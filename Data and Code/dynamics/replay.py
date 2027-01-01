from pathlib import Path
from decimal import Decimal
from collections import Counter
import argparse
import csv
import hashlib
import json
import os
import re
import shutil
import subprocess
import zipfile

HOME = Path(__file__).resolve().parent
ROOT = HOME.parent
ROTOR = 'IEA-15-240-RWT'
MODEL = ROTOR + '-Monopile'
SOLVERS = ('openfast_x64.exe', 'TurbSim_x64.exe', 'libdiscon.dll')
os.environ.update(OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1', MKL_NUM_THREADS='1',
                  BLIS_NUM_THREADS='1', NUMEXPR_NUM_THREADS='1')


def rows(path):
    with path.open(encoding='utf-8-sig', newline='') as stream:
        return list(csv.DictReader(stream))


def load(path):
    return json.loads(path.read_text(encoding='utf-8-sig'))


def sha(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def require(ok, cause):
    if not ok:
        raise ValueError(cause)


def payload(record):
    note, sep, body = record.partition(b'\n')
    require(sep and note.startswith(b'! Study input | ') and body, 'Missing source notice')
    return body


def verify():
    cases = rows(HOME / 'Cases.csv')
    inputs = load(HOME / 'Inputs.json')
    index = {q['Case']:q for q in cases}
    storms = {q['tag']:q for q in rows(ROOT/'inputs/paired_records/Environment.csv')}
    require(len(index) == len(cases) and {q['Set'] for q in cases} == set(inputs), 'Case index')
    require(len(storms) == 491, 'Cohort size')
    require({r['Path'] for r in cases if r['Series']=='Paired'} == set(storms), 'Cohort identifiers')
    require(len({r['wind_sha256'] for r in storms.values()}) == len(storms), 'Wind realisations')
    files = {v for deck in inputs.values() for v in deck.values()}
    for key, deck in inputs.items():
        require(hashlib.sha256(json.dumps(deck,sort_keys=True).encode()).hexdigest()==key, key)
        require(all(Path(k).name==k and not k.startswith('.') for k in deck), 'Unsafe input name')
    with zipfile.ZipFile(HOME/'Solver_inputs.zip') as data:
        require(files == set(data.namelist()), 'Input objects')
        for k in files:
            require(hashlib.sha256(payload(data.read(k))).hexdigest()==k, k)
        sections = set()
        for r in cases:
            deck = inputs[r['Set']]
            require(set(['field.inp','iw.dat',r['Driver'],MODEL+'_DISCON.IN']) <= set(deck),r['Case'])
            require((r['Group']=='Auxiliary' and r['Path'] not in storms) or
                    (r['Group']==storms[r['Path']]['role']), r['Path'])
            driver = payload(data.read(deck[r['Driver']])).decode('utf-8-sig')
            opts = {s.split()[1]:s.split()[0].strip('"') for s in driver.splitlines()
                    if len(s.split())>1 and s.split()[1] in ('DT','DT_Out','TMax','TStart','SubFile')}
            require(opts['SubFile'] in deck and float(opts['TStart'])==0, r['Case'])
            for key, label in [('DT','Step_s'),('DT_Out','OutputStep_s'),('TMax','End_s')]:
                require(Decimal(opts[key]) == Decimal(r[label]), r['Case'])
            require(float(r['End_s'])==400, 'Duration')
            if r['Series']=='Paired':
                key=(r['Path'], float(r['Restraint_m']), r['Discretisation'])
                require(key not in sections, 'Repeated comparison')
                sections.add(key)
    requested=set()
    for tag, rec in storms.items():
        requested.add((tag, 0., 'std'))
        for ell in ([15.] if rec['role']=='Fit' else [7.5,10.,22.5,30.]):
            requested.add((tag,ell,'std'))
            if rec['role'] not in ('W','Fit'):
                requested.add((tag,ell,'both'))
    require(requested == sections, 'Unpaired response')
    fine = [(r['Path'],float(r['Restraint_m'])) for r in cases if r['Group'] in ('Z','Y')
            and r['Series'] in ('Modes','Modal') and r['Discretisation']=='D4N4_M4']
    require(len(fine)==len(set(fine))==832, 'Additional four-mode cases')
    stopped = {r['Case'] for r in cases if r['Outcome'] == 'Stopped'}
    require(len(stopped) == 8 and len(cases) == 7052 and stopped == {
        r['Case'] for r in cases if r['Series'] == 'Modes' and r['Discretisation'] == 'D2N2_M4'
    }, 'Stopped diagnostics')
    for r in cases:
        if r['Case'] in stopped:
            require(0 < Decimal(r['Stop_s']) < 120, r['Case'])
        else:
            require(r['Outcome'] == 'Complete' and not r['Stop_s'], r['Case'])
    print('Completed cases', len(cases)-len(stopped), 'stopped before the window', len(stopped))
    print(len(cases),'cases and',len(files),'distinct input files checked')
    print('Primary paired solutions',len(sections),'over',len(storms),'forcing paths')
    return index,inputs,storms


def materialise(r, deck, folder):
    site = folder/'OpenFAST'/MODEL
    site.mkdir(parents=True, exist_ok=False)
    shutil.copytree(HOME/'Turbine'/ROTOR, site.parent/ROTOR)
    with zipfile.ZipFile(HOME/'Solver_inputs.zip') as data:
        for filename, key in deck.items():
            (site/filename).write_bytes(payload(data.read(key)))
        with (folder/'Input_sources.txt').open('w',encoding='utf8') as f:
            for filename,key in sorted(deck.items()):
                note=data.read(key).partition(b'\n')[0].decode('ascii')
                print(filename, note, file=f)
    shutil.copyfile(HOME/'Turbine'/'LICENSE.txt', folder/'Model_license.txt')
    return site


def execute(exe, parameter, site, stop=None):
    logfile = site/(exe.stem+'.txt')
    kw = {'creationflags':subprocess.CREATE_NO_WINDOW} if os.name=='nt' else {}
    with logfile.open('wb') as stream:
        task=subprocess.run([str(exe),parameter], cwd=site, stdout=stream, stderr=subprocess.STDOUT,
                            stdin=subprocess.DEVNULL,timeout=21600, **kw)
    status=logfile.read_text(encoding='utf-8',errors='replace')
    if stop is not None:
        text = ' '.join(status.lower().split())
        match = re.search(r'at simulation time ([0-9]+[.][0-9]+)', text)
        require('fatal error' in text and 'terminated normally' not in text and match and
                'larger than 0.4 radians' in text and 'mach number exceeds 1.0' in text,
                'Unexpected outcome. Inspect ' + str(logfile))
        final = Decimal(match.group(1))
        require(abs(final-Decimal(stop)) <= Decimal('0.0005') and final < 120,
                'Different termination time in ' + str(logfile))
        return dict(Outcome='Stopped', Stop_s=str(final), Return_code=task.returncode)
    require(task.returncode==0 and 'terminated normally' in status and 'fatal error' not in status.lower(),
            'Inspect '+str(logfile))
    return {q:status.lower().count(q) for q in ['mach number exceeds','turning off ua','clamped to the grid']}


def field_hash(path, tag, storms):
    if tag not in storms:
        return sha(path)
    conditions = {s['Path']:s['Description'] for s in rows(HOME/'Wind_headers.csv')}
    require(set(conditions) == set(storms), 'Wind descriptions')
    with path.open('rb') as stream:
        info = stream.read(70)
        size = int.from_bytes(info[66:70], 'little')
        expected = conditions[tag].encode('ascii')
        require(size == len(expected), 'Wind description length')
        text = stream.read(size)
        require(text.startswith(b'This full-field file was generated by TurbSim on '), 'Wind description')
        check = hashlib.sha256(info + expected)
        for block in iter(lambda: stream.read(2**20), b''):
            check.update(block)
    require(check.hexdigest()==storms[tag]['wind_sha256'], 'Wind mismatch for '+tag)
    return check.hexdigest()


def simulate(site, r, binaries, storms, source=None):
    hashes=load(ROOT/'config/paired.json')['bin_SHA256']
    for f in SOLVERS:
        require(sha(binaries/f)==hashes[f], 'Binary mismatch for '+f)
    servo=(site/(MODEL+'_ServoDyn.dat')).read_text(encoding='utf-8-sig')
    controller=next(line.split()[0].strip('"') for line in servo.splitlines() if 'DLL_FileName' in line)
    target=(site/controller).resolve()
    require(target.parent.name in ('bin','of') and target.parent.parent==site.parents[1], 'Controller path')
    target.parent.mkdir(exist_ok=True)
    shutil.copyfile(binaries/'libdiscon.dll', target)
    if source is None:
        execute(binaries/'TurbSim_x64.exe', 'field.inp', site)
    else:
        require(r['Path'] in storms, 'Auxiliary inputs need their own wind generation')
        shutil.copyfile(source,site/'field.bts')
    wind=field_hash(site/'field.bts',r['Path'],storms)
    flags=execute(binaries/'openfast_x64.exe',r['Driver'],site,r['Stop_s'] or None)
    return wind,flags

def moments(path, r):
    import numpy as np
    with path.open('rb') as f:
        for _ in range(6):
            next(f)
        labels=next(f).decode().split()
        units=next(f).decode().split()
        cols=[labels.index(v) for v in ('Time','M1N1MKye','-ReactMYss')]
        require([units[k] for k in cols]==['(s)','(N*m)','(N*m)'], 'Channel units')
        x=np.loadtxt(f,usecols=cols,ndmin=2)
    dt=float(r['OutputStep_s'])
    require(x.shape==(round(400/dt)+1,3) and np.isfinite(x).all(), 'Output array')
    t=np.arange(len(x))*dt
    require(np.max(np.abs(t-x[:,0]))<0.000051,'Time column')
    sel=slice(round(120/dt),round(390/dt)+1)
    step=round(.05/dt)
    require(abs(step*dt-.05)<1e-9, 'Common grid')
    y=x[sel,1]
    y0=y[::step]
    require(len(y0)==5401,'Score window')
    top=int(np.argmax(abs(y)))
    report=dict(Peak_Nm=float(abs(y[top])), First_time_s=float(t[sel][top]),
                Matched_peak_Nm=float(np.max(abs(y0))), Samples=len(y))
    if r['Series']=='Paired':
        match=[]
        p=ROOT/'inputs/paired_records'
        ell=float(r['Restraint_m'])
        def test(v,w):
            a=np.asarray(v,dtype=float)
            b=np.asarray(w,dtype=float)
            require(a.shape==b.shape, 'Shape')
            match.append(float(np.max(abs(a-b))))
        def find(f):
            return f['tag'].tolist().index(r['Path'])
        if r['Group']=='Fit':
            with np.load(ROOT/'inputs/development/old15.npz',allow_pickle=False) as f:
                test(x[:,1:],f['data'][find(f),int(ell==15.)][:,[0,2]])
        elif ell==0.:
            with np.load(p/(r['Group']+'.npz'),allow_pickle=False) as f:
                j=find(f)
                test(x[:,1],f['section_Nm'][j])
                test(x[:,2],f['reaction_Nm'][j])
        elif r['Group']=='W':
            with np.load(p/'W_standard.npz',allow_pickle=False) as f:
                col=f['length_m'].tolist().index(ell)
                test(y0,f['changed_Nm'][find(f),col])
        else:
            with np.load(p/(r['Group']+'.npz'),allow_pickle=False) as f:
                col=f['length_m'].tolist().index(ell)
                vec=f['reference_MNm'][find(f),col]*1.e6
                if r['Discretisation']=='std':
                    test(report['Matched_peak_Nm'],vec[0])
                else:
                    test(report['Matched_peak_Nm'],vec[1])
                    test(report['Peak_Nm'],vec[2])
        report['Max_difference_Nm']=max(match)
        require(max(match)<=1.e-5,'Archived response mismatch in N m for '+r['Case']+' of '+str(max(match)))
    return report


def main():
    ap=argparse.ArgumentParser(description='Check input files, export a deck or run a coupled case.')
    ap.add_argument('--case',nargs='+',help='Identifiers from Cases.csv, in the desired order')
    ap.add_argument('--out',type=Path,help='Fresh output root outside the supplied article directory')
    ap.add_argument('--bin',type=Path,help='Folder with the two solver executables and the controller')
    ap.add_argument('--solve',action='store_true',help='Generate the incident field and solve each selected case')
    ap.add_argument('--wind',type=Path,help='Existing TurbSim field for one forcing path, verified before use')
    ap.add_argument('--reproduce-stop', action='store_true',
                    help='Deliberately reproduce a stopped diagnostic without evaluating a peak')
    args=ap.parse_args()
    require(not args.reproduce_stop or args.solve, 'Use --reproduce-stop with --solve')
    require(not args.wind or args.solve, 'Use a supplied field only with the solver')
    index,decks,storms=verify()
    if args.case is None:
        require(not (args.out or args.solve or args.bin),'Select at least one case')
        return
    require(args.out is not None and not args.out.exists(),'Choose a new output directory')
    out=args.out.resolve()
    require(not out.is_relative_to(ROOT.parent),'Keep results separate from the article')
    require(len(set(args.case))==len(args.case) and set(args.case)<=set(index),'Unknown or duplicate case')
    if args.solve:
        for case in args.case:
            require(args.reproduce_stop == (index[case]['Outcome'] == 'Stopped'),
                    'Use --reproduce-stop only for the separate set of stopped diagnostics')
    require(not args.solve or args.bin is not None, 'Supply the solver location')
    fields={}
    for case in args.case:
        r=index[case]
        print(case,flush=True)
        site=materialise(r,decks[r['Set']],out/case)
        if args.solve:
            wind,flags=simulate(site,r,args.bin.resolve(),storms,fields.get(r['Path'],args.wind))
            if r['Path'] in storms:
                fields[r['Path']]=site/'field.bts'
            if args.reproduce_stop:
                record = dict(Case=case, Wind=wind, Raw_file=sha(site/'field.bts'), **flags)
                (out/case/'Termination.json').write_text(json.dumps(record, indent=2)+chr(10), encoding='utf8')
                print(flags, flush=True)
                continue
            report=moments((site/r['Driver']).with_suffix('.out'),r)
            selected = {q['Case']: q for q in rows(HOME/'Mode_responses.csv')}
            if case in selected:
                saved = selected[case]
                error = max(abs(report['Peak_Nm'] - float(saved['Peak_Nm'])),
                            abs(report['Matched_peak_Nm'] - float(saved['Common_Nm'])))
                require(error <= 1e-5, 'Diagnostic peak mismatch in N m for ' + case)
                require(abs(report['First_time_s'] - float(saved['First_peak_s'])) < 1e-6,
                        'Diagnostic time mismatch for ' + case)
                report['Diagnostic_difference_Nm'] = error
            result=dict(Case=case,Wind=wind,Raw_file=sha(site/'field.bts'),Warnings=flags,**report)
            (out/case/'Peaks.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf8')
            print(report,flush=True)


if __name__=='__main__':
    main()
