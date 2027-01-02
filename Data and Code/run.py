from pathlib import Path
from datetime import datetime, timezone
from importlib import metadata
import argparse
import csv
import hashlib
import json
import os
import platform
import subprocess
import sys
import time


ROOT = Path(__file__).resolve().parent
PAPER = ROOT.parent


def digest(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def rows(path):
    with path.open('r', encoding='utf-8-sig', newline='') as stream:
        return list(csv.DictReader(stream))


def now():
    return datetime.now(timezone.utc).isoformat(timespec='seconds')


def run():
    if not __debug__ or sys.version_info < (3, 11):
        raise SystemExit('Use Python 3.11 or later with assertions enabled.')
    parser = argparse.ArgumentParser(description='Evaluate the article and supplement in sequence.')
    parser.add_argument('--out', required=True, type=Path,
                        help='A new directory outside the supplied paper and data directories.')
    parser.add_argument('--plots', action='store_true',
                        help='Regenerate the quantitative figures and compare all exports.')
    parser.add_argument('--measurements', type=Path, nargs='?', const=ROOT,
                        help='Read the supplied signals or their equivalents in a separate input tree.')
    parser.add_argument('--quick', action='store_true',
                        help='Run the short numerical checks and a subset of any requested plots.')
    arg = parser.parse_args()
    target = arg.out.resolve()
    data = arg.measurements.resolve() if arg.measurements else None
    fig_tree = PAPER / 'Figures'
    source_tree = PAPER
    if target.exists() or target.is_relative_to(source_tree) or (data and target.is_relative_to(data)):
        raise SystemExit('Choose a fresh, separate output directory.')
    if data:
        raw = {r['Relative_file']: r['SHA256'] for r in rows(ROOT / 'Measurement_files.csv')}
        missing = [x for x in raw if not (data / x).is_file()]
        if missing:
            tip = ' See restore_frame.py and Sources.md.' if any('experiments/Frame/' in x for x in missing) else ''
            raise SystemExit(f'Missing {len(missing)} source files. First missing file is {missing[0]}.' + tip)
    env = dict(os.environ)
    for key in ['OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS',
                'BLIS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'NUMEXPR_NUM_THREADS']:
        env[key] = '1'
    env.update(PYTHONUTF8='1', PYTHONDONTWRITEBYTECODE='1', PYTHONHASHSEED='0',
               MPLBACKEND='Agg', PYTHONOPTIMIZE='')
    names = ['numpy', 'scipy', 'mpmath', 'networkx']
    if arg.plots:
        names.append('matplotlib')
    if data:
        names.append('duckdb')
    packages = {k:metadata.version(k) for k in names}
    target.mkdir(parents=True)
    log = dict(start=now(), python=platform.python_version(), system=platform.platform(),
               libraries=packages, manifest=digest(ROOT / 'Files.csv'),
               run=digest(Path(__file__)), steps=[], status='checking')
    def save():
        (target / 'Run.json').write_text(json.dumps(log, indent=2) + '\n', encoding='utf-8')
    save()
    source = rows(ROOT / 'Files.csv')
    measurements = {r['Relative_file'] for r in rows(ROOT / 'Measurement_files.csv')}
    if len(set(row['File'] for row in source)) != len(source):
        raise AssertionError('Nonunique file identifiers')
    indexed = {r['File'][len('Data and Code/'):]:r['SHA256'] for r in source if r['File'].startswith('Data and Code/')}
    if any(indexed.get(row['Relative_file']) != row['SHA256'] for row in rows(ROOT/'Measurement_files.csv')):
        raise AssertionError('Signal identifiers differ across manifests')
    n = 0
    for row in source:
        if row['File'].startswith(('Data and Code/field/raw/', 'Data and Code/inputs/experiments/')) and row['File'][len('Data and Code/'):] in measurements:
            continue
        category, child = row['File'].split('/', 1)
        if category == 'Figures' and not fig_tree.exists():
            continue
        parent = {'Data and Code': ROOT, 'Figures': fig_tree}[category]
        path = (parent / child).resolve()
        if not path.is_relative_to(parent) or not path.is_file() or digest(path) != row['SHA256']:
            raise ValueError('Source mismatch in ' + row['File'])
        n += 1
    log['checked_files'] = n
    log['figure_reference'] = 'files and manifest' if fig_tree.exists() else 'manifest only'
    log['status'] = 'running'
    save()
    steps = [('mechanics_unit','mechanics',['--scope','unit']), ('unit', 'check_results', ['unit']), ('basis', 'check_clocks', ['--mode','unit']), ('fit', 'verify_methods', ['--scope','fit']),
             ('mechanics_small','mechanics',['--scope','small']), ('small', 'check_results', ['small']), ('subset','verify_methods',['--scope','small']),
             ('definition','check_discussion',['unit']),('paired','check_discussion',['pilot'])]
    if not arg.quick:
        steps.extend([('theory','mechanics',['--scope','full']), ('clocks', 'check_clocks', ['--mode','all']),
                      ('methods', 'verify_methods', ['--scope','full']),
                      ('results', 'check_results', ['full']),
                      ('transitions', 'paired_transitions', []),
                      ('reconstruction', 'phase_reconstruction', []),
                      ('modes', 'mode_screen', []),
                      ('radial', 'radial_history', []),
                      ('orders', 'check_comparisons', []),
                      ('envelope', 'paired_envelope', []),
                      ('witnesses', 'ordered_subsets', ['verify']),
                      ('certificates', 'ordered_subsets', ['build']),
                      ('intro', 'check_intro', []),
                      ('discussion', 'check_discussion', ['all']),
                      ('supplement', 'supplement', [])])
    steps.extend([('sensitivity','decision_sensitivity',[]),('broadband','broadband_stability',[]),('interactions','interactions',[])])
    if arg.plots:
        steps.append(('figures','redraw',['--only','03','05','09','14','15','S02','S03','S14','S28','S49','S73','16','S74','S75','17','S76','S77'] if arg.quick else []))
    if data:
        steps.append(('measurements','measured_records',['--data', str(data)]))
    for alias, name, args in steps:
        program = ROOT / 'analysis' / (name + '.py')
        print('Starting',alias,flush=True)
        start = time.monotonic()
        dest = target / alias
        task = dict(name=alias, program=program.name, sha256=digest(program), start=now())
        log['steps'].append(task)
        save()
        with (target / (alias+'.log')).open('wb') as stream:
            status = subprocess.run([sys.executable,'-B','-X','utf8','-u',str(program),
                                     *args,'--out',str(dest)], cwd=ROOT,env=env,
                                     stdout=stream,stderr=subprocess.STDOUT).returncode
        task.update(end=now(),seconds=time.monotonic()-start,returncode=status)
        save()
        if status:
            log['status']='failed'
            save()
            raise SystemExit(f'{alias} failed. Inspect {alias}.log.')
        task['reports'] = {f.name:digest(f) for f in dest.iterdir() if f.is_file()}
        if alias in ('sensitivity','broadband','interactions'):
            files = sorted((ROOT / 'results' / alias).glob('*.csv'))
            if len(files) != {'sensitivity':8,'broadband':5,'interactions':9}[alias]:
                raise AssertionError('Missing decision outputs')
            task['compared'] = len(files)
            task['identical'] = sum(digest(v) == digest(dest / v.name) for v in files)
        if alias == 'theory':
            stats = rows(dest/'Comparisons.csv')
            if len(stats) != 72:
                raise AssertionError('Missing theory comparisons')
            task.update(theory_tables=len(stats), identical_tables=sum(r['byte_identical']=='True' for r in stats))
        if alias == 'figures':
            stats = json.loads((dest / 'Run.json').read_text(encoding='utf-8'))
            task.update(figures=stats['count'], compared=stats['compared'], identical=stats['match'])
            if stats['count'] != (17 if arg.quick else 84):
                raise AssertionError('Unexpected figure count')
            if stats['match'] != stats['compared']:
                print('Export differences. Assess figures/Comparison.csv for rendering or data differences.')
        if alias == 'certificates':
            files=sorted((ROOT/'results'/'certificates').glob('*.csv'))
            if len(files)!=7 or not all((dest/q.name).is_file() for q in files):
                raise AssertionError('Missing conflict or attainment tables')
            task['certificates']={f.name: digest(f)==digest(dest/f.name) for f in files}
            if not all(task['certificates'].values()):
                print('A certificate differs. Check the alternative integer solution against its bounds.')
        if alias == 'measurements':
            checked = {r['Relative_file']:r['SHA256'] for r in rows(dest / 'Measurement_files.csv')}
            if raw != checked:
                raise AssertionError('The measured signal inventory changed')
            task['source_files'] = len(checked)
        print('Completed',alias,round(task['seconds'],2),'s',flush=True)
        save()
    comparisons = []
    for saved in rows(ROOT/'Reference_outputs.csv'):
        rel = Path(saved['Table'])
        if rel.parts[0] not in {s[0] for s in steps}:
            continue
        current = target / rel
        if not current.is_file():
            raise AssertionError(f'Missing output {rel}')
        same = digest(current) == saved['SHA256']
        comparisons.append(dict(file=rel.as_posix(), reference=saved['SHA256'],
                                reproduced=digest(current), identical=same))
    log['compared']=comparisons
    if any(not item['identical'] for item in comparisons):
        print('Check differences in table hashes in Run.json against numerical tolerances.')
    if not arg.quick and len(comparisons)!=(38 if data else 32):
        raise AssertionError('Missing comparison tables')
    changed = sum(not item['identical'] for item in comparisons)
    changed += sum(r.get('compared', 0) - r.get('identical', 0) for r in log['steps'])
    changed += sum(sum(not v for v in r.get('certificates',{}).values()) for r in log['steps'])
    log.update(end=now(),status='differences' if changed else 'complete')
    print('Reference tables compared', len(comparisons), 'Total differences', changed)
    save()
    if changed:
        raise SystemExit('Inspect the numerical and plot differences in the output directory.')


if __name__ == '__main__':
    run()
