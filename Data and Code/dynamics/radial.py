from pathlib import Path
import hashlib
import argparse
import numpy as np
from replay import HOME, ROOT, MODEL, rows, require, verify, materialise, simulate, sha, payload

EXTRA = HOME / 'Blade_outputs.dat'
FILENAME = MODEL + '_AeroDyn15.dat'
WINDOW = slice(2400, 7801)
MACH = [f'AB{b}N{j:03d}M' for b in range(1, 4) for j in range(1, 51)]


def extract(stream, arm):
    for _ in range(6):
        next(stream)
    keys = next(stream).decode('ascii').split()
    units = next(stream).decode('ascii').split()
    nb = 40 if arm == 'S' else 640
    require(len(set(keys)) == len(keys) == len(units) == nb, 'Output channel count')
    cols = ['Time', 'M1N1MKye'] + (MACH if nb == 640 else [])
    chosen = [keys.index(k) for k in cols]
    require([units[k] for k in chosen] == ['(s)', '(N*m)'] + ['(-)'] * (len(cols)-2), 'Channel units')
    x = np.loadtxt(stream, usecols=chosen, ndmin=2)
    require(x.shape == (8001, len(cols)) and np.all(np.isfinite(x)), 'Record shape')
    require(np.max(np.abs(x[:, 0] - np.arange(8001) / 20)) < 1e-8, 'Clock')
    m = x[WINDOW, 1].copy()
    if nb == 40:
        return m, None
    u = x[WINDOW, 2:].reshape(len(m), 3, 50)
    return m, u.max(axis=1).max(axis=0)


def store(data, folder):
    data.sort(key=lambda x: x[0])
    case, moment, station = zip(*data)
    require(len(set(case)) == len(case) == 90, 'Record identifiers')
    keep = np.array([i for i, s in enumerate(station) if s is not None])
    require(len(keep) == 72, 'Number of station runs')
    np.savez_compressed(folder / 'Sections.npz', Case=np.array(case), Time_s=np.arange(2400,7801)/20,
                        Section_Nm=np.stack(moment), Station_rows=keep,
                        Mach_max=np.stack([station[i] for i in keep]))


def main():
    ap=argparse.ArgumentParser(description='Export, run or collect aerodynamic diagnostics')
    modes = ap.add_mutually_exclusive_group(required=True)
    modes.add_argument('--case',nargs='+',help='One or more diagnostic identifiers from Cases.csv')
    modes.add_argument('--collect',type=Path,help='Root with all 90 solved case folders')
    ap.add_argument('--out',type=Path,required=True)
    ap.add_argument('--bin',type=Path,help='When present, run both solvers from this folder')
    args=ap.parse_args()
    out=args.out.resolve()
    require(not out.exists() and not out.is_relative_to(ROOT.parent), 'Use a new folder outside the article')
    index,decks,storms=verify()
    cases={k:r for k,r in index.items() if r['Series']=='Diagnostic'}
    require(len(cases)==90, 'Six paths, three restraints and five settings')
    require(hashlib.sha256(payload(EXTRA.read_bytes())).hexdigest() == '151e58e0344ee1c2aee2628531430400768b21325c5a2b50a34cbc6cd0c6962b', 'Station file')
    if args.case:
        require(set(args.case) <= cases.keys() and len(args.case)==len(set(args.case)), 'Invalid diagnostic')
        for k in args.case:
            r=cases[k]
            site=materialise(r,decks[r['Set']],out/k)
            if r['Setting']=='N':
                (site/FILENAME).write_bytes(payload(EXTRA.read_bytes()))
                with (out/k/'Input_sources.txt').open('a',encoding='utf8') as f:
                    print(FILENAME, EXTRA.read_bytes().splitlines()[0].decode('ascii'), file=f)
            if args.bin:
                simulate(site,r,args.bin.resolve(),storms)
                with (site/'sim.out').open('rb') as stream:
                    moment,station=extract(stream,r['Setting'])
                print(k, 'peak in N m', abs(moment).max(),
                      'maximum Mach number', None if station is None else station.max(),flush=True)
        return
    require(not args.bin,'Do not supply a solver when collecting records')
    data=[]
    for k,r in cases.items():
        site=args.collect/k/'OpenFAST'/MODEL
        for file,value in decks[r['Set']].items():
            expected=hashlib.sha256(payload(EXTRA.read_bytes())).hexdigest() if r['Setting']=='N' and file==FILENAME else value
            require(sha(site/file)==expected, 'Input mismatch for '+k+' '+file)
        with (site/'sim.out').open('rb') as stream:
            data.append((k,*extract(stream,r['Setting'])))
    out.mkdir(parents=True)
    store(data,out)


if __name__=='__main__':
    main()
