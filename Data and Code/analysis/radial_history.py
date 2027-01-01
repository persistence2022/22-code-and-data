from pathlib import Path
from collections import Counter
import csv
import argparse
import numpy as np

from airfoil_events import counts as event_counts

ROOT = Path(__file__).resolve().parents[1]
LIMIT = 230.
BAND = 11.5


def rows(path):
    with path.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))


def save(path, data):
    with path.open('w', encoding='utf8', newline='') as f:
        out = csv.DictWriter(f, fieldnames=list(data[0]), lineterminator='\n')
        out.writeheader()
        out.writerows(data)


def side(v):
    if v <= LIMIT - BAND:
        return -2
    if v < LIMIT:
        return -1
    if v == LIMIT:
        return 0
    return 1 if v < LIMIT + BAND else 2


def measures(x, y, t):
    i, j = np.argmax(abs(x)), np.argmax(abs(y))
    p, q, held = abs(x[i]), abs(y[j]), abs(y[i])
    centre = min(p,q) <= LIMIT <= max(p,q)
    conflict = centre and (min(p,q) <= LIMIT - BAND or max(p,q) >= LIMIT + BAND)
    a, b = side(p), side(q)
    assert held <= q and abs(q-p) <= max(abs(x-y)) + 1.e-9
    return dict(ref=p, alt=q, difference=q-p, at_ref=held-p, reselect=q-held,
                t_ref=t[i], t_alt=t[j], max_signal=np.max(abs(x-y)),
                rms_signal=np.linalg.norm(x-y)/np.sqrt(len(x)), sign_ref=int(np.sign(x[i])),
                sign_alt=int(np.sign(y[j])), from_label=a, to_label=b,
                cross=int(a*b < 0), touch=int(a*b == 0),
                required_flip=int((a if abs(a)==2 else 0)!=(b if abs(b)==2 else 0)),
                conflict=int(conflict))


def run(out, data):
    cases=rows(ROOT/'inputs/rotor/Channel_map.csv')
    cases={r['Case']: r for r in cases}
    reference=ROOT/'results/radial/diagnostic'
    peaks=rows(reference/'peaks.csv')
    stations=rows(reference/'geometry.csv')
    assert [int(r['station']) for r in stations] == list(range(1,51))
    with np.load(data, allow_pickle=False) as f:
        names=f['Case'].tolist()
        assert len(set(names))==len(names)==90 and set(names)==set(cases)
        moment=f['Section_Nm'] / 1.e6
        mach=f['Mach_max']
        times=f['Time_s']
        station_rows=f['Station_rows']
    assert moment.shape==(90,5401) and np.array_equal(times,np.arange(2400,7801)/20)
    assert mach.shape==(72,50) and np.all(np.isfinite(moment)) and np.all(np.isfinite(mach))
    assert np.array_equal(station_rows,[i for i,n in enumerate(names) if cases[n]['Setting']!='S'])
    samples={}
    source={}
    mach_rows=[]
    for i,case in enumerate(names):
        record=cases[case]
        label=record['Setting']
        tag=record['Path']
        ell=float(record['Restraint_m'])
        key=(tag,ell,label)
        assert key not in samples and abs(np.max(abs(moment[i]))*1e6 - float(record['Peak_Nm'])) < 1e-5
        samples[key]=moment[i]
        source[key]=record['Raw']
    assert len(set(k[0] for k in samples))==6 and {k[1] for k in samples}=={0.,10.,22.5}
    for k,i in enumerate(station_rows):
        record=cases[names[i]]
        label=record['Setting']
        enabled=np.array([int(s[label])==1 for s in stations])
        hit=mach[k] > .30
        idx=np.flatnonzero(hit)
        first=int(idx[0]+1) if idx.size else 0
        assert first==int(record['Mach_first']) and np.max(mach[k])==float(record['Mach_max'])
        mach_rows.append(dict(Case=names[i],Path=record['Path'],Length_m=record['Restraint_m'],
                              Setting=label,First_station=first,Above=int(hit.sum()),
                              Solver_warning=int(record['Mach_warning']),
                              Eligible_above=int(np.sum(hit & enabled)),Peak_Mach=np.max(mach[k]),
                              Peak_eligible_Mach=np.max(mach[k,enabled])))
    records=[]
    contrasts={}
    for r in peaks:
        tag,ell,arm=r['tag'],float(r['ell']),r['arm']
        u,v=arm.split('to') if 'to' in arm else ('N',arm)
        assert source[tag,ell,v]==r['raw']
        result=measures(samples[tag,ell,u],samples[tag,ell,v],times)
        for label,value in result.items():
            assert abs(float(r[label])-value) <= (1e-9 if label in
                   ('ref','alt','difference','at_ref','reselect','max_signal','rms_signal') else 0.), (tag,ell,arm,label)
        contrasts[tag,ell,arm]=result
        records.append(dict(Path=tag,Length_m=ell,Setting=arm,**result))
    assert len(contrasts)==len(records)==216
    differences=[]
    for a,b in [('NtoO','NtoI'), ('ItoB','OtoB')]:
        for tag,ell in sorted(set((k[0],k[1]) for k in samples)):
            x,y=contrasts[tag,ell,a],contrasts[tag,ell,b]
            delta={s:abs(x[s])-abs(y[s]) for s in ['rms_signal','max_signal','difference']}
            differences.append(dict(Path=tag,Length_m=ell,Outer=a,Inner=b,**delta))
    for v in 'NOIB':
        subset=[r for r in mach_rows if r['Setting']==v]
        print(v,len(subset),Counter(r['First_station'] for r in subset),
              sum(r['Eligible_above']>0 for r in subset), max(r['Peak_Mach'] for r in subset),
              sum(r['Solver_warning'] for r in subset))
    for c in ['NtoO','ItoB']:
        subset=[r for r in differences if r['Outer']==c]
        print(c, len(subset), [sum(r[f]>0 for r in subset) for f in delta])
    out.mkdir(parents=True)
    save(out/'Contrasts.csv',records)
    save(out/'Stations.csv',mach_rows)
    save(out/'Event_counts.csv',event_counts())
    save(out/'Outer_minus_inner.csv',differences)


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--out',type=Path,required=True)
    ap.add_argument('--records',type=Path,default=ROOT/'inputs/rotor/Sections.npz')
    args=ap.parse_args()
    target=args.out.resolve()
    if not __debug__ or target.is_relative_to(ROOT.parent) or target.exists():
        raise SystemExit('Use a new folder outside the article with assertions enabled.')
    run(target,args.records)
