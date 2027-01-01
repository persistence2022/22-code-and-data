from pathlib import Path
import argparse
import csv
import hashlib
import json
import os
import shutil
import sys
from decimal import Decimal, InvalidOperation

ROOT = Path(__file__).resolve().parents[1]
STORED = ROOT / 'results' / 'calculations'
sys.path[:0] = [str(ROOT / folder) for folder in ['calculations','src','dynamics']]


def digest(p):
    with p.open('rb') as stream:
        return hashlib.file_digest(stream,'sha256').hexdigest()


def compare(q, original):
    same = digest(q)==digest(original)
    with q.open(encoding='utf-8-sig',newline='') as handle:
        first = list(csv.reader(handle))
    if same:
        return len(first)-1, True, 0, 0.
    with original.open(encoding='utf-8-sig',newline='') as handle:
        second = list(csv.reader(handle))
    if first[0] != second[0] or len(first)!=len(second):
        raise ArithmeticError('Schema or row count in ' + str(original))
    changed, maximum = 0, Decimal(0)
    for row,(v,w) in enumerate(zip(first[1:],second[1:],strict=True),2):
        for field,a,b in zip(first[0],v,w,strict=True):
            if a==b:
                continue
            try:
                x,y = Decimal(a),Decimal(b)
                if not (x.is_finite() and y.is_finite()):
                    raise InvalidOperation
                if all(s.lstrip('+-').isdigit() for s in (a,b)) and x!=y:
                    raise InvalidOperation
                delta = abs(x-y)/max(Decimal(1),abs(x),abs(y))
                if delta > Decimal('1e-11'):
                    raise InvalidOperation
            except InvalidOperation as error:
                raise ArithmeticError(f'{original} row {row} field {field} returned {a}, expected {b}') from error
            maximum=max(maximum,delta)
            changed+=1
    return len(first)-1,False,changed,float(maximum)


def run():
    if not __debug__:
        raise SystemExit('Assertions must be enabled.')
    parser = argparse.ArgumentParser(description='Rebuild the beam, signed sampling bounds and finite decisions.')
    parser.add_argument('--out', type=Path,required=True)
    parser.add_argument('--scope',choices=('unit','small','full'), default='full')
    opts = parser.parse_args()
    base=opts.out.resolve()
    if base.exists() or base.is_relative_to(ROOT.parent):
        raise FileExistsError('Choose a fresh output directory outside the article.')
    base.mkdir(parents=True)
    work=base/'calculations'
    os.environ['MONOPILE_RESULTS']=str(base)
    import replay, load_bounds
    import dyadic, phase_beam, phase_trials, enclosed_beam, section_transfer
    import check_schedule, phase_law, support_envelope, time_error, policy_trials
    import folded, joint_archive, joint_cases, taps, check_taps, linear_archive, linear_size
    import partial_order, verify_ladder, check_bound, paired_bound
    from common import table

    def record(label,result):
        print(label, result, flush=True)
        return result

    if opts.scope=='unit':
        results={}
        for m in [dyadic,phase_beam,folded,joint_archive,joint_cases,taps,check_taps,linear_archive,
                  linear_size,policy_trials,time_error,partial_order,verify_ladder,paired_bound,check_bound]:
            method=m.test if m is dyadic else m.unit
            r=method()
            results[m.__name__]=record(m.__name__,r if r is not None else 'pass')
        deck=section_transfer.module_check()
        table(base/'Static_transfer.csv',deck)
        results['static_conditions']=len(deck)
        index,decks,storms=replay.verify()
        results['inputs']=dict(cases=len(index),sets=len(decks),wind_paths=len(storms))
        (base/'Module_checks.json').write_text(json.dumps(results,indent=2,default=str)+'\n',encoding='utf-8')
        return

    trial=opts.scope=='small'
    for n in ((4,) if trial else (4,5,6,7)):
        for rel in [f'sampling/lower_{n}.csv.gz',f'sampling/cover_{n}.json']:
            (work/rel).parent.mkdir(exist_ok=True,parents=True)
            shutil.copyfile(STORED/rel,work/rel)
    phase_beam.main(base,trial)
    phase_trials.main(base,trial)
    first=enclosed_beam.run(base,False)
    if not trial:
        second=enclosed_beam.run(base,False,True)
        overlaps=[]
        for x,y in zip(first,second,strict=True):
            assert (x['topic'],x['quantity'])==(y['topic'],y['quantity'])
            if x['quantity'] in ('max_tail','max_Anorm'):
                continue
            low=max(x['dyadic_lower'],y['dyadic_lower'])
            high=min(x['dyadic_upper'],y['dyadic_upper'])
            assert low<=high
            overlaps.append(dict(topic=x['topic'],quantity=x['quantity'],low=low,high=high,power=x['power']))
        table(base/'Enclosure_intersections.csv',overlaps)
    load_bounds.run(work/'enclosure'/'bounds.csv', base/'Load_bounds.csv')
    check_schedule.main(base,trial)
    if trial:
        policy_trials.experiment(base,True)
        return
    phase_law.run(base)
    support_envelope.main(base)
    time_error.run(base,False)
    policy_trials.experiment(base,False)
    folded.run(base,False)
    joint_archive.run(base,False)
    joint_cases.main(base,False)
    taps.run(base,False)
    check_taps.run(base,False)
    linear_archive.main(base,False)
    linear_size.main(base,False)
    for group in ('J','Y','Z'):
        (work/group).mkdir(parents=True,exist_ok=True)
        shutil.copyfile(STORED/group/'ladder.csv',work/group/'ladder.csv')
        paired_bound.audit(base,group)
    check_bound.validate(base,['J','Y','Z'])
    comparison=[]
    failures=[]
    for p in sorted(work.rglob('*.csv')):
        rel=p.relative_to(work)
        if p.name=='ladder.csv' or not (STORED/rel).is_file():
            continue
        try:
            n,identical,count,error=compare(p,STORED/rel)
        except ArithmeticError as e:
            failures.append(str(e))
            continue
        comparison.append(dict(table=rel.as_posix(),rows=n,byte_identical=identical,
                               fields_with_new_format_or_roundoff=count,max_scaled_error=error))
    table(base/'Comparisons.csv',comparison)
    print('Compared',len(comparison),'tables',flush=True)
    if failures:
        raise ArithmeticError('\n'.join(failures))
    if len(comparison)!=72:
        raise ArithmeticError('Incomplete set of calculation tables.')


if __name__=='__main__':
    run()
