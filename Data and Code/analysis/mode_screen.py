import argparse
import csv
from collections import Counter, defaultdict
from decimal import Decimal
import json
from pathlib import Path
import zipfile

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / 'dynamics'
PARAMETERS = ('TMax', 'DT', 'DT_Out', 'NumCrctn', 'IntMethod', 'SDdeltaT',
              'SttcSolve', 'NDiv', 'Nmodes', 'JDampings', 'GuyanDampMod')
VARY = {'DT', 'DT_Out', 'NumCrctn', 'NDiv', 'Nmodes', 'JDampings'}
CENTRE = 230_000_000


def read(p):
    with p.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))


def save(p, values):
    with p.open('w', encoding='utf-8', newline='') as f:
        dest = csv.DictWriter(f, list(values[0]), lineterminator='\n')
        dest.writeheader()
        dest.writerows(values)


def selection():

    records = read(ROOT / 'results/calculations/Y/decisions.csv')
    intervals = {}
    reasons = defaultdict(set)
    for r in records:
        key = r['tag'], Decimal(r['ell'])
        pair = tuple(round(Decimal(r[s]) * 10**6) for s in ('lo', 'hi'))
        assert intervals.setdefault(key, pair) == pair
        if int(r['bad']):
            reasons[key].add(r['method'])
    assert len(records) == 640 and len(intervals) == 320
    for c in (218_500_000, CENTRE, 241_500_000):
        touch = [k for k, (x, y) in intervals.items() if x <= c <= y]
        if touch:
            for k in touch:
                reasons[k].add('touch_' + str(c))
        else:
            for side, pairs in [('below', [(c-y, k) for k, (x, y) in intervals.items() if y < c]),
                                ('above', [(x-c, k) for k, (x, y) in intervals.items() if c < x])]:
                _, k = min(pairs)
                reasons[k].add(side + '_' + str(c))
    assert len(reasons) == 8
    return reasons


def parameters(deck, archive):
    fixed = {k: v for k, v in deck.items() if k not in ('sim.fst', 'pile.dat')}
    data = {}
    for name in ('sim.fst', 'pile.dat'):
        lines = []
        for line in archive.read(deck[name]).partition(b'\n')[2].decode('utf-8-sig').splitlines():
            words = line.split()
            field = 'JDampings' if 'JDampings' in words else words[1] if len(words) > 1 else ''
            if field in PARAMETERS:
                assert field not in data
                data[field] = words[:words.index(field)]
            if field not in VARY:
                lines.append(line)
        fixed[name] = tuple(lines)
    assert set(data) == set(PARAMETERS)
    value = {k: v[0].strip('"').lower() for k, v in data.items()}
    assert Decimal(value['TMax']) == 400 and value['DT'] == value['DT_Out']
    assert value['IntMethod'] == '3' and value['SttcSolve'] == 'true'
    assert value['GuyanDampMod'] == '0' and value['SDdeltaT'] == 'default'
    modes = int(value['Nmodes'])
    assert [Decimal(v) for v in data['JDampings']] == [1] * max(modes, 1)
    servo, = [v for k, v in deck.items() if k.endswith('_ServoDyn.dat')]
    commands = [s.split() for s in archive.read(servo).partition(b'\n')[2].decode('utf-8-sig').splitlines()]
    assert {x[1]: x[0].strip('"').lower() for x in commands if len(x) >= 2 and
            x[1] in ('DT', 'DLL_DT')} == {'DT': 'default', 'DLL_DT': 'default'}
    step = Decimal(value['DT']) * 10**6
    assert step in (1250, 2500)
    return (int(step), int(value['NDiv']), modes, int(value['NumCrctn'])), fixed


def run(dest):
    selected = selection()
    cases = read(SOURCE / 'Cases.csv')
    index = {r['Case']: r for r in cases}
    assert len(index) == len(cases) == 7052
    stage = Counter((r['Outcome'], r['Series'] == 'Paired') for r in cases)
    assert stage == {('Complete', True): 3651, ('Complete', False): 3393, ('Stopped', False): 8}
    expected = {(dt, 2, m, c) for dt in (1250, 2500) for m in (0, 4) for c in (0, 1)}
    expected.update({(2500, 2, 2, 0), (1250, 2, 2, 0), (1250, 4, 0, 0),
                     (1250, 4, 2, 0), (1250, 4, 4, 0)})
    observations = read(SOURCE / 'Mode_responses.csv')
    assert len(observations) == len({q['Case'] for q in observations}) == 104
    inputs = json.loads((SOURCE / 'Inputs.json').read_text(encoding='utf-8-sig'))
    table = defaultdict(dict)
    fixed = {}
    stops = []
    fine = set()
    with zipfile.ZipFile(SOURCE / 'Solver_inputs.zip') as z:
        for r in cases:
            if r['Discretisation'] != 'D4N4_M4':
                continue
            k = r['Group'], r['Path'], Decimal(r['Restraint_m'])
            assert r['Outcome'] == 'Complete' and k not in fine
            assert parameters(inputs[r['Set']], z)[0] == (1250, 4, 4, 0)
            fine.add(k)
        assert Counter(k[0] for k in fine) == {'Y': 320, 'Z': 512}
        for obs in observations:
            cid = obs['Case']
            r = index[cid]
            key = r['Path'], Decimal(r['Restraint_m'])
            assert r['Group'] == 'Y' and key in selected
            cell, unchanged = parameters(inputs[r['Set']], z)
            assert cell not in table[key] and fixed.setdefault(key, unchanged) == unchanged
            dt = Decimal(cell[0]) / 10**6
            assert dt == Decimal(r['OutputStep_s']) == Decimal(r['Step_s'])
            final = dt * (int(obs['Sample_count']) - 1)
            assert final == Decimal(obs['Final_sample_s'])
            stopped = r['Outcome'] == 'Stopped'
            assert stopped == (cell == (2500, 2, 4, 0))
            assert [int(obs[m]) for m in ('Angle_over_04', 'Mach_over_1')] == [int(stopped)] * 2
            if stopped:
                assert not any(obs[x] for x in ('Peak_Nm', 'Common_Nm', 'First_peak_s'))
                stop = Decimal(r['Stop_s'])
                assert 0 < final < 120 and abs(final - stop) <= dt + Decimal('0.0005')
                stops.append(stop)
                table[key][cell] = (None, None)
            else:
                assert final == 400 and not r['Stop_s'] and 120 <= float(obs['First_peak_s']) <= 390
                pair = tuple(Decimal(obs[k]) for k in ('Peak_Nm', 'Common_Nm'))
                assert pair[0] >= pair[1] > 0 and all(x == round(x) for x in pair)
                table[key][cell] = tuple(map(int, pair))
    assert table.keys() == selected.keys() and len(stops) == 8
    results = []
    for key in sorted(table):
        data = table[key]
        assert set(data) == expected
        for k, grid in enumerate(('native', 'common')):
            for label, lhs, rhs in [
                    ('Corrector', (1250, 2, 4, 0), (1250, 2, 4, 1)),
                    ('Step_and_controller', (2500, 2, 4, 1), (1250, 2, 4, 1)),
                    ('Subdivision', (1250, 2, 4, 0), (1250, 4, 4, 0)),
                    ('Modes', (1250, 4, 0, 0), (1250, 4, 4, 0))]:
                a, b = data[lhs][k], data[rhs][k]
                results.append(dict(Path=key[0], Length_m=key[1], Reason=' '.join(sorted(selected[key])),
                                    Grid=grid, Contrast=label, Initial_Nm=a, Final_Nm=b,
                                    Difference_Nm=b-a, Initial_margin_Nm=a-CENTRE, Final_margin_Nm=b-CENTRE,
                                    Change_at_230=int((a >= CENTRE) != (b >= CENTRE))))
    summary = []
    for cell in sorted(expected):
        rows = [group[cell] for group in table.values()]
        finished = sum(r[0] is not None for r in rows)
        summary.append(dict(Step_us=cell[0], Subdivisions=cell[1], Modes=cell[2], Corrections=cell[3],
                            Requests=len(rows), Complete=finished, Stopped=len(rows)-finished,
                            First_stop_s=min(stops) if not finished else '',
                            Last_stop_s=max(stops) if not finished else ''))
    assert sum(s['Complete'] for s in summary) == 96 and len(results) == 64
    dest.mkdir(parents=True, exist_ok=False)
    save(dest / 'Outcomes.csv', summary)
    save(dest / 'Contrasts.csv', results)
    for label in ('Corrector', 'Step_and_controller', 'Subdivision', 'Modes'):
        for grid in ('native', 'common'):
            r = [v for v in results if v['Grid'] == grid and v['Contrast'] == label]
            print(grid, label, 'maximum absolute difference in N m', max(abs(q['Difference_Nm']) for q in r),
                  'changes at 230 MN m', [q['Path'] for q in r if q['Change_at_230']])


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--out', type=Path, required=True)
    out = parser.parse_args().out.resolve()
    if out.is_relative_to(ROOT.parent) or not __debug__:
        raise SystemExit('Use a new directory outside the paper with assertions enabled.')
    run(out)
