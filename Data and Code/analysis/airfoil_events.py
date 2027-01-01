from collections import Counter, defaultdict
from pathlib import Path
import argparse
import csv
import re

ROOT = Path(__file__).resolve().parents[1]
SERIES = ('Paired', 'Aerodynamic', 'Diagnostic')
DATA = ROOT / 'inputs' / 'rotor' / 'First_events.csv'


def read(path):
    with path.open(encoding='utf-8-sig', newline='') as fh:
        return list(csv.DictReader(fh))


def first_messages(payload):

    record = ' '.join(payload.decode('latin1').lower().split())
    if 'terminated normally' not in record or 'fatal error' in record:
        raise ValueError('Expected a completed OpenFAST simulation')
    answer = {}
    for name, phrase, context in [
        ('Suspension', 'turning off ua', 'high angle of attack or low relative velocity'),
        ('Mach', 'mach number exceeds 0.3', 'theory is invalid')
    ]:
        where = record.find(phrase)
        station, blade = '', ''
        if where >= 0:
            if context not in record[where:where+220]:
                raise ValueError('Check the solver message for ' + name)

            region = record[max(where-190, 0):where]
            nodes = re.findall(r'\bnode\s+(\d+),\s*blade\s+(\d+)', region)
            if not nodes:
                raise ValueError('Station and blade numbers are missing')
            station, blade = nodes[-1]
        answer[name+'_station'] = station
        answer[name+'_blade'] = blade
    answer['Grid_boundary'] = str(int('clamped to the grid' in record))
    return answer


def selected_cases():
    rows = [r for r in read(ROOT/'dynamics'/'Cases.csv') if r['Series'] in SERIES]
    cases = {r['Case']: r for r in rows}
    assert len(cases) == len(rows) and all(r['Outcome'] == 'Complete' for r in rows)
    return cases


def counts():

    cases = selected_cases()
    measurements = read(DATA)
    assert len(measurements) == len(cases) == 5476
    assert {r['Case'] for r in measurements} == cases.keys()
    diag = {r['Case']: int(r['Mach_warning'])
            for r in read(ROOT/'inputs'/'rotor'/'Channel_map.csv')}
    lookup = {}
    for group in ('J', 'Z'):
        for r in read(ROOT/'results'/'calculations'/'rotor'/group/'runs.csv'):
            key = r['tag'], float(r['ell']), r['arm'], r['branch']
            lookup[key] = int(r['mach']), int(r['UA'])
    strata = defaultdict(list)
    for row in measurements:
        case = row['Case']
        spec = cases[case]
        setting = spec['Setting']
        key = (spec['Path'], float(spec['Restraint_m']), setting, spec['Discretisation'])
        for event in ('Suspension', 'Mach'):
            s, b = row[event+'_station'], row[event+'_blade']
            assert bool(s) == bool(b)
            if s:
                lo, hi = {'N': (5, 50), 'I': (9, 50), 'O': (5, 37), 'B': (9, 37)}[setting]
                assert lo <= int(s) <= hi and 1 <= int(b) <= 3, case
        m = int(bool(row['Mach_station']))
        u = int(bool(row['Suspension_station']))
        if case in diag:
            assert diag[case] == m
        if key in lookup:
            assert lookup[key] == (m, u), case
        assert row['Grid_boundary'] in ('0', '1')
        strata[spec['Series'], spec['Group'], setting].append(row)
    result = []
    for (series, group, setting), rows in sorted(strata.items()):
        n = len(rows)
        k = Counter(r['Mach_station'] for r in rows)
        s = Counter(r['Suspension_station'] for r in rows)
        both = [r for r in rows if r['Mach_station'] and r['Suspension_station']]
        result.append(dict(Series=series, Group=group, Setting=setting, Runs=n,
                           Paths=len({cases[r['Case']]['Path'] for r in rows}),
                           Suspended=n-s[''], At_station_5=s['5'], Mach=n-k[''],
                           At_station_37=k['37'], At_station_48=k['48'],
                           At_station_49=k['49'], At_station_50=k['50'],
                           Both=len(both),
                           Same_station=sum(r['Mach_station']==r['Suspension_station'] for r in both),
                           Grid_boundary=sum(int(r['Grid_boundary']) for r in rows)))
    return result


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description='Compare first reported blade stations for a repeated run.')
    ap.add_argument('--case', required=True)
    ap.add_argument('--log', required=True, type=Path, help='Path to openfast_x64.txt')
    args = ap.parse_args()
    records = {r['Case']: r for r in read(DATA)}
    if args.case not in records:
        raise SystemExit('Choose a paired, aerodynamic or diagnostic case.')
    values = first_messages(args.log.read_bytes())
    reference = records[args.case]
    for field, val in values.items():
        print(field, val or 'none')
    if any(reference[name] != val for name, val in values.items()):
        raise SystemExit('The first reported airfoil events differ for this case.')
