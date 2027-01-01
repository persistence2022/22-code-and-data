import argparse
import csv
from pathlib import Path
from collections import Counter

DATA = Path(__file__).resolve().parents[1] / 'results' / 'calculations'
LENGTHS = (7.5, 10.0, 22.5, 30.0)
METHODS = ('spectrum', 'finite')


def rows(name):
    with (DATA / name).open('r', encoding='utf-8-sig', newline='') as stream:
        yield from csv.DictReader(stream)


def save(file, records):
    with file.open('w', encoding='utf-8', newline='') as stream:
        table = csv.DictWriter(stream, fieldnames=list(records[0]), lineterminator='\n')
        table.writeheader()
        table.writerows(records)


def key(record):
    return record['tag'], float(record['ell'])


def action(value, scale, width):
    z = (value - 230.0) / scale
    return int(z > width) - int(z < -width)


def interval(low, high):
    lower = int(high >= 241.5) - int(high < 230.0)
    upper = int(low > 230.0) - int(low <= 218.5)
    return lower, upper


def paired_transitions():
    fixed = {}
    for r in rows('Z/context.csv'):
        if r['policy'] == 'at_old':
            ident = (*key(r), r['method'])
            assert ident not in fixed
            fixed[ident] = r
    changed = {}
    for r in rows('census/result/cases.csv'):
        ref = tuple(int(r[j]) / 1e6 for j in ('common_Nm', 'native_Nm'))
        assert ref[0] <= ref[1] and ref == changed.setdefault(key(r), ref)
    path_ids = sorted({k[0] for k in changed})
    requests = {(path, length) for path in path_ids for length in LENGTHS}
    assert len(path_ids) == 128 and set(changed) == requests
    expected = {(*req, f) for req in requests for f in METHODS}
    assert set(fixed) == expected
    inputs = {}
    for r in rows('Z/decisions.csv'):
        ident = (*key(r), r['method'])
        assert ident not in inputs
        inputs[ident] = r
    assert set(inputs) == expected
    values, changes, summaries = [], [], []
    for nref in (3, 5):
        for method in METHODS:
            for path in path_ids:
                n_old = n_full = 0
                for length in LENGTHS:
                    ident = path, length, method
                    old, full = fixed[ident], inputs[ident]
                    lo, hi = float(full['lo']), float(full['hi'])
                    if nref == 5:
                        common, native = changed[(path, length)]
                        lo, hi = min(lo, common), max(hi, native)
                    low, high = interval(lo, hi)
                    assert low <= high
                    width, scale = float(full['guard']), float(full['scale'])
                    x_old, x_full = float(old['peak']), float(full['forecast'])
                    assert scale > 0 and width >= 0 and x_old <= x_full + 1e-10
                    a_old, a_full = (action(x, scale, width) for x in (x_old, x_full))
                    assert a_old == int(old['action']) and a_full == int(full['action'])
                    b_old = int(not low <= a_old <= high)
                    b_full = int(not low <= a_full <= high)
                    if nref == 3:
                        assert (low, high) == (int(full['lower']), int(full['upper']))
                        assert (b_old, b_full) == (int(old['bad']), int(full['bad']))
                    n_old += b_old
                    n_full += b_full
                    values.append(dict(Readings=nref, Method=method, Path=path,
                                       Length_m=length, Min_MNm=lo, Max_MNm=hi,
                                       Lower=low, Upper=high, Fixed_MNm=x_old, Full_MNm=x_full,
                                       Fixed_action=a_old, Full_action=a_full,
                                       Fixed_failure=b_old, Full_failure=b_full))
                changes.append(dict(Readings=nref, Method=method, Path=path,
                                    Fixed_inadmissible=n_old, Full_inadmissible=n_full,
                                    Fixed_failure=int(n_old > 0), Full_failure=int(n_full > 0)))
            counts = Counter((p['Fixed_failure'], p['Full_failure']) for p in changes
                             if p['Readings'] == nref and p['Method'] == method)
            assert counts.total() == 128
            summaries.append(dict(Readings=nref, Method=method, Paths=counts.total(),
                                  Both_pass=counts[0, 0], Fixed_only_fails=counts[1, 0],
                                  Full_only_fails=counts[0, 1], Both_fail=counts[1, 1],
                                  Fixed_failures=counts[1, 0] + counts[1, 1],
                                  Full_failures=counts[0, 1] + counts[1, 1]))
    return values, changes, summaries


def main():
    cli = argparse.ArgumentParser(description='Compare decisions at the clamped maximum and over the full response interval.\n\nThe path is the unit. All four requests must pass on a path. Use the same\nprediction and calibration in both reference sets. All input moments are in\nMN m except for the two four-mode peaks supplied in N m.\n')
    cli.add_argument('--out', type=Path, required=True)
    dest = cli.parse_args().out.resolve()
    if not __debug__ or dest.is_relative_to(DATA.parents[2]):
        raise SystemExit('Enable assertions and use a fresh output directory outside the article.')
    data, events, totals = paired_transitions()
    dest.mkdir(parents=True, exist_ok=False)
    save(dest / 'Requests.csv', data)
    save(dest / 'Paths.csv', events)
    save(dest / 'Transitions.csv', totals)
    for row in totals:
        print(row)


if __name__ == '__main__':
    main()
