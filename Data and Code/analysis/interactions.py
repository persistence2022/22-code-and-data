import argparse
import csv
import os
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, product
from math import comb, prod
from pathlib import Path

for key in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS',
            'BLIS_NUM_THREADS', 'NUMEXPR_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'):
    os.environ[key] = '1'

import numpy as np
from scipy.signal import lfilter


ROOT = Path(__file__).resolve().parents[1]
INPUT = ROOT / 'inputs' / 'paired_records'
METHODS = ('spectrum', 'finite')
LENGTHS = (7.5, 10., 22.5, 30.)
WINDOW = slice(2400, 7801)
CUT = 230
HALF_BAND = 11.5
SEED = 20270102
REPLICATES = 20000


class Sample:
    def __init__(self, cohort):
        self.cohort = cohort
        with np.load(INPUT / (cohort + '.npz'), allow_pickle=False) as data:
            self.tags = data['tag']
            self.m = data['section_Nm'][:, WINDOW] / 1e6
            self.r = data['reaction_Nm'] / 1e6
            self.forecast = data['forecast_MNm']
            ref = data['reference_MNm']
            assert tuple(data['length_m']) == LENGTHS
        self.n = len(self.tags)
        assert self.n == len(set(self.tags)) == dict(C=39, J=100, Y=80, Z=128)[cohort]
        assert self.m.shape == (self.n, 5401) and self.r.shape == (self.n, 8001)
        assert ref.shape == (self.n, 4, 3) and self.forecast.shape == (self.n, 4, 2)
        self.low, self.high = ref.min(2), ref.max(2)
        self.scale = abs(self.m).max(1)[:, None] * np.array(LENGTHS) / 15
        self.origin = abs(self.m).argmax(1)
        assert np.isfinite(ref).all() and np.isfinite(self.forecast).all() and (self.scale > 0).all()

    def bounds(self, cut):
        lower = np.where(self.high < cut, -1, (self.high >= cut + HALF_BAND).astype(int))
        upper = np.where(self.low > cut, 1, -(self.low <= cut - HALF_BAND).astype(int))
        return lower, upper

    def scores(self, k):
        return (self.forecast[:, :, k] - CUT) / self.scale


def act(z, q):
    return np.where(z > q, 1, np.where(z < -q, -1, 0))


def invalid(actions, bounds):
    left, right = bounds
    return (actions < left) | (actions > right)


def predicted_peaks(sample):
    with np.load(ROOT / 'inputs' / 'coupled' / 'fit' / 'fitted.npz', allow_pickle=False) as fit:
        Q, g = fit['Q'][:, [0, 2]], fit['g'][[0, 2]]
        G, b = fit['G'][:, [0, 2]], fit['b'][[0, 2]]
    m, r = sample.m, sample.r
    ix = np.arange(sample.n)
    fft_r = np.fft.rfft(r, n=10000)
    peaks = np.empty((2, 2, 2, sample.n, 4))
    details = []
    for j, ell in enumerate(LENGTHS):
        a = ell / 15
        w = 1 - a
        denominator = 1 + w * Q[:, 1]
        dc = g[0] - w * g[1] * Q[0, 0].real / denominator[0].real
        den = w * G[:, 1]
        den[0] += 1
        step = lfilter(G[:, 0], den, np.full(2001, -w * b[1])) + b[0]
        offset = np.repeat(step, 4)[WINDOW]
        for feedback in (0, 1):
            weights = a * Q[:, 0] / denominator if feedback else a * Q[:, 0]
            kernel = np.fft.fftshift(np.fft.irfft(weights))
            response = np.fft.irfft(fft_r * np.fft.rfft(kernel, n=10000), n=10000)
            spectral = m + response[:, 3200:8601] + dc
            history = np.empty_like(r)
            for h in range(4):
                history[:, h::4] = lfilter(a * G[:, 0], den if feedback else [1.], r[:, h::4])
            finite = m + history[:, WINDOW] + offset
            for k, y in enumerate((spectral, finite)):
                best = abs(y).argmax(1)
                fixed, searched = y[ix, sample.origin], y[ix, best]
                peaks[k, feedback, 0, :, j] = abs(fixed)
                peaks[k, feedback, 1, :, j] = abs(searched)
                assert np.all(abs(searched) >= abs(fixed))
                if feedback:
                    assert np.max(abs(abs(searched) - sample.forecast[:, j, k])) < 2e-8
                for i, tag in enumerate(sample.tags):
                    details.append(dict(cohort=sample.cohort, tag=tag, length_m=ell,
                                        method=METHODS[k], feedback=feedback,
                                        fixed_tick=int(sample.origin[i]), searched_tick=int(best[i]),
                                        fixed_signed_MNm=fixed[i], searched_signed_MNm=searched[i],
                                        low_MNm=sample.low[i, j], high_MNm=sample.high[i, j]))
    return peaks, details


def interval(values, draws):
    means = values[draws].mean(1)
    return np.quantile(means, [.025, .975], method='linear')


def factorial(sample, tables):
    peaks, requests = predicted_peaks(sample)
    tables['Predictions'].extend(requests)
    n = sample.n
    rng = np.random.Generator(np.random.PCG64(SEED))
    draws = rng.integers(0, n, size=(REPLICATES, n))
    for k, method in enumerate(METHODS):
        p = peaks[k]
        err = np.maximum(abs(p - sample.low), abs(p - sample.high)).mean(-1)
        fixed_error, searched_error = err[0] - err[1]
        change_error = searched_error - fixed_error
        middle = (sample.low + sample.high)/2
        rise = (p[:, 1] - p[:, 0]).mean(-1)
        excess = (np.maximum(p[:, 1]-middle, 0) - np.maximum(p[:, 0]-middle, 0)).mean(-1)
        np.testing.assert_allclose(err[:, 0] - err[:, 1], rise - 2*excess, atol=2e-12, rtol=0)
        np.testing.assert_allclose(change_error, rise[1]-rise[0]+2*(excess[0]-excess[1]), atol=2e-12, rtol=0)
        low_error, high_error = interval(change_error, draws)
        for cut in (229, 230, 231):
            key = dict(cohort=sample.cohort, threshold=cut, method=method)
            action = act(p - cut, 0.)
            bad = invalid(action, sample.bounds(cut))
            failed = bad.any(-1).astype(int)
            for f, s in product(range(2), repeat=2):
                selected = action[f, s] != 0
                tables['Cells'].append(dict(**key, feedback=f, search=s, paths=n, requests=4*n,
                                            failed_paths=failed[f, s].sum(), answers=selected.sum(),
                                            wrong_requests=(bad[f, s] & selected).sum(),
                                            omissions=(bad[f, s] & ~selected).sum(),
                                            mae_MNm=err[f, s].mean()))
            fixed, searched = failed[0] - failed[1]
            change = searched - fixed
            low, high = 100 * interval(change, draws)
            tables['Contrasts'].append(dict(**key, paths=n, fixed_gain=fixed.sum(),
                                            searched_gain=searched.sum(), interaction_count=change.sum(),
                                            interaction_pp=100*change.mean(), low_pp=low, high_pp=high,
                                            fixed_gain_MNm=fixed_error.mean(), searched_gain_MNm=searched_error.mean(),
                                            interaction_MNm=change_error.mean(), low_MNm=low_error, high_MNm=high_error,
                                            rise_off_MNm=rise[0].mean(), rise_on_MNm=rise[1].mean(),
                                            excess_off_MNm=excess[0].mean(), excess_on_MNm=excess[1].mean(),
                                            rise_effect_MNm=(rise[1]-rise[0]).mean(),
                                            excess_effect_MNm=2*(excess[0]-excess[1]).mean()))
            for i, tag in enumerate(sample.tags):
                row = dict(**key, tag=tag)
                for f, s in product(range(2), repeat=2):
                    row[f'failed_{f}{s}'] = failed[f, s, i]
                    row[f'error_{f}{s}_MNm'] = err[f, s, i]
                tables['PathEffects'].append(dict(**row, interaction=change[i], interaction_MNm=change_error[i]))


def calibration_limits(cal):
    lower, upper = cal.bounds(CUT)
    floor, ceiling = [], []
    for k in range(2):
        z = cal.scores(k)
        forbidden = invalid(act(z, 0.), (lower, upper))
        minimum = np.where(forbidden, abs(z), 0.).max(1)
        maximum = np.minimum(np.where(lower > 0, z, np.inf), np.where(upper < 0, -z, np.inf)).min(1)
        assert minimum.max() < maximum.min()
        assert not invalid(act(z, minimum.max()), (lower, upper)).any()
        floor.append(minimum)
        ceiling.append(maximum)
    return np.column_stack(floor), np.column_stack(ceiling)


def matched_dispositions(test, floor, ceiling, tables):
    bounds = test.bounds(CUT)
    choices = []
    for k in range(2):
        z = test.scores(k)
        qmin, qmax = floor[:, k].max(), ceiling[:, k].min()
        observed = np.unique(abs(z))
        widths = np.r_[qmin, observed[(observed > qmin) & (observed < qmax)]]
        by_count = {}
        for q in widths:
            answers = act(z, q)
            by_count[np.count_nonzero(answers)] = (q, answers)
        choices.append(by_count)
    for n in sorted(choices[0].keys() & choices[1].keys()):
        qs, s = choices[0][n]
        qf, f = choices[1][n]
        sa, fa = s != 0, f != 0
        sb, fb = invalid(s, bounds), invalid(f, bounds)
        sf, ff = sb.any(1), fb.any(1)
        shared = sa & fa
        tables['Coverage'].append(dict(answers=n, shared_answers=shared.sum(),
                                       opposite=(shared & (s != f)).sum(),
                                       shared_wrong=(shared & sb & fb).sum(),
                                       spectrum_failed=sf.sum(), finite_failed=ff.sum(),
                                       spectrum_only_wrong=(sa & ~fa & sb).sum(),
                                       finite_only_wrong=(fa & ~sa & fb).sum(),
                                       spectrum_four=sa.all(1).sum(), finite_four=fa.all(1).sum(),
                                       shared_four=shared.all(1).sum(),
                                       spectrum_omissions=(~sa & sb).sum(), finite_omissions=(~fa & fb).sum(),
                                       spectrum_only_failed=(sf & ~ff).sum(), finite_only_failed=(ff & ~sf).sum(),
                                       spectrum_q=qs, finite_q=qf,
                                       spectrum_shared_wrong=(shared & sb).sum(), finite_shared_wrong=(shared & fb).sum()))
        for i, tag in enumerate(test.tags):
            for j, ell in enumerate(LENGTHS):
                tables['CoverageRequests'].append(dict(answers=n, tag=tag, length_m=ell,
                                                       lower=bounds[0][i, j], upper=bounds[1][i, j],
                                                       spectrum_action=s[i,j], finite_action=f[i,j],
                                                       spectrum_bad=int(sb[i,j]), finite_bad=int(fb[i,j])))


def exact_calibration(cal, test, floor, tables):
    with (INPUT / 'Environment.csv').open(encoding='utf-8-sig', newline='') as stream:
        cells = {row['tag']: row['U_mps'] + '_' + row['Hs_m']
                 for row in csv.DictReader(stream) if row['role'] == 'C'}
    assert set(cells) == set(cal.tags)
    active = tuple(cal.tags[floor.argmax(0)])
    assert active == ('jc016', 'jc032')
    strata = defaultdict(list)
    for i, tag in enumerate(cal.tags):
        strata[cells[tag]].append(i)
        tables['CalibrationPaths'].append(dict(tag=tag, cell=cells[tag],
                                                spectrum_q=floor[i, 0], finite_q=floor[i, 1]))
    names = tuple(sorted(strata))
    assert tuple(len(strata[t]) for t in names) == (10, 9, 10, 10)

    @lru_cache(None)
    def distribution(name, size):
        freq = Counter()
        for subset in combinations(strata[name], size):
            qs, qf = floor[list(subset)].max(0)
            selected = set(cal.tags[list(subset)])
            freq[qs, qf, int(active[0] in selected), int(active[1] in selected)] += 1
        assert sum(freq.values()) == comb(len(strata[name]), size)
        return tuple(freq.items())

    @lru_cache(None)
    def performance(k, q):
        actions = act(test.scores(k), q)
        bad = invalid(actions, test.bounds(CUT))
        return np.count_nonzero(actions), int(bad.any(1).sum())

    for design in [*combinations(names, 2), names]:
        size = 16 // len(design)
        name = 'all4' if design == names else '+'.join(design)
        total = prod(comb(len(strata[t]), size) for t in design)
        counts = Counter()
        for parts in product(*(distribution(t, size) for t in design)):
            states, multiplicities = zip(*parts)
            joint = tuple(map(max, zip(*states)))
            counts[joint] += prod(multiplicities)
        assert sum(counts.values()) == total
        states = []
        for (qs, qf, a, b), count in sorted(counts.items()):
            ns, fs = performance(0, qs)
            nf, ff = performance(1, qf)
            states.append(dict(design=name, include_C016=a, include_C032=b,
                               subsets=count, total_subsets=total, probability=count/total,
                               spectrum_q=qs, finite_q=qf, spectrum_answers=ns, finite_answers=nf,
                               spectrum_failed=fs, finite_failed=ff))
            assert a == (qs == floor[:, 0].max()) and b == (qf == floor[:, 1].max())
        tables['CalibrationStates'].extend(states)
        for method in METHODS:
            def expectation(field):
                return sum(v['subsets'] * v[field] for v in states) / total
            failed = [v[method + '_failed'] for v in states]
            answers = [v[method + '_answers'] for v in states]
            p16, p32 = expectation('include_C016'), expectation('include_C032')
            for tag, p in zip(active, (p16, p32)):
                assert p == (size/len(strata[cells[tag]]) if cells[tag] in design else 0.)
            tables['Calibration'].append(dict(design=name, method=method, n_cal=size*len(design),
                                              mean_answers=expectation(method + '_answers'),
                                              mean_failed=expectation(method + '_failed'),
                                              min_failed=min(failed), max_failed=max(failed),
                                              p_C016=p16, p_C032=p32, min_answers=min(answers),
                                              max_answers=max(answers), total_subsets=total))


def calculate():
    tables = defaultdict(list)
    cal = Sample('C')
    test = Sample('Z')
    tags = set(cal.tags)
    for group in ('Z', 'J', 'Y'):
        data = test if group == 'Z' else Sample(group)
        assert not tags.intersection(data.tags)
        tags.update(data.tags)
        factorial(data, tables)
    floor, ceiling = calibration_limits(cal)
    matched_dispositions(test, floor, ceiling, tables)
    exact_calibration(cal, test, floor, tables)
    return tables


def main():
    parser = argparse.ArgumentParser(description='Paired feedback effects, coverage and exact stratified calibration.')
    parser.add_argument('--out', type=Path, default=ROOT / 'results' / 'interactions',
                        help='New or empty output directory')
    destination = parser.parse_args().out.resolve()
    if not __debug__:
        raise RuntimeError('Enable assertions for these calculations.')
    if destination.exists() and (not destination.is_dir() or any(destination.iterdir())):
        raise FileExistsError('Choose an empty directory.')
    tables = calculate()
    destination.mkdir(parents=True, exist_ok=True)
    for name, rows in tables.items():
        with (destination / (name + '.csv')).open('x', encoding='utf-8', newline='') as stream:
            writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator='\n')
            writer.writeheader()
            writer.writerows(rows)
        print(f'{name}.csv  {len(rows)} rows')


if __name__ == '__main__':
    main()
