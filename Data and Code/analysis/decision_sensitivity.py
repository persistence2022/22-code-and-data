
from pathlib import Path
from fractions import Fraction
from functools import lru_cache
from math import comb
import argparse
import csv
import os

for key in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS',
            'NUMEXPR_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'BLIS_NUM_THREADS'):
    os.environ[key] = '1'

import numpy as np
from scipy.signal import lfilter
from scipy.special import betaincinv

ROOT = Path(__file__).resolve().parents[1]
METHODS = ('spectrum', 'finite')
THRESHOLDS = (180, 200, 210, 220, 225, 229, 230, 231, 235, 240, 250, 260, 280, 300)
BANDS = (5.75, 8.625, 11.5, 14.375, 17.25)
INTERVAL = slice(2400, 7801)
NBOOT = 20000
SEED = 129473
MN = 1_000_000


def write_table(directory, name, records):
    path = directory / (name + '.csv')
    with path.open('w', encoding='utf-8', newline='') as fh:
        writer = csv.DictWriter(fh, fieldnames=list(records[0]), lineterminator='\n')
        writer.writeheader()
        writer.writerows(records)


class Sample:
    def __init__(self, cohort):
        with np.load(ROOT / 'inputs' / 'paired_records' / f'{cohort}.npz') as data:
            self.paths = data['tag']
            self.lengths = data['length_m']
            self.section = data['section_Nm'][:, INTERVAL] / MN
            self.reaction = data['reaction_Nm'] / MN
            self.m = np.max(np.abs(self.section), axis=1)
            self.r = np.max(np.abs(self.reaction[:, INTERVAL]), axis=1)
            self.scale = self.m[:, None] * self.lengths / 15
            self.forecast = data['forecast_MNm']
            ref = data['reference_MNm'] * MN
        if np.max(abs(np.rint(ref) - ref)) > 1.e-6:
            raise ValueError('Reference peaks must have integer values in N m.')
        ref = np.rint(ref).astype(np.int64)
        self.lo = ref.min(axis=-1)
        self.hi = ref.max(axis=-1)
        assert len(self.paths) == len(set(self.paths)) == dict(C=39, Z=128)[cohort]
        assert list(self.lengths) == [7.5, 10., 22.5, 30.]
        assert ref.shape == (len(self.paths), 4, 3)
        assert self.forecast.shape == (len(self.paths), 4, len(METHODS))
        assert np.all(self.scale > 0) and np.isfinite(self.forecast).all()

    def scores(self, c, k):
        return (self.forecast[:, :, k] - c) / self.scale

    def bounds(self, c, band):
        p = int(c * MN)
        s = int(round(band * MN))
        low = np.select([self.hi < p, self.hi >= p+s], [-1, 1], default=0)
        high = np.select([self.lo > p, self.lo <= p-s], [1, -1], default=0)
        return low, high

    def conflicts(self, bounds):
        order = ((self.m[:, None] <= self.m) & (self.r[:, None] <= self.r))
        lo, hi = bounds
        directed = order & (lo[:, None, :] > hi[None, :, :]).any(2)
        return directed | directed.T

    def location(self, selector):
        return ' '.join(f'{self.paths[i]}@{self.lengths[j]:g}' for i, j in zip(*np.where(selector)))


def decide(z, q):
    return np.select([z < -q, z > q], [-1, 1], default=0)


def errors(actions, bounds):
    lo, hi = bounds
    return (actions < lo) | (actions > hi)


def calibrate(data, z, c, band, omit=None):
    p, s = int(c * MN), int(round(band * MN))
    valid = np.ones(z.shape, dtype=bool)
    if omit is not None:
        valid[omit] = False
    wrong = ((z > 0) & (data.lo <= p)) | ((z < 0) & (data.hi >= p))
    q = float(np.max(abs(z[wrong & valid]), initial=0.))
    forced = valid & (abs(z) <= q)
    distance = np.maximum(data.hi - p, p - data.lo)
    critical = int(np.max(distance[forced], initial=0))
    demands = np.minimum(np.where(data.hi >= p+s, z, np.inf),
                         np.where(data.lo <= p-s, -z, np.inf))
    upper = np.min(demands[valid])
    legal = s > critical
    assert (q < upper) == legal
    bad = errors(decide(z, q), data.bounds(c, band))
    assert (not bad[valid].any()) == legal
    return dict(q_min=q, q_upper=float(upper), min_half_band=critical / MN,
                feasible=int(legal), active_q=data.location(valid & wrong & (abs(z) == q)),
                active_band=data.location(forced & (distance == critical)),
                active_upper=data.location(valid & (demands == upper)) if np.isfinite(upper) else '')


def bit_indices(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


def nondominated(pairs):
    frontier = []
    best = float('inf')
    for a, joint in sorted(pairs):
        if joint < best:
            frontier.append((a, joint))
            best = joint
    return frontier


def discordance_front(graph, failed):
    adj = [sum(1 << int(i) for i in np.flatnonzero(row)) for row in graph]
    forecast = sum(1 << int(i) for i in np.flatnonzero(failed))
    compulsory = sum(1 << int(i) for i in np.flatnonzero(np.diag(graph)))

    def include(mask, pairs):
        joint = (forecast & mask).bit_count()
        a = mask.bit_count() - joint
        return [(u+a, v+joint) for u, v in pairs]

    @lru_cache(None)
    def cover(mask):
        live = sum(1 << i for i in bit_indices(mask) if adj[i] & mask)
        if not live:
            return [(0, 0)]
        if live != mask:
            return cover(live)
        v = max(bit_indices(mask), key=lambda i: (adj[i] & mask).bit_count())
        component = queue = 1 << v
        while queue:
            bit = queue & -queue
            new = adj[bit.bit_length()-1] & mask & ~component
            queue = (queue ^ bit) | new
            component |= new
        if component != mask:
            left, right = cover(component), cover(mask ^ component)
            return nondominated([(a+c, b+d) for a, b in left for c, d in right])
        neighbors = adj[v] & mask
        pick = include(1 << v, cover(mask ^ (1 << v)))
        skip = include(neighbors, cover(mask & ~(neighbors | (1 << v))))
        return nondominated(pick + skip)

    pairs = include(compulsory, cover(((1 << len(adj))-1) ^ compulsory))
    cover.cache_clear()
    return [(a, forecast.bit_count()-joint) for a, joint in pairs]


@lru_cache(None)
def tail(a, b):
    return Fraction(sum(comb(a+b, k) for k in range(a, a+b+1)), 2**(a+b))


@lru_cache(None)
def lower(a, b, n):
    low = betaincinv(a, n-a+1, .0125) if a else 0.
    high = betaincinv(b+1, n-b, .9875) if b < n else 1.
    return float(low - high)


def class_analysis(graph, failed):
    pairs = discordance_front(graph, failed)
    n = len(failed)
    p, pa, pb = max((tail(a, b), a, b) for a, b in pairs)
    bound, la, lb = min((lower(a, b, n), a, b) for a, b in pairs)
    diff = min(a - b for a, b in pairs)
    return dict(comparator_min=diff + int(failed.sum()), difference_pp=100*diff/n,
                lower_pp=100*bound, lower_a=la, lower_b=lb,
                p_max=float(p), p_exact=str(p), tail_a=pa, tail_b=pb)


def one_setting(cal, test, c, band, deleted=False):
    bounds = test.bounds(c, band)
    graph = test.conflicts(bounds)
    count = class_analysis(graph, np.zeros(len(test.paths), dtype=bool))['comparator_min']
    comparisons = {}
    output = []
    for k, method in enumerate(METHODS):
        zc, zt = cal.scores(c, k), test.scores(c, k)
        for omit in (range(len(cal.paths)) if deleted else [None]):
            interval = calibrate(cal, zc, c, band, omit)
            q = interval['q_min']
            row = dict(threshold=c, method=method, half_band=band, **interval,
                       edges=int(np.triu(graph).sum()), comparator_min=count,
                       answers='', failed_paths='', wrong_requests='', omissions='',
                       difference_pp='', lower_pp='', lower_a='', lower_b='',
                       p_max='', p_exact='', tail_a='', tail_b='')
            if deleted:
                heldout = errors(decide(zc, q), cal.bounds(c, band))[omit]
                row.update(omitted=cal.paths[omit], heldout_failed=int(heldout.any()))
            if interval['feasible']:
                action = decide(zt, q)
                bad = errors(action, bounds)
                fail = bad.any(1)
                key = fail.tobytes()
                if key not in comparisons:
                    comparisons[key] = class_analysis(graph, fail)
                assert comparisons[key]['comparator_min'] == count
                row.update(answers=np.count_nonzero(action), failed_paths=int(fail.sum()),
                           wrong_requests=int((bad & (action != 0)).sum()),
                           omissions=int((bad & (action == 0)).sum()), **comparisons[key])
            output.append(row)
    return output


def all_widths(z, left, right):
    values = np.unique(abs(z))
    return np.r_[left, values[(values > left) & (values < right)]]


def matched_coverage(cal, test):
    bounds = test.bounds(230, 11.5)
    models = []
    for k in range(2):
        limits = calibrate(cal, cal.scores(230, k), 230, 11.5)
        z = test.scores(230, k)
        widths = all_widths(z, limits['q_min'], limits['q_upper'])
        counts = {}
        for q, upper in zip(widths, [*widths[1:], limits['q_upper']]):
            act = decide(z, q)
            answered = act != 0
            failed = errors(act, bounds).any(1)
            counts[int(answered.sum())] = q, upper, answered, failed
        models.append(counts)
    rows = []
    for n in sorted(models[0].keys() & models[1].keys()):
        qs, us, s, es = models[0][n]
        qf, uf, f, ef = models[1][n]
        shared = s & f
        rows.append(dict(answers=n, shared_answers=int(shared.sum()),
                         spectrum_q=qs, spectrum_upper=us, finite_q=qf, finite_upper=uf,
                         spectrum_failed=int(es.sum()), finite_failed=int(ef.sum()),
                         spectrum_only_failed=int((es & ~ef).sum()),
                         finite_only_failed=int((ef & ~es).sum()),
                         both_failed=int((ef & es).sum()),
                         shared_answer_paths=int(shared.any(1).sum()),
                         shared_four_paths=int(shared.all(1).sum()),
                         same_mask_paths=int((s == f).all(1).sum()),
                         spectrum_all_four=int(s.all(1).sum()), finite_all_four=int(f.all(1).sum()),
                         spectrum_failed_tags=' '.join(test.paths[es]),
                         finite_failed_tags=' '.join(test.paths[ef])))
    return rows

def alternate_predictions(data):
    with np.load(ROOT / 'inputs' / 'coupled' / 'fit' / 'fitted.npz') as fit:
        Q, g = fit['Q'][:, [0, 2]], fit['g'][[0, 2]]
        G, b = fit['G'][:, [0, 2]], fit['b'][[0, 2]]
    m, r = data.section, data.reaction
    kernel = np.fft.fftshift(np.fft.irfft(Q[:, 0]))
    spectrum = np.fft.irfft(np.fft.rfft(r, n=10000) * np.fft.rfft(kernel, n=10000), n=10000)
    finite = np.empty_like(r)
    for t in range(4):
        finite[:, t::4] = lfilter(G[:, 0], [1.], r[:, t::4])
    responses = [spectrum[:, 3200:8601], finite[:, INTERVAL]]
    fixed = [g[0], b[0]]
    scaled = np.empty_like(data.forecast)
    matched = np.empty_like(data.forecast)
    for j, a in enumerate(data.lengths / 15):
        w = 1-a
        spectral_offset = g[0] - w*g[1]*Q[0, 0].real/(1+w*Q[0, 1].real)
        denominator = w*G[:, 1]
        denominator[0] += 1
        response = lfilter(G[:, 0], denominator, np.full(2001, -w*b[1])) + b[0]
        memory_offset = np.repeat(response, 4)[INTERVAL]
        for k, offset in enumerate([spectral_offset, memory_offset]):
            history = m + a*responses[k]
            scaled[:, j, k] = abs(history + a*fixed[k]).max(1)
            matched[:, j, k] = abs(history + offset).max(1)
    return {'scaled': scaled, 'matched_offset': matched, 'feedback': data.forecast}


def feasibility(cal, forecasts):
    bounds = cal.bounds(230, 11.5)
    rows = []
    for name, prediction in forecasts.items():
        for k, method in enumerate(METHODS):
            z = (prediction[:, :, k] - 230) / cal.scale
            interval = calibrate(cal, z, 230, 11.5)
            blocked = ((bounds[0] == 1) & (z <= 0)) | ((bounds[1] == -1) & (z >= 0))
            assert (interval['q_upper'] <= 0) == blocked.any()
            rows.append(dict(method=method, variant=name, **interval,
                             compulsory_blocked=int(blocked.sum()),
                             blocked_paths=int(blocked.any(1).sum()),
                             blocked_requests=cal.location(blocked)))
    return rows


def measure(test, pred):
    z = (pred - 230) / test.scale
    act = decide(z, 0.)
    bad = errors(act, test.bounds(230, 11.5))
    err = np.maximum(abs(pred-test.lo/MN), abs(pred-test.hi/MN))
    return act, bad, err


def compare(paths, method, ell, control, full, draws):
    a0, bad0, e0 = control
    a1, bad1, e1 = full
    f0, f1 = bad0.any(1), bad1.any(1)
    n = len(paths)
    a, b = int((f0 & ~f1).sum()), int((f1 & ~f0).sum())
    delta = (e0-e1).mean(1)
    lo, hi = np.quantile(delta[draws].mean(1), [.025, .975], method='linear')
    return dict(method=method, length_m=ell, paths=n, requests=a0.size,
                scaled_answers=np.count_nonzero(a0), feedback_answers=np.count_nonzero(a1),
                scaled_failed=int(f0.sum()), feedback_failed=int(f1.sum()),
                scaled_only=a, feedback_only=b, both_failed=int((f0 & f1).sum()),
                difference_pp=100*(a-b)/n, lower_pp=100*lower(a, b, n),
                upper_pp=-100*lower(b, a, n), scaled_mae=float(e0.mean()),
                feedback_mae=float(e1.mean()), mae_gain=float(delta.mean()),
                mae_low=float(lo), mae_high=float(hi),
                improved=int((delta > 0).sum()), worsened=int((delta < 0).sum()))


def feedback(test, forecasts):
    rng = np.random.Generator(np.random.PCG64(SEED))
    draws = rng.integers(0, len(test.paths), size=(NBOOT, len(test.paths)))
    results, offset, details = [], [], []
    for k, method in enumerate(METHODS):
        measures = {name: measure(test, p[:, :, k]) for name, p in forecasts.items()}
        for j, ell in enumerate([*test.lengths, 'all']):
            sl = slice(None) if ell == 'all' else slice(j, j+1)
            metrics = {name: tuple(x[:, sl] for x in triplet) for name, triplet in measures.items()}
            main = metrics['feedback']
            scaled = compare(test.paths, method, ell, metrics['scaled'], main, draws)
            matched = compare(test.paths, method, ell, metrics['matched_offset'], main, draws)
            offset.append({name.replace('scaled', 'matched_offset'): v for name, v in matched.items()})
            results.append(dict(**scaled, matched_offset_failed=matched['scaled_failed'],
                                matched_offset_mae=matched['scaled_mae']))
            for i, tag in enumerate(test.paths):
                record = dict(method=method, length_m=ell, tag=tag)
                for name, (acts, bad, err) in metrics.items():
                    record[name+'_failed'] = int(bad[i].any())
                    record[name+'_mae'] = float(err[i].mean())
                    if ell != 'all':
                        record[name+'_peak'] = float(forecasts[name][i, j, k])
                        record[name+'_action'] = int(acts[i, 0])
                    else:
                        record[name+'_peak'] = record[name+'_action'] = ''
                details.append(record)
    return results, offset, details


def calculate():
    cal, test = Sample('C'), Sample('Z')
    assert not (set(cal.paths) & set(test.paths))
    outputs = {
        'Thresholds': [r for c in THRESHOLDS for r in one_setting(cal, test, c, 11.5)],
        'Bands': [r for s in BANDS for r in one_setting(cal, test, 230, s)],
        'Deletion': one_setting(cal, test, 230, 11.5, deleted=True),
        'Coverage': matched_coverage(cal, test),
        'Feasibility': feasibility(cal, alternate_predictions(cal))
    }
    full, matched, paths = feedback(test, alternate_predictions(test))
    outputs.update(Feedback=full, OffsetMatched=matched, PairedPaths=paths)
    return outputs


def main():
    parser = argparse.ArgumentParser(description='Exploratory sensitivity on C and Z.')
    parser.add_argument('--out', type=Path, default=ROOT / 'results' / 'sensitivity',
                        help='Directory for the eight sensitivity tables.')
    destination = parser.parse_args().out
    if not __debug__:
        raise SystemExit('Enable assertions for the sensitivity calculations.')
    outputs = calculate()
    destination.mkdir(parents=True, exist_ok=True)
    for name, records in outputs.items():
        write_table(destination, name, records)
        print(f'{name}.csv  {len(records)} rows')


if __name__ == '__main__':
    main()
