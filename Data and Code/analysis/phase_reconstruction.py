import argparse
import csv
from collections import defaultdict
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import numpy as np

BASE = Path(__file__).resolve().parents[1]
SOURCE = BASE / 'inputs' / 'sampling'
TABLES = BASE / 'results' / 'calculations'
LENGTHS = ('7.5', '10', '22.5', '30')
N = 520
S = 10**11
W = 10**12
B = S * W
G = 1 - 2 * (Q('3.142') / N)**2
CYCLE = np.exp((2j*np.pi/N)*np.arange(N))
PATTERNS = ('Uniform', 'Signs', 'Zero', 'Cycle')


def read(path):
    with path.open(encoding='utf-8-sig', newline='') as stream:
        yield from csv.DictReader(stream)


def save(file, rows):
    with file.open('w', encoding='utf-8', newline='') as out:
        writer = csv.DictWriter(out, fieldnames=rows[0].keys(), lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def transfer():
    entries = {}
    for r in read(TABLES / 'enclosure' / 'bounds.csv'):
        if r['quantity'].startswith('transfer_'):
            entries[r['topic'], r['quantity']] = float((Q(r['lower'])+Q(r['upper']))/2)
    return {ell: np.array([complex(entries[f, 'transfer_'+ell+'_Re'], entries[f, 'transfer_'+ell+'_Im'])
                           for f in ('f=3/26', 'f=3/13')]) for ell in LENGTHS}


def original(state, channel):
    return np.array([complex(float(state[channel+i+'_real']), float(state[channel+i+'_imag']))
                     for i in ('1', '2')])


def response(z, phase):
    return ((z[0] + z[1]*phase)*phase).real


def stationary_peak(z):


    a, b = z
    if b == 0:
        return abs(a)
    roots = np.roots([2*b, a, 0, -a.conjugate(), -2*b.conjugate()])
    physical = roots[abs(abs(roots)-1) < 1e-6]
    assert len(physical) >= 2
    return max(abs(response(z, physical / abs(physical))))


def weights():
    by_phase = defaultdict(list)
    for r in read(TABLES / 'decision' / 'weights.csv'):
        ch = r['length_m']
        assert r['channel'] == ('M' if ch == '0' else 'R')
        assert int(r['denominator']) == W and int(r['error_denominator']) == B
        by_phase[ch, int(r['phase'])].append((int(r['chronological_index']),
                    int(r['coefficient_numerator']), int(r['error_numerator'])))
    out = {}
    for ell in ('0',) + LENGTHS:
        seq = []
        for j in range(N):
            pairs = by_phase[ell, j]
            bounds = {v for _, _, v in pairs}
            assert len(bounds) == 1 and len({i for i, _, _ in pairs}) == len(pairs)
            seq.append(([(i, w) for i, w, _ in pairs], bounds.pop()))
        out[ell] = seq
    return out


def predict(seq, values, start):

    raw = [round(Q(x) * S) for x in values]
    projection, radius = [], []
    for j in range(N):
        taps, guard = seq[3*(j-start) % N]
        projection.append(sum(raw[i]*v for i, v in taps))
        radius.append(guard)
    return projection, radius


def action(low, high):
    if high < 1:
        return 'low'
    if low > 1:
        return 'high'
    assert low > Q('0.9') and high < Q('1.1')
    return 'defer'


def main(folder):
    folder.mkdir(parents=True, exist_ok=False)
    by_sample = defaultdict(dict)
    for row in read(SOURCE / 'readings.csv'):
        samples = by_sample[int(row['index']), row['channel']]
        tick = int(row['tick'])
        assert tick not in samples
        samples[tick] = row['reported']
    ref = {}
    for row in read(TABLES / 'decision' / 'decisions.csv'):
        key = int(row['index']), row['ell_m'], row['target']
        assert key not in ref
        ref[key] = row
    h, taps = transfer(), weights()
    largest = np.zeros(4)
    out, origins, data = [], set(), defaultdict(list)
    for i, row in enumerate(read(SOURCE / 'states.csv')):
        assert int(row['index']) == i
        if i >= 2:
            origins.add((int(row['offset_M']), int(row['offset_R'])))
        obs, truth = {}, {}
        for ch, step in [('M', 52), ('R', 20)]:
            start = int(row['offset_'+ch])
            samples = by_sample.pop((i, ch))
            ticks = sorted(samples)
            assert ticks == list(range(start, N, step)) and 0 <= start < step
            obs[ch] = start, [samples[j] for j in ticks]
            truth[ch] = original(row, ch)
            diff = response(truth[ch], CYCLE[3*np.array(ticks) % N]) - np.array(obs[ch][1], float)
            assert max(abs(diff)) <= 0.005 and max(abs(np.array(obs[ch][1], float))) <= 20
            assert abs(max(abs(diff))-float(row['max_error_'+ch])) < 1e-12
        mx, me = predict(taps['0'], obs['M'][1], obs['M'][0])
        for ell in LENGTHS:
            rx, re = predict(taps[ell], obs['R'][1], obs['R'][0])
            values = [abs(x+y) for x,y in zip(mx,rx)]
            radii = [x+y for x,y in zip(me,re)]
            estimate = Q(max(values), B)
            low = Q(max(0, max(v-r for v,r in zip(values,radii))), B)
            high = Q(max(v+r for v,r in zip(values,radii)), B)
            z = truth['M']+h[ell]*truth['R']
            peaks = {'clock':max(abs(response(z,CYCLE))), 'continuous':stationary_peak(z)}
            assert peaks['continuous'] >= peaks['clock']-1e-12
            exact = {}
            for mode, factor in [('clock', Q(1)), ('continuous', G)]:
                check = ref.pop((i, ell, mode))
                assert int(check['world']) == int(row['side'])
                upper = high/factor
                assert float(low)-1e-11 <= peaks[mode] <= float(upper)+1e-11
                assert action(low, upper) == check['action']
                largest = np.maximum(largest, [abs(peaks[mode]-float(check['peak'])),
                   float(abs(estimate-Q(check['projected_peak_MNm']))),
                   float(abs(low-Q(check['lower_MNm']))), float(abs(upper-Q(check['upper_MNm'])))])
                exact[mode] = Q(check['peak'])
            pattern = PATTERNS[(i-2)%4] if i >= 2 else 'Pair'


            grid = 10**6*(estimate-exact['clock'])
            sampling = 10**6*(exact['clock']-exact['continuous'])
            total = 10**6*(estimate-exact['continuous'])
            assert grid + sampling == total
            if i >= 2:
                data[ell, pattern].append([float(abs(q)) for q in (grid, sampling, total)])
            out.append(dict(Record=i, Pattern=pattern, Length_m=ell, Estimate_MNm=float(estimate),
                Projected_minus_grid_Nm=float(grid), Grid_minus_continuous_Nm=float(sampling),
                Projected_minus_continuous_Nm=float(total)))
    assert len(out)==4168 and not by_sample and not ref
    assert origins == set(product(range(52),range(20)))
    assert largest[0]<1e-10 and max(largest[1:])<2e-18, largest
    print('Max discrepancies in MN m for peak, projection and both endpoints', largest)
    summary = []
    for (ell, pattern), rows in data.items():
        assert len(rows)==260
        record = {'Length_m':ell, 'Pattern':pattern, 'Cases':len(rows)}
        for k, col in enumerate(('Projection','Sampling','Total')):
            vals = sorted(v[k] for v in rows)
            record[col+'_median_absolute_Nm'] = (vals[129]+vals[130])/2
            record[col+'_max_absolute_Nm'] = vals[-1]
        summary.append(record)
    save(folder/'Components.csv',out)
    save(folder/'Error_summary.csv',summary)
    print('Reconstructed intervals', 2*len(out), 'distinct origin pairs', len(origins))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='Reconstruct two-harmonic peaks from ten section and 26 reaction readings.\n\nEach realisation has 520 possible phase indices, with three phase ticks per\nchronological sample. All native calculations use MN m. The saved differences\nuse N m. The raw error box precedes the estimation of a section peak.\n')
    parser.add_argument('--out', required=True, type=Path)
    main(parser.parse_args().out)
