"""Bounds on admissible wave and thrust coefficients in Sections S1.5, S1.6 and S2.1.

Use the outward enclosures from the beam calculation. Moments use MN m.
The amplitudes in the clock calculation are normalised by the channel tolerance.
"""
from itertools import combinations, product
from math import comb
from pathlib import Path
from check_schedule import cs, inverse, inner, limits
from dyadic import C, D, PI, raw
from common import table


CLOCKS = (
    (1040, (0, 34, 68, 231, 250, 397, 546, 562, 711, 858, 877)),
    (520, (0, 15, 60, 98, 158, 241, 256, 324, 339, 354, 422, 437)),
)
LENGTHS = ('7.5', '10', '22.5', '30')


def magnitude(x, y):
    return (x**2 + y**2).sqrt()


def amplitudes(count, ticks):
    """Exhaust the normalised polytope defined by signed reaction readings.

    Every vertex has four independent active rows. Opposite vertices have
    the same amplitudes. Fix the first sign and use all other sign choices.
    Each retained vertex satisfies every inactive slab strictly.
    """
    rows = []
    for t in ticks:
        a, b = cs(3*t, count)
        c, d = cs(6*t, count)
        rows.append((a, -b, c, -d))
    vertices, tested = [], 0
    for ids in combinations(range(len(rows)), 4):
        inv, determinant = inverse([rows[i] for i in ids])
        assert not determinant.contains(0)
        others = [r for j, r in enumerate(rows) if j not in ids]
        for tail in product((1, -1), repeat=3):
            tested += 2
            x = [inner(r, (1,) + tail) for r in inv]
            margins = [abs(inner(r, x)) for r in others]
            if any(z.above(1) for z in margins):
                continue
            if not all(z.below(1) for z in margins):
                raise ArithmeticError('The active set needs a tighter enclosure')
            vertices.append((magnitude(*x[:2]), magnitude(*x[2:])))
    assert tested == 16 * comb(len(ticks), 4) and vertices
    return tested, 2*len(vertices), [raw(max(v.a for v in vals), max(v.b for v in vals))
                                  for vals in zip(*vertices)]


def calculate(enclosure):
    data = limits(Path(enclosure))
    result = []

    def report(section, case, quantity, x, unit, tested='', kept=''):
        lo, hi = x.decimal(15)
        result.append(dict(section=section, case=case, quantity=quantity,
                           lower=lo, upper=hi, unit=unit, signed_bases=tested,
                           vertices=kept))

    gains = []
    for j, freq in enumerate(('3/26', '3/13')):
        prefix = 'f=' + freq

        def get(key):
            return data[prefix, key]

        def phasor(key):
            return C(get(key + '_Re'), get(key + '_Im'))

        def bound(name, limit):
            mult = get('inverse_' + name)
            assert mult.below(limit)
            report('S1.5', prefix, 'inverse_' + name, mult, '1/(MN m)')

        bound('M', ('1.288', '0.898')[j])
        bound('R', ('1.089', '0.794')[j])
        thrust, gain = [], []
        for length in LENGTHS:
            h = phasor('transfer_' + length)
            thrust.append(abs(phasor('top_M_MNm') + h * phasor('top_R_MNm')))
            gain.append(get('magnitude_' + length))
        assert all(v.above((3, 10)[j]) for v in thrust)
        assert all(v.below(('0.0978', '8.6881')[j]) for v in gain)
        gains.append(gain[2])
        report('S1.6', prefix, 'maximum_gain',
               raw(max(x.a for x in gain), max(x.b for x in gain)), '1')
        report('S2.1', prefix, 'minimum_thrust_gain',
               raw(min(x.a for x in thrust), min(x.b for x in thrust)), 'MN m')
    assert gains[1].above('8.6879')

    gamma = 1 - 2*(PI/520)**2
    a = D('0.05') / gamma
    d = a / D('8.6879')
    root_two = D(2).sqrt()
    vertices = ((D(0), D(0)), (D('0.1')*root_two, D(0)), (D(0), 2*a))
    for tag, (m, v) in zip(('origin', 'first', 'second'), vertices):
        bound_norm = magnitude(D('1.288')*m + D('1.089')*8*d,
                               D('0.898')*(1+v) + D('0.794')*d)
        assert bound_norm.below('0.994')
        report('S1.5', tag, 'load_envelope', bound_norm, '1')

    assert root_two.below('1.415')
    for j, (count, ticks) in enumerate(CLOCKS):
        tested, kept, factors = amplitudes(count, ticks)
        for row, (v, limit) in enumerate(zip(factors, (('1.572', '1.035'), ('1.496', '1.031'))[j])):
            assert v.below(limit)
            report('S1.6', str(len(ticks)) + '_readings',
                   'harmonic_' + str(row+1), v, '1', tested, kept)

    tol = D('0.005')
    twice_section = 2*root_two*tol
    r1, r2 = D('1.58')*tol, D('1.415')*tol
    mixed = magnitude(D('1.288')*(twice_section+D('0.0978')*r1) + D('1.089')*r1,
                      D('0.898')*(1+twice_section+D('8.6881')*r2) + D('0.794')*r2)
    assert mixed.below('0.973')
    report('S1.6', 'uniform_and_mixed', 'load_envelope', mixed, '1')

    delta = magnitude(D('1.288')*a + D('1.089')*a/gains[0],
                      D('0.898')*a + D('0.794')*a/gains[1])
    midpoint = magnitude(a/3, D('1.05')/10)
    assert delta.below('0.84') and midpoint.below('0.11')
    assert (delta + midpoint).below(1)
    report('S2.1', 'compressed', 'perturbation_envelope', delta, '1')
    report('S2.1', 'compressed', 'midpoint_envelope', midpoint, '1')
    return result


def run(enclosure, output):
    rows = calculate(enclosure)
    table(Path(output), rows)
    print('Load envelopes and clock factors', len(rows), flush=True)
