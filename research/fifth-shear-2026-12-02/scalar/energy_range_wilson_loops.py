"""Expand the energy-range matrix or the scalar gain in SU(2) Wilson half-traces.

Run --gain N [--cap C] --reader FILE for the linear objective V_h(G_N-C).
C defaults to zero. Output objective_by_loop gives its signed coefficient
for each loop. For example, this writes the direct upper-bound objective:

    python3 -B -m scalar.energy_range_wilson_loops --example-reader |
      python3 -B -m scalar.energy_range_wilson_loops --gain 2 --cap 533/500 --reader -

Run with --matrix DEGREE --reader FILE for the upper triangle. Both modes
also accept inline JSON or --reader - for stdin.
Use --example-reader for a complete input and no arguments for exact checks.
The reader supplies positive integer step_links and lists named left and right.
Each term has a real rational weight, offset [x,y,z,t] and a closed path
of signed axes 1,2,3,4. A negative step uses the inverse link at its endpoint.
An empty path has half-trace one. An optional periods array specifies an
ordinary untwisted torus; a null axis is unbounded and windings are retained.

W(kh) is the joint expectation of left at its stated offsets and right moved
by k*step_links along +4. The caller supplies the reflected/adjointed left
reader when the physical pairing requires it. For reflection about t=0,
negate the temporal offset and every signed direction 4. SU(2) half-traces
are real. W(kh) is evaluated in the same translation-invariant law throughout.
The mapper performs trace algebra only. The renormalized T00 matching, physical
separations, limits and choice of phase must be supplied by the caller.

With P(U)=Tr(U)/2 and C the path from the left base to the shifted right base,
P(A)P(B) equals [P(A C B C^-1) + P(A C B^-1 C^-1)]/2 on each configuration.
This follows from B+B^-1=Tr(B) I. After gluing, translation invariance permits
a common base for cyclic cuts and inverse words. The output at path [] denotes
the constant 1. Each entry [i,j,c] is the coefficient in M[i,j]=M[j,i], using
zero-based indices. A quadratic form counts each off-diagonal entry twice.
"""

import argparse
from collections import defaultdict
from decimal import Decimal
from fractions import Fraction
from itertools import product
import json
from pathlib import Path
from random import Random
import sys

if __package__:
    from .energy_range_affine import C, affine_pencil, chebyshev_probe, range_readout_coefficients
else:
    from energy_range_affine import C, affine_pencil, chebyshev_probe, range_readout_coefficients


def inverse(path):
    return tuple(-step for step in reversed(path))


def reduce_path(path):
    stack = []
    for step in path:
        if stack and step == -stack[-1]:
            stack.pop()
        else:
            stack.append(step)
    return tuple(stack)


def least_rotation(word):
    """Lexicographically least cyclic shift in linear time."""
    length = len(word)
    doubled = word + word
    first, second, matched = 0, 1, 0
    while first < length and second < length and matched < length:
        a, b = doubled[first + matched], doubled[second + matched]
        if a == b:
            matched += 1
            continue
        if a > b:
            first = max(first + matched + 1, second + 1)
        else:
            second = max(second + matched + 1, first + 1)
        matched = 0
    start = min(first, second)
    return doubled[start:start + length]


def loop_key(path):
    """A cyclically reduced unoriented loop, measured at translated base points."""
    word = reduce_path(path)
    lo, hi = 0, len(word)
    while hi-lo >= 2 and word[lo] == -word[hi-1]:
        lo += 1
        hi -= 1
    word = word[lo:hi]
    return min(least_rotation(word), least_rotation(inverse(word)))


def displacement(path):
    end = [0, 0, 0, 0]
    for step in path:
        end[abs(step)-1] += 1 if step > 0 else -1
    return end


def connector(left, right, time_shift, periods):
    """Axis-ordered shortest displacement. An exact periodic tie uses +axis."""
    route = []
    for axis, (start, stop, period) in enumerate(zip(left, right, periods), 1):
        difference = stop - start + (time_shift if axis == 4 else 0)
        if period:
            difference %= period
            if 2*difference > period:
                difference -= period
        direction = axis if difference >= 0 else -axis
        route.extend([direction] * abs(difference))
    return tuple(route)


def read_terms(raw, side, periods):
    items = raw.get(side)
    if not isinstance(items, list):
        raise ValueError(f'{side} must be a list of loop terms')
    combined = defaultdict(Fraction)
    for number, term in enumerate(items):
        where = f'{side}[{number}]'
        if not isinstance(term, dict) or not {'weight', 'offset', 'path'} <= term.keys():
            raise ValueError(f'{where} needs weight, offset and path')
        offset, path = term['offset'], term['path']
        if not isinstance(offset, list) or len(offset) != 4 or any(type(v) is not int for v in offset):
            raise ValueError(f'{where}.offset must contain four integers')
        if not isinstance(path, list) or any(type(v) is not int or not 1 <= abs(v) <= 4 for v in path):
            raise ValueError(f'{where}.path must contain signed axes 1 through 4')
        for dist, period in zip(displacement(path), periods):
            if (dist % period if period else dist) != 0:
                raise ValueError(f'{where}.path is open on the specified lattice')
        weight = term['weight']
        if isinstance(weight, bool) or not isinstance(weight, (int, str, Decimal, Fraction)):
            raise ValueError(f'{where}.weight must be a rational number')
        try:
            weight = Fraction(weight)
        except (ValueError, ZeroDivisionError, OverflowError) as error:
            raise ValueError(f'{where}.weight must be a finite rational number') from error
        base = tuple(v % n if n else v for v, n in zip(offset, periods))
        # Retain the base of each insertion until both have been joined.
        combined[base, reduce_path(path)] += weight
    return [(base, path, w) for (base, path), w in combined.items() if w]


def parse_reader(raw):
    if not isinstance(raw, dict):
        raise ValueError('reader must be a JSON object')
    stride = raw.get('step_links')
    if type(stride) is not int or stride <= 0:
        raise ValueError('step_links must be a positive integer')
    periods = raw.get('periods')
    if periods is None:
        periods = [None] * 4
    if (not isinstance(periods, list) or len(periods) != 4
            or any(p is not None and (type(p) is not int or p <= 0) for p in periods)):
        raise ValueError('periods must contain four positive integers or null axes')
    left, right = (read_terms(raw, side, periods) for side in ('left', 'right'))
    return stride, periods, left, right


def loop_products(left, right, time_shift, periods):
    weights = defaultdict(Fraction)
    for lbase, a, lw in left:
        for rbase, b, rw in right:
            if not a or not b:
                weights[loop_key(a or b)] += lw*rw
                continue
            route = connector(lbase, rbase, time_shift, periods)
            back = inverse(route)
            for orientation in (b, inverse(b)):
                weights[loop_key(a + route + orientation + back)] += lw*rw/2
    return {word: weight for word, weight in weights.items() if weight}


def wilson_pencil(degree, raw):
    stride, periods, left, right = parse_reader(raw)
    pencil = affine_pencil(degree)
    combined = defaultdict(lambda: defaultdict(Fraction))
    for k, entries in pencil['upper_triangle_by_W_kh'].items():
        at_time = loop_products(left, right, k*stride, periods)
        exact_entries = [(i, j, Fraction(v)) for i, j, v in entries]
        for word, weight in at_time.items():
            for i, j, coefficient in exact_entries:
                combined[word][i, j] += weight * coefficient
    output = []
    for word in sorted(combined, key=lambda w: (len(w), w)):
        entries = [[i, j, str(v)] for (i, j), v in sorted(combined[word].items()) if v]
        if entries:
            output.append({'path': list(word), 'entries': entries})
    return {'size': pencil['size'], 'step_links': stride, 'periods': periods,
            'upper_triangle_by_loop': output}


def rational_text(value):
    """Decimal(int) preserves exact digits, including large-order integer coefficients."""
    numerator = str(Decimal(value.numerator))
    return numerator if value.denominator == 1 else numerator + '/' + str(Decimal(value.denominator))


def wilson_gain(order, raw, cap=0, mode="gain"):
    stride, periods, left, right = parse_reader(raw)
    cap = Fraction(cap)
    by_shift = defaultdict(Fraction)
    for k, coefficient in enumerate(range_readout_coefficients(order, mode, cap)):
        if coefficient:
            shift = (k*stride) % periods[3] if periods[3] else k*stride
            by_shift[shift] += coefficient
    combined = defaultdict(Fraction)
    for shift, coefficient in by_shift.items():
        if coefficient:
            for word, weight in loop_products(left, right, shift, periods).items():
                combined[word] += coefficient * weight
    output = [{'path': list(word), 'coefficient': rational_text(combined[word])}
              for word in sorted(combined, key=lambda w: (len(w), w)) if combined[word]]
    labels = {'gain': 'V_h(G_N-cap)', 'cross': 'V_h(3G_N-2G_(2N)-cap)',
              'cross_difference': '<v,(1-X)(3K_N-2K_(2N))v>-cap*V_h',
              'increment': 'V_h(G_(N+1)-G_N-cap)',
              'curvature': 'V_h(G_(N+1)-2G_N+G_(N-1)-cap)',
              'density': 'V_h(J_N-cap)'}
    return {'objective': labels[mode], 'order': order, 'cap': rational_text(cap),
            'step_links': stride, 'periods': periods, 'objective_by_loop': output}


def example_reader():
    """A reflected temporal plaquette pair. Its weights have no physical matching."""
    return {'step_links': 1,
            'left': [{'weight': '1', 'offset': [0, 0, 0, 0], 'path': [1, -4, -1, 4]}],
            'right': [{'weight': '1', 'offset': [0, 0, 0, 0], 'path': [1, 4, -1, -4]}]}


def half_trace_checks():
    """Compare all compiled entries with direct two-loop products, before trace reduction."""
    # Twice the unit quaternion, using the 24-element binary tetrahedral subgroup.
    units = [tuple(2*s if k == j else 0 for k in range(4)) for j in range(4) for s in (-1, 1)]
    units.extend(product((-1, 1), repeat=4))
    identity = (2, 0, 0, 0)

    def multiply(u, v):
        a, b, c, d = u
        e, f, g, h = v
        numerators = (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
                      a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e)
        assert all(q % 2 == 0 for q in numerators)
        return tuple(q//2 for q in numerators)

    assert all(multiply(u, v) in units for u in units for v in units)
    periods = (2, 2, 2, 5)
    sites = list(product(*(range(n) for n in periods)))
    rng = Random(13701)
    field = {(x, axis): rng.choice(units) for x in sites for axis in range(4)}

    def walk(base, path):
        point = [k % n for k, n in zip(base, periods)]
        value = identity
        for direction in path:
            axis = abs(direction)-1
            if direction < 0:
                point[axis] = (point[axis]-1) % periods[axis]
                a, b, c, d = field[tuple(point), axis]
                edge = (a, -b, -c, -d)
            else:
                edge = field[tuple(point), axis]
                point[axis] = (point[axis]+1) % periods[axis]
            value = multiply(value, edge)
        assert all(x == b % n for x, b, n in zip(point, base, periods))
        return Fraction(value[0], 2)

    def location(term, site, move):
        return [x+y+(move if j == 3 else 0) for j, (x, y) in enumerate(zip(site, term['offset']))]

    def direct_terms(terms, site, move):
        return sum(Fraction(t['weight']) * walk(location(t, site, move), t['path']) for t in terms)

    def check(reader, degree):
        output = wilson_pencil(degree, reader)
        stride = reader['step_links']
        ws = {k: sum(direct_terms(reader['left'], x, 0) * direct_terms(reader['right'], x, k*stride)
                     for x in sites) / len(sites) for k in range(1, 2*degree+6)}
        for k in ws:
            for left, right in product(reader['left'], reader['right']):
                bridge = connector(left['offset'], right['offset'], k*stride, output['periods'])
                a, b = tuple(left['path']), tuple(right['path'])
                glued = [a + bridge + path + inverse(bridge) for path in (b, inverse(b))]
                raw = []
                for site in sites:
                    base = location(left, site, 0)
                    pair = walk(base, a) * walk(location(right, site, k*stride), b)
                    assert 2*pair == sum(walk(base, path) for path in glued)
                    raw.append(pair)
                keys = [loop_key(path) for path in glued]
                assert 2*sum(raw) == sum(walk(site, key) for site in sites for key in keys)
        s = [ws[j+1]-2*ws[j+2]+ws[j+3] for j in range(2*degree+3)]
        expected = {(0, 0): Fraction(533, 500)*s[0]}
        for i in range(degree+1):
            expected[0, i+1] = s[i]
            for j in range(i, degree+1):
                expected[i+1, j+1] = s[i+j]-4*s[i+j+1]+4*s[i+j+2]
        actual = {ij: Fraction() for ij in expected}
        for row in output['upper_triangle_by_loop']:
            measured = sum(walk(x, row['path']) for x in sites) / len(sites)
            for i, j, weight in row['entries']:
                actual[i, j] += measured * Fraction(weight)
        assert actual == expected
        assert any(actual.values())
        return len(output['upper_triangle_by_loop']), str(actual[0, 0])

    basic = example_reader()
    elementary = check(basic, 0)
    mixed = {'step_links': 2, 'periods': list(periods),
             'left': basic['left'] + [
                 {'weight': '-2/3', 'offset': [-1, 0, 1, -2], 'path': [1, 1]},
                 {'weight': '1/7', 'offset': [1, -2, 3, 0], 'path': []}],
             'right': basic['right'] + [
                 {'weight': '3/5', 'offset': [1, 0, -1, 1], 'path': [-2, 3, 2, -3]}]}
    winding = check(mixed, 2)
    gain_checks = 0
    for reader in (basic, mixed):
        for order in (1, 2, 3):
            probe = chebyshev_probe(order)
            direction = [1, *(-v for v in probe)]
            matrix = wilson_pencil(len(probe)-1, reader)['upper_triangle_by_loop']
            for cap in (0, C, Fraction(7, 3)):
                expected = {}
                for row in matrix:
                    quadratic = variance = Fraction()
                    for i, j, weight in row['entries']:
                        c = Fraction(weight)
                        quadratic += (1 if i == j else 2)*direction[i]*direction[j]*c
                        if i == j == 0:
                            variance = c/C
                    value = -quadratic + (C-cap)*variance
                    if value:
                        expected[tuple(row['path'])] = value
                output = wilson_gain(order, reader, cap)['objective_by_loop']
                assert {tuple(row['path']): Fraction(row['coefficient']) for row in output} == expected
                gain_checks += 1
    # K_1(x)=16x(1-x) gives an independent five-time sign and cap check.
    cap = Fraction(7, 3)
    ws = [sum(direct_terms(mixed['left'], x, 0) * direct_terms(mixed['right'], x, k*mixed['step_links'])
              for x in sites) / len(sites) for k in range(1, 6)]
    direct = 16*(ws[1]-3*ws[2]+3*ws[3]-ws[4])-cap*(ws[0]-2*ws[1]+ws[2])
    output = wilson_gain(1, mixed, cap)['objective_by_loop']
    via_loops = sum(Fraction(row['coefficient'])*sum(walk(x, row['path']) for x in sites) / len(sites)
                    for row in output)
    assert direct == via_loops
    assert not wilson_gain(4, dict(mixed, step_links=periods[3]), cap)['objective_by_loop']
    constant = {'weight': '1', 'offset': [0]*4, 'path': []}
    assert not wilson_pencil(1, dict(basic, left=[constant]))['upper_triangle_by_loop']
    assert not wilson_gain(3, dict(basic, left=[constant]), cap)['objective_by_loop']
    try:
        wilson_pencil(0, dict(mixed, periods=None))
    except ValueError as error:
        assert 'open' in str(error)
    else:
        raise AssertionError('open winding on an unbounded axis should be rejected')
    for size in range(1, 8):
        for word in product((-1, 1, 2), repeat=size):
            assert least_rotation(word) == min(word[j:]+word[:j] for j in range(size))
    return {'all_entries_agree_exactly': True, 'ensemble': 'translation orbit of one test field',
            'translated_configurations': len(sites),
            'degree_zero_loops_and_M00': elementary, 'degree_two_winding_loops_and_M00': winding,
            'direct_gain_contractions_checked': gain_checks, 'gain_N1_cap_7_3_on_test_field': str(direct)}


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument('--matrix', type=int, metavar='DEGREE')
    modes.add_argument('--gain', type=int, metavar='N', help='direct single-trace objective V_h(G_N-cap)')
    modes.add_argument('--cross', type=int, metavar='N', help='signed readout 3G_N-2G_(2N)')
    modes.add_argument('--cross-difference', type=int, metavar='N', help='cross readout with one extra time difference')
    modes.add_argument('--increment', type=int, metavar='N', help='signed readout G_(N+1)-G_N')
    modes.add_argument('--curvature', type=int, metavar='N', help='signed second difference at N')
    modes.add_argument('--density', type=int, metavar='N', help='normalized squared kernel density readout J_N')
    modes.add_argument('--example-reader', action='store_true', help='print a sample input')
    parser.add_argument('--cap', metavar='C', help='rational gain cap, default 0')
    parser.add_argument('--reader', help='reader file, literal JSON object, or - for stdin')
    args = parser.parse_args()
    readout = next(((mode, getattr(args,mode)) for mode in
                    ('gain','cross','cross_difference','increment','curvature','density') if getattr(args,mode) is not None), None)
    if args.cap is not None and readout is None:
        parser.error('--cap requires a scalar readout')
    if args.example_reader:
        if args.reader is not None:
            parser.error('--example-reader runs on its own')
        result = example_reader()
    elif args.reader is None and args.matrix is None and readout is None:
        result = half_trace_checks()
    elif args.reader is None or (args.matrix is None and readout is None):
        parser.error('supply --reader with a scalar readout or --matrix')
    else:
        try:
            if args.reader == '-':
                source = sys.stdin.read()
            elif args.reader.lstrip().startswith('{'):
                source = args.reader
            else:
                source = Path(args.reader).read_text(encoding='utf-8')
            reader = json.loads(source, parse_float=Decimal)
            if readout is not None:
                mode, order = readout
                result = wilson_gain(order, reader, 0 if args.cap is None else args.cap, mode)
            else:
                result = wilson_pencil(args.matrix, reader)
        except (ValueError, ZeroDivisionError, OSError) as error:
            parser.error(str(error))
    print(json.dumps(result, ensure_ascii=False))


if __name__ == '__main__':
    main()
