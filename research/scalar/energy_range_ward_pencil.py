"""Compile a real source basis into one symmetric matrix per SU(2) Wilson loop.

All sources use the same positive step_links, four periods and translation-
invariant expectation. Each named source supplies its own left (reflected) and
right loop terms in the energy_range_wilson_loops reader format. The caller
supplies the physical reflection and Ward matching of these representatives.
For each loop, the upper triangle stores B_ii on the diagonal and
(B_ij+B_ji)/2 off the diagonal, where B_ij uses left_i and shifted right_j.
For real source coefficients c the contracted loop coefficient is c^T Q c.
The empty path represents one, including contributions from coincident loops.

Print an example with --example-basis or run without arguments for exact checks.
For example, compile the signed 3G_N-2G_(2N) readout at N=2 with

    python3 -B -m scalar.energy_range_ward_pencil --example-basis |
      python3 -B -m scalar.energy_range_ward_pencil --basis - --order 2 --mode cross

Add --weights '[1,"-2/3",0]' for a scalar objective in objective_by_loop.
Order, readout and cap have the same normalization as wilson_gain.
"""

import argparse
from collections import defaultdict
from decimal import Decimal, InvalidOperation
from fractions import Fraction
import json
from pathlib import Path
import sys

if __package__:
    from .energy_range_affine import range_readout_coefficients
    from .energy_range_wilson_loops import loop_products, parse_reader, rational_text, wilson_gain
else:
    from energy_range_affine import range_readout_coefficients
    from energy_range_wilson_loops import loop_products, parse_reader, rational_text, wilson_gain


MODES = ('gain', 'cross', 'cross_difference', 'increment', 'curvature', 'density')


def _fraction(value):
    """Read exact JSON numbers and arbitrarily long rational_text coefficients."""
    if isinstance(value, bool) or not isinstance(value, (int, Fraction, Decimal, str)):
        raise ValueError('expected an exact rational number')
    try:
        if isinstance(value, str):
            numerator, slash, denominator = value.partition('/')
            result = Fraction(Decimal(numerator))
            return result / Fraction(Decimal(denominator)) if slash else result
        return Fraction(value)
    except (InvalidOperation, ValueError, OverflowError, ZeroDivisionError) as error:
        raise ValueError('expected a finite rational number') from error


def _parse_basis(basis):
    if not isinstance(basis, dict):
        raise ValueError('basis must be a JSON object')
    stride, periods, _, _ = parse_reader(dict(basis, left=[], right=[]))
    sources = basis.get('sources')
    if not isinstance(sources, list) or not sources:
        raise ValueError('sources must be a nonempty list')
    names, readers = [], []
    for index, source in enumerate(sources):
        if not isinstance(source, dict):
            raise ValueError(f'sources[{index}] must be a named reader')
        name = source.get('name')
        if not isinstance(name, str) or not name.strip() or name in names:
            raise ValueError(f'sources[{index}] needs a unique nonempty name')
        local = {'step_links': stride, 'periods': periods, **source}
        try:
            local_stride, local_periods, left, right = parse_reader(local)
        except ValueError as error:
            raise ValueError(f'sources[{index}] ({name}): {error}') from error
        if (local_stride, local_periods) != (stride, periods):
            raise ValueError(f'sources[{index}] ({name}) must use the common step_links and periods')
        names.append(name)
        readers.append((left, right))
    return stride, periods, names, readers


def ward_pencil(order, basis, cap=0, mode='cross'):
    """Return upper_triangle_by_loop, indexed by the supplied order of source names."""
    stride, periods, names, readers = _parse_basis(basis)
    cap = _fraction(cap)
    # Fold physical shifts once for the entire matrix, before expanding loops.
    by_shift = defaultdict(Fraction)
    for k, coefficient in enumerate(range_readout_coefficients(order, mode, cap)):
        if coefficient:
            shift = (k*stride) % periods[3] if periods[3] else k*stride
            by_shift[shift] += coefficient
    shifts = [(shift, c) for shift, c in by_shift.items() if c]

    rows = defaultdict(list)
    for i, (left_i, right_i) in enumerate(readers):
        for j in range(i, len(readers)):
            left_j, right_j = readers[j]
            pairs = [(left_i, right_j)]
            if i != j:
                pairs.append((left_j, right_i))
            entry = defaultdict(Fraction)
            for left, right in pairs:
                for shift, c in shifts:
                    for word, weight in loop_products(left, right, shift, periods).items():
                        entry[word] += c * weight
            for word, value in entry.items():
                if value:
                    rows[word].append([i, j, rational_text(value / len(pairs))])
    return {'mode': mode, 'order': order, 'cap': rational_text(cap), 'step_links': stride,
            'periods': periods, 'size': len(readers), 'names': names, 'upper_triangle_by_loop': [
                {'path': list(word), 'entries': rows[word]}
                for word in sorted(rows, key=lambda w: (len(w), w))]}


def contract_pencil(pencil, weights):
    """Contract a compiled pencil with exact source coefficients in its names order."""
    if not isinstance(weights, (list, tuple)) or len(weights) != pencil['size']:
        raise ValueError('supply one weight per source in basis order')
    weights = [_fraction(weight) for weight in weights]
    terms = []
    for row in pencil['upper_triangle_by_loop']:
        value = sum((1 if i == j else 2)*weights[i]*weights[j]*_fraction(c)
                    for i, j, c in row['entries'])
        if value:
            terms.append({'path': row['path'], 'coefficient': rational_text(value)})
    return {**{key: pencil[key] for key in ('mode', 'order', 'cap', 'step_links', 'periods')},
            'objective_by_loop': terms}


def example_basis():
    def term(weight, offset, path):
        return {'weight': weight, 'offset': offset, 'path': path}

    return {'step_links': 2, 'periods': [3, 2, None, 5], 'sources': [
        {'name': 'temporal_x',
         'left': [term('3/2', [0, 0, 0, -1], [1, -4, -1, 4])],
         'right': [term('3/2', [0, 0, 0, 1], [1, 4, -1, -4])]},
        {'name': 'winding_y',
         'left': [term('-2/3', [1, 0, 0, -2], [2, 2])],
         'right': [term('-2/3', [1, 0, 0, 2], [2, 2])]},
        {'name': 'identity', 'left': [term('1', [0]*4, [])], 'right': [term('1', [0]*4, [])]}]}


def _direct_field_check(basis, pencil):
    """Direct products on the translation orbit of one time-dependent SU(2) field."""
    # Spatial links are diag(i^p, i^-p), constant on each spatial slice.
    # All temporal links equal one, so the only moving coordinate is time.
    phases = ((0, 1, 3, 0, 2), (0, 2, 0, 1, 1), (1, 0, 0, 2, 0))
    period = basis['periods'][3]

    def walk(path, time):
        total = 0
        for step in path:
            sign = 1 if step > 0 else -1
            if abs(step) == 4:
                time += sign
            else:
                total += sign * phases[abs(step)-1][time % period]
        return (1, 0, -1, 0)[total % 4]

    def insertion(terms, time):
        return sum(Fraction(t['weight'])*walk(t['path'], time+t['offset'][3]) for t in terms)

    sources = basis['sources']
    cap = Fraction(pencil['cap'])
    # K_1=16x(1-x), including the k=1 buffer and the outer time difference.
    time_weights = (-cap, 16+2*cap, -48-cap, 48, -16)

    def ordered(i, j):
        return sum(c*insertion(sources[i]['left'], t)
                   * insertion(sources[j]['right'], t+k*basis['step_links'])
                   for t in range(period) for k, c in enumerate(time_weights, 1)) / period

    size = len(sources)
    expected = {(i, j): (ordered(i, j)+ordered(j, i))/2
                for i in range(size) for j in range(i, size)}
    measured = dict.fromkeys(expected, Fraction(0))
    for row in pencil['upper_triangle_by_loop']:
        mean = Fraction(sum(walk(row['path'], t) for t in range(period)), period)
        for i, j, c in row['entries']:
            measured[i, j] += Fraction(c)*mean
    assert measured == expected
    assert ordered(0, 1) != ordered(1, 0) and expected[0, 1] != 0
    return [str(ordered(0, 1)), str(ordered(1, 0)), str(expected[0, 1])]


def checks():
    basis = example_basis()
    cap = Fraction(7, 3)
    cases = ((1, '-2/3', 0), ('-5/4', '3/7', 2), (0, 0, 1), (1, 0, 0), (0, 1, 0))
    total = 0
    for periods in (basis['periods'], [3, 2, None, None]):
        geometry = {'periods': periods, 'step_links': basis['step_links']}
        for mode in MODES:
            for order in (1, 2):
                pencil = ward_pencil(order, dict(basis, **geometry), cap, mode)
                assert all(i < 2 and j < 2 for row in pencil['upper_triangle_by_loop']
                           for i, j, _ in row['entries'])
                for weights in cases:
                    mixed = {side: [dict(t, weight=str(Fraction(w)*Fraction(t['weight'])))
                                    for w, source in zip(weights, basis['sources']) for t in source[side]]
                             for side in ('left', 'right')}
                    direct = wilson_gain(order, dict(mixed, **geometry), cap, mode)['objective_by_loop']
                    assert contract_pencil(pencil, weights)['objective_by_loop'] == direct
                    total += 1

    pencil = ward_pencil(1, basis, cap, 'gain')
    direct_cross = _direct_field_check(basis, pencil)
    row, = (r for r in pencil['upper_triangle_by_loop'] if r['path'] == [])
    diagonal, = (c for i, j, c in row['entries'] if i == j == 1)
    # At k=3 the winding meets its reflection. The inverse orientation gives 1.
    assert Fraction(diagonal) == (-48-cap)*Fraction(4, 9)/2 == Fraction(-302, 27)
    wrapped = ward_pencil(1, dict(basis, step_links=7), cap, 'gain')
    assert wrapped['upper_triangle_by_loop'] == pencil['upper_triangle_by_loop']
    assert not ward_pencil(2, dict(basis, step_links=5), cap)['upper_triangle_by_loop']

    def entries(compiled):
        return {(tuple(row['path']), i, j): Fraction(c) for row in compiled['upper_triangle_by_loop']
                for i, j, c in row['entries']}

    # (1-X) acts on the signed kernel. The cap multiplies the unshifted variance.
    shifted = [dict(source, right=[dict(t, offset=[*t['offset'][:3], t['offset'][3]+basis['step_links']])
                                   for t in source['right']]) for source in basis['sources']]
    base = entries(ward_pencil(2, basis, cap, 'cross'))
    delayed = entries(ward_pencil(2, dict(basis, sources=shifted), 0, 'cross'))
    diff = entries(ward_pencil(2, basis, cap, 'cross_difference'))
    all_entries = base.keys() | delayed.keys() | diff.keys()
    assert all(diff.get(key, 0) == base.get(key, 0)-delayed.get(key, 0) for key in all_entries)
    for geometry in ({'periods': [3, None, None, 5]}, {'step_links': 1}):
        # Both a winding opened by a changed period and a mismatched stride fail.
        local = dict(basis['sources'][1], **geometry)
        try:
            ward_pencil(1, dict(basis, sources=[basis['sources'][0], local]))
        except ValueError:
            pass
        else:
            raise AssertionError('incompatible source geometry accepted')
    return {'exact_loopwise_contractions': total, 'modes': list(MODES),
            'direct_field_B01_B10_Q01': direct_cross, 'identity_source_row_vanishes': True,
            'coincident_winding_constant_coefficient': diagonal, 'periodic_shift_checks': True,
            'cross_difference_with_unshifted_cap': True}


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--example-basis', action='store_true')
    parser.add_argument('--basis', help='JSON file, literal object, or - for stdin')
    parser.add_argument('--order', type=int, metavar='N')
    parser.add_argument('--mode', choices=MODES, help='readout to compile, default cross')
    parser.add_argument('--cap', help='rational cap, default 0')
    parser.add_argument('--weights', help='JSON array of rational weights in basis order')
    args = parser.parse_args()
    if args.basis is None:
        if any(v is not None for v in (args.order, args.mode, args.cap, args.weights)):
            parser.error('supply --basis and --order for a readout')
        result = example_basis() if args.example_basis else checks()
    else:
        if args.example_basis or args.order is None:
            parser.error('--basis requires --order, and --example-basis runs on its own')
        try:
            if args.basis == '-':
                source = sys.stdin.read()
            elif args.basis.lstrip().startswith('{'):
                source = args.basis
            else:
                source = Path(args.basis).read_text(encoding='utf-8')
            basis = json.loads(source, parse_float=Decimal)
            result = ward_pencil(args.order, basis, 0 if args.cap is None else args.cap, args.mode or 'cross')
            if args.weights is not None:
                result = contract_pencil(result, json.loads(args.weights, parse_float=Decimal))
        except (OSError, ValueError) as error:
            parser.error(str(error))
    print(json.dumps(result, indent=2, ensure_ascii=False))


if __name__ == '__main__':
    main()
