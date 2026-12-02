"""Verify finite Wilson loop-equation upper bounds for a direct gain objective.

Run without arguments for three rational couplings of the same spatial plaquette
reader on a periodic 12^4 lattice. Use --beta 1/8 --certificate to print the
rooted rows, rational multipliers, residual loops and their single-link bounds.
--objective FILE (or - for stdin) reads the JSON from energy_range_wilson_loops
--gain. The optional thermal five-time estimate is specific to the built-in reader.
"""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations
import json
from pathlib import Path
from random import Random
import sys

if __package__:
    from .energy_range_wilson_loops import inverse, loop_key, rational_text, wilson_gain
else:
    from energy_range_wilson_loops import inverse, loop_key, rational_text, wilson_gain


def move(position, axis, step, periods):
    shifted = list(position)
    shifted[axis] += step
    if periods[axis]:
        shifted[axis] %= periods[axis]
    return tuple(shifted)


def links(word, periods):
    """The actual undirected edge is identified by its positive base and axis."""
    position = (0, 0, 0, 0)
    edges = []
    for direction in word:
        if type(direction) is not int or not 1 <= abs(direction) <= 4:
            raise ValueError('each path step must be a signed axis from 1 to 4')
        axis = abs(direction)-1
        next_site = move(position, axis, 1 if direction > 0 else -1, periods)
        edges.append((position if direction > 0 else next_site, axis))
        position = next_site
    if any(position):
        raise ValueError('open path on the specified lattice')
    return edges


def incident(edge, periods):
    point, axis = edge
    faces = set()
    for other in range(4):
        if other != axis:
            directions = tuple(sorted((axis, other)))
            faces.add((point, directions))
            faces.add((move(point, other, -1, periods), directions))
    assert len(faces) == 6
    return faces


def root_once(word, periods):
    edges = links(word, periods)
    counts = Counter(edges)
    for i, edge in enumerate(edges):
        if counts[edge] != 1:
            continue
        if word[i] < 0:
            word = inverse(word)
            i = len(word)-1-i
        rooted = word[i:] + word[:i]
        assert rooted[0] > 0
        return rooted
    return None


def sd_row(rooted, beta, periods):
    edges = links(rooted, periods)
    if rooted[0] <= 0 or edges.count(edges[0]) != 1:
        raise ValueError('the first edge must be positive and occur once')
    axis = rooted[0]
    row = defaultdict(F)
    row[loop_key(rooted)] -= 6
    for transverse in range(1, 5):
        if transverse == axis:
            continue
        for other in (transverse, -transverse):
            face = (axis, other, -axis, -other)
            row[loop_key(rooted + inverse(face))] += beta
            row[loop_key(rooted + face)] -= beta
    return {word: value for word, value in row.items() if value}


def heatbath_edges(word, periods):
    counts = Counter(links(word, periods))
    candidates = sorted(edge for edge, n in counts.items() if n == 1)
    surroundings = [incident(edge, periods) for edge in candidates]
    for i, j in combinations(range(len(candidates)), 2):
        if surroundings[i].isdisjoint(surroundings[j]):
            return [candidates[i], candidates[j]]
    return candidates[:1]


def bessel_upper(r):
    """Bound I_2(r)/I_1(r) above by the ratio recurrence with rational endpoints."""
    r = F(r)
    depth = 24
    lo, hi = F(0), r/(2*(depth+1))
    for nu in range(depth-1, 0, -1):
        lo, hi = r/(2*(nu+1)+r*hi), r/(2*(nu+1)+r*lo)
    return min(F(1), hi)


def default_objective():
    plaquette = {'weight': '1', 'offset': [0]*4, 'path': [1, 2, -1, -2]}
    reader = {'periods': [12]*4, 'step_links': 1, 'left': [plaquette], 'right': [plaquette]}
    return wilson_gain(1, reader)


def round_up(value, digits=9):
    scale = 10**digits
    units = -((-value.numerator*scale)//value.denominator)
    sign = '-' if units < 0 else ''
    whole, decimal = divmod(abs(units), scale)
    return f'{sign}{whole}.{decimal:0{digits}d}'


def certify(objective, beta, detailed=False):
    beta = F(beta)
    if beta < 0:
        raise ValueError('beta must be nonnegative')
    periods = objective['periods']
    if (not isinstance(periods, list) or len(periods) != 4 or
            any(n is not None and (type(n) is not int or n < 4) for n in periods)):
        raise ValueError('all finite periods must be at least four')
    target = defaultdict(F)
    for term in objective['objective_by_loop']:
        path = tuple(term['path'])
        links(path, periods)
        target[loop_key(path)] += F(term['coefficient'])
    target = {word: value for word, value in target.items() if value}
    rows = []
    for word, value in sorted(target.items()):
        rooted = root_once(word, periods)
        if rooted:
            rows.append((rooted, -value/6, sd_row(rooted, beta, periods)))
    residual = defaultdict(F, target)
    for rooted, multiplier, row in rows:
        for word, value in row.items():
            residual[word] -= multiplier*value
    residual = {word: value for word, value in residual.items() if value}
    a = bessel_upper(6*beta)
    incidence = Counter(w for _, _, row in rows for w in row)
    selected = {w: heatbath_edges(w, periods) for w in set(target) | set(incidence) if w}

    def endpoints(terms):
        constant = terms.get((), F(0))
        box = constant + sum(abs(v) for w, v in terms.items() if w)
        heat = constant + sum(abs(v)*a**len(selected[w]) for w, v in terms.items() if w)
        return box, heat

    # A feasible assignment saturating y=0 certifies optimality for this row list.
    def saturate(use_heat):
        def radius(w):
            return a**len(selected[w]) if use_heat else F(1)
        values = {w: (1 if c > 0 else -1)*radius(w) for w, c in target.items() if w}
        values[()] = F(1)
        for _, _, row in rows:
            free = [w for w in row if w and w not in target and incidence[w] == 1]
            need = -sum(c*values.get(w, 0) for w, c in row.items())
            capacity = sum((abs(row[w])*radius(w) for w in free), F())
            if abs(need) > capacity:
                return False
            if capacity:
                for w in free:
                    values[w] = need*radius(w)*(1 if row[w] > 0 else -1)/capacity
        assert all(sum(c*values.get(w, 0) for w,c in row.items()) == 0 for _, _, row in rows)
        assert all(abs(v) <= radius(w) for w,v in values.items() if w)
        return True

    box0, heat0 = endpoints(target)
    box1, heat1 = endpoints(residual)
    result = {'beta': rational_text(beta), 'nonzero_target_terms': len(target),
              'rooted_rows': len(rows), 'nonzero_residual_terms': len(residual),
              'box_zero_multiplier': rational_text(box0), 'box_row_multiplier': rational_text(box1),
              'heatbath_zero_multiplier_upper': round_up(heat0),
              'heatbath_row_multiplier_upper': round_up(heat1),
              'box_zero_optimality_certified_for_these_rows': saturate(False),
              'heatbath_zero_optimality_certified_for_these_rows': saturate(True),
              'best_of_these_upper': round_up(min(box0, box1, heat0, heat1))}
    if detailed:
        result['bessel_upper'] = rational_text(a)
        result['multipliers'] = [{'rooted_path': list(w), 'y': rational_text(y)} for w, y, _ in rows]
        result['residual'] = [{'path': list(w), 'coefficient': rational_text(c),
                               'positive_edges': [[*p, d+1] for p, d in selected.get(w, [])]}
                              for w, c in sorted(residual.items())]
        result['heatbath_target_edges'] = [{'path': list(w), 'positive_edges': [[*p, d+1] for p, d in edges]}
                                           for w, edges in sorted(selected.items()) if w in target]
    return result


def check_haar_derivative(rooted, periods):
    """One exact conditional Haar derivative per face, on literal signed edges."""
    # Signed labels represent 1,i,j,k. The eight axial points integrate every
    # quadratic on S^3 exactly, which suffices for the derivative at beta=0.
    table = ((1, 2, 3, 4), (2, -1, 4, -3), (3, -4, -1, 2), (4, 3, -2, -1))
    units = tuple(v for v in range(-4, 5) if v)
    rng = Random(219844)
    field = {}
    def trace(word):
        q = 1
        for direction, edge in zip(word, links(word, periods)):
            if edge not in field:
                field[edge] = rng.choice(units)
            u = field[edge]
            if direction < 0 and abs(u) != 1:
                u = -u
            sign = -1 if q*u < 0 else 1
            q = sign*table[abs(q)-1][abs(u)-1]
        return q if abs(q) == 1 else 0
    edge = links(rooted, periods)[0]
    for t in range(1, 5):
        if t != rooted[0]:
            for other in (t, -t):
                face = (rooted[0], other, -rooted[0], -other)
                total = 0
                for u in units:
                    field[edge] = u
                    total += (trace(rooted+inverse(face)) - trace(rooted+face)
                              - 6*trace(rooted)*trace(face))
                assert total == 0


def verify(beta):
    word = (1, 2, -1, -2)
    row = sd_row(word, beta, [12]*4)
    if beta:
        assert row[()] == beta and row[loop_key(word+word)] == -beta
    assert row[loop_key(word)] == -6
    assert root_once((-1, 2, 1, -2), [12]*4)[0] > 0
    assert root_once(word+word, [12]*4) is None
    assert root_once((1,)*4, [4]*4) == (1,)*4
    assert root_once((1,)*8, [4]*4) is None
    # 27/16 - 16x(1-x)^3 = (4x-1)^2(16x^2-40x+27)/16.
    for x in (F(0), F(1, 4), F(1, 2), F(1), F(2)):
        assert F(27,16)-16*x*(1-x)**3 == (4*x-1)**2*(16*x*x-40*x+27)/16


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--beta', help='nonnegative rational Wilson coupling')
    parser.add_argument('--objective', help='direct --gain JSON file or - for stdin')
    parser.add_argument('--certificate', action='store_true', help='include row multipliers and residual')
    args = parser.parse_args()
    try:
        if args.objective:
            raw = sys.stdin.read() if args.objective == '-' else Path(args.objective).read_text(encoding='utf-8')
            objective = json.loads(raw)
        else:
            objective = default_objective()
            for term in objective['objective_by_loop']:
                check_haar_derivative(root_once(tuple(term['path']), objective['periods']),
                                      objective['periods'])
        betas = [F(args.beta)] if args.beta is not None else [F(1,8), F('2.299188'), F('2.510363')]
        results = []
        for beta in betas:
            verify(beta)
            result = certify(objective, beta, args.certificate)
            if not args.objective:
                assert result['nonzero_target_terms'] == result['rooted_rows'] == 8
                a = bessel_upper(6*beta)
                assert result['box_row_multiplier'] == rational_text(F(704,3)*beta)
                assert result['heatbath_row_multiplier_upper'] == round_up(F(64,3)*beta*(a+10*a*a))
                result['five_time_heatbath_upper'] = round_up(F(27,16)*a*a)
            results.append(result)
    except (KeyError, ValueError, ZeroDivisionError, OSError) as error:
        parser.error(str(error))
    print(json.dumps(results, ensure_ascii=False, indent=2))


if __name__ == '__main__':
    main()
