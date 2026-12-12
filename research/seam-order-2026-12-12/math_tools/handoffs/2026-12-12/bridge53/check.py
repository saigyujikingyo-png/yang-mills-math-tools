"""Exact checks for the two-cut prediction estimates. Standard library only."""

from fractions import Fraction as F
from itertools import product
import json
from math import prod


def multiply(a, b):
    cols = list(zip(*b))
    return [[sum(x*y for x, y in zip(row, col)) for col in cols] for row in a]


def powers(t, length):
    n = len(t)
    result = [[[int(i == j) for j in range(n)] for i in range(n)]]
    for _ in range(length):
        result.append(multiply(result[-1], t))
    return result


def trace(a):
    return sum(row[i] for i, row in enumerate(a))


def conditional(tpower, length, distance, signs, trial):
    """One slice insertion, two equidistant cuts. Zero mass terms are omitted."""
    n = len(signs)
    u, v, w = tpower[length-2*distance], tpower[2*distance], tpower[distance]
    total = trace(tpower[length])
    value = [[F(0) for _ in range(n)] for _ in range(n)]
    score = moment = error = F(0)
    for x, y in product(range(n), repeat=2):
        if not v[x][y]:
            continue
        c = sum(w[x][z]*w[z][y]*signs[z] for z in range(n))
        mass = F(u[x][y]*v[x][y], total)
        f = value[x][y] = F(c, v[x][y])
        g = trial[x][y]
        score += mass*f*f
        moment += mass*(2*g*f-g*g)
        error += mass*(f-g)**2
    assert score == moment + error
    return value, score, moment, error


def exact_variation():
    # B B^t with a strictly positive, invertible B.
    bmat = [[1, 1, 1], [1, 2, 1], [1, 1, 3]]
    n, m, length = 3, 2, 12
    t = multiply(bmat, list(zip(*bmat)))
    power = powers(t, 2*length)
    s, r, h = length-2*m-2, 2*m, 1
    q = abs(s+2-r)+4*h
    z = trace(power[length])
    trial = [[F(i-j, 3) + F(1, 4) for j in range(n)] for i in range(n)]
    assert max(abs(v) for row in trial for v in row) <= 1
    assert min(s+2, r) >= 2*h+1
    theta2 = F(trace(power[length-q])*trace(power[length+q]), z*z)
    assert theta2 >= 1
    for k in range(-h, h+1):
        left = 2*(s+2-2*k)
        right = 2*(r+2*k)
        assert left+right == 2*length
        assert trace(power[left])*trace(power[right]) <= theta2*z*z
    best = F(0)
    for signs in product((-1, 1), repeat=n):
        a, fa, pa, ea = conditional(power, length, m+1, signs, trial)
        b, fb, pb, eb = conditional(power, length, m, signs, trial)
        delta = fb-fa
        assert 0 <= delta <= 1
        assert delta == pb-pa+eb-ea
        joint = F(0)
        for i, j, u, v in product(range(n), repeat=4):
            weight = power[s][i][j]*t[i][u]*t[j][v]*power[r][u][v]
            joint += weight*(a[i][j]-b[u][v])**2
        assert joint == z*delta
        for k in range(-h, h+1):
            phi = conditional(power, length, m+k, signs, trial)[2]
            assert abs(phi) <= 3
        best = max(best, delta)
    assert best > 0
    return {"max_delta": str(best), "theta_squared": str(theta2)}


def annealed_graphs():
    """Every 3-by-3 bipartite graph at p=1/3. The tilt is included exactly."""
    n, length, prob = 3, 8, F(1, 3)
    signs = list(product((-1, 1), repeat=n))
    graph_count = 0
    norm = avg_open = simple_norm = avg_good = F(0)
    for bits in product((0, 1), repeat=n*n):
        graph_count += 1
        graph_prob = prob**sum(bits)*(1-prob)**(n*n-sum(bits))
        bmat = [bits[n*i:n*(i+1)] for i in range(n)]
        t = multiply(bmat, list(zip(*bmat)))
        power = powers(t, length)
        z = trace(power[length])
        if not z:
            continue
        norm += graph_prob*z
        # At m=1, each half of the X exterior uses two bipartite edges.
        # A simple path between left vertices i and w is unique exactly if
        # i != w and there is exactly one common right neighbour.
        open_count, good_total = 0, F(0)
        for x, y in product(range(n), repeat=2):
            count = power[length//2][x][y]
            if count == 0:
                continue
            coeff = [int(x != w and y != w and t[x][w] == t[y][w] == 1)
                     for w in range(n)]
            signed = sum(sum(c*v for c, v in zip(coeff, sig))**2
                         for sig in signs)
            assert signed == len(signs)*sum(c*c for c in coeff)
            assert sum(coeff) <= count
            open_count += count
            # The X-endpoint mass count^2/z cancels the square denominator.
            good_total += F(count*count, z)*F(signed, count*count*len(signs))
        assert z*good_total <= open_count
        avg_good += graph_prob*z*good_total
        avg_open += graph_prob*open_count
        # A second length (3) is small enough to have actual simple cycles.
        for order in product(range(n), repeat=6):
            if len(set(order[::2])) < 3 or len(set(order[1::2])) < 3:
                continue
            if all(bmat[order[i]][order[(i+1) % 6]] and
                   bmat[order[i]][order[(i-1) % 6]] for i in range(0, 6, 2)):
                simple_norm += graph_prob
    assert graph_count == 512 and norm > 0
    assert 0 < avg_good <= avg_open
    assert simple_norm == (3*2*1)**2*prob**6
    # Recount without enumerating graphs. A specified walk with e distinct
    # unoriented edges has probability p^e even if it backtracks.
    def walk_mean(steps, closed):
        total = F(0)
        for order in product(range(n), repeat=steps+1-int(closed)):
            if closed:
                order += (order[0],)
            edges = {(order[i], order[i+1]) if i % 2 == 0 else
                     (order[i+1], order[i]) for i in range(steps)}
            total += prob**len(edges)
        return total
    assert avg_open == walk_mean(length, False)
    # Closed length 16 would have 3^16 words. Use a 3-by-3 length-6 check
    # by inclusion of all edge subsets in the direct 6-step walk count.
    short = F(0)
    for bits in product((0, 1), repeat=n*n):
        bmat = [bits[n*i:n*(i+1)] for i in range(n)]
        t = multiply(bmat, list(zip(*bmat)))
        short += (prob**sum(bits)*(1-prob)**(n*n-sum(bits))
                  *trace(powers(t, 3)[3]))
    assert short == walk_mean(6, True) >= simple_norm
    return {"graphs": graph_count, "simple_6_cycle_weight": str(simple_norm),
            "tilted_good_square": str(avg_good/norm),
            "open_over_closed": str(avg_open/norm)}


def analytic_constants():
    # Bound e by its series through 5! with a geometric tail.
    e_upper = sum(F(1, prod(range(1, k+1))) for k in range(6)) + F(7, 6*720)
    assert 1+2*e_upper < 7
    assert (7*3*4)**2 < 32**2*7
    # For H>=128n the nearest integer from R/sqrt(2) is inside 3R/4.
    assert F(1, 2) < (F(3, 4)-F(1, 128))**2
    assert F(3, 2)/(1-F(32, 128)) == 2
    assert 128+F(6, 128)+3 < 256 and 2*128 == 256
    assert 3*256 == 768
    # Explicit d for which the elementary bounds in (2),(3) already
    # certify a near-unit increment, before the tiny perturbation.
    rows = []
    for m in (1, 2, 5, 10, 32):
        length, k = 4*m+4, 4*m
        d = 10**6*(2*length)**(2*length)
        assert d**(length-2) >= 2*length**2
        p_bad = F(2*(2*length)**(2*length), d) + F((2*length)**2*k, d*d)
        j_bound = F(2*(length+1)**(length+1), d*d)
        loss = 6*p_bad+2*j_bound
        assert loss < F(13, 10**6)
        rows.append({"m": m, "d_digits": len(str(d)),
                     "delta_lower": "999987/1000000"})
    return rows


def short_inner_arcs():
    # Five 2-edge paths. Enumerate coincidences of endpoints and internal
    # vertices in a complete 4-by-4 bipartite graph, with every edge distinct
    # across the two parts even if their integer labels agree.
    counts = {}
    for x, y, z, *mid in product(range(4), repeat=8):
        endpoints = [(y, x), (x, z), (x, z), (z, y), (z, y)]
        edges = {(a, b) for pair, b in zip(endpoints, mid) for a in pair}
        vertices = len({x, y, z}) + len(set(mid))
        c, repeated = len(edges)-vertices+1, 10-len(edges)
        assert c >= 0
        counts[c] = counts.get(c, 0)+1
        if c == 2:
            assert repeated >= 1
        if c == 1:
            assert repeated >= min(3, 2)  # L=3, l=1 in this small test
        if c == 0:
            assert repeated >= 5
    assert set(range(4)) <= set(counts) and sum(counts.values()) == 4**8
    bounds = []
    for m in (4, 5, 10, 32):
        length, s = 16*m, 4*m
        k, tail = 2*(s+2+2*m), length-s-1
        exponent = k+2
        assert k < length and exponent <= length-2
        assert min(length, 2*tail) >= exponent+1
        assert 2*length-s >= 2*exponent+1
        assert length-s-2-2*m > length//2
        v = 2*s+4+4*tail+5
        assert v == 4*length-2*s+5
        d = 10**14*(2*s+1)**(2*s+1)*v**v
        assert d >= 2*length**2
        p_bad = F(2*(2*length)**(2*length), d) + F((2*length)**2*k, d*d)
        # Twice (3a) costs 4*sqrt((2s+1)^(2s+1) V^V/d) = 4*10^-7.
        assert 13*p_bad + F(4, 10**7) < F(1, 10**6)
        bounds.append({"m": m, "delta_lower": "999999/1000000"})
    return {"cycle_rank_counts": counts, "counterexample": bounds}


if __name__ == "__main__":
    print(json.dumps({"variation": exact_variation(), "graphs": annealed_graphs(),
                      "counterexample": analytic_constants(),
                      "short_inner": short_inner_arcs()}, indent=2))
