"""Independent, exact, read-only checks for CLIP, PHASES and the stored Q8 intervals."""

from fractions import Fraction as F
from itertools import product
import json
from math import factorial
from pathlib import Path


def multiply(a, b):
    cols = list(zip(*b))
    return [[sum(x*y for x, y in zip(row, col)) for col in cols] for row in a]


def powers(a, n):
    p = a
    for k in range(1, n + 1):
        if k > 1:
            p = multiply(p, a)
        if k % 2 == 0:
            yield sum(row[i] for i, row in enumerate(p))


def clip_test():
    # Two starting points, and a private rare bit on each circle.
    states = list(product(range(2), repeat=2))
    p, c, u = F(1, 32), F(2, 3), F(1, 3)
    h, top = 1/(2*c), (1+u)/2
    coins = [1-p, p]
    mass = [coins[bit]/2 for _, bit in states]
    q = [[F(1) if x == y else u for y, _ in states] for x, _ in states]
    obs = [[F(1) if a != b else c*q[i][j] for j, (_, b) in enumerate(states)]
           for i, (_, a) in enumerate(states)]
    clipped = [[min(v, h*q[i][j]) for j, v in enumerate(row)]
               for i, row in enumerate(obs)]
    for i, row in enumerate(clipped):
        assert sum(w*x*x for w, x in zip(mass, row)) <= h*h*top
    for x, y in product(range(2), repeat=2):
        mu = F(1) if x == y else u
        def cell(a):
            return sum(coins[i]*coins[j]*a[2*x+i][2*y+j]
                       for i, j in product(range(2), repeat=2))
        assert cell([[v*v for v in row] for row in obs]) <= mu**2
        assert cell(obs) >= c*mu
        assert cell(clipped) >= cell(obs)-mu/(4*h)
    # Paired paths use the same draw in a group with probability 1/d.
    # Their exact joint transfer counts all intersections, including identical paths.
    pairs = list(product(range(4), repeat=2))
    def transfer(a, w):
        return [[v*x for v, x in zip(row, w)] for row in a]
    count = 0
    for d in [1, 2, 7, 32, 128]:
        joint = [mass[i]*((d-1)*mass[j]+(i == j))/d for i, j in pairs]
        assert sum(joint) == 1
        two = [[clipped[i][j]*clipped[r][s] for j, s in pairs] for i, r in pairs]
        first = powers(transfer(clipped, mass), 10)
        second = powers(transfer(two, joint), 10)
        for k, a, b in zip(range(2, 11, 2), first, second, strict=True):
            assert a >= (c*top/2)**k
            assert 1 <= b/a**2 <= (1+(1/(top*c**4)-1)/d)**k
            count += 1
    return count


def phases():
    # Coefficients of the primitive cyclotomic polynomials, low degree first.
    cyclo = {2: [1, 1], 3: [1, 1, 1], 4: [1, 0, 1], 5: [1]*5,
             6: [1, -1, 1], 7: [1]*7, 8: [1, 0, 0, 0, 1],
             9: [1, 0, 0, 1, 0, 0, 1], 10: [1, -1, 1, -1, 1],
             12: [1, 0, -1, 0, 1]}
    count = 0
    for n, poly in cyclo.items():
        for r in [n, 2*n, 3*n]:
            for xs in [(2,), (1, 2, 5), (3, 7, 7, 9)]:
                # Before the 1/r factor in U, multiply all separate geometric series.
                # Row t stores coefficients of z^t by phase exponent modulo n.
                rows = [[0]*n for _ in range(n+1)]
                rows[0][0] = 1
                for j in range(1, r+1):
                    for x in xs:
                        for t in range(1, n+1):
                            for m in range(n):
                                rows[t][m] += x*rows[t-1][(m-j) % n]
                for t, row in enumerate(rows[1:], 1):
                    for m in range(n-len(poly), -1, -1):
                        v = row[m+len(poly)-1]
                        for j, w in enumerate(poly):
                            row[m+j] -= v*w
                    assert not any(row[1:])
                    if t < n:
                        assert row[0] == 0
                    else:
                        factor = F(factorial(n), r**n)*F(r**(n-1), factorial(n-1))
                        assert factor*row[0] == sum(x**n for x in xs)
                count += 1
    return count


def q8():
    path = Path(__file__).resolve().parent.parent / 'physical-balance92' / 'results.json'
    data = json.loads(path.read_text(encoding='utf-8'))
    out = data['return_circle']
    scale = out['scale']
    assert data['batch']['scale'] == scale
    assert [case['b'] for case in out['outputs']] == [2, 4, 8, 12]
    ratios = []
    for case in out['outputs']:
        b = str(case['b'])
        k_lo, k_hi = case['K']
        for _, v in data['batch']['cases'][b]['lambda_u'].values():
            assert v*v*k_hi < scale**3
        for j in range(2):
            spans = [case['partial'][str(d)][j] for d in (1, int(b), 2*int(b))]
            assert all(a[1] < b_[0] for a, b_ in zip(spans, spans[1:]))
        r = [F(lo*k_lo, scale**2) for lo, _ in case['partial'][b]]
        assert r[0] > F(4, 5) and r[1] > F(9, 10)
        ratios.append([int(10**6*x) for x in r])
    return ratios


def raw_half():
    # Two 4-step circles with fixed starts x=0, y=1 and one unintegrated site per arc.
    T = [[3, 1], [1, 2]]
    V = multiply(T, T)
    H = multiply(V, V)
    total = H[0][0]*H[1][1]
    mass = exact = clipped = 0
    by_pair = {}
    for z, w, a, b, c, d in product(range(2), repeat=6):
        weight = (T[0][a]*T[a][z]*T[z][c]*T[c][0] *
                  T[1][b]*T[b][w]*T[w][d]*T[d][1])
        first = F(T[a][w]*T[b][z], T[a][z]*T[b][w])
        second = F(T[w][c]*T[z][d], T[z][c]*T[w][d])
        L = (first+second)/(1+first*second)
        assert max(0, L-1) == max(0, (first-1)*(1-second))/(1+first*second)
        R = F(V[z][1]*V[w][0], V[z][0]*V[w][1])
        group = tuple(sorted((z, w)))
        by_pair[group] = by_pair.get(group, 0)+weight*(L-2*R/(1+R*R))
        mass += weight
        exact += weight*L
        clipped += weight*min(1, L)
    assert mass == total and exact == H[0][1]**2
    assert 0 < clipped < exact and not any(by_pair.values())
    return [str(x/total) for x in (exact, clipped)]


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O to keep the checks enabled.')
    print(json.dumps({'paired_cycles': clip_test(), 'phase_screens': phases(),
                      'raw_second_moments': raw_half(),
                      'half_seam_lower_millionths': q8()}, sort_keys=True))
