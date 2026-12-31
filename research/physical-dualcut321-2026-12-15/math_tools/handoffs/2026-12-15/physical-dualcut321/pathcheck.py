"""Run with python3 -IB. No fitting, random draws or file writes."""
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, isclose, isqrt, sqrt
from pathlib import Path
import re


def close(a, b):
    assert isclose(a, b, rel_tol=3e-11, abs_tol=2e-11), (a, b)


def layout(k, kind):
    """Two forward neighbours on the fixed 2k by 4k array, per endpoint."""
    label = {}
    for t, x in product(range(2*k), range(4*k)):
        row, i = divmod(t, k)
        col, j = divmod(x, k)
        site = 4*k*t + x
        if kind == '*':
            key = ('B', t, x)
        elif col % 2 == 0 and kind == 2:
            key = ('S', t, (col//2)*k + j)
        else:
            name = 'A' if col % 2 else ('N' if kind == 1 else 'R')
            key = (name, i, (row*2 + col//2)*k + j)
        assert key not in label
        label[key] = site
    out = [None]*len(label)
    for (name, t, x), site in label.items():
        h = 2*k if name in ('S', 'B') else k
        w = 2*k if name == 'S' else 4*k
        off = k if name == 'N' and t + 1 == h else 0
        out[site] = (label[name, (t+1) % h, (x+off) % w],
                     label[name, t, (x+1) % w])
    for p, (a, b) in enumerate(out):
        assert out[a][1] == out[b][0]
    for d in (0, 1):
        assert sorted(pair[d] for pair in out) == list(range(len(out)))
    if kind in ('*', 2):
        for i, t in product((0, 1), range(2*k)):
            name, x = ('B', 2*i*k) if kind == '*' else ('S', i*k)
            assert label[name, t, x] == 4*k*t + 2*i*k
    return out


def weight(s, graph):
    return 1 << sum(((s >> u) ^ (s >> v)) & 1 == 0
                    for u, pair in enumerate(graph) for v in pair)


def direct(t, x, shift):
    graph = [(((i+1) % t)*x + (j + (shift if i+1 == t else 0)) % x,
              i*x + (j+1) % x)
             for i, j in product(range(t), range(x))]
    return sum(weight(s, graph) for s in range(1 << (t*x)))


def rectangle(t, x):
    # Independent exact transfer product along the second axis, never diagonalized.
    n = 1 << t
    M = []
    for i in range(n):
        rot = (i >> 1) + ((i & 1) << (t-1))
        M.append([1 << (2*t - (i ^ rot).bit_count() - (i ^ j).bit_count())
                  for j in range(n)])
    result = M
    for _ in range(x-1):
        result = [[sum(a*b for a, b in zip(row, col)) for col in zip(*M)]
                  for row in result]
    return sum(result[i][i] for i in range(n))


def ordinary(k):
    A, N = rectangle(k, 4*k), direct(k, 4*k, k)
    S, B, C = (rectangle(2*k, j*k) for j in (2, 4, 3))
    assert A > N >= S and C*C < S*B
    if k == 2:
        assert N > S
    X = F(A*A, B)
    r = C/sqrt(A*B)
    D = float(X)*(1-r)
    for b in (0.125, 1, 2, 5, sqrt(X), sqrt(X)*r):
        last = (A*S - 2*b*sqrt(A)*C + b*b*B)/B
        total = (A*(A-N) + A*(N-S))/B + last
        close(total, D*(1+r) + (b-sqrt(X)*r)**2)
        assert total >= D-1e-12
        if b >= sqrt(X):
            assert total/2 >= D-1e-12
        if b == sqrt(X):
            close(total, 2*D)
        if b == sqrt(X)*r:
            assert total/2 < D
    print(f'Ising k={k}  A={A}  N={N}  S={S}  B={B}  C={C}'
          f'  X={float(X):.8f}  D={D:.8f}')
    return A, N, S, B, C


def seams(w0, w1, B):
    """Exact one-edge path and the reversed successful switch, l=2."""
    n = len(w0)
    d = n.bit_length() - 1
    assert 1 << d == n
    ratios = [F(b, a) for a, b in zip(w0, w1)]
    one = F(sum(max(a-b, 0) for a, b in zip(w0, w1)), B)
    two = excess = F()
    for s in range(n):
        probs = {s ^ (1 << j): min(F(1), ratios_s)
                 for j in range(d)
                 for ratios_s in (F(w0[s ^ (1 << j)], w0[s]),)}
        probs = {t: p/(2*d) for t, p in probs.items()}
        probs[s] = 1 - sum(probs.values())
        for t, p in probs.items():
            m = (ratios[s]+ratios[t])/2
            mass = w0[s]*p/B
            two += mass*max(F(), 1-m)
            excess += mass*max(F(), m-1)
            for u in (s, t):
                forward = mass*min(1, m)*ratios[u]/(2*m)
                reverse = mass*ratios[u]/2*min(1, 1/m)
                assert forward == reverse
            if t != s:
                assert w0[s]*p == w0[t]*min(1, F(w0[s], w0[t]))/(2*d)
    exact = F(sum(w0)-sum(w1), B)
    assert one >= two == exact + excess >= exact
    print('  seam  true, l=1, l=2', *(f'{float(v):.9f}' for v in (exact, one, two)))
    return one, two


def label_kernel(w2, wb, b):
    """Keep columns 0,2 fixed. Lazy spin Metropolis and a label heat bath."""
    w = w2 + [b*b*v for v in wb]
    n = len(wb)
    free = (1, 3, 5, 7)
    P = []
    for s, v in enumerate(w):
        a = s ^ n
        row = {a: F(w[a], 2*(v+w[a]))}
        for j in free:
            t = s ^ (1 << j)
            row[t] = F(min(v, w[t]), 4*len(free)*v)
        row[s] = 1 - sum(row.values())
        assert row[s] >= 0
        P.append(row)
    for s, row in enumerate(P):
        for t, prob in row.items():
            assert w[s]*prob == w[t]*P[t][s]
            assert (s & 0x55) == (t & 0x55)
    return P, w


def loss(z):
    return 1 - sqrt(max(0., 1 - float(z)**2))


def folded(z, L):
    tail = F(comb(2*L, L), 4**L)
    v = sum(F(comb(2*j, j), 4**j*(2*j-1))*z**(2*j)
            for j in range(1, L+1))
    v += tail*z**(2*L)
    assert loss(z) - 1e-12 <= v <= (1 + 2*float(tail))*loss(z) + 1e-12
    return v


def score(z, T):
    p = float((1+z)/2)
    return sum(comb(T, j)*p**j*(1-p)**(T-j)*loss(F(2*j-T, T))
               for j in range(T+1))


def pair(w2, wb, A, N, S, B, C):
    b = 2
    P, w = label_kernel(w2, wb, b)
    masses = {}
    for s, v in enumerate(w):
        masses.setdefault(s & 0x55, [0, 0])[s >> 8] += v
    assert len(masses) == 16
    cut_c = 0
    last = 0.
    limit = F()
    for p, q in masses.values():
        q0, rem = divmod(q, b*b)
        assert not rem
        a, rem = divmod(p, A)
        assert not rem
        c = isqrt(a*q0)
        assert c*c == a*q0
        cut_c += c
        z = F(p-q, p+q)
        last += (p+q)*loss(z)/B
        limit += F(p+q, B)*z*z
        for L in (1, 3, 7):
            folded(z, L)
    assert cut_c == C
    close(last, A*S/B + b*b - 2*b*sqrt(A)*C/B)
    assert last < limit < 2*last
    collapsed = (sqrt(A*S/B)-b)**2
    assert collapsed < last
    print(f'  paired  L2={last:.9f}  no walls={collapsed:.9f}'
          f'  limiting product={float(limit):.9f}')

    def step(v):
        return [sum(p*v[t] for t, p in row.items()) for row in P]

    sigma = [1]*256 + [-1]*256
    v = sigma
    for m in (1, 2, 3):
        v = step(v)
        v2 = v
        for _ in range(m):
            v2 = step(v2)
        product2 = sum(a*x*x for a, x in zip(w, v))/B
        endpoint = sum(a*s*y for a, s, y in zip(w, sigma, v2))/B
        assert product2 == endpoint >= limit
        mean = sum(a*score(x, 8) for a, x in zip(w, v))/B
        many = sum(a*folded(x, 3) for a, x in zip(w, v))/B
        assert product2 >= many >= last-1e-10
        assert mean >= last-1e-10
        print(f'  m={m}  T=8  positive={mean:.9f}  pair={float(product2):.9f}'
              f'  folded={float(many):.9f}')


def visits(ws, B):
    # Check occupancy, including truncation, for a label-only heat bath.
    actual = cap = truncated = F()
    pmin = min(F(u[0], sum(u)) for u in zip(*ws))
    for s, u in enumerate(zip(*ws)):
        p = F(u[0], sum(u))
        cost = [F((s + 3*i) % 5, 4) for i in range(1, 4)]
        conditional = sum(F(v, u[0])*f for v, f in zip(u[1:], cost))
        survive = (1-p)**5
        mass = F(u[0], B)
        actual += mass*conditional
        truncated += mass*conditional*(1-survive)
        cap += mass*survive/pmin
    assert truncated < actual < truncated+cap
    assert cap <= (1-pmin)**5 / pmin
    print('  capped Kac lower / true / upper',
          *(f'{float(z):.5f}' for z in (truncated, actual, truncated+cap)))


def ordinary_paths(ws, A, N, S, B, C):
    """Two ordinary one-step paths. Both start at the same unmodified B root."""
    wb, w0, w1, w2 = ws
    b = 2
    ratios = [[F(u, v) for u, v in zip(w, wb)] for w in ws[1:]]
    ratios.append([F(b*b)]*256)

    def transitions(s, free):
        # One Haar-bit proposal, including a stay on equal proposal/rejection.
        h = 2*len(free)
        stay = F(1)
        for k in free:
            t = s ^ (1 << k)
            p = F(min(wb[s], wb[t]), h*wb[s])
            stay -= p
            yield t, p
        yield s, stay

    seam, direct_cost = F(), F()
    skew = pair_cost = no_wall = no_1 = 0.
    scalar = F()
    for s in range(256):
        mass = F(wb[s], B)
        no_1 += float(mass)*sqrt(ratios[2][s])
        for fixed, free in [(False, range(8)), (True, (1, 3, 5, 7))]:
            for t, p in transitions(s, free):
                prob = mass*p
                m = [(r[s] + r[t])/2 for r in ratios]
                pairs = ((2, 3),) if fixed else ((0, 1), (1, 2))
                for i, j in pairs:
                    ai = (m[j]/(m[i]+m[j]) if fixed else min(1, m[j]/m[i]))
                    aj = (m[i]/(m[i]+m[j]) if fixed else min(1, m[i]/m[j]))
                    for v, z in product((s, t), repeat=2):
                        fwd = ratios[i][v]*ai*ratios[j][z]/(4*m[j])
                        rev = ratios[j][z]*aj*ratios[i][v]/(4*m[i])
                        assert fwd == rev
                    if fixed:
                        h = (sqrt(m[i])-b)**2
                        close(h, float(m[i]+m[j])*(1-2*sqrt(ai*aj)))
                        frac = (m[i]-m[j])**2/(m[i]+m[j])
                        assert h - 1e-11 <= frac <= 2*h + 1e-11
                    else:
                        assert m[i]*(1-ai) == max(F(), m[i]-m[j])
                if fixed:
                    assert s & 0x55 == t & 0x55
                    skew += float(prob)*sqrt(m[2])
                    scalar += prob*m[2]
                    pair_cost += float(prob)*(sqrt(m[2])-b)**2
                else:
                    seam += prob*(max(F(), m[0]-m[1])+max(F(), m[1]-m[2]))
                    direct_cost += prob*max(F(), m[0]-m[2])
                    no_wall += float(prob)*sqrt(m[2])
    assert scalar == F(A*S, B)
    assert seam >= direct_cost >= F(A*(A-S), B)
    assert no_1 <= skew <= sqrt(A)*C/B
    X = A*A/B
    D = X*(1-C/sqrt(A*B))
    target = X + b*b - 2*b*sqrt(A)*C/B
    assert float(direct_cost)+pair_cost >= target >= D
    assert X - sqrt(X)*skew >= D
    assert X - sqrt(X)*sqrt(scalar) < D
    invalid = sum(max(u-v, 0)+max(v-z, 0) for u, v, z in zip(w0,w1,w2))/(2*B)
    assert invalid < D
    print(f'  ordinary l=s=2  F={float(seam)+pair_cost:.9f}'
          f'  merged={float(direct_cost)+pair_cost:.9f}  J={target:.9f}'
          f'  O3={X-sqrt(X)*skew:.9f}  invalid b={invalid:.9f}')


def exact_spins():
    A, N, S, B, C = ordinary(1)
    ordinary(2)
    ws = []
    for kind, target in zip(('*', 0, 1, 2), (B, A*A, A*N, A*S)):
        graph = layout(1, kind)
        w = [weight(s, graph) for s in range(256)]
        assert sum(w) == target
        ws.append(w)
    wb, w0, w1, w2 = ws
    seams(w0, w1, B)
    one, two = seams(w1, w2, B)
    assert one == two > 0 and N == S
    # A path of three observations can straddle the threshold.
    assert any(w2[s] < w1[s] and w2[s ^ (1 << i) ^ (1 << j)] > w1[s ^ (1 << i) ^ (1 << j)]
               for s in range(256) for i, j in combinations(range(8), 2))
    pair(w2, wb, A, N, S, B, C)
    ordinary_paths(ws, A, N, S, B, C)
    visits(ws, B)


def qmul(a, b):
    # 1, i, j, k and their negatives as unit quaternions in SU(2).
    i, j = a & 3, b & 3
    neg = i != 0 and j != 0 and (j - i) % 3 != 1
    return a ^ b ^ (4 if neg else 0)


def su2_slots(k):
    """Actual four-dimensional Wilson plaquette bookkeeping at beta=log(2).
    These deterministic SU(2) matrices are configurations, not integration rules.
    """
    q = [[qmul(i, j) for j in range(8)] for i in range(8)]
    inv = [a ^ (4 if a & 3 else 0) for a in range(8)]
    assert q[1][2] == 3 and q[2][1] == 7
    assert all(q[a][inv[a]] == 0 for a in range(8))
    assert all(q[q[a][b]][c] == q[a][q[b][c]]
               for a, b, c in product(range(8), repeat=3))
    Y, Z = 8*k, 32*k
    area = Y*Z
    n = 8*k*k*area
    links = []
    u = 177
    for _ in range(4*n):
        u = (1664525*u + 1013904223) % 2**32
        links.append(u >> 29)

    def directions(kind):
        graph = layout(k, kind)
        for i, (t, x) in enumerate(graph):
            for y in range(Y):
                for z in range(Z):
                    p = i*area + y*Z + z
                    yield (t*area+y*Z+z, x*area+y*Z+z,
                           p + (Z if y+1 < Y else Z-area),
                           p + (1 if z+1 < Z else 1-Z))

    def slots(neigh):
        for p, row in enumerate(neigh):
            for a, b in combinations(range(4), 2):
                assert neigh[row[a]][b] == neigh[row[b]][a]
                yield 4*p+a, 4*row[a]+b, 4*row[b]+a, 4*p+b

    def power(slot):
        a, b, c, d = (links[j] for j in slot)
        prod = q[q[a][b]][inv[q[d][c]]]
        return 0 if prod == 0 else 2 if prod == 4 else 1

    base = list(slots(list(directions('*'))))
    values = list(map(power, base))
    assert len(base) == 6*n
    # For each ordered prefix, count plaquettes meeting both free sides.
    for pinned in (False, True):
        rank = {}
        for z in range(Z):
            for p in range(z, n, Z):
                for axis in range(4):
                    if pinned and (p//area) % (4*k) in (0, 2*k) and axis != 1:
                        continue
                    rank[4*p+axis] = len(rank)
        change = [0]*(len(rank)+1)
        for slot in base:
            ids = [rank[j] for j in slot if j in rank]
            if ids:
                change[min(ids)+1] += 1
                change[max(ids)+1] -= 1
        peak = current = 0
        for jump in change:
            current += jump
            peak = max(peak, current)
        assert current == 0 and 0 < peak <= 18*n//Z
        print(f'  free-edges={len(rank)}  peak crossing slots={peak}/{18*n//Z}')
    # The complete tangential x-cut edge coordinates agree before any update.
    for kind in (0, 1, 2):
        neigh = list(directions(kind))
        changed = delta = full = 0
        local = []
        for ix, (s, old) in enumerate(zip(slots(neigh), base, strict=True)):
            cur = power(s)
            full += cur
            if s != old:
                changed += 1
                delta += cur - values[ix]
            if 0 in s:
                local.append(s)
        assert delta == full - sum(values) and abs(delta) <= 2*changed
        assert 0 < changed <= 6*n//k
        before = sum(map(power, local))
        links[0] ^= 1
        update = sum(map(power, local)) - before
        links[0] ^= 1
        assert len(local) == 6 and abs(update) <= 12
        print(f'  SU(2) k={k}  label={kind}  changed={changed}/{6*n}'
              f'  log2(weight ratio)={-delta}  one-edge step={-update}')


def main():
    exact_spins()
    su2_slots(2)
    folder = Path(__file__).resolve().parent
    doc = '\n'.join((folder/name).read_text(encoding='utf-8')
                    for name in ['Ordinary.md', 'Twisted.md'])
    refs = re.findall(r'\]\(([^)]+\.md)\)', doc)
    assert len(refs) >= 4 and all((folder/path).is_file() for path in refs)
    assert doc.count(r'\[') == doc.count(r'\]')
    print('OK')


if __name__ == '__main__':
    main()
