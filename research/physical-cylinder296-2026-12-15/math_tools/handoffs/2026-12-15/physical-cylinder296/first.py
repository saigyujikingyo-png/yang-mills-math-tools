"""Deterministic finite checks for Cylinder296. Python standard library only."""
from collections import Counter
from functools import lru_cache
from itertools import product
from math import fsum, log, prod, sqrt


def matrix_multiply(a, b):
    return [[sum(x*y for x, y in zip(row, col))
             for col in zip(*b)] for row in a]


def matrix_power(a, n):
    q = len(a)
    out = [[int(i == j) for j in range(q)] for i in range(q)]
    for _ in range(n):
        out = matrix_multiply(out, a)
    return out


def mark_check():
    # U=(21 I+ones)/24, symmetric colors (x+y)/2 modulo 3.
    # Common denominator for each open path is 3*24**10.
    q, ell = 3, 8
    grid = range(q)
    u = [[1+21*(i == j) for j in grid] for i in grid]
    color = [[2*(i+j) % q for j in grid] for i in grid]
    counts = Counter()
    paths = 0
    for x in product(grid, repeat=ell+3):
        paths += 1
        i = color[x[1]][x[2]]
        if color[x[0]][x[1]] == i or color[x[-2]][x[-1]] == i:
            continue
        if any(color[a][b] != i for a, b in zip(x[1:-2], x[2:-1])):
            continue
        counts[i, x[0], x[-1]] += prod(u[a][b] for a, b in zip(x, x[1:]))
    error = 0
    for i in grid:
        keep = [[u[x][y]*(color[x][y] == i) for y in grid] for x in grid]
        diff = [[u[x][y]-keep[x][y] for y in grid] for x in grid]
        full = matrix_multiply(diff, matrix_multiply(matrix_power(keep, ell), diff))
        for x, y in product(grid, repeat=2):
            assert counts[i, x, y] == full[x][y]
            lead = 22**ell*diff[x][i]*diff[y][i]
            assert lead <= full[x][y]
            error += full[x][y]-lead
    tv_bound = error/(q*24**(ell+2))
    assert tv_bound <= q*(sqrt(2)/24)**ell
    print(f"CY3-4  {paths} open paths, exact endpoint table, L1 error {tv_bound:.4g}")


def local_check():
    # An arbitrary positive cyclic law on six pairs of bits conditioned on
    # an external bit Z. DLR is only used at the two time separators.
    n = 6
    z = 1 << (2*n)
    u = [(1 << i) for i in range(n)]
    v = [(1 << (i+n)) for i in range(n)]
    states = range(2*z)
    weights = []
    for x in states:
        t = [bool(x & bit) for bit in u]
        s = [bool(x & bit) for bit in v]
        w = 1 + int(bool(x & z))
        for j in range(n):
            w *= (1+(t[j] == s[j])*(2+int(bool(x & z))))
            w *= (1+2*(t[j] == t[j-1])) * (1+(s[j] == s[j-1]))
            w *= (1+(s[j] == t[j-1]))
        weights.append(w)

    @lru_cache(maxsize=None)
    def marginal(mask):
        out = Counter()
        for x in states:
            out[x & mask] += weights[x]
        return out

    def table(a, h):
        top, bottom = marginal(a | h), marginal(h)
        return [(top[x & (a | h)], bottom[x & h]) for x in states]

    def information(a, b, h):
        j, m = table(a, h | b), table(a, h)
        return [log((p*t)/(q*r)) for (p, q), (r, t) in zip(j, m)]

    full_u, full_v = sum(u), sum(v)
    whole = information(full_u, full_v, z)
    chain = [0.0]*len(states)
    local_bound = 0
    for j in range(n):
        def face(k):
            return u[k % n] | v[k % n]
        previous = sum(u[:j])
        interior = face(j-1) | face(j) | face(j+1)
        ends = face(j-2) | face(j+2)
        a = u[j]
        h = z | (previous & interior)
        b = ends | (full_v & interior)
        c = previous & ~h
        joint = table(a, z | previous | full_v | ends)
        reduced = table(a, h | b)
        assert all(p*t == q*r for (p, q), (r, t) in zip(joint, reduced))
        direct = information(a, full_v, h | c)
        one = information(a, b, h)
        two = information(a, c, h)
        three = information(a, ends, h | c | full_v)
        local_bound += fsum(w*min(0.7, max(0, d)) for w, d in zip(weights, one))
        for x in states:
            chain[x] += direct[x]
            assert abs(direct[x]-one[x]+two[x]+three[x]) < 3e-14
    assert max(abs(x-y) for x, y in zip(whole, chain)) < 3e-14
    whole_clip = fsum(w*min(0.7, max(0, d)) for w, d in zip(weights, whole))
    assert whole_clip <= local_bound + 2*n*sum(weights)
    print(f"CY12   {n*len(states)} conditional rows, integer separator and log chain pass")


def shared_reading(q, lam):
    # Each of two masked groups sees a uniform q-symbol.
    # After the given pads are removed the symbols share their value with
    # probability lam, and are otherwise independent. One group can carry
    # a second independent digit without changing the score.
    p = lam+(1-lam)/q
    delta = log(q*p)
    mutual = p*delta + (1-p)*log(1-lam)
    score = p*(1-(2-p)/q)*delta
    if q <= 8:
        mass = {(x, y): (p if x == y else (1-lam)/q)/q
                for x, y in product(range(q), repeat=2)}
        summed = []
        for (x, y), a in mass.items():
            for (xx, yy), b in mass.items():
                d = log(a*q*q)
                cross = log(a*b/(mass[x, yy]*mass[xx, y]))
                summed.append(a*b*max(0, min(2*log(q), d, cross)))
        assert abs(fsum(summed)-score) < 1e-13
    assert abs(mutual-lam*log(q)) <= log(2)+1e-12
    assert abs(mutual-score) <= 3
    return score


def score_check():
    for q in (2, 3, 4, 5, 7, 8, 2**20, 2**60, 2**200):
        f = [0.75, 0.25]
        first, second = [shared_reading(q, (1+t)/2) for t in f]
        recovered = 2*(first-second)/(f[0]-f[1])
        assert abs(recovered - log(q)) < 2
        if q >= 2**20:
            print(f"CY21   {q.bit_length()-1:3d} bits shared digit, difference {recovered:.5f}, "
                  f"target {log(q):.5f} nats")
    for q in (2, 3, 5, 7):
        shared = Counter()
        for a, b, x, y in product(range(q), repeat=4):
            shared[x, (a+b*x) % q, y, (a+b*y) % q] += 1
        mi = fsum(k*log(k) for k in shared.values())/q**4
        assert abs(mi-log(q)/q) < 1e-12
    print("CY21   direct exchange enumeration and two independent evaluation readings pass")


def selection_check():
    # Under the unscreened law slots are independent given their shared caps.
    n = 5
    rows = []
    for bits in product((0, 1), repeat=2*n):
        caps, letters = bits[:n], bits[n:]
        weight = prod(1+2*(letters[i] == (caps[i] ^ caps[i-1])) for i in range(n))
        selected = (sum(letters)+sum(caps)) % 2 == 0
        rows.append((caps, letters, weight, selected))
    total = sum(r[2] for r in rows)
    chosen = sum(r[2] for r in rows if r[3])

    def entropy(key):
        counts = Counter()
        for caps, letters, w, sel in rows:
            if sel:
                counts[key(caps, letters)] += w
        return fsum(w*log(chosen/w) for w in counts.values())/chosen

    joint = entropy(lambda c, y: (c, y))-entropy(lambda c, y: c)
    local = sum(entropy(lambda c, y: (c[i-1], c[i], y[i]))
                - entropy(lambda c, y: (c[i-1], c[i])) for i in range(n))
    assert 0 <= local-joint <= log(total/chosen)+1e-12
    print(f"CY9    {len(rows)} rows, entropy loss {local-joint:.6f}, "
          f"KL budget {log(total/chosen):.6f} nats")



def union_check():
    # Exhaust the truth table after the four common buffers have been absorbed.
    # Each indicator records agreement with a fixed candidate i.
    cases = 0
    for left, right, reach in ((3, 4, 1), (4, 3, 2), (5, 5, 3)):
        size = left+right+1
        center = left
        for line in product((0, 1), repeat=size):
            h_minus = all(line[center-reach:center+1])
            h_plus = all(line[center:center+reach+1])
            complete_left, complete_right = all(line[:center+1]), all(line[center:])
            report = int((h_minus or h_plus) and not complete_left and not complete_right)
            summed = (h_minus + h_plus - all(line[center-reach:center+reach+1])
                      - complete_left - complete_right + all(line))
            assert report == summed
            cases += 1
    for k in (4, 8):
        for m in (4, 8):
            for j in (1, 2, 3):
                positions = {tuple(a+k*b for a, b in zip(axes, cells))
                             for axes in product(range(k), repeat=j)
                             for cells in product(range(m), repeat=j)}
                assert len(positions) == k**j*m**j
                assert len(positions)//k**(j-1) == k*m**j
    print(f"CY24-28   {cases} two-sided guard patterns, 12 translation counts pass")

if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    mark_check()
    selection_check()
    local_check()
    score_check()
    union_check()
