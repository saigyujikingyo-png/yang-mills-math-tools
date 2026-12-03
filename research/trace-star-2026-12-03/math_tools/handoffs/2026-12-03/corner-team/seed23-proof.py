"""Exact finite checks for seed23-proof.md. Python standard library, no writes."""
from fractions import Fraction as Q
from itertools import product
from math import prod

S = tuple(range(4))
T = 2
LAM = (Q(1, 2), Q(1, 3))
ONE = Q(1)


def chi(x, mask):
    return (-1) ** bin(x & mask).count("1")


def kernel(x, y, power=1):
    return prod((1 + chi(x ^ y, 1 << i) * a**power) / 2
                for i, a in enumerate(LAM))


P = [[kernel(x, y) for y in S] for x in S]
PINV = [[kernel(x, y, -1) for y in S] for x in S]
assert all(sum(P[x][j] * PINV[j][y] for j in S) == int(x == y)
           for x, y in product(S, repeat=2))


def path_weight(t):
    return prod(P[x][y] for x, y in zip(t, t[1:]))


def F(t):
    x, y, z = t
    return 2 + 3 * chi(x, 1) - chi(z, 2) + chi(x, 2) * chi(y, 1) + 5 * int(z > x)


def at_boundary(rev):
    out = [Q(0)] * 4
    for t in product(S, repeat=T+1):
        out[t[0]] += path_weight(t) * F(t[::-1] if rev else t)
    return out


v, w = at_boundary(False), at_boundary(True)
assert v != w


def advance(f, n):
    return [sum(kernel(x, y, n) * f[y] for y in S) for x in S]


def dot(a, b):
    return sum(x*y for x, y in zip(a, b)) / 4


def c(n):
    return dot(v, advance(v, n))


spectrum = {}
for mask in S:
    lam = prod((a for i, a in enumerate(LAM) if mask & (1 << i)), start=ONE)
    spectrum[lam] = dot(v, [chi(x, mask) for x in S])**2
assert min(spectrum.values()) > 0
assert all(c(n) == sum(m*x**n for x, m in spectrum.items()) for n in range(16))

# H stores the time interval [-1,s+1]. At each step integrate x=X_s
# keeping both neighbours fixed and invert only the last electric kernel.
paths = {t: path_weight(t)/4 for t in product(S, repeat=T+3)}
assert sum(paths.values()) == 1
W = {t: Q(F(t[2:][::-1])) for t in paths}
H, differences = W, {}
checks = 0
for s in reversed(range(T+1)):
    B = {}
    for u in product(S, repeat=s+1):
        z = u[-1]
        target = [sum(P[z][x] * P[x][y] * H[u+(x, y)] for x in S) for y in S]
        for x in S:
            B[u+(x,)] = sum(PINV[x][y] * target[y] for y in S) / P[z][x]
        for y in S:
            assert sum(P[z][x]*P[x][y]*(B[u+(x,)]-H[u+(x, y)])
                       for x in S) == 0
            checks += 1
    differences[s] = {t: B[t[:s+2]] - H[t[:s+3]] for t in paths}
    H = B
assert all(H[t[:2]] == W[t] + sum(d[t] for d in differences.values()) for t in paths)


def trace_on(U, time):
    vals = [Q(0)] * 4
    for t, weight in paths.items():
        vals[t[time+1]] += weight * U[t]
    return vals


def pair(a, b):
    return sum(x*y for x, y in zip(a, b))


traces = [(trace_on(U, 0), trace_on(U, 1))
          for U in (W, *(differences[s] for s in range(T+1)))]
responses = 0
for n in (4, 5, 8, 13, 24):
    rho = c(2*n+1)/c(2*n)
    residual = [x-rho*y for x, y in zip(advance(v, 1), v)]
    for q in (v, residual):
        f, g = advance(q, n), advance(q, n+1)
        corr = [pair(a, f)-pair(b, g) for a, b in traces]
        assert corr[0] == 0 and all(x == 0 for x in corr[3:])
        a = n-T-1
        diag = dot(v, advance(q, a)) - dot(v, advance(q, a+2))
        assert sum(corr) == diag
        assert dot(f, f)-dot(g, g) > 0
        if q == v:
            assert diag == c(a)-c(a+2) > 0
            assert pair(traces[0][0], f) == dot(w, g)
        else:
            integ = sum((x-y)*x**(2*n)*y**a *
                        (1-y*y-(y/x)**(n+T+1)*(1-x*x))*mx*my
                        for x, mx in spectrum.items() for y, my in spectrum.items()
                        if x > y)
            assert -c(2*n)*diag == integ > 0
        responses += 1

budget = 0
for i in range(40):
    m, d = 4*6**i, 5*6**i
    budget += m
    assert m + 4*d == 4*6**(i+1)
    assert budget == 4*(6**(i+1)-1)//5
    assert 5*(d-budget) == 6**i+4 and d-budget >= 1

# Independent uniforms x,y and the label (floor(Mx)+floor(My)) mod M.
# Every label leaves x uniform, whereas knowing y fixes the x bin.
for M in (2, 3, 7, 16, 41):
    for code in range(M):
        bins = [(code-j) % M for j in range(M)]
        means = [Q(2*i+1, 2*M) for i in bins]
        seconds = [Q(3*i*i+3*i+1, 3*M*M) for i in bins]
        block = sum(seconds)/M-(sum(means)/M)**2
        single = sum(t-a*a for a, t in zip(means, seconds))/M
        assert block == Q(1, 12) and single == block/(M*M)
print(f"OK  paths={len(paths)}  conditional_identities={checks}  "
      f"responses={responses}  truncation_steps=40  label_cells=69")
