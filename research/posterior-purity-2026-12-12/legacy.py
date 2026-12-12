"""Small, independent implication checks. No RG or production sampling."""
import json
from fractions import Fraction as Q
from sys import argv


def purity(terms):
    return sum(x*x for x in terms)/sum(terms)**2


def checks():
    out = {}
    def put(key, ok, values):
        if not ok:
            raise ArithmeticError(key)
        out[key] = [str(x) for x in values]

    # X and two observed bits, conditioned on a noisy parity.
    c = [[7 if (x ^ i ^ j) == 0 else 1 for i in range(2) for j in range(2)]
         for x in range(2)]
    assert sum(u*u for row in c for u in row) == 200
    for i in range(2):
        for x in range(2):
            assert sum(v*v for j, v in enumerate(c[x]) if j//2 == i) == 50
            assert sum(v*v for j, v in enumerate(c[x]) if j % 2 == i) == 50
    u = sum(Q(sum(v*w for v, w in zip(row, col)), 200)**2 for row in c for col in c)
    loss = 1-Q(sum(map(sum, c)), 40)
    put("block-purity", 0 < 1-u <= 4*loss and loss == Q(1, 5), (u, loss))
    h = Q(sum(a*b for a, b in zip(*c)), 100)
    C = (1-h)/2
    put("spatial-prefix-purity", (1+h*h)/2 == u and (1-C)**2 <= u, (h, C, u))
    put("wall", Q(c[0][0]**2, c[0][0]**2+c[1][0]**2) == Q(49, 50),
        (Q(1, 2), Q(49, 50)))

    v, w = Q(1, 3), Q(1, 2)
    f = lambda x: x*x/(1-2*x*x)
    put("bridge", f(v) == Q(1, 7) and f(w) == w, (v, f(v), f(w)))
    xs = (Q(1), Q(1, 2), Q(1, 4))
    a, b = purity(xs), purity([x*x for x in xs])
    put("finite-spectra", (a, b) == (Q(3, 7), Q(13, 21)), (a, b))
    q = (7,)+(-1,)*7
    put("flux", sum(q) == 0 and 8*q[0]**2 == 7*sum(x*x for x in q),
        (q[0]**2, sum(x*x for x in q)))
    put("neutral-wall", purity([Q(1)]*8) == Q(1, 8) and purity([Q(1)]) == 1,
        (Q(1, 8), 1))
    m = 32
    wk = [Q(1, 2**k) for k in range(1, m+1)]
    z = 1+sum(x*(1+Q(k, k+1)**m) for k, x in enumerate(wk, 1))
    put("limit-counterexample", 1 < z < 3 and all(x/z > x/3 for x in wk),
        (Q(1, 2), Q(m, m+1), Q(1, 3*2**m)))
    for n in range(2, 51):
        x = Q(n-1, n)**n
        assert x >= Q(1, 4) and purity([Q(1)]+[x]*n) <= Q(4, n+4)
    put("mesoscopic", True, (50, Q(4, 54)))
    s = Q(4, 5)
    put("open-block", s*s == Q(16, 25), (0, s*s))
    # c is now the normalized square root of (9,1,1,9)/20.
    c = [[3, 1], [1, 3]]
    u = sum(Q(sum(v*w for v, w in zip(a, b)), 20)**2 for a in c for b in c)
    # Jeffreys divergence = (2/5) log 9 >= (2/5)*2.
    put("opposite-slice-entropy", u == Q(17, 25) and Q(4, 5) > 2*(1-u),
        (u, 2*(1-u), Q(4, 5)))
    put("reflected-seam-purity", Q(400*400, 272*272) == 1/u**2, (400, 272, 1/u**2))
    def cheb(y):
        a, b = 1, y
        for _ in range(32):
            yield b*b
            a, b = b, 2*y*b-a
    lo, hi = list(cheb(Q(1, 3))), list(cheb(Q(7, 5)))
    eps = min((1-x)/(y-x) for x, y in zip(lo[:12], hi[:12]))/2
    values = [(1-eps)*x + eps*y for x, y in zip(lo, hi)]
    n = next(i for i, v in enumerate(values, 1) if v > 1)
    put("phase-test", n > 12 and eps > 0, (eps, n))
    fair = (-1, 1)
    hold = Q(sum(x*x for x in fair), 2)
    fresh = Q(sum(x*y for x in fair for y in fair), 4)
    put("sampling", (hold, fresh) == (1, 0), (hold, fresh))
    n = 40
    z = Q(1, n**4)
    put("short-circle", n**3*z < 1 < n**6*z, (n**3*z, n**6*z))
    d = Q(1, 4)
    a, b = purity([Q(1), d]), purity([Q(1)])
    e = d/(1+d)
    put("spin-cutoff", (1-e)**2*b <= a < b and 1-a <= 2*e, (e, a, b))
    put("swap-boundary", Q(3, 5)**12 < Q(1, 400),
        (1, Q(3, 5)**12))
    x = Q(3, 4)
    y = [x**j+x**(6-j) for j in range(7)]
    forward = Q(3, 2)*y[2]-Q(1, 2)*y[1]-y[3]
    put("thermal-limit", forward < 0 and (1-x)*(x-Q(1, 2)) > 0,
        (forward, (1-x)*(x-Q(1, 2))))
    assert len(out) == 18
    return out


if __name__ == "__main__":
    tests = checks()
    if argv[1:]:
        tests = {k: tests[k] for k in argv[1:]}
    print(json.dumps(tests, sort_keys=True, indent=2))
