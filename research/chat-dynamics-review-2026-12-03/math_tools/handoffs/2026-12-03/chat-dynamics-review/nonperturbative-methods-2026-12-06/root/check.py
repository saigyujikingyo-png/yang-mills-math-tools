"""Exact finite controls for NONLINEAR-CENTER.md; no Wilson sampling."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import json


def qmul(a, b):
    r, x, y, z = a
    s, u, v, w = b
    return (r*s-x*u-y*v-z*w, r*u+x*s+y*w-z*v,
            r*v-x*w+y*s+z*u, r*w+x*v-y*u+z*s)


def qconj(a):
    return (a[0], -a[1], -a[2], -a[3])


def norm2(a):
    return sum(x*x for x in a)


def sub(a, b):
    return tuple(x-y for x, y in zip(a, b))


def stereographic(t):
    ss = norm2(t)
    return ((1-ss)/(1+ss),) + tuple(2*x/(1+ss) for x in t)


def main():
    qs = {stereographic(t) for den in (1, 2)
          for t in product((F(-1, den), F(0), F(1, den)), repeat=3)}
    qs.add((F(-1), F(0), F(0), F(0)))
    qs = sorted(qs)
    for u in qs:
        assert norm2(u) == 1
        sig = 1 if u[0] >= 0 else -1
        assert norm2(sub(u, (sig, 0, 0, 0))) <= 2*norm2(u[1:])
    transports = [(F(1), F(0), F(0), F(0)),
                  (F(3, 5), F(4, 5), F(0), F(0)),
                  (F(5, 13), F(0), F(12, 13), F(0))]
    edges = 0
    for u, v, a in product(qs, qs, transports):
        av = qmul(qmul(a, v), qconj(a))
        residual = norm2(sub(u, av))
        assert residual == (u[0]-v[0])**2+norm2(sub(u[1:], av[1:]))
        if (u[0] >= 0) != (v[0] >= 0):
            assert 1 <= residual/2+(norm2(u[1:])+norm2(v[1:]))/2
        edges += 1
    smoothing = 0
    for m, i in product((1, 2, 4, 8, 32, 128), range(101)):
        x = F(i, 100)
        assert x**(2*m)*(1-x) <= F(1, 2*m+1)
        smoothing += 1
    budgets = 0
    for i, j in product(range(33), repeat=2):
        delta, eps = F(i, 32*16), F(j, 32*8)
        # Analytic inequality tanh(eps/2)<=eps/2 is used in the proof.
        upper = delta+(1-delta)*eps/2
        assert upper <= F(31, 256) < F(1, 8)
        budgets += 1
    output = {
        "unit_quaternions": len(qs), "edge_controls": edges,
        "spectral_smoothing_controls": smoothing,
        "two_law_budget_controls": budgets,
        "scope": "Exact finite algebra only; continuous and physical claims use the written proof."
    }
    print(json.dumps(output, sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
