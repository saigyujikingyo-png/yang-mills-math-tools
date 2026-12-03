"""Signed, separated, same-source rows. Standard library only."""
from fractions import Fraction as F
from functools import lru_cache
from math import comb
import argparse
import json


def conv(a, b):
    c = [0]*(len(a)+len(b)-1)
    for i, u in enumerate(a):
        for j, v in enumerate(b):
            c[i+j] += u*v
    return c


def value(a, x):
    y = 0
    for c in reversed(a):
        y = y*x+c
    return y


@lru_cache(None)
def coeff(m):
    """T_m(1+2x), in ascending powers."""
    if m < 0:
        raise ValueError("negative degree")
    return tuple(1 if j == 0 else 4**j*m*comb(m+j, 2*j)//(m+j)
                 for j in range(m+1))


def space(m):
    c = coeff(m)
    D = sum(c)
    return [F((-1)**k*sum(c[k:]), D) for k in range(m+1)]


def gamma(m, M=None):
    if M is None or (M == 3 and 0 < m < M):
        return F(1, sum(coeff(m)))
    if not 0 < m < M:
        raise ValueError("need 0 < m < M for a circle with 2M cells")
    N = 2*M-1
    s = F(m, N)
    return (3+(1-s)**(N-m)*(1+s)**(N+m))/(2*sum(coeff(m)))


def ceil_q(r):
    d, b = 4**r, 8**r
    den = 5*d**3
    lo, hi = 0, den
    rhs = den**b
    while hi-lo > 1:
        mid = (lo+hi)//2
        if 5*mid**b >= rhs:
            hi = mid
        else:
            lo = mid
    return F(hi, den)


def family(r):
    if not isinstance(r, int) or r < 0:
        raise ValueError("choose a nonnegative integer level")
    d, p, q = 4**r, F(1, 8**r), ceil_q(r)
    R = [(-1)**(d+j)*a/q**j for j, a in enumerate(coeff(d))]
    return p, q, conv([1, -1], R), 3*d


def row(P, q, p, t, m, M=None):
    if not 0 < q < 1 or p <= 0 or t <= F(1, 2) or m < 1:
        raise ValueError("invalid scale, offset, threshold or degree")
    c = conv(conv(P, P), [1, -1/F(q)])
    w = space(m)
    grams = [-(1 if j == 0 else 2)*sum(x*y for x, y in zip(P, P[j:]))
             for j in range(len(P))]
    return dict(time=[(t+j*p, a) for j, a in enumerate(c)],
                space=[(k, w[abs(k)]) for k in range(-m, m+1)],
                K_P=[(j*p, v) for j, v in enumerate(grams)],
                K_P_multiplier=2*(1+1/F(q))*gamma(m, M),
                absolute=sum(map(abs, c))*(2*sum(map(abs, w))-1),
                p=p, q=q, P=P, spatial_cells=2*M if M else None)


def flat(a, sign=0):
    """Linear coefficients for L_A + sign * error. Symmetric t in K_P."""
    out = {}
    for t, u in a["time"]:
        for k, v in a["space"]:
            out[t, k] = out.get((t, k), 0)+u*v
    if sign:
        for t, v in a["K_P"]:
            for j in {-t, t}:
                out[j, 1] = out.get((j, 1), 0)+sign*v*a["K_P_multiplier"]/len({-t,t})
    return [(t, k, v) for (t, k), v in sorted(out.items()) if v]


def test():
    rows = []
    for r in range(4):
        p, q, P, m = family(r)
        d = 4**r
        a = row(P, q, p, F(1), m)
        t1 = a["time"][-1][0]
        assert 5*q**(8**r) >= 1 > 5*(q-F(1, 5*d**3))**(8**r)
        assert sum(P) == 0 and t1 == 1+(2*d+3)*p <= 6
        assert sum(x for _, x in a["K_P"]) == 0
        assert sum(abs(x) for x in P) == 2*value(coeff(d), 1/q)
        assert sum(abs(x) for _, x in a["time"]) == (1+1/q)*sum(map(abs,P))**2
        if r <= 2:
            for sign in [-1, 0, 1]:
                assert all(abs(t) > F(1,2) or k != 0 for t,k,c in flat(a,sign))
        rows.append(dict(level=r,d=d,p=p,q=q,m=m,latest=t1,orders=len(a['time']),
                         absolute_lt_power_two=a["absolute"].numerator.bit_length()
                         -a["absolute"].denominator.bit_length()+1))
    return rows


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--level', type=int)
    cli.add_argument('--half-cells', type=int)
    cli.add_argument('--flat', choices=['lower','central','upper'])
    args = cli.parse_args()
    if args.level is None:
        result = test()
    else:
        p,q,P,m = family(args.level)
        result = row(P,q,p,F(1),m,args.half_cells)
        if args.flat:
            result = flat(result, dict(lower=-1,central=0,upper=1)[args.flat])
    print(json.dumps(result, default=str, indent=2))
