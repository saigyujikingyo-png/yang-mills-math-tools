"""Stage 341 single-anchor limits and Ward windows, using exact rational arithmetic."""

import argparse
from collections import defaultdict
from fractions import Fraction as F
from math import comb


ANCHORS = {24: F(9128456, 649780325), 48: F(3781651, 169176876)}


def thermal(k, x, length):
    if length is None:
        return x**k
    return (x**k + x**(length-k)) / (1 + x**length)


def bracket(a, s, length):
    if not 0 < a < 1 or s < 2 or (length is not None and length < 4*s-1):
        raise ValueError("require 0<a<1, s>=2 and L>=4s-1")
    # The lower root is at most 4*a**s. Starting there also resolves small tails.
    lo, hi = F(0), min(a, 4*a**s)
    for _ in range(110):
        mid = (lo + hi)/2
        if mid <= 4*(a-mid)**s:
            lo = mid
        else:
            hi = mid
    u = thermal(s, a, length)
    v = thermal(2*s, a, length)
    upper = 4*u*u / ((1+u)*(u+v))
    assert thermal(1, a, length) >= a and lo <= upper
    return lo, upper


def hat(x, r):
    return max(F(0), 1-(1-x)/r)


def budget(p, j, harmonic=False):
    bound = F(j+1, 2**p * (j+2))
    if harmonic:
        partial = sum(F(1,k) for k in range(1,j+2))
        bound *= partial/(partial+F(1,j+2))
    return bound


def leakage(r, degree):
    # Uniform error, attained at the knot 1-r of the convex piecewise linear hat.
    q = 1-r
    k = int(degree*q)
    return q * comb(degree-1, k) * q**k * r**(degree-1-k)


def window(j, degree, p, harmonic=False):
    if j < 0 or degree < 1 or p < 1:
        raise ValueError("require j>=0, degree>=1 and p>=1")
    r = F(1, 2**(j+1))
    d = budget(p, j, harmonic)
    nodes = [hat(F(k, degree), r/2) - d*hat(F(k, degree), r)
             for k in range(degree+1)]
    return nodes, r, d


def bernstein_value(nodes, x):
    n = len(nodes)-1
    return sum(w*comb(n,k)*x**k*(1-x)**(n-k)
               for k,w in enumerate(nodes) if w)


def power_row(nodes):
    """Binomial finite differences are the coefficients on time translates X^i."""
    n = len(nodes)-1
    work = list(nodes)
    row = {}
    for i in range(n+1):
        if work[0]:
            row[i] = comb(n, i)*work[0]
        work = [b-a for a,b in zip(work, work[1:])]
    return row


def raw_row(moments, order, b, t0, h):
    # The fixed source contributes X^b (1-X^b)^(2*order), in base lattice units.
    row = defaultdict(F)
    for k, coeff in moments.items():
        for i in range(2*order+1):
            row[t0+k*h+(1+i)*b] += coeff*(-1)**i*comb(2*order, i)
    return {t: w for t,w in sorted(row.items()) if w}


def gapless_hat(j, p, terms=32):
    # Tail masses G_k=2^(-p*k)/(k+1)^2 at the dyadic nodes u_k=2^(-k-1).
    # F_j=sum_{i>=1} 2^(-i)G_{j+i}; G decreases.
    def tail(k):
        return F(1, 2**(p*k)*(k+1)**2)
    low = sum(F(1, 2**i)*tail(j+i) for i in range(1, terms+1))
    return low, low + F(1, 2**terms)*tail(j+terms+1)


def show_anchors():
    for period, a in ANCHORS.items():
        for s in (2,4):
            lo, up = bracket(a, s, period-6)
            print(f"N={period:2d} s={s}  lower={float(lo):.12g}  "
                  f"witness={float(up):.12g}  headroom_percent={float(100*(up/lo-1)):.9g}")


def show_row(j, degree, order, b, t0, h, basis, harmonic):
    if min(order,b,h) < 1 or t0 < 0:
        raise ValueError("positive order, buffer, step and nonnegative reference time required")
    nodes, r, d = window(j, degree, 2*order+3,harmonic)
    print(f"r={r} d={d}  raw-polynomial minus true-row in "
          f"[-{d*leakage(r,degree)}, {leakage(r/2,degree)}] times source norm squared")
    if basis == "bernstein":
        coeffs = {k:w for k,w in enumerate(nodes) if w}
    elif basis == "moments":
        coeffs = power_row(nodes)
    else:
        coeffs = raw_row(power_row(nodes), order, b, t0, h)
    print(" ".join(f"{k}={v}" for k,v in coeffs.items()) or "zero")
    if basis == "raw" and coeffs and coeffs[min(coeffs)] < 0:
        print(f"paired heat kernel takes both signs for every period N>{min(coeffs)+max(coeffs)}")


def checks():
    for N,a in ANCHORS.items():
        lower,upper = bracket(a, 4, N-6)
        allowed = F(443,10000000) if N == 24 else F(1782,10000000)
        assert 0 < upper/lower-1 < allowed
    for s in (4,8,16,32):
        a, top = F(1,4), F(3,4)
        lo, up = bracket(a, s, None)
        assert 4*a**s*(1-4*s*a**(s-1)) <= lo + 4*a**s/F(2**110)
        rel = (a/top)**s
        weight = rel/(1+rel)
        moment = lambda k: (1-weight)*a**k + weight*top**k
        assert moment(1) >= a and moment(s)**2/moment(2*s) <= 4*rel/(1+rel)**2
    checked = 0
    for j in range(4):
        for degree in (2,5,12,32):
            vals, r, d = window(j,degree,5)
            mono = power_row(vals)
            knots = [1-r, 1-r/2]
            for radius in (r,r/2):
                single = [hat(F(k,degree),radius) for k in range(degree+1)]
                assert bernstein_value(single,1-radius) == leakage(radius,degree)
            for x in knots + [F(k,20) for k in range(21)]:
                bval = bernstein_value(vals,x)
                target = hat(x,r/2)-d*hat(x,r)
                assert -d*leakage(r,degree) <= bval-target <= leakage(r/2,degree)
                assert bval == sum(v*x**k for k,v in mono.items())
                for order,buffer,t0,step in ((1,1,1,1),(2,2,1,3)):
                    raw = raw_row(mono,order,buffer,t0,step)
                    expected = x**(t0+buffer)*(1-x**buffer)**(2*order)
                    assert sum(v*x**k for k,v in raw.items()) == expected*bernstein_value(vals,x**step)
                checked += 1
    nodes,r,d = window(0,2,5)
    x = F(5,8)
    print(f"one atom: degree-2 row={bernstein_value(nodes,x)}, true row={hat(x,r/2)-d*hat(x,r)}")
    assert bernstein_value(nodes,x) == F(1575,4096) and hat(x,r/2)-d*hat(x,r) == -F(1,256)
    for j in (0,2,4,8,16,32):
        lo, hi = gapless_hat(j,5)
        lower_next, upper_next = gapless_hat(j+1,5)
        critical = budget(5,j)
        assert upper_next < critical*lo
        assert lower_next > critical*F(j+1,j+2)*hi
        print(f"gapless j={j:2d}  F_next/F={float(lower_next/hi):.10g}  critical={float(critical):.10g}")
    for j in range(7):
        degree = 2**(j+2)
        for harmonic in (False,True):
            nodes,_,d = window(j,degree,5,harmonic)
            coeff = degree*d/2
            assert power_row(nodes) == {degree-1:-coeff, degree:1-d+coeff}
    assert budget(5,0,True) == F(1,96)
    print(f"{checked} exact basis/endpoint/row checks passed")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="action", required=True)
    commands.add_parser("anchors")
    commands.add_parser("check")
    row = commands.add_parser("window-row")
    row.add_argument("j", type=int)
    row.add_argument("degree", type=int)
    row.add_argument("--order", type=int, default=1)
    row.add_argument("--buffer", type=int, default=1)
    row.add_argument("--reference", type=int, default=1)
    row.add_argument("--step", type=int, default=1)
    row.add_argument("--basis", choices=["bernstein","moments","raw"], default="raw")
    row.add_argument("--harmonic", action="store_true", help="apply the harmonic-loss Ward criterion")
    args = parser.parse_args()
    if args.action == "anchors":
        show_anchors()
    elif args.action == "check":
        checks()
    else:
        show_row(args.j,args.degree,args.order,args.buffer,args.reference,args.step,args.basis,args.harmonic)
