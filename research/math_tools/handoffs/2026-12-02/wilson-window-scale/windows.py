"""Rational envelopes and finite rows for dilated compact Ward windows."""

import argparse
from collections import defaultdict
from fractions import Fraction as F
from math import comb


DEFAULT_A = F(1,128)
DEFAULT_C = F(1,7)
BOX_RADIUS = F(2243,2500)


def window(t, x):
    return max(F(0), x-t)/(1-t)


def parameters(a, c, p=5):
    if not 0 < a < c < 1 or p < 1:
        raise ValueError("need 0<a<c<1 and p>=1")
    gamma = (1-a)/(1-c)
    d = gamma**(-p)
    upper2 = 1/(4*c*(1-c))
    upper1 = d/(1-a)
    if upper1 > 2*upper2:
        raise ValueError("two-moment envelope needs a separate thermal correction for this pair")
    return gamma, d, upper2, upper1


def paired(x, k, length):
    if k > length or k < 0:
        raise ValueError("lag outside the paired interval")
    return (x**k + x**(length-k))/(1+x**length)


def row_value(a, c, d, z):
    return window(c,z) - d*window(a,z)


def coefficients(nodes):
    """Newton differences convert normalized Bernstein nodes to powers of z."""
    degree = len(nodes)-1
    work = list(nodes)
    result = {}
    for k in range(degree+1):
        if work[0]:
            result[k] = comb(degree,k)*work[0]
        work = [b-a for a,b in zip(work,work[1:])]
    return result


def ladder(gamma, start, length):
    if gamma <= 1 or start <= 1/(gamma-1) or length < 1:
        raise ValueError("integer start must exceed 1/(gamma-1), and length must be positive")
    nodes = [start]
    for _ in range(1,length):
        nodes.append(int(gamma*nodes[-1]))
    return nodes


def combined_row(a,c,order,degree,start,levels):
    """One aggregate row on a rounded ladder. Input times count physical base units."""
    if degree < 1 or order < 1:
        raise ValueError("positive degree and difference order required")
    gamma,d,_,_ = parameters(a,c,2*order+3)
    times = ladder(gamma,start,levels)
    nodes = [row_value(a,c,d,F(i,degree)) for i in range(degree+1)]
    single = coefficients(nodes)
    combined = defaultdict(F)
    for j,k in enumerate(times):
        for i,weight in single.items():
            combined[i*k] += weight/d**(j+1)
    return times, {k:w for k,w in sorted(combined.items()) if w}


def raw_row(row,order,b,t0,h):
    if min(order,b,h) < 1 or t0 < 0:
        raise ValueError("need positive order, buffer and step, and nonnegative reference")
    out = defaultdict(F)
    for k,c in row.items():
        for i in range(2*order+1):
            out[t0+k*h+(1+i)*b] += c*(-1)**i*comb(2*order,i)
    return {t:w for t,w in sorted(out.items()) if w}


def fixed_box():
    # If t1 >= b, the eight-step purity can be at most P(b^8) for b near 1.
    lower = F(583473,10**6)
    top = BOX_RADIUS
    y = top**8
    assert (1+y*y)/(1+y)**2 < lower
    gamma,_,_,_ = parameters(DEFAULT_A,DEFAULT_C)
    assert top**45 < DEFAULT_A and top**44 > DEFAULT_A and top**179 < DEFAULT_A**4
    geometric_j = 0
    while gamma**geometric_j < F(179,4):
        geometric_j += 1
    times = ladder(gamma,7,40)
    integer_j = next(j for j,k in enumerate(times) if k>=45)
    assert 2*(F(1,3)+F(1,81)) > F(69,100)
    assert 1280*F(69,100) > 6*64*F("2.299188")
    print(f"on the 8-step purity event, t1<{top}; all real k>=179/4 give g_a=g_c=0")
    print(f"real ladder j>={geometric_j}; rounded ladder from 7, j>={integer_j}, k={times[integer_j]}")
    print("deterministic fixed-volume minorization already suffices at k>=2^1283")


def checks():
    a,c=DEFAULT_A,DEFAULT_C
    gamma,d,A,B=parameters(a,c)
    assert gamma==F(889,768)
    # z=v**768 makes the noninteger dilation an exact rational power check.
    for v in (F(0), F(9,10), F(249,250), F(998,999), F(99999,100000), F(1)):
        assert window(a,v**889) >= window(c,v**768)
    approximation_checks = 0
    for theta in (a,c):
        for degree in (1,3,16,41):
            for z in (F(0),a/2,a,c,F(1,2),F(99,100),F(1)):
                approx = sum(window(theta,F(i,degree))*comb(degree,i)*z**i*(1-z)**(degree-i)
                             for i in range(degree+1))
                error = approx-window(theta,z)
                assert error>=0 and degree*(1-theta)**2*error**2 <= z*(1-z)
                approximation_checks+=1
    checks_done=0
    for N in (12,24,48):
        L=N-4
        for k in (1,2,3):
            for i in range(81):
                x=F(i,80)
                z=x**k
                actual=row_value(a,c,d,z)
                upper=A*paired(x,2*k,L)-B*paired(x,k,L)+B*a
                lower=-d*paired(x,k,L)
                assert lower<=actual<=upper
                checks_done+=1
    for degree in (2,4,12):
        times,row=combined_row(a,c,1,degree,7,5)
        converted=raw_row(row,1,1,0,1)
        for x in (F(1,3),F(5,6),F(1)):
            nodes=[row_value(a,c,d,F(i,degree)) for i in range(degree+1)]
            total=F(0)
            for j,k in enumerate(times):
                z=x**k
                bern=sum(w*comb(degree,i)*z**i*(1-z)**(degree-i) for i,w in enumerate(nodes))
                total+=bern/d**(j+1)
            assert sum(w*x**i for i,w in row.items())==total
            assert sum(w*x**i for i,w in converted.items())==x*(1-x)**2*total
    print(f"{checks_done} exact paired bounds and 9 exact aggregate/raw comparisons passed")
    print(f"6 rational dilations and {approximation_checks} weighted Bernstein errors passed")
    fixed_box()


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    sub=parser.add_subparsers(dest="task",required=True)
    sub.add_parser("check")
    sub.add_parser("fixed-box")
    cmd=sub.add_parser("aggregate")
    cmd.add_argument("--outer",type=F,default=DEFAULT_A)
    cmd.add_argument("--inner",type=F,default=DEFAULT_C)
    cmd.add_argument("--degree",type=int,default=4)
    cmd.add_argument("--levels",type=int,default=3)
    cmd.add_argument("--start",type=int,default=7)
    cmd.add_argument("--order",type=int,default=1)
    cmd.add_argument("--buffer",type=int,default=1)
    cmd.add_argument("--reference",type=int,default=0)
    cmd.add_argument("--step",type=int,default=1)
    cmd.add_argument("--raw",action="store_true")
    args=parser.parse_args()
    if args.task=="check":
        checks()
    elif args.task=="fixed-box":
        fixed_box()
    else:
        times,row=combined_row(args.outer,args.inner,args.order,args.degree,args.start,args.levels)
        if args.raw:
            row=raw_row(row,args.order,args.buffer,args.reference,args.step)
        print("ladder",times)
        print(" ".join(f"{k}={v}" for k,v in row.items()) or "zero")
