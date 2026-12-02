"""Compile the centered shear compression test into three-copy Wilson time moments."""

import argparse
from collections import defaultdict
from fractions import Fraction as F
from itertools import product


def compression_row(q, coeffs):
    """E[(q-X)(f(X)-f(Y))(f(X)-f(Z))], identical independent copies."""
    row = defaultdict(F)
    for i,a in enumerate(coeffs):
        for j,b in enumerate(coeffs):
            for shift, weight in ((0,q),(1,-1)):
                for exps,sgn in (((i+j+shift,0,0),1), ((i+shift,0,j),-1),
                                 ((j+shift,i,0),-1), ((shift,i,j),1)):
                    row[tuple(sorted(exps))] += sgn*weight*a*b
    return {k:v for k,v in sorted(row.items()) if v}


def raw_wilson(row, stride, buffer, difference):
    raw = defaultdict(F)
    for times, weight in row.items():
        for additions in product(range(3),repeat=3):
            indices = tuple(sorted(buffer+t*stride+i*difference for t,i in zip(times,additions)))
            raw[indices] += weight*(-2)**additions.count(1)
    return {k:v for k,v in sorted(raw.items()) if v}


def audit():
    count = 0
    for x,y in ((F(1,5),F(3,4)),(F(1,2),F(4,5)),(F(1,32),F(5,9))):
        for w in (F(1,7),F(1,3),F(3,5)):
            c = [w*x**n+(1-w)*y**n for n in range(20)]
            q = (1-w)*x+w*y
            first = [F(0),c[1]]+[(c[2]-c[1]**2)*q**j for j in range(18)]
            for n in range(1,len(c)):
                assert c[n] == sum(first[i]*c[n-i] for i in range(1,n+1))
            sigma = 1/(w/(1-x)+(1-w)/(1-y))
            assert (1-x)*(1-y) == sigma*(1-q)
            for qp in (q-F(1,100), q, q+F(1,100)):
                for coeffs in ((0,1),(2,1,-3),(0,1,-2,1)):
                    row = compression_row(qp,coeffs)
                    result = sum(k*c[a]*c[b]*c[d] for (a,b,d),k in row.items())
                    f = lambda z:sum(k*z**j for j,k in enumerate(coeffs))
                    assert result == (qp-q)*w*(1-w)*(f(x)-f(y))**2
                    raw = raw_wilson(row,2,1,3)
                    m = lambda n:w*x**n+(1-w)*y**n
                    s = lambda n:m(2*n+1)-2*m(2*n+4)+m(2*n+7)
                    assert sum(k*m(a)*m(b)*m(d) for (a,b,d),k in raw.items()) == sum(
                        k*s(a)*s(b)*s(d) for (a,b,d),k in row.items())
                    count += 1
    print(count,"exact compression and raw-row comparisons; 171 renewal identities")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--q",type=F)
    parser.add_argument("--poly",nargs="+",type=F,default=(0,1))
    parser.add_argument("--raw",action="store_true")
    parser.add_argument("--stride",type=int,default=1)
    parser.add_argument("--buffer",type=int,default=1)
    parser.add_argument("--difference",type=int,default=1)
    args = parser.parse_args()
    if args.q is None:
        audit()
    else:
        if not 0 <= args.q < 1 or min(args.stride,args.difference) < 1 or args.buffer < 0:
            parser.error("need 0 <= q < 1, positive stride/difference and nonnegative buffer")
        row = compression_row(args.q,args.poly)
        if args.raw:
            row = raw_wilson(row,args.stride,args.buffer,args.difference)
        for times,weight in row.items():
            print(*times,weight)
