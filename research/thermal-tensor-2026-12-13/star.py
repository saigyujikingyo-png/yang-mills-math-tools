"""Rational checks for the SU(2) fixed-neighbour obstruction."""
from fractions import Fraction as F
from math import factorial as fact


def vratio(t, depth):
    # A(t)=2 I_1(t)/t and A'(t). Both have positive Taylor terms.
    a = F(1)
    A, D = F(0), F(0)
    for j in range(depth):
        A += a
        D += a*t/(2*(j+2))
        a *= t*t/(4*(j+1)*(j+2))
    r = t*t/(4*(depth+1)*(depth+2))
    assert 0 <= r < 1
    tail = a/(1-r)
    return D/(A+tail), (D+tail*t/(2*(depth+2)))/A


def charge(b, r):
    return b*r/32 - F(65,36864)*b*b*(1-2*r/(3*b))


def check():
    # Exact coefficients up to 32, the analytic tail is in WARD.md.
    A = [F(1,4**k*fact(k)*fact(k+1)) for k in range(33)]
    for k, a in enumerate(A):
        c = sum(A[l]*A[k-l] for l in range(k+1))/4**k
        e = a-c
        if k:
            e -= A[k-1]/16
        if k>1:
            e += F(13,3072)*A[k-2]
        assert (k <= 2 and e == 0) or (k>2 and e>0)
    # monotonicity on [0,b] only needs b^2 < 96/13.
    rows=[]
    for t,raw_min,upper in [('2',49876428, (634,22)), ('2.299188',57283705,(734,25)),
                            ('2.510363',62325958,(713,27))]:
        b=F(t)
        assert 13*b*b<96
        lo,hi=vratio(6*b,68)
        assert hi-lo<F(1,10**60)
        d=charge(b,lo)
        c=F(raw_min,10**9)
        assert c<d<charge(b,hi)<c+F(1,10**9)
        cap=F(upper[0],10**upper[1])
        assert (1-c)**864<cap
        # Max number of retained sites before an inverse polynomial test
        # is impossible for m=2^16, using n=1 and exponent 7/4.
        h=0
        while (1-c)**(h+1) >= F(1,2**28):
            h+=1
        rows.append(dict(beta_min=t,c_nano=raw_min, bound_864=str(cap),
                         max_intact_m65536=h))
    return dict(coefficients=33,root_terms=68,rows=rows)


if __name__=='__main__':
    import json
    print(json.dumps(check(),indent=2))
