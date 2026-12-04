"""Finite rational tests of the spatial reflection, old-plane cost and time-arm product."""
from fractions import Fraction as F
from itertools import product
from math import prod

import numpy as np

from orthogonal import enclosed


def circle():
    count = 0
    for r in (F(0),F(1,5),F(1,2),F(7,8)):
        states = list(product((-1,1), repeat=6))
        p = {s:prod((1+r*s[i]*s[(i+1)%6])/2 for i in range(6))/(1+r**6) for s in states}
        assert sum(p.values())==1
        def dot(a,b):
            return sum(w*a[s]*b[s] for s,w in p.items())
        def given(a,indices):
            sums, weights = {}, {}
            for s,w in p.items():
                key=tuple(s[i] for i in indices)
                sums[key]=sums.get(key,0)+w*a[s]
                weights[key]=weights.get(key,0)+w
            return {s:sums[tuple(s[i] for i in indices)]/weights[tuple(s[i] for i in indices)] for s in p}
        f={s:sum(s) for s in p}
        h={s:s[0] for s in p}
        oldf=given(f,(0,))
        far={s:s[1] for s in p}
        # Translation gives identical full contacts but different conditional innovations.
        assert dot(f,h)==dot(f,far) and dot(f,h)==dot(oldf,h)
        assert dot(f,far)>dot(oldf,given(far,(0,)))
        for u,v,w in product((-1,0,1), repeat=3):
            def trial(s):
                return u*s[1]+v*s[2]+w*s[1]*s[2]-F(1,16)*s[0]
            d={s:trial(s) for s in p}
            reflect={s:trial(tuple(s[-i%6] for i in range(6))) for s in p}
            walls, old=given(d,(0,3)),given(d,(0,))
            b, g, k, hcontact=dot(d,reflect),dot(h,h),dot(h,d),dot(f,h)
            assert b==dot(walls,walls)>=dot(old,old)
            a=dot(f,f)
            u0=dot(oldf,old)
            assert (g*u0-hcontact*k)**2<=(g*a-hcontact*hcontact)*(g*b-k*k)
            count+=1
    # A single-wall two-atom old projection can saturate the common-direction correction.
    for x,y in product((F(-2),F(-1,3),F(0),F(4,5)),repeat=2):
        h,k,g=(.5,.5),(-.25,-.25),(1.,1.)
        a=float(F(1,4)+x*x); b=float(F(1,16)+y*y)
        box=enclosed(h,k,g,(1.,1.),a,b,0)
        actual=float(F(-1,8)+x*y)
        assert box["valid"] and box["old_residual_product_interval"][0]-1e-14<=actual<=box["old_residual_product_interval"][1]+1e-14
        count+=1
    return count


def temporal():
    # Compute the signed long-circle ratios by spectral pairs, including the reverse arc.
    c=(F(1,256),F(-44,256),F(1))
    for r in (F(0), F(1,7), F(3,5), F(9,10)):
        for N in (8,12,18):
            eigen=(F(1),r)
            op=((F(0),F(4,5)),(F(4,5),F(-1,7)))
            raw=sum(c[j-1]*c[k-1]*sum(eigen[a]**(N-j-k)*eigen[b]**(j+k)*op[a][b]**2
                                      for a,b in product(range(2),repeat=2))
                    for j,k in product(range(1,4),repeat=2))
            half=sum(op[a][b]**2*eigen[a]**(N-6)*
                     sum(v*eigen[a]**(2-j)*eigen[b]**(j+1) for j,v in enumerate(c))**2
                     for a,b in product(range(2),repeat=2))
            assert raw==half and raw>=op[0][1]**2*sum(v*r**j for j,v in enumerate(c,1))**2
    # Gauge checkerboard pairs: at equal longitudinal coordinates choose only one edge.
    edges=range(6)
    for signs in product((0,1),repeat=6):
        chosen={(i,branch) for i,branch in zip(edges,signs)}
        assert len(chosen)==6 and not any((i,0) in chosen and (i,1) in chosen for i in edges)
    # This bound applies to the genuine one-link field r <= 6 beta < 14.
    assert prod(F(49,(k+1)**2) for k in range(1,36)) < F(11,10**25)
    return 12,64


def contact_layouts():
    from sympy import Matrix, Rational, diag, trace
    step=Matrix([[3,2,1],[2,3,1],[1,1,4]])/6
    m=diag(-2,1,4)
    count=0
    for p in (step,(step+Matrix.eye(3))/2):
        k=[p**n for n in range(13)]
        for s in (diag(1,3,-1),diag(3,-2,1)):
            for j in (1,2,3):
                ref=trace(m*k[j]*s*k[12-j])/trace(k[12])
                for past,future in ((k[6-(j-1)]*m*k[j-1],k[1]*s*k[5]),
                                    (k[5]*s*k[1],k[j-1]*m*k[6-(j-1)])):
                    result=Rational(0)
                    for a,b in product(range(3),repeat=2):
                        prob=k[6][a,b]*k[6][b,a]/trace(k[12])
                        result+=prob*(past[a,b]/k[6][a,b])*(future[b,a]/k[6][b,a])
                    assert ref==result
                    count+=1
    return count


if __name__ == "__main__":
    print(circle(), temporal(), contact_layouts())
