"""Exact tilted seam geometry, reflected small fields, finite positive heat blocks."""
from fractions import Fraction as F
import itertools
from math import gcd


def geometry():
    n = 0
    for ell in [128,256,384,512]:
        d = ell//2
        a = d//4
        def R(c,z):
            t,x = z
            return c-x,c-t
        def canon(z):
            t,x = z
            return (t%d,(x-d*(t//d))%(2*ell))
        v = d//8-1
        for i,j in itertools.product(range(-v,v+1),repeat=2):
            z = (i,a+j)
            x = R(a,z)
            assert R(d,x)==(i+d-a,j+d)
            assert 0 < sum(z) < d and 0 < sum(x) < d
            assert canon(z)==canon((i+d,a+j+d))==canon((i-ell,a+j+ell))
            assert canon(z)!=canon((i+d,a+j))
            n += 1
        assert len({canon((i,j)) for i in range(d) for j in range(2*ell)}) == 2*ell*d
    print("LNR2-3 real anchors",n)


def seam():
    count = 0
    for n in [4,8,12,16]:
        # Every entry positive. The quarter-shift trace retains all momenta.
        for j in range(1,8):
            for k in range(1,5):
                def half(i,r):
                    return (j if i==r else 0)+k
                def prod(i,r):
                    return sum(half(i,m)*half(m,r) for m in range(n))
                shift = n//4
                w = sum(prod(i,(i+shift)%n) for i in range(n))
                assert w == n*(2*j*k+n*k*k) > 0
                assert w == sum(half(i,r)*half((i+shift)%n,r) for i in range(n) for r in range(n))
                for a,b in itertools.product(range(7),repeat=2):
                    assert (((a-b)*(b-a)*w>=0) == (a==b))
                    count += 1
    print("LNR4 signed tests",count)


def omega():
    n = 0
    for t in range(1,10):
        p = [F(y,y+t) for y in range(1,8)]
        a = [1-x for x in p]
        for m in range(8):
            diff = [x*F((j+m)%8,7) for j,x in enumerate(a)]
            r = sum(x*y for x,y in zip(p,diff))
            for k in range(1,33):
                v = F(k,4)
                assert sum(diff) <= sum(x for x,y in zip(a,p) if v*y<1)+v*r
                n += 1
    print("LPT19 scalar tests",n)


if __name__ == "__main__":
    geometry()
    seam()
    omega()
