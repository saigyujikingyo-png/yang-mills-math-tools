"""JT. Geometry, convexity, entropy and normalization checks."""
from fractions import Fraction as Q
import numpy as np


def check():
    n = 0
    for s in range(12,601,4):
        assert 2*((s-2)//2)+2==s
        assert sum(36*(2**k*s**3)*2**(3-k) for k in range(4))==1152*s**3
        for h in (s+2,3*s//2,2*s,4*s):
            r = min(Q(1,2),1-Q(s,h))
            assert (1-r)*h>=s and h-1>=s
            for gap in (.002,.03,.22):
                E = gap*np.array([0,1,1,1,2,5,13,41,42])
                F = lambda t: np.log(np.exp(-float(t)*E).sum())
                p = np.exp(-h*E-F(h))
                H = F((1-r)*h)-float(1-r)*F(h)
                assert F(h-1)-F(h)<=F(s)/(h-s)+1e-12
                assert H<=F(s)+1e-12
                assert 2*F(h)-F(2*h)<=F(h)+h*(p@E)+1e-12
                assert F(h)+h*(p@E)<=H/float(r)+1e-10
                n += 1
    return n


if __name__ == "__main__":
    print(f"JT: {check()} scalar and spectral comparisons including a triple level.")

