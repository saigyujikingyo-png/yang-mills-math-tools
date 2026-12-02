"""Exact integer transfer example for nested Haar projections at a seam."""
from fractions import Fraction
from itertools import combinations

import numpy as np


def rows(n, m, denominator):
    sites = 1 << n
    mask = sites - 1
    q = denominator
    # R is the square root of the normalized electric convolution, up to one common scalar.
    R = np.array([[(q-1)**(n-(x^y).bit_count()) for y in range(sites)]
                  for x in range(sites)], dtype=object)
    D = []
    for x in range(sites):
        walls = (x^(((x<<1)&mask)|(x>>(n-1)))).bit_count()
        nminus = x.bit_count()
        D.append(q**(n-walls)*49**nminus*50**(n-nminus))
    T = (R*np.array([v*v for v in D],dtype=object))@R
    W = np.linalg.matrix_power(T,m)
    results = []
    for k in range(n+1):
        layer=[]
        for keep in combinations(range(n),n-k):
            labels=[sum(((x>>i)&1)<<j for j,i in enumerate(keep)) for x in range(sites)]
            M=np.zeros((1<<len(keep),1<<len(keep)),dtype=object)
            for x,ix in enumerate(labels):
                for y,iy in enumerate(labels): M[ix,iy]+=W[x,y]
            p=Fraction((M*M).sum(),np.trace(M)**2)
            assert 0<p<=1
            layer.append(p)
        results.append((min(layer),max(layer)))
    return results


if __name__=="__main__":
    n,m=4,6
    tail=Fraction(49,50)**(2*n*m)
    limit=(1+tail**2)/(1+tail)**2
    print("limiting purity at every proper subset",float(limit))
    for q in (64,256,1024):
        layer=rows(n,m,q)
        assert layer[-1]==(Fraction(1),Fraction(1))
        assert max(abs(x-layer[0][0]) for pair in layer[:-1] for x in pair)<Fraction(1,q)
        print("reciprocal epsilon",q,"ranges by number removed",
              [(round(float(lo),9),round(float(hi),9)) for lo,hi in layer])
