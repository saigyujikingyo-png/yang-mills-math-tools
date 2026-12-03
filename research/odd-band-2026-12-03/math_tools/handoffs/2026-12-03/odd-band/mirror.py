"""Finite algebra for a reflected conditional amplitude and the obstruction off mirror."""
from fractions import Fraction as F
from itertools import product
from math import factorial
import json


def check_identity():
    # Fix a side label and the complementary coordinates. The first two rows are bad.
    S=[[1,1],[1,2],[5,1],[1,7],[3,5]]
    bad=[0,1]
    def dot(x,y):
        return sum(u*v for u,v in zip(x,y))
    def apply(x):
        return [dot(r,x) for r in S]
    def gram(a,b):
        return [[sum(r[i]*r[j] for r in a[:b]) for j in range(2)] for i in range(2)]
    G=gram(S,5)
    B=gram(S,2)
    eta=F(1,8)
    H=[[eta*G[i][j]-B[i][j] for i in range(2)] for j in range(2)]
    assert H[0][0]>0 and H[0][0]*H[1][1]>H[0][1]**2
    count=0
    for i,j in product(range(1,5),repeat=2):
        a=apply([i,j])
        Z=dot(a,a)
        for u,v in product(range(-4,5),repeat=2):
            b=apply([u,v])
            c=F(dot(a,b),Z)
            psi=apply([u-c*i,v-c*j])
            assert psi==[w*(F(t,w)-c) for w,t in zip(a,b)]
            assert not dot(a,psi)
            assert sum(psi[k]**2 for k in bad)<=eta*dot(psi,psi)
            count+=1
    return count


def asymmetric():
    # In four Gaussian dimensions, beta=16: P(chi^2_4<=16)=1-9 exp(-8).
    # One-sided lower bound using exp series with positive terms.
    b=16
    elow=lambda x:sum(F(x**j,factorial(j)) for j in range(51))
    ball=1-9/elow(8)
    delta=1/(1+elow(2*b))
    lower=ball*(1-4*delta)/(1-2*delta)
    assert lower>F(996,1000)
    # 1/sqrt(2) < 71/100. Bound applies to the symmetric square.
    upper=F(71,100)/elow(8)
    assert upper<F(24,100000)
    # Symmetric Gaussian pairs, with t=e^(2s). The constant term needs both signs.
    for i in range(1,22):
        for j in range(1,22):
            t=F(i,j)
            assert 1/(1+t)+1/(1+1/t)==1
            assert (1+t)*((t-1)/(1+t)-(1-2*delta))**2/4 == 1/(1+t)-2*delta+delta**2*(1+t)
    return dict(beta=b,symmetric_upper_lt="24/100000",asymmetric_lower_gt="996/1000",
                paired_tests=441,scope="unprojected two-charge comparison only")


if __name__=="__main__":
    print(json.dumps(dict(symmetric=check_identity(),asymmetric=asymmetric()),indent=2))
