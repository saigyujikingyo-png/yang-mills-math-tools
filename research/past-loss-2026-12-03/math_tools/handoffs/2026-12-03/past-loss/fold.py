"""Folded time, including reversal and a signed endpoint polynomial."""
from fractions import Fraction as F
from itertools import product
import json,math
import numpy as np
from band import trial,ends,q

def fold():
    count=0
    for M in range(1,13):
        for n in (2*M,2*M+2,4*M):
            for x in [F(0),F(1,4),F(2,3),1-F(1,5*M),F(1)]:
                for i,j in product(range(M+1),repeat=2):
                    k=x**abs(i-j)
                    l=x**i*x**(M-j)+x**j*x**(M-i)
                    assert k+x**(n-abs(i-j))==(1-x**n)*k+x**(n-M)*l
                    count+=1
                # The extremizing cost direction is e_0-e_M.
                assert (1+x**n)-(x**M+x**(n-M))==(1-x**(n-M))*(1-x**M)
    return count
def joint():
    count=0
    for M,k in ((21,1),(42,2),(84,4)):
        a,_=trial(M,k,True)
        for x in [F(1,3),F(5,6),F(11,12),1-F(1,M),1-F(1,8*M),F(1)]:
            p,K=ends(a,x,2*k+2)
            r,Kr=ends(a[::-1],x,2*k+2)
            assert K==Kr
            for n in (2*M,2*M+12,4*M):
                c=(1-x**n)*K+2*x**(n-M)*p*r
                assert c>=(1-x**(n-M))*K
                for h in (1,3,M):
                    assert 2*(p*p+x**(n-2*M+2*h)*r*r)<=8*(1+F(M,h))**2*q**(k*(4 if k>=4 else 2))*c*(1-x**h)**2
                    count+=1
    x=F(1,2)
    h=F(1)
    wrong=x**8*(1/x-x)**2*(1-1/x)
    right=x**8*(1/x-x)**2*(1-1/x)**2/2
    assert wrong<0<right
    return dict(rows=count,wrong=str(wrong),folded=str(right))
def shift():
    for n in range(1,31):
        for h in range(1,7):
            a=np.eye(n+h,n)-np.eye(n+h,n,-h)
            ref=2-2*math.cos(math.pi/(math.ceil(n/h)+1))
            assert abs(np.linalg.eigvalsh(a.T@a)[0]-ref)<4e-15
    return n*h
print(json.dumps(dict(cost_entries=fold(),reverse=joint(),injection_float=shift()),indent=2))
