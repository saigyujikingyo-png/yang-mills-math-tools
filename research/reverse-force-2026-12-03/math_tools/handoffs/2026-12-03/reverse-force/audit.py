"""Projection, duration and two-arm normalizations. Model only, no Wilson fields."""
import json,itertools
from fractions import Fraction as F
import numpy as np
from mpmath import mp

def arm():
    # State=(center bit triple,internal index); the two summands are not proportional.
    A=np.array([[3,1],[1,2]],object)
    C=np.array([[1,1],[1,2]],object)
    I=np.eye(8,dtype=int).astype(object);J=np.ones((8,8),dtype=object)
    T=np.kron(I,A)+np.kron(J,C)
    proj=np.kron(J*F(1,8),np.eye(2,dtype=int).astype(object))
    assert np.array_equal(proj@proj,proj) and np.array_equal(proj@T,T@proj)
    rows=0;wrong=[]
    for neutral in (False,True):
        U=T@proj if neutral else T
        power=[np.linalg.matrix_power(U,i) for i in range(15)]
        z=[np.trace(p) for p in power]
        for k,h in itertools.combinations(range(1,8),2):
            p,q=power[k]**2,power[h]**2
            mid=power[k]*power[h]
            assert int(np.sum(p))==z[2*k] and np.sum(q)==z[2*h]
            assert np.sum(mid)==z[k+h] and np.array_equal(mid**2,p*q)
            assert z[k+h]**2<=z[2*k]*z[2*h]
            if neutral:
                a=np.linalg.matrix_power(T,k)
                flips=[np.array([2*((i//2)^b)+i%2 for i in range(16)]) for b in range(8)]
                common=sum(a[:,f]**2 for f in flips)*F(1,8)
                independent=sum(a[:,f] for f in flips)**2*F(1,64)
                assert np.array_equal(independent,p)
                assert np.sum(common)>z[2*k]
                assert not np.array_equal(common*z[2*k],p*np.sum(common))
                wrong.append(F(np.sum(common),z[2*k]))
            rows+=1
    return rows, len(wrong),str(wrong[0])

def strong():
    mp.dps=50
    beta=mp.mpf(31)/400
    a=beta/2
    v=12*a*a/(1-6*a)
    d=1-12*a-2*v
    angle=mp.acosh(d/(2*(a+v)))
    c=mp.exp(6*beta)*3*beta/mp.besseli(1,6*beta)
    loss=4*c/3*(2*12**3+1)/mp.cosh(6*angle)**2
    assert loss < mp.mpf('6.44266004e-7')
    return mp.nstr(loss,14)

def chain():
    # The chronological normalized geometric conditionals need not be the middle law.
    p=[F(t,16) for t in (1,3,5,7)]
    q=[F(t,16) for t in (5,7,3,1)]
    def calc(arr):return [sum(arr[:2]),sum(arr[2:])]
    a,b=calc(p),calc(q);sqrt=mp.sqrt
    def root(t):return sqrt(mp.mpf(t.numerator)/t.denominator)
    Z=sum(root(x*y) for x,y in zip(p,q))
    z=sum(root(x*y) for x,y in zip(a,b))
    w=[root(x*y)/z for x,y in zip(a,b)]
    sub=[sum(root(p[j]*q[j]/(a[i]*b[i])) for j in range(2*i,2*i+2)) for i in range(2)]
    assert abs(sum(w[i]*z*sub[i] for i in range(2))-Z)<mp.mpf('1e-40')
    assert abs(w[0]-w[0]*z*sub[0]/Z)>mp.mpf('.001')
    return dict(actual=mp.nstr(Z,14),prefix_only=mp.nstr(z,14),first_weight=mp.nstr(w[0],14),
                middle_first_weight=mp.nstr(w[0]*z*sub[0]/Z,14))

if __name__=='__main__':
    print(json.dumps(dict(centers=arm(),first_hit=strong(),prefix=chain()),indent=2,sort_keys=True))
