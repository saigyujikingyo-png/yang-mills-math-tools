"""Finite real tangent tests, independent of the entropy flow."""
import numpy as np
from tiles import pauli, x, z
from itertools import product
from math import sqrt

def part(x,y):
    return x@y.conj().T

def reduce(U,w,d):
    a=(U*w)@U.T
    return a.reshape(d,len(w)//d,d,len(w)//d).transpose(0,2,1,3).reshape(d*d,-1)

def test(N,d,k,R):
    H=sum(-.61*pauli(N,i,x)-.48*pauli(N,i,z)
          -k*pauli(N,i,z)@pauli(N,(i+1)%N,z) for i in range(N))
    E,U=np.linalg.eigh(H)
    E-=E[0]
    w=np.exp(-R*E/2)
    w=w/np.linalg.norm(w)
    m=w**2@E
    p=reduce(U,w,d)
    v=reduce(U,w*(E-m),d)
    a=part(p,p)
    tangent=(part(p,v)-part(v,p))/(2j)
    lam,W=np.linalg.eigh(a)
    b=W.T@tangent@W
    inv=(lam[:,None]+lam[None,:])*.5
    null=inv<1e-13
    assert np.linalg.norm(b[null])<1e-8
    t=np.sum(abs(b[~null])**2/inv[~null])
    var=np.linalg.norm(v)**2
    M=N//int(round(np.log2(d)))
    assert M*t<=var+1e-9
    if k==0:assert abs(t*M-var)<1e-9
    return t*M/var
if __name__=="__main__":
    table=[test(*args) for args in product((2,4,8),(2,4),(0.,.65),(.1,.7,1.5,2.3))]
    print(f"polar tangent {len(table)} ratio range {min(table):.8f}..{max(table):.8f}")
