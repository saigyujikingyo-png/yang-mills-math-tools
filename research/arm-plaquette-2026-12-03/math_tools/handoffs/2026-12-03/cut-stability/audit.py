"""Independent periodic Fourier diagnostics. Only flux.py gives certified infinite bounds."""
import numpy as np
from scipy.special import ive
from fractions import Fraction as F
from itertools import product
from math import pi
import json
from flux import zero,one,star,shared,entry,suite
def fourier(L):
    # Sum the time momentum first. At zero spatial momentum only the harmonic slot remains.
    z=np.exp(2j*pi*np.arange(L)/L)-1
    axes=[z[:,None,None],z[None,:,None],z[None,None,:]]
    norm=sum(abs(t)**2 for t in axes)
    w=np.zeros_like(norm)
    for h in abs(z)**2:
        w+=1/(norm+h+(norm+h==0))/L
    E=sorted(star(zero)|star(one))
    Q=np.zeros((11,11))
    for i,j in product(range(3),repeat=2):
        m=w*((i==j)*norm-axes[i]*np.conj(axes[j]))
        m[0,0,0]=(i==j)/L
        m=np.fft.ifftn(m).real
        for a,(x,s) in enumerate(E):
            for b,(y,t) in enumerate(E):
                if (s,t)==(i,j):Q[a,b]=m[tuple(x[d]-y[d] for d in range(3))]
    assert np.max(abs(Q-Q.T))<1e-12
    assert abs(Q[0,0]-(.5+.5/L**4))<1e-12
    out=[]
    for B,c in [({shared},0),(star(zero),1),(set(E),2),(set(E)-{shared},1)]:
        a=[i for i,x in enumerate(E) if x in B]
        H=Q[np.ix_(a,a)]
        eig=np.linalg.eigvalsh(H)
        assert np.sum(abs(eig)<1e-11)==c and min(eig)>-1e-11
        out.append(round(float(np.prod(eig[c:])),12))
        u=np.arange(1,len(a)+1)*.35
        left=np.linalg.det(np.eye(len(a))-(np.eye(len(a))-H)*(u/(1+u)))*np.prod(1+u)
        assert abs(left/np.linalg.det(np.eye(len(a))+H*u)-1)<1e-12
    return out
def walk_check():
    # Full four-dimensional Fourier sum on a torus larger than every tested walk.
    L=16
    k=np.exp(2j*pi*np.arange(L)/L)-1
    fields=np.meshgrid(*([k]*4),indexing='ij')
    lam=sum(abs(x)**2 for x in fields)
    g=sum((1-lam/16)**j for j in range(8))/16
    E=sorted(star(zero)|star(one))
    for i,j in product(range(3),repeat=2):
        y=np.fft.ifftn(g*(fields[i]*np.conj(fields[j])+(i==j)*abs(fields[3])**2)).real
        for a in E:
            for b in E:
                if (a[1],b[1])!=(i,j):continue
                d=tuple(x-y for x,y in zip(a[0],b[0]))
                assert abs(y[d]-float(entry(a,b,8)[0]))<1e-13
    return len(E)**2
def trace_tests():
    T=[[F(3),F(1)],[F(1),F(2)]]
    def mm(A,B):return [[sum(x*y for x,y in zip(r,c)) for c in zip(*B)] for r in A]
    def power(A,n):
        Y=[[F(1),F(0)],[F(0),F(1)]]
        for _ in range(n):Y=mm(Y,A)
        return Y
    def tr(A):return A[0][0]+A[1][1]
    count=0
    for m in (1,2,3,4,5,6):
        H=[[F(3),F(m)],[F(m),F(2)]]
        for n in (4,6,8,12,24):
            assert tr(mm(H,power(T,n-1)))**n<=tr(power(H,n))*tr(power(T,n))**(n-1)
            count+=1
    # A symmetric, strictly entrywise positive insertion need not have positive odd trace bounds.
    H=[[F(1),F(10)],[F(10),F(1)]]
    T=[[F(11),F(10)],[F(10),F(11)]]
    assert tr(mm(H,power(T,2)))**3>tr(power(H,3))*tr(power(T,3))**2
    return count
def multipliers():
    errors=[]
    for beta in (32,128,512,2048):
        l=np.arange(int(10*np.sqrt(beta))+1)
        z=lambda x:ive(l+1,x)/ive(1,x)
        err=[]
        for t in (.125,1.,3.):
            r=z(beta/(1+t))/z(beta)
            assert np.all(np.diff(r)<0)
            err.append(float(np.max(abs(r-np.exp(-t*l*(l+2)/(2*beta))))))
        errors.append(round(max(err),9))
    assert all(y<x for x,y in zip(errors,errors[1:]))
    return errors
if __name__=='__main__':
    vals={str(L):fourier(L) for L in [8,16,32,64]}
    for val,b in zip(vals['64'],suite(192).values()):assert b['det_low']<val<b['det_high']
    print(json.dumps(dict(periodic_nonzero_determinants=vals,short_walk_matrix=walk_check(),
                          even_trace_examples=trace_tests(),odd_trace_counterexample=True,
                          multiplier_errors=multipliers()),indent=2))
