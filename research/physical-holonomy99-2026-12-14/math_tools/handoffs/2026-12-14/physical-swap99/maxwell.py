"""Compact U(1) check with rigorous rational Fourier tails.
The Gaussian determinant comparison is a separate floating-point test.
"""
from fractions import Fraction as F
from itertools import product
from math import factorial
import numpy as np


def bessel(j,hmax=22):
    v=sum(F(1,factorial(h)*factorial(h+j)) for h in range(hmax+1))
    n=hmax+1
    tail=F(1,factorial(n)*factorial(n+j))/(1-F(1,(n+1)*(n+j+1)))
    return v,v+tail


def circ_k(t,m=6):
    a,b=bessel(0)
    z0=z1=F(1)
    for j in range(1,m+1):
        c,d=bessel(j)
        z0+=2*(c/b)**t
        z1+=2*(d/a)**t
    # I_j(2)/I_0(2) <= 1/j! directly. The omitted terms decrease
    # geometrically with ratio at most (m+2)^(-t).
    z1+=2*F(1,factorial(m+1)**t)/(1-F(1,(m+2)**t))
    return z0,z1


def circle():
    a,b=circ_k(16)
    y,z=circ_k(32)
    lo,hi=y/b**2,z/a**2
    assert 0<lo<hi<1 and hi-lo<F(1,10**31)
    assert int(lo*10**15)==int(hi*10**15)
    return int(lo*10**15)


def fourier():
    # Independent coordinates: two physical polarizations for every
    # nonzero lattice wave vector. Check partial, mixed linear reports.
    rng=np.random.default_rng(7715)
    n=4
    waves=np.array([4*sum(np.sin(np.pi*j/n)**2 for j in k)
                    for k in product(range(n),repeat=3) if any(k)])
    count=0
    for m,s in product((0,.43),(.41,1.25,3.3)):
        w=np.repeat(np.sqrt(waves+m*m),2)
        q,_=np.linalg.qr(rng.normal(size=(len(w),len(w))))
        h=w*s/2
        for r in (1,5,13,len(w)):
            p=q[:,:r]
            def compress(v):
                return (p.T*v)@p
            a=compress(w*np.tanh(h))
            b=compress(w/np.tanh(h))
            # Compute the covariance of the conditionally free coordinates
            # independently as a Schur complement of the full covariance.
            total=(q.T*(.5/(w*np.tanh(h))))@q
            cov=total[:r,:r]
            if r!=len(w):
                cov=cov-total[:r,r:]@np.linalg.solve(total[r:,r:],total[r:,:r])
            assert np.linalg.norm(2*cov@a-np.eye(r))<1e-10
            z=np.linalg.cholesky(cov)
            b0=compress(2*w/np.tanh(h)/np.cosh(h)**2)
            ll=.5*np.linalg.slogdet(np.eye(r)+z.T@b0@z)[1]
            ff=.5*(np.linalg.slogdet(b)[1]-np.linalg.slogdet(a)[1])
            assert abs(ll-ff)<1e-9
            if r==len(w):
                assert abs(ff+np.log(np.tanh(h)).sum())<1e-10
            if m>0:
                assert ff <= -r*np.log(np.tanh(m*s/2))+1e-10
            count+=1
    return count


def curls():
    # An exact integer curl with a compact support. Direct finite
    # differences verify the divergence and the b^(-2) scaling.
    vals=[]
    for b in (6,9,12,18,24):
        h=np.array([0,0]+[j*j*(b-j)**2 for j in range(b+1)]+[0,0],dtype=object)
        f=h[:,None,None]*h[None,:,None]*h[None,None,:]
        def dif(x,j):
            return x-np.roll(x,1,j)
        u,v=dif(f,1),-dif(f,0)
        assert not (dif(u,0)+dif(v,1)).any()
        assert u.sum()==v.sum()==0
        q=sum(int((dif(w,j)**2).sum()) for w in (u,v) for j in range(3))
        p=int((u*u+v*v).sum())
        a=F(b*b*q,p)
        assert 30<a<75
        vals.append(int(1000*a))
    return vals


def run():
    return dict(circle_purity_e15=circle(),gauss=fourier(),curl_milli=curls())


if __name__=='__main__':
    print(run())

