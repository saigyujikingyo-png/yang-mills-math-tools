#!/usr/bin/env python3
"""Finite checks of row-momentum. No network, generated samples or file writes."""
from fractions import Fraction as Q
from itertools import product
from math import ceil, comb, factorial, floor, pi, sin, exp, log
from collections import defaultdict
import numpy as np


def polynomial():
    # (D_{YZ}-D_Y)^(2n), centred by Z^(-n)Y^(-2n), with factor 4^n removed.
    count=0
    for n in range(1,17):
        terms=defaultdict(int)
        for m in range(2*n+1):
            r=2*n-m
            for i,j in product(range(m+1),range(r+1)):
                terms[i+j-2*n,i-n]+=((-1)**(n+r+2*n-i-j)
                    *comb(2*n,m)*comb(m,i)*comb(r,j))
                count+=1
        expected={(0,i-n):(-1)**(n+i)*comb(2*n,i) for i in range(2*n+1)}
        assert {key:v for key,v in terms.items() if v}==expected
        assert sum(abs(c) for c in expected.values())==4**n
        assert Q(4608,2**15)<Q(1,4)
    print("centred difference identities",16,"raw coefficients",count)


def lattice():
    # P covers the Brillouin zone. Vary it relative to the microscopic unit.
    count=large=0
    for d in (1,3,5,9,27,225,9375):
        a=1/d
        for N in (128,4*384,2**16,2**19,2**22,2**25,2**30):
            R=N*a
            for j in range(-3,38):
                P=2.**j/R
                if P*a>pi: continue
                b=ceil(1/(a*P))*a
                n=floor(R*P/(2**17))
                lo,hi=P,min(2*P,pi/a)
                for p in np.linspace(lo,hi,23):
                    assert 1-1e-12<=p*b<=4+1e-12
                    assert sin(b*p/2)>1/3
                    assert n*b/R<=2.**-15+1e-14
                    assert -n*log(4)<=log(4)-R*P/(2**17)+1e-11
                    count+=1
                    large+=n>0
    # A frozen even step makes a pair of opposite-phase sites invisible.
    assert (-1)**2==1 and (-1)**1!=1
    print("frequency band points",count,"including positive difference orders",large)
    print("Nyquist at step 2 has multiplier zero, at step 1 it has modulus one")


def lagrange():
    count=0
    for k in [1,2,3,4,8,9,12,16,32,48,64,96,128]:
        # Integer nodes with one common factor removed.
        nodes=list(range(2*k,3*k))
        weights=[]
        for j in range(k):
            w=Q(1)
            for i in range(k):
                if i!=j: w*=Q(-nodes[i],nodes[j]-nodes[i])
            weights.append(w)
        for n in (0,1,k-1,k):
            val=sum((w*z**n for w,z in zip(weights,nodes)),Q(0))
            if n<k:
                assert val==int(n==0)
            else:
                assert val==(-1)**(k+1)*factorial(3*k-1)//factorial(2*k-1)
        assert sum(map(abs,weights))<=Q((8*k)**(k-1),factorial(k-1))<=24**k
        for d in (1,2,5,11):
            u=Q(1,2**(5+d))
            assert 2*u/(1-2*u)<=3*u
            for z in (0,1,2,3,4,5,6,7):
                ell=8*k*d+z
                b=(ell+2*k-1)//(2*k)
                assert ell<=b*nodes[0] and b*nodes[-1]<=2*ell
                count+=1
    print("rational interpolation and grid selections",count)


def toll():
    # Here a=1, Y is the Holder target, and l need not divide R.
    checks=nonexact=0
    for ell in (128,129,219,1818,2047):
        for q in (4,11,32,110):
            d=q*ell
            for N in (257*d+4,829*d,2048*d-8,4096*d+12):
                K=N//(256*d)
                p=2*((2*N+ell-1)//ell)
                l=N//p
                assert (ell/6)<l<=ell/4 and p*l>N-p and p*l>=N//2
                for k in range(1,K+1):
                    Y=Q(N-2*k*l,1-Q(2*k,p))
                    assert p>2*k and Y>=N
                    assert Q(2*k,p)+(N-2*k*l)/Y==1
                    # Convex slope and imaginary tilt cost.
                    assert Q(2*k,p)*Q(2*(N-p*l),N)<=Q(4*k,N)
                    theta=Q(d,N//2-d)
                    assert Q(2*d,N)<=theta<=Q(4*d,N)
                    assert d*(1-theta)+N//2*theta==2*d
                    checks+=1
                    nonexact+=p*l<N
    print("Holder/trace rounding cases",checks,"strict shortening",nonexact)


def real_ising():
    # Ordinary periodic Ising. y is time, z is the row coordinate.
    # Normalise the symmetric transfer after forming it. Use the same lattice
    # as a genuine finite test of positivity, not of the large-R asymptote.
    checks=0
    for L in (4,6,8):
        x=np.array(list(product((-1,1),repeat=L)),float)
        index={tuple(s):j for j,s in enumerate(x)}
        shifts=np.array([[index[tuple(np.roll(s,-z))] for s in x] for z in range(L)])
        for coupling in (.12,.43,.75):
            on=np.sum(x*np.roll(x,-1,axis=1),axis=1)
            T=np.exp(coupling*(x@x.T+(on[:,None]+on[None,:])/2))
            T/=np.linalg.eigvalsh(T)[-1]
            ks=[np.linalg.matrix_power(T,j) for j in range(L+1)]
            Z=np.trace(ks[-1])
            row=(x[:,0]-x[:,1])/2
            for f in (row,row*(x[:,2]-x[:,3])/2,x[:,0]*x[:,2]):
                B=[]
                for j in range(L+1):
                    law=ks[j]*ks[L-j].T/Z
                    assert abs(law.sum()-1)<1e-12
                    B.append((f@law)@f[shifts].T)
                B=np.array(B)
                mu=np.fft.fft(B,axis=1)/L
                assert np.max(np.abs(mu.imag))<1e-11
                mu=mu.real
                assert np.min(mu)>-1e-11
                assert np.max(mu.sum(axis=1))<1+1e-11
                assert np.max(mu[1:-1]**2-mu[:-2]*mu[2:])<1e-11
                for n in range(1,4):
                    for b in range(1,L+1):
                        val=sum((-1)**(n+j)*comb(2*n,j)*B[L//2,((j-n)*b)%L]
                              for j in range(2*n+1))/4**n
                        rhs=sum(mu[L//2,j]*sin(pi*j*b/L)**(2*n) for j in range(L))
                        assert abs(val-rhs)<3e-12
                        checks+=1
    print("actual finite Ising row spectra, centred identities",checks)


def limits():
    count=0
    for c in (1,3,6,8):
        for d in range(20):
            delta=Q(d,10)
            for j in range(1,30):
                g=Q(j,30)*(3-delta)/c
                assert min(2,3-c*g)>delta
                count+=1
        assert all(min(2,3-Q(j,30))==2 for j in range(1,30))
    print("strict exponent tests",count)


if __name__=="__main__":
    polynomial()
    lattice()
    lagrange()
    toll()
    real_ising()
    limits()
    print("all transverse and interpolation checks passed")
