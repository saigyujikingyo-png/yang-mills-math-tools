"""Audits for the block comparison and ordinary SU(2) finite Wilson clock.

Array checks evaluate the finite angular potential, no sampling of a vacuum.
"""
from fractions import Fraction as F
from itertools import product
from math import gcd, pi, sqrt
import numpy as np


def check(condition, meaning):
    if not condition:
        raise AssertionError(meaning)


def cover():
    count = 0
    for N in range(2, 33):
        for k in range(1, N):
            n = N - k
            g = gcd(n, k)
            ck = n * k // g
            angle = (k//g, -n//g)
            check(angle[0]*n + angle[1]*k == 0, "det")
            check(F(angle[0]**2*n + angle[1]**2*k,N) == F(n*k, g*g), "metric")
            check(F(2*N*N*n*k,N**2) == 2*n*k, "C_ad")
            # An exact enumeration in the circle factor.
            good = [j for j in range(2*ck) if j*n*angle[0] % (2*ck) == 0
                    and j*k*angle[1] % (2*ck) == 0]
            check(good == list(range(0,2*ck,2)), "cover degree")
            check((n*k == N-1) == (1 in (k, n)), "primitive")
            for V in (64, 120, 1000):
                E = 3*V
                K = ck**(V+2)
                check(F(ck**E, K)*ck**E*F(K,ck**(2*E)) == 1, "cover volume")
            count += 1
    for j in range(1, 63):
        # Test t via the exact parametrization t=(r-1)^2/r.
        r = F(j+8,8)
        t = (r-1)**2/r
        a = r/(r-1)
        check(a == 1+a/(1+t*a) and r == 1+t*a, "Schur")
        check((a-F(1,2))**2 == 1/t+F(1,4), "frequency")
    print("cover identities", count, "blocks and 62 Schur identities")


def flat_count():
    # The 2^3 lattice appears only here as a cubical cochain complex.
    # Compute all lifts via the three periods and a based gauge.
    side=2
    X=list(product(range(side), repeat=3))
    def inc(x,i):
        q=list(x)
        q[i]=(q[i]+1)%side
        return tuple(q)
    for order in (2,3):
        seen=set()
        for data in product(range(order),repeat=10):
            a=dict(zip(X,(0,)+data[:7]))
            U={(x,i):(a[x]-a[inc(x,i)]+(x[i]==1)*data[7+i])%order
               for x in X for i in range(3)}
            for x in X:
                for i,j in ((0,1),(1,2),(2,0)):
                    check((U[x,i]+U[inc(x,i),j]-U[inc(x,j),i]-U[x,j])%
                          order == 0,"lift curvature")
            seen.add(bytes(U.values()))
        check(len(seen)==order**10, "distinct flat cochains")
        print("flat cochains", order, len(seen))


def clocks(shape, axis):
    """Original finite Fourier sum and shifted endpoint quadrature."""
    m=shape[axis]
    L=shape[:axis]+shape[axis+1:]
    p=np.arange(m)*(pi/m)
    mu=sum(4*np.sin(np.arange(r)*pi/r)**2 if i==0 else
           4*np.sin(np.arange(r)[:,None]*pi/r)**2 for i,r in enumerate(L))
    mu=mu.ravel()
    c=sqrt(np.prod(shape))/m

    def freq(t):
        return 2*np.arcsinh(np.sqrt(t)/2)
    base=freq(mu[:,None]+4*np.sin(p)**2)
    def U(t):
        t=np.asarray(t)
        x=mu[:,None]+4*np.sin(p+t[...,None,None]/m)**2
        return 2*(freq(x)-base).sum(axis=(-1,-2))

    qmax=U(pi/2)
    nodes,weights=np.polynomial.legendre.leggauss(88)
    v=(nodes+1)/2
    start=np.array([0.,.001,.01,.05,.14,.25,.40,.47])*pi
    A=pi/2-start
    t=start[:,None]+A[:,None]*v**2
    jac=A[:,None]*v*weights
    q=U(start)
    diff=U(t)-q[:,None]
    check(np.min(diff)>0, "turning interval")
    p0=np.sqrt(2*diff)
    S=2*c*(jac*p0).sum(axis=-1)
    T=2*c*(jac/p0).sum(axis=-1)
    # Check the moving endpoint action against the integrated sum of prices.
    cost=2*c*(jac*(U(t)+diff)/p0).sum(axis=-1)
    check(np.max(np.abs(cost-S-T*q))<1e-10,"trajectory")
    check(np.all(np.diff(T)<0),"strict clock")
    check(np.all(np.diff(S)/np.diff(q)<-T[1:]),"upper slopes")
    check(np.all(np.diff(S)/np.diff(q)>-T[:-1]),"lower slopes")
    jj=np.arange(len(T))
    check(np.all(np.argmin(S+T[:,None]*q,axis=1)==jj),"dual")
    check(abs(S[0]-S[1]-q[1]*T[1])>1e-10, "nonlinear edge")
    check(np.max(np.abs(U(pi-start)-U(start))) < 1e-10,"Weyl")
    # Independent endpoint time from the curvature at the midpoint.
    d=2e-3
    limit=pi*c*d/sqrt(2*(qmax-U(pi/2-d)))
    check(limit<T[-1], "saddle")
    return float(S[0]),float(T[0]),float(limit),float(qmax)


def main():
    cover()
    flat_count()
    check(F(4,5)-F(1,15)==F(11,15) and
          F(2,3)+F(1,30)==F(7,10), "inner support")
    for shape in ((4,4,4),(5,4,4),(6,5,4),(4,8,12)):
        vals=[clocks(shape,i) for i in range(3)]
        for i,j in product(range(3),repeat=2):
            if shape[i]>=shape[j]:
                check(vals[i][0] <= (shape[j]/shape[i])**1.5*vals[j][0]+1e-9,
                      "axis choice")
        print(shape," S0 T0 Tb peak ", np.round(vals,7).tolist())
    print("all finite clock checks passed")


if __name__=="__main__":
    main()
