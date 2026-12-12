#!/usr/bin/env python3
"""Independent contract tests for diagonal-entropy. No lattice file input."""
from itertools import product
from math import exp, log, sqrt, e
from fractions import Fraction as F
import numpy as np


def same(x,y,tol=3e-12):
    np.testing.assert_allclose(x,y,rtol=tol,atol=tol)


def shifts():
    # All multiplications before the final display use Python integers.
    # T is unnormalised, symmetric, strictly positive, PSD and commutes with J.
    # C_i is signed, may fail to be symmetric, and |C_i| <= T^w entrywise.
    T=np.array([[47,1,1],[1,47,1],[1,1,46]],dtype=object)
    step=lambda k: np.linalg.matrix_power(T,k)
    J=np.array([[0,1,0],[1,0,0],[0,0,1]],dtype=object)
    assert np.array_equal(T@J,J@T)
    count=0
    vals=[]
    for w,m in product((16,24,32),(4,6)):
        b=8*w
        Y=m*b//2
        Z=np.trace(step(Y))
        G=step(w)
        g=[w if i%2==0 else 5*w for i in range(m)]
        signs=[np.array([((-1)**((i*i+u*j+u+3*j)%3)) for u in range(3)
                        for j in range(3)],dtype=object).reshape(3,3)
               for i in range(m)]
        C=[G*si for si in signs]
        for A in C:
            assert np.trace(np.linalg.matrix_power(A@A.T,2*m))<=Z
        h=max(1,w//16)
        for direction in ((1,)*m,tuple((-1)**j for j in range(m)),
                          tuple((-1)**(j//2) for j in range(m))):
            for twist in (np.eye(3,dtype=object),J):
                acc=0
                for bits in product((0,1),repeat=m):
                    pos=[h*a*t for a,t in zip(direction,bits)]
                    power=[g[i]+pos[(i+1)%m]-pos[i] for i in range(m)]
                    assert m*w+sum(power)==Y and min(power)>0
                    B=twist.copy()
                    for i in range(m):
                        B=B@C[i]@step(power[i])
                    assert abs(np.trace(B))<=Z
                    acc+=(-1)**sum(bits)*np.trace(B)
                alt=twist.copy()
                for i in range(m):
                    a=direction[i]*h
                    D=step(h)@C[i]@step(h)-step(h+a)@C[i]@step(h-a)
                    alt=alt@D@step(g[i]-2*h)
                assert acc==np.trace(alt)
                value=F(int(abs(acc)),int(Z)*2**m)
                lim=F(16*h,b)**m
                assert value<=lim
                vals.append(value/lim)
                count+=1
    assert min(vals)>0
    print("integer mixed translations",count,"all nonzero and within (4)")


def shapes():
    # Ordinary separate log-convexity and trace doubling alone do not give
    # nonnegative shape cost. Here F(y,z)=log[(1+x^y)(1+x^z)].
    x=F(9,10)
    assert (1+x**2)*(1+x**8)<(1+x**4)**2
    print('axis-only convex counterexample', (1+x**2)*(1+x**8)-(1+x**4)**2)
    # Test (5)-(6) on independent crossing chains (one per line, each axis),
    # with signed bulk terms of either sign.
    count=0
    for R,C,slope,d,e0,rho in product((24,96,192),(-.5,0,.25),(.004,.075),
                                       (3,8,24),(2,4,16),(.02,.25,.75,1.)):
        s=R*rho/2
        P=R+e0
        f=lambda t:log(sum(exp(-slope*k*t) for k in range(d)))
        F0=lambda y,z:C*y*z+z*f(y)+y*f(z)
        H=R*f(s)
        eps=P/R-1
        hr=F0(R/2,2*R)-F0(R,R)
        hp=F0(P/2,2*P)-F0(P,P)
        assert -1e-10<=hr<=2*H+1e-10
        assert hp<=(1+eps)**2*hr+(4*eps+6*eps**2)*H+1e-9
        assert F0(P,P)>=(1+eps)**2*F0(R,R)-(4*eps+6*eps**2)*H-1e-9
        assert P*f(R/2)<=(2+4*eps)*H+1e-10
        count+=1
    print("two-axis rounding tables",count)
    count=0
    for R,l,e0,slope in product((24,36,60),(.125,.25),(2,4,8),(.002,.05)):
        P=R+e0
        tau=R*l
        spec=np.exp(-slope*np.arange(7))
        z=lambda t:sum(spec**t)
        w0=spec**(R-tau)/z(R)
        w1=spec**(P-tau)/z(P)
        diff=sum(abs(w0-w1))
        assert diff<=2*(z(R-tau)-z(P-tau))+1e-12
        assert diff<=8*(P/R-1)*z(R/2)/e+1e-12
        count+=1
    print("single-axis enlargements",count)


def bands():
    count=0
    for d,p,q,n,m in product((3,4,5),(1,3,7),(2,5),(1,5),(2,6)):
        a=np.arange(d*d).reshape(d,d)
        A=1.+np.sin(a+1)**2
        T=A@A.T+4*d*np.eye(d)
        T/=np.linalg.eigvalsh(T)[-1]
        step=lambda k:np.linalg.matrix_power(T,k)
        Z=lambda k:np.trace(step(k))
        # First and second bands have lengths n,m. Two empty arcs p,q.
        z=Z(n+m+p+q)
        w=np.einsum("ab,bc,cd,da->abcd",step(n),step(p),step(m),step(q))/z
        aa=np.einsum("a,ab,b->ab",np.sqrt(np.diag(step(q))),step(n),
                     np.sqrt(np.diag(step(p))))
        bb=np.einsum("c,cd,d->cd",np.sqrt(np.diag(step(p))),step(m),
                     np.sqrt(np.diag(step(q))))
        same(w.sum(),1)
        assert max(aa.sum(),bb.sum())<=sqrt(Z(p)*Z(q))+1e-12
        def cross(x,y):
            return np.einsum("ab,cd->abcd",x,y)
        w0=cross(aa/aa.sum(),bb/bb.sum())
        ww=cross(w.sum(axis=(2,3)),w.sum(axis=(0,1)))
        assert np.max(w/w0)<=Z(p)*Z(q)/z+1e-11
        I=np.sum(w*np.log(w/ww))
        L=np.sum(w*np.log(w/w0))
        assert -.0000000001<=I<=L+1e-11 and L<=log(Z(p)*Z(q)/z)+1e-11
        count+=1
    print("two-band joint laws",count)


def signs():
    # Real observations with ties, a non-product law and repeated positions.
    states=np.array(list(product((-1,1),repeat=4)),float)
    w=(4+states[:,1]*states[:,2]+2*states[:,0]*states[:,3])/64
    b=np.array(list(product((-1,1),repeat=6)),float)
    sig=np.column_stack((states[:,0],states[:,0]*states[:,1],
                         states[:,1],states[:,1]*states[:,3],states[:,2],
                         (states[:,1]+states[:,2])/2))
    same(w@sig,np.zeros(6))
    for r in (1/32,.25,.6,.81):
        lik=np.prod((1+sqrt(r)*sig[:,None,:]*b[None,:,:])/2,axis=-1)
        prob=w@lik
        same(prob.sum(),1)
        cost=prob@np.log(64*prob)
        value=0.
        chain=0.
        for i in range(6):
            for bits in product((-1,1),repeat=i):
                field=w*np.prod((1+sqrt(r)*np.asarray(bits)*sig[:,:i])/2,axis=1)
                port=field.sum()
                mu=(field@sig[:,i])/port
                value+=port*mu**2/6
                z=(1+sqrt(r)*mu)/2
                chain+=port*(z*log(2*z)+(1-z)*log(2-2*z))
        same(chain,cost)
        assert value<=2*cost/(r*6)+1e-11
    print("six-symbol posterior prefixes",4*63)


def criteria():
    # Formal limits from the two-parameter counting floor in (22).
    count=0
    for a in range(0,31):
        for b in range(0,11):
            delta,lam=F(a,10),F(b,10)
            for C in (1,4,7,12):
                if delta<1:
                    assert (3-delta)/C>=3*(1-delta)/C
                if delta<3-lam:
                    for factor in (F(1,3),F(9,10),F(999,1000)):
                        g=factor*(3-lam-delta)/C
                        assert 3-lam-C*g>delta
                        count+=1
    print("strict exponent comparisons",count)
    # A finite-colour ferromagnet, number of colours depends on physical size.
    # q=2^{floor(R^1.5)}, links of unequal colour carry weight 2^{-R^7}.
    # Bound all nonconstant configurations by their total count times one
    # suppressed edge. The ground shift costs at most R^4*q*2^{-R^7}.
    for R in range(4,100,4):
        d=int(sqrt(R**3))
        assert d*R**4-R**7 < -R**7//2
        assert d+4*R.bit_length()-R**7<-R**7//2
    print("ordered spin shape control",24)


if __name__=="__main__":
    shifts()
    shapes()
    bands()
    signs()
    criteria()
    print("all independent finite checks passed")
