#!/usr/bin/env python3
"""Check the ordinary screw, reflected replicas and conditional signs.
Small integer tests plus independent floating transfer at width eight.
"""
from itertools import product
from math import prod, log
from fractions import Fraction as F
import numpy as np


def spins(n):
    return np.array(list(product((-1,1),repeat=n)),int)


def power(A,n):
    return np.linalg.matrix_power(A,n)


def cyl(n):
    x=spins(n)
    left=(x[:,None,:]==x[None,:,:]).sum(axis=2)
    # u=y+z increases by one. A z edge keeps y, a y edge increments y.
    right=(x[:,None,:]==np.roll(x,-1,axis=1)[None,:,:]).sum(axis=2)
    within=(x==np.roll(x,1,axis=1)).sum(axis=1)
    D=2**(left+right)
    T=2**(within[:,None]+left)
    return x,D,T


def ordinary4():
    # For a single spectator spin layer the coefficients are exact integers.
    x,D,T=cyl(4)
    D,T=D.astype(object),T.astype(object)
    z=power(T,4).trace()
    assert z==power(D,4).trace()
    zfree=power(D@D.T,2).trace()
    # Rows of length 8, propagated twice, then translated by +/-2.
    y,_,U=cyl(8)
    U=U.astype(object)
    index={tuple(s):j for j,s in enumerate(y)}
    twist=np.array([index[tuple(np.roll(s,2))] for s in y])
    def trace2(A,p):
        return np.sum(A*(A[:,p].T))
    assert zfree==trace2(U,twist)
    zrect=trace2(U,np.arange(256))
    assert z<zfree<zrect<=power(T,2).trace()**2
    # A +/- pair in y at z=0, reproduced as two distinct diagonal strips.
    a=(D*x[:,1][None,:])@D
    b=(D*x[:,-1][None,:])@D
    yscaled=(T*x[:,0][None,:])@T
    assert (a@b).trace()==(yscaled@yscaled).trace()
    assert (a@b).trace()**2<=(a@a.T).trace()*(b@b.T).trace()
    # Identify the untwisted u replica with the shifted y trace. Original spin
    # at (y,z)=(1,0) and its u=0 mirror at (0,-1).
    B=U*y[:,-1,None]
    C=U*y[:,0,None]
    # With rows numbered by y=0,1, the closure reads z -> z-2.
    assert (a@a.T).trace()==np.sum(B*C[:,twist].T)
    print("width4 integer spin traces ordinary, diagonal, rectangle",z,zfree,zrect)
    # The single-site transverse Z2 Wilson reduction has two independent spin
    # layers and a common y,z plaquette factor at fixed area.
    print("reduced Z2 Wilson H",float(2*log(zrect/z)))
    print("strict cost if screw omitted",float(2*log(zfree/z)))


def joint8():
    L=8
    x,D,T=cyl(L)
    D,T=D.astype(float)/2**(2*L),T.astype(float)/2**(2*L)
    H=power(T,4)
    z=np.trace(H@H)
    assert abs(np.trace(power(D,8))/z-1)<1e-10
    free=np.trace(power(D@D.T,4))
    assert free/z>1
    A=[D@D,(D*x[:,1][None,:])@D,(D*x[:,-1][None,:])@D]
    B=[np.trace(power(a@a.T,2))**.25 for a in A]
    assert abs(B[0]**4/free-1)<1e-10
    marks=(0,4)
    R=x[:,marks]
    # Conditional law at y=1 given y=0 and y=4.
    prob=H*H.T/z
    prior=power(T,3)
    for r in (.1,.25,.5,.9):
        diag=0.
        straight=0.
        for f,g in product((0,1),repeat=2):
            word=(x[:,0]**f)*(x[:,4]**g)
            m=(T*word[None,:])@prior
            # m/H is the conditional mean. Trace the mirror with correct T.
            m1=(prior*word[None,:])@T
            cond=np.sum(prob*(m/H)**2)
            assert abs(cond-np.trace(m@m1)/z)<1e-10
            inds=(f,2*g,g,2*f)
            val=np.trace(A[inds[0]]@A[inds[1]]@A[inds[2]]@A[inds[3]])
            assert val<=prod(B[i] for i in inds)*(1+1e-10)
            assert abs(val/z-cond)<1e-10
            diag+=r**(f+g)*val/z
            straight+=r**(f+g)*cond
        col=0.
        KL=0.
        for signs in product((-1,1),repeat=2):
            v=np.prod(1+np.sqrt(r)*np.asarray(signs)[None,:]*R,axis=1)/4
            pb=((T*v[None,:])@prior)/H
            col+=4*np.sum(prob*pb**2)
            KL+=np.sum(prob*pb*np.log(4*pb))
        assert max(abs(col-straight),abs(diag-straight))<1e-10
        assert 0<KL<=log(col)
        print("width8 sign r",r,"row KL %.8f log collision %.8f"%(KL,log(col)))


def geometric():
    count=circles=0
    for grid in (1,3,5,35,105,315):
        for R in (1200,1604,3204,4892,8112,15996):
            for b0 in (12,19,26,53):
                m=2*((R+2*b0-1)//(2*b0))
                b=8*((R*grid+8*m-1)//(8*m))
                P=m*b
                assert P>=R*grid and P-R*grid<8*m
                assert m%2==0 and b%8==0
                for j in range(m//2):
                    # At consecutive active z locations each of m slabs
                    # receives exactly one insertion when every second cut
                    # is occupied.
                    assert ((2*j*b+b//4)%P)//b==2*j
                    assert ((2*j*b-b//4)%P)//b==(2*j-1)%m
                for a in (b//4,3*b//4):
                    y=sorted([((2*j*b+s*a+a)//2)%(P//2)
                              for j in range(m//2) for s in (-1,1)])
                    gap=[v-u for u,v in zip(y,y[1:]+[y[0]+P//2])]
                    assert sorted(gap)==[b//4]*(m//2)+[3*b//4]*(m//2)
                    assert all(g-b//8>=b//8 for g in gap)
                    assert m*(b//8)+sum(g-b//8 for g in gap)==P//2
                    count+=m
                circles+=1
    print("integer replica placements",count,"periods",circles)


def parity():
    # U_{ij}=a_i b_j, independent a,b. Reflection swaps i,j.
    # An extra iid sign of mean 1/2 at each site ensures full support.
    Fp=((3,1),(3,2))
    Gp=((1,0),(2,0))
    def gap(a,b):
        pairs=tuple((j,i) for i,j in a)+b
        out=F(0)
        for bits in product((-1,1),repeat=8):
            out+=F(prod(bits[i]*bits[4+j] for i,j in pairs),256)
        return out*F(1,2)**sum(pairs.count(p)%2 for p in set(pairs))
    rows=[[gap(a,b) for b in (Fp,Gp)] for a in (Fp,Gp)]
    assert rows==[[0,F(1,16)],[F(1,16),0]]
    print("full-support product signs, diagonal Gram det", -F(1,256))


if __name__=="__main__":
    ordinary4()
    joint8()
    geometric()
    parity()
    print("all diagonal and conditional checks passed")
