#!/usr/bin/env python3
"""Checks for local switching, circle normalization, rare weights and the axial control."""
from fractions import Fraction as Q
from itertools import product
from math import comb, factorial, exp, log, sqrt, tanh
import numpy as np

def quat(a,b):
    s=1 if a*b>0 else -1
    a,b=abs(a),abs(b)
    if a==1 or b==1:
        return s*a*b
    if a==b:
        return -s
    return s*(1 if (a,b) in ((2,3),(3,4),(4,2)) else -1)*(9-a-b)

def inv(x):
    return x if abs(x)==1 else -x

def re(x):
    return x if abs(x)==1 else 0

def act(h,x):
    return tuple(quat(quat(h,u),inv(h)) for u in x)


def scalar():
    n=0
    for u in (Q(1,4),Q(1,12),-Q(1,5),-Q(1,16)):
        a=abs(u)
        B=(1+a)/(1-a)
        z=4*(1+a*a)/(a*(1-a)**2)
        assert 1+2*a*a*z/(1-a)**2==B**4
        for x,y in product((Q(j,5) for j in range(-5,6)),repeat=2):
            for i,j in product((Q(0),u),repeat=2):
                off=int(i==0)+int(j==0)
                on_x=(1+u*x)/(1-u*x)
                on_y=(1+u*y)/(1-u*y)
                ab=(1+j*x)*(1-i*y)/((1-i*x)*(1+j*y))
                assert ab>0 and ab*B**off>=on_x/on_y
                for sign in (-1,1):
                    aa=(1+sign*i*y)*(1+sign*j*x)/((1+sign*i*x)*(1+sign*j*y))
                    if off==1:
                        assert 1/B<=aa<=B
                    else:
                        assert aa==1
                n+=1
    print(n,"rational switch comparisons and 4 threshold identities")
    # With one inactive endpoint a bare v/v choice without damping
    # cannot have both same-side kernels bounded by the original.
    x,y,i,j=Q(1),Q(-1),Q(1,4),Q(0)
    r=(1-i*y)*(1-j*x)/((1-i*x)*(1-j*y))
    assert r==Q(5,3)
    print("one inactive endpoint, missing damping would cost",r)

def factors(x,beta,s,m,gamma):
    u=s/4
    F=((1+x)/2)**m if gamma else x**m
    base=(1+x)/2 if gamma else x
    v=.5 if gamma else 1.
    d=np.array([comb(m,h)*v**h*sqrt(factorial(h)/beta**h)*base**(m-h)
                for h in range(1,m+1)]).T
    G=d@d.T
    c=.5*np.log1p(2*u*u*np.diag(G)/(1-abs(u))**2)
    b=log((1+abs(u))/(1-abs(u)))
    on=c<=2*b
    t=np.where(on,u,0.)
    pay=np.where(on,c,b)
    fee=np.minimum(c,2*b)
    assert np.all(fee <= np.minimum(s*s*np.diag(G)/9,16*abs(s)/15)+1e-13)
    ell=np.log((1+u*F)/(1-u*F))
    def cross(z1,z2):
        t1=z1*t[:,None]
        t2=z2*t[None,:]
        inv=np.exp(-pay[:,None]-pay[None,:])/((1+t1*F[:,None])*(1+t2*F[None,:]))
        # Uncancelled derivative contraction and the extra direct-sum component.
        return inv*(1+t1*F[None,:]+t2*F[:,None]+
                    t1*t2*(np.outer(F,F)+G)+np.outer(t,t)*G)
    AA,BB,AB=cross(-1,-1),cross(1,1),cross(-1,1)
    assert max(abs(AA).max(),abs(BB).max())<=1+5e-12
    cert=np.exp(ell[:,None]-ell[None,:]-fee[:,None]-fee[None,:])
    assert np.all(AB+5e-12>=cert)
    return AA,BB,AB,cert,F,fee,on

def group(g):
    # Two loops with a shared Gauss action and a magnetic commutator.
    xs=list(product(g,repeat=2))
    n=len(xs)
    P=np.zeros((n,n))
    for i,x in enumerate(xs):
        for h in g:
            P[i,xs.index(act(h,x))]+=1/len(g)
    assert np.array_equal(P.T,P) and np.array_equal(P@P,P)
    W=np.array([exp(.45*re(quat(quat(quat(a,b),inv(a)),inv(b)))) for a,b in xs])
    X=np.array([[re(z) for z in x] for x in xs],dtype=float)
    gram=np.array([[sum(re(quat(inv(a),b)) for a,b in zip(x,y))
                    for y in xs] for x in xs],dtype=float)
    def project(K):
        return np.outer(W,W)*(P@K@P)
    num=mix=0
    for beta in (1.,2.,4.):
        K=np.exp(beta*(gram-2))
        T=project(K)
        scale=np.linalg.eigvalsh(T)[-1]
        T=T/scale
        for s in ((.35,-.75),(-1.,.6),(-.1,-.3)):
            tests=[factors(X[:,j],beta,s[j],(7,5)[j],j==0) for j in range(2)]
            mix+=sum(1 for f in tests if f[6].any() and not f[6].all())
            U,V,A,C=[project(K*tests[0][j]*tests[1][j])/scale for j in range(4)]
            assert np.linalg.eigvalsh(np.block([[U,A],[A.T,V]]))[0]>-2e-11
            assert np.all(A+1e-12>=C)
            f=sum(s[j]*tests[j][4] for j in range(2))/2
            fee=sum(z[5] for z in tests)
            lower=np.exp(f[:,None]-f[None,:]-fee[:,None]-fee[None,:])*T
            for N in (4,6,8):
                for k in range(1,N//2+1):
                    def ratio(M):
                        return np.trace(np.linalg.matrix_power(M,k)@np.linalg.matrix_power(T,N-k))/np.trace(np.linalg.matrix_power(T,N))
                    a=ratio(A); b=ratio(C)
                    assert -1e-12<b<=a+1e-11 and a<=1+1e-11
                    # Taylor expense at endpoints only, independent of k.
                    assert ratio(lower)*exp(-max(map(abs,s))*sum(x*x for x in s)/45)<=b+1e-11
                    num+=1
    assert mix>0
    print("group order",len(g),"Gauss dimension",round(np.trace(P)),"mixed switches",mix,"circle tests",num)

def posterior():
    num=0
    # Tiny transfer. Enumerate paths and a nonlinear noisy observation.
    for beta in (1.,2.,5.):
        states=np.array(list(product([-1.,1.],repeat=2)))
        path=np.array(list(product(range(4),repeat=4)))
        X=states[path]
        law=np.exp(beta*(X*np.roll(X,-1,axis=1)).sum((1,2))+.17*(X[:,:,0]*X[:,:,1]).sum(1))
        law/=law.sum()
        for k,m in product((1,2),(1,5,9)):
            V=(X[:,0,:]**m-X[:,k,:]**m)/2
            d=sum(comb(m,h)**2*factorial(h)*beta**(-h) for h in range(1,m+1))
            for rate in (.2,.7,.99):
                p=(1+rate*np.tanh(V[:,0]+.5*V[:,1]+X[:,2,:].prod(1)))/2
                joint=law[:,None]*np.column_stack([p,1-p])
                pm=joint.sum(0)
                a=(joint.T@V)/pm[:,None]
                info=(joint*np.log(joint/(law[:,None]*pm))).sum()
                energy=pm@(a*a).sum(1)/2
                for t in (1/256,1/16,.5,1.):
                    charge=2*k*min(t*d/9,16/15)
                    assert (1-t*t/45)*energy<=info/(2*t)+charge+1e-11
                    assert (1-t*t/45)*energy<=(info+log(2))/(2*t)+min(charge,1)+1e-11
                    num+=1
    print(num,"two-site posterior energy checks under dependent observations")

def rare():
    # Direct counting by Hamming weight at beta=4/9.
    for m in [1,8,64,256,1024]:
        mean=Q(0)
        for j in range(m+1):
            val=(Q(9,4)+Q(25,16)**j*Q(9,16)**(m-j)-int(j==m))/4
            mean+=Q(comb(m,j),2**m)*val
        assert 4*mean==Q(9,4)+Q(17,16)**m-Q(1,2)**m
    assert sqrt(5)+sqrt(3)<4
    print("rare-event example: 5 exact Hamming sums; mean d at m=1024 exceeds 1e26" if mean>10**26 else "mean d check")
    assert mean>10**26

def axial():
    assert sum(Q(14**j,factorial(j)) for j in range(41))>10**6
    assert Q(5,2*10**6)<Q(3,2**17)
    for L in (4,6,8,10,12):
        for r in (Q(1,3),Q(4,5),Q(23,24)):
            # Conditioning periodic Ising bonds on total product +1.
            a=b=Q(0)
            for j in range(0,L+1,2):
                z=Q(comb(L,j))*(1-r)**j*(1+r)**(L-j)
                a+=z*Q(4*j*(L-j),L*L*(L-1))
                b+=z
            assert a/b==(1-r*r)*(1-r**(L-2))/(L*(1+r**L))
    print("15 rational Nyquist identities for the flat axial model; strict shape separation")

if __name__=="__main__":
    scalar()
    group((1,-1))
    group((1,-1,2,-2,3,-3,4,-4))
    posterior()
    rare()
    axial()
    print("all checks passed")
