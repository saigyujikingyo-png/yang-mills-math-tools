"""Direct closed-circle checks for true endpoint products with a nonconstant field."""
from math import exp,log,sqrt,sinh,tanh
import numpy as np
from scipy.linalg import expm

def make(n,seed):
    rng=np.random.default_rng(seed)
    A=rng.uniform(.015,.09,(n,n))
    A=(A+A.T)*.5
    A=A-np.diag(A.sum(1)+rng.uniform(.02,.15,n))
    A-=np.linalg.eigvalsh(A).max()*np.eye(n)
    values=-np.linalg.eigvalsh(A)
    cache={0:np.eye(n)}
    def K(t):
        if t not in cache:
            assert t>0
            V=expm(t*A)
            assert V.min()>0
            cache[t]=(V+V.T)/2
        return cache[t]
    return K,values

def norm(a,b):
    assert abs(a.sum()-1)<2e-11 and abs(b.sum()-1)<2e-11
    return float(np.sum((np.sqrt(a)-np.sqrt(b))**2))

def bands(n,seed,w,d,L):
    R=2*L
    h=2*d
    b=L-w-d
    c=b+2*d
    K,E=make(n,seed)
    F=lambda t:log(np.trace(K(t)))
    Z=np.trace(K(R))
    # Density axes x,z,y,zprime.
    p=np.einsum('xz,zy,yt,tx->xzyt',K(w),K(b),K(w),K(c))/Z
    q=np.einsum('xz,zy,yt,tx->xzyt',K(w),K(c),K(w),K(b))/Z
    h4=norm(p,q)
    h3=norm(p.sum(-1),q.sum(-1))
    J=np.sqrt(K(b+w)*K(c+w))
    B=K(w)@np.sqrt(K(b)*K(c))
    assert abs(h3-2+2*(J*B).sum()/Z)<2e-12
    assert abs(h4-2*h3+2*((J-B)*(J-B.T)).sum()/Z)<2e-12
    assert h3<=h4+1e-12 and h4<=2*h3+1e-12
    # The actual antipodal completion and the two independent arms.
    H=Hswap=0.
    for x in range(n):
        for y in range(n):
            pair=K(w)[x,:,None]*K(b)*K(d)[None,:,y]/K(L)[x,y]
            rho=K(L)[x,y]**2/Z
            H+=rho*norm(pair,np.outer(pair.sum(1),pair.sum(0)))
            root=np.sqrt(pair)
            Hswap+=2*rho*(1-np.linalg.norm(root@root.T)**2)
    a=np.einsum('ab,cd,ac,bd->abcd',K(2*w),K(2*d),K(b),K(b))/Z
    sw=norm(a,a.swapaxes(2,3))
    assert abs(sw-Hswap)<4e-12
    assert h3<=H+2e-12 and H<=sw+2e-12 and sw<=4*H+2e-12
    def crossed(r):
        T=K(r)
        M=np.kron(T,T)
        M2=M.reshape(n,n,n,n).swapaxes(2,3).reshape(n*n,n*n)
        return .5*(M-M2)**2/(M+M2)
    start=K(2*w).flatten()
    end=K(2*d).flatten()
    middle=b//2
    two=start@crossed(middle)@crossed(b-middle)@end/Z
    one=start@crossed(b)@end/Z
    fine=start@np.linalg.matrix_power(crossed(1),b)@end/Z
    assert one<=two+1e-13 and two<=fine+1e-13 and fine<=1+1e-13
    assert one<=sw+1e-13 and sw<=2*one+1e-13
    # Same three lengths and the additional integer buffer.
    upper=[]
    for width in [2*w+h,2*w+5*h]:
        if width>=R:continue
        m=(F(R-width)-F(R+width))/(2*width)
        A=K(b)*exp(m*(b-L))/sqrt(Z)
        B=K(c)*exp(m*(c-L))/sqrt(Z)
        U=(A+B)/2
        T=K(w)*exp(m*w)
        M=np.sqrt(A*B)
        assert abs((A*(T@B@T)).sum()-1)<2e-12
        assert abs(h4-2+2*(M*(T@M@T)).sum())<2e-12
        curv=F(R-width)+F(R+width)-2*F(R)
        delta=2*np.expm1(curv/2)
        assert h4<=2*delta+2e-12
        assert .75*np.linalg.norm(A-B)**2+np.linalg.norm(T@U@T-U)**2<=delta+2e-12
        upper.append(h4/(2*delta))
    return [h4,h3,H,sw,one,two,fine,max(upper)]

def sharp_grid():
    trials=0
    maxrat=0
    for n in [1,2,3,7,13,32,100,500]:
        for u in np.linspace(.0001,9.,35):
            for ratio in [0.,.05,.5,1.,5.,10.]:
                v=u/n
                x=ratio*v
                d=2*sinh((2*n+.5)*v+x)
                assert 2*exp(x)*sinh(v/2)<=d/(4*n+1)+1e-12
                for j in (2,3):
                    ans=exp((n+.5)*v+x)*(-np.expm1(-v))**j
                    assert ans*n**j<=(2 if j==2 else 6)*d+2e-10
                    trials+=1
        # Test arbitrary nonnegative discrete data with exact zeros in either cell.
        rng=np.random.default_rng(104+n)
        js=np.arange(-n,n+2)
        for _ in range(32):
            row=abs((js-rng.uniform(-1,2))**2+rng.uniform(-.8,.8))
            if _%3==0:row[n+_%2]=0.
            M=abs(np.diff(row,n=2)).max()
            a,b=row[n:n+2]
            r=.5*(sqrt(a)-sqrt(b))**2
            rat=r/(M+abs(a-b)/(n+1))
            assert rat<=1+1e-10
            maxrat=max(rat,maxrat)
    return dict(spectral_multipliers=trials,pointwise=256,ratio=float(maxrat))

def verify():
    cases=[bands(n,s,w,d,L) for n in (2,3,5,6) for s in range(4)
           for w,d,L in ((1,1,6),(2,1,8),(1,2,9),(2,3,12),(1,1,15))]
    return dict(circles=len(cases),worst_h_to_bound=max(x[-1] for x in cases),
                example=cases[42],sharp=sharp_grid())
