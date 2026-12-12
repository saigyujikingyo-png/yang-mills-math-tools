"""Finite diagnostics for the flux estimates. Python >=3.10 with NumPy."""
from itertools import product
from fractions import Fraction as F
from math import pi, prod, sqrt
import numpy as np

rng=np.random.default_rng(760122)

def omega(x):
    return 2*np.arcsinh(np.sqrt(np.maximum(0,x))*.5)

def rot(v):
    u,x,y,z=v/np.linalg.norm(v)
    J=np.array([[0,-z,y],[z,0,-x],[-y,x,0]])
    return np.eye(3)+2*(u*J+J@J)

def lattice(ns,mode):
    coords=list(product(*(range(k) for k in ns)))
    ids={v:i for i,v in enumerate(coords)}
    V=prod(ns)
    def shift(x,i):
        y=list(x)
        y[i]=(y[i]+1)%ns[i]
        return tuple(y)
    mats={}
    comp=[]
    for i,n in enumerate(ns):
        A=2*np.eye(3*V)
        for x in coords:
            y=shift(x,i)
            if mode==0:
                b=rot(rng.normal(size=4))
            elif mode==1:
                b=rot([np.cos(.7/n),np.sin(.7/n),0.,0.]) if i==0 else np.eye(3)
            else:
                b=rot([1.,.02,.01,.03] if i==1 else [1.,0.,.03,-.09])
            mats[x,i]=b
            il,jl=3*ids[x],3*ids[y]
            A[il:il+3,jl:jl+3]-=b
            A[jl:jl+3,il:il+3]-=b.T
        comp.append(A)
    p=np.array(coords)*2*pi/np.array(ns)
    def trace(theta=0.,i=0):
        return omega((2-2*np.cos(p+np.eye(3)[i]*theta/ns[i])).sum(axis=1)).sum()
    f=trace()
    D=omega(np.linalg.eigvalsh(sum(comp))).sum()-3*f
    U=[]
    for i,n in enumerate(ns):
        v=0.
        for x in coords:
            if x[i]:continue
            H=np.eye(3)
            for k in range(n):
                H=H@mats[x,i]
                x=shift(x,i)
            theta=np.arccos(np.clip((np.trace(H)-1)/2,-1.,1.))
            v+=2*(trace(theta,i)-f)
        U.append(v*n/V)
    assert min(U)>-1e-10 and D+1e-6>=max(U)
    if mode==1:
        assert abs(D-U[0])<1e-6
    else:
        assert D>max(U)+1e-3
    return D,max(U)

def gaussian():
    ratio=0
    for n in (3,8,40):
        for _ in range(8):
            C=rng.normal(size=(n-2,n))/sqrt(n)
            delta=10.**rng.uniform(-3,-.25)
            H=C.T@C+delta**2*np.eye(n)
            a,U=np.linalg.eigh(H)
            G=(U*np.sqrt(a+a*a/4))@U.T
            B=np.eye(n)+H/2+G
            R=np.linalg.inv(B)
            assert np.linalg.norm((np.eye(n)+H/2-R)-G)<2e-12
            assert abs(np.linalg.slogdet(B)[1]-omega(a).sum())<2e-11
            assert np.linalg.norm(R,2)<=1/(1+delta)+1e-12
            v=rng.normal(size=n)
            w=rng.normal(size=n)
            lhs=(w-v)@(w-v)+(v@H@v+w@H@w)/2+w@G@w-v@G@v
            rhs=(w-R@v)@B@(w-R@v)
            ratio=max(ratio,abs(lhs-rhs)/(1+abs(lhs)))
    assert ratio<4e-12
    return ratio

def schur(t,T):
    U=T[:2,2:]
    G=np.linalg.inv(t*np.eye(2)-T[2:,2:])
    return T[:2,:2]+U@G@U.T,-U@G@G@U.T

def budgets():
    # The exponents are affine in a. Check the endpoints exactly.
    def exponents(a):
        q=(4*a+F(2,3))/2
        return {
            'magnetic':F(2,3)-4*a,'soft':F(1,3)-a,
            'large step':F(1,2)-3*a,'root':1-F(11,2)*a,
            'endpoint1':1-5*a,'endpoint2':F(1,2)-3*a,
            'angular':1-3*a,'block ball':1-(q+3*a)/2,
            'junction':1-3*a,'block cost':q-4*a,
            'drift':1-q-2*a,'end move':2-q-3*a,
            'change':2-3*q,'fourth':2-2*q-4*a}
    r=exponents(F(0))
    t=exponents(F(1,6))
    assert min(r.values())>0 and min(t.values())==0
    for l in range(2,19):
        a=F(1,6)-F(1,6*2**l)
        for k,v in exponents(a).items():
            assert v==(1-6*a)*r[k]+6*a*t[k]>0
    print('aspect-independent exponents',len(r),'endpoint ties',sum(v==0 for v in t.values()))


def table(N,power,eps):
    """Positive kernel on (Z/N)^power times four internal states."""
    points=np.array(list(product(range(N),repeat=power)))
    val=np.minimum(points,N-points)
    a=(val*(N-val))/(N-1.)
    s=np.linalg.norm(a,axis=1)
    H=np.array([[2.,.33,.17,.31],[.33,1.,.18,.15],[.17,.18,.61,.08],[.31,.15,.08,.49]])
    V=np.array([[.8,.1,.17,.03],[.1,.2,.015,.04],[.17,.015,.01,.05],[.03,.04,.05,.13]])
    D=(eps**s)[:,None,None]*V
    D[0]=H
    phases=np.exp(2j*pi*(points@points.T)/N)
    T=np.einsum('ij,jab->iab',phases,D)
    assert np.max(abs(T.imag))<1e-13
    T=T.real
    T/=np.linalg.eigvalsh(T[0])[-1]
    ev=np.linalg.eigvalsh(T)
    assert min(ev[:,0])>0
    ds=-np.log(ev[:,-1])
    R,Rp=schur(1.,T[0])
    v=np.linalg.eigh(R)[1][:,-1]
    den=1-v@Rp@v
    assert den>1.01
    assert abs(den*np.linalg.norm(np.linalg.eigh(T[0])[1][:2,-1])**2-1)<1e-12
    vals=np.array([v@schur(1.,block)[0]@v/den for block in T])
    rates=(phases.conj()@vals)/len(vals)
    assert np.max(abs(rates.imag))<1e-12 and min(rates.real)>-1e-13
    approx=((1-phases.real)@rates.real)
    defect=np.max(abs(approx-ds))
    assert defect<80*eps**2
    kappa=(np.sin(points*pi/N)**2/np.sin(pi/N)**2).sum(axis=1)
    dev=np.max(abs(ds/ds[1]-kappa))
    assert dev<50*eps**min(.41,2*(N-2)/(N-1)-1 if N>=4 else .5)
    for x in (.03,.5,3.,9.):
        t=x/ds[1]
        twisted=phases@np.exp(np.log(ev)*t).sum(axis=1)
        assert min(twisted.real)>-2e-9
        assert np.max(abs(twisted-(phases@np.exp(-kappa*x))))<20*dev+1e-10
        heat=np.exp(-x*(np.sin(np.arange(N)*pi/N)**2/np.sin(pi/N)**2)).sum()**power
        assert abs(twisted[0]-heat)<10*dev+1e-9
    return defect,dev

if __name__=='__main__':
    if not __debug__:raise SystemExit('Assertions must be enabled')
    budgets()
    for ns in ((4,4,4),(4,5,6),(7,4,5)):
        print('axis force, bound',ns,[tuple(round(float(v),8) for v in lattice(ns,m)) for m in range(3)])
    print('Gaussian normalized residual',gaussian())
    for N,p in ((2,3),(3,3),(4,2),(5,2),(8,1)):
        values=np.array([table(N,p,e) for e in (1e-3,1e-4,1e-5)])
        assert values[2,1]<values[0,1]
        print(N,p,'last errors',values[-1])
    print('finite flux checks passed')
