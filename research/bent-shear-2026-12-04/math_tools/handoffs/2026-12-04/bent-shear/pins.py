"""A two-Gaussian conditional estimator for a six-link SU(2) folded Wilson loop."""
from fractions import Fraction as F
from math import factorial
from itertools import product

import numpy as np
from scipy.special import ive

ONE=np.array([1.,0.,0.,0.])
BASIS=np.eye(4)


def mul(a,b):
    a0,a1,a2,a3=a;b0,b1,b2,b3=b
    # Same Pauli convention as slabs/heatbath.cpp.
    return np.array([a0*b0-a1*b1-a2*b2-a3*b3,a0*b1+a1*b0+a2*b3-a3*b2,
                     a0*b2-a1*b3+a2*b0+a3*b1,a0*b3+a1*b2-a2*b1+a3*b0])


def conj(a):return a*np.array([1,-1,-1,-1])


def compose(a):
    v=ONE
    for q in a:v=mul(v,q)
    return v


def path(site,steps,L):
    out=[];s=np.array(site)
    for a in steps:
        d=abs(a)-1;sign=1 if a>0 else -1
        if sign<0:s[d]=(s[d]-1)%L
        out.append(((tuple(s),d),sign))
        if sign>0:s[d]=(s[d]+1)%L
    return tuple(out)


def values(f,word):
    return [f[e] if sign==1 else conj(f[e]) for e,sign in word]


def trace(f,word):return compose(values(f,word))[0]


def extract(f,L,u,d,delta,beta):
    """Four equal axes here are (x,y,z,time); directions d=0,1 and delta=±1."""
    assert d in (0,1) and delta in (-1,1) and len(u)==4
    e=delta*(2-d)
    wings=path(u,[3,d+1,-3],L)+path(u,[e,d+1,-e],L)
    index={edge:(j,sign) for j,(edge,sign) in enumerate(wings)}
    assert len(index)==6
    affected={}
    for edge in index:
        site,axis=edge
        for k in range(4):
            if k==axis:continue
            i,j=sorted((axis,k))
            for offset in (0,-1):
                base=list(site);base[k]=(base[k]+offset)%L
                word=path(base,[i+1,j+1,-i-1,-j-1],L)
                affected[tuple(base),i,j]=word
    groups={}
    for word in affected.values():
        active=tuple(sorted(index[edge][0] for edge,_ in word if edge in index))
        groups.setdefault(active,[]).append(word)
    assert set(k for k in groups if len(k)>1)=={(0,1,2),(3,4,5),(0,3),(2,5)}
    fields=np.zeros((6,4));rot=[]
    current=dict(f)
    def replace(j,x):
        key,sign=wings[j];current[key]=x if sign==1 else conj(x)
    for j in range(6):
        for i,v in enumerate(BASIS):
            replace(j,v);fields[j,i]=beta*sum(trace(current,w) for w in groups[j,])
    for a,b in ((0,3),(2,5)):
        (w,)=groups[a,b];o=np.empty((4,4))
        for j,x in enumerate(BASIS):
            for k,y in enumerate(BASIS):
                replace(a,x);replace(b,y);o[j,k]=trace(current,w)
        np.testing.assert_allclose(o.T@o,np.eye(4),atol=3e-14,rtol=0)
        rot.append(o)
    return np.array(values(f,wings)),fields,np.array(rot),f[(tuple(u),d)],wings,list(affected.values())


def polynomial(beta,n):
    # Chebyshev U coefficients of sum_{k<=n} (beta*(1+t))^k/k!.
    cur=np.array([1.]);total=np.zeros(n+1);total[0]=1
    for k in range(1,n+1):
        nxt=np.zeros(k+1);nxt[:-1]+=cur;nxt[1:]+=cur/2;nxt[:-2]+=cur[1:]/2
        cur=nxt*(beta/k);total[:k+1]+=cur
    return total


def wing(seam,fields,beta,degree=40):
    if not 0<beta<=3 or degree<1:raise ValueError("require 0 < beta <= 3 and positive degree")
    r=np.linalg.norm(fields,axis=1);order=np.arange(degree+2)
    pole=ONE;moments=np.ones(degree+2)
    for h,n in zip(fields,r):
        if n==0:
            moments[1:]=0
        else:
            pole=mul(pole,h/n)
            moments*=ive(order+1,n)/ive(1,n)
    u=seam@pole
    cheb=np.ones(degree+2);der=np.zeros_like(cheb)
    cheb[1]=2*u;der[1]=2
    for j in range(2,len(cheb)):
        cheb[j]=2*u*cheb[j-1]-cheb[j-2]
        der[j]=2*cheb[j-1]+2*u*der[j-1]-der[j-2]
    z=polynomial(beta,degree)
    axial=np.zeros(degree+2);axial[1:]+=z/2;axial[:-2]+=z[1:]/2
    primitive=polynomial(beta,degree+1)/beta
    norm=z@(moments*cheb)[:-1]
    mean=((axial@(moments*cheb))*seam+(primitive@(moments*der))*(pole-u*seam))/norm
    if not np.isfinite(mean).all() or norm<1-1e-11 or np.linalg.norm(mean)>1+1e-10:
        raise ArithmeticError("insufficient floating-point accuracy for this input")
    return mean


def conditional(seam,actual,external,rotations,beta,noise,degree=40):
    """noise must be a fresh pair of independent standard normal four-vectors."""
    h=external.copy()
    for k,(i,j) in enumerate(((0,3),(2,5))):
        o=rotations[k];pin=noise[k]+np.sqrt(beta)*(actual[i]+o@actual[j])
        h[i]+=np.sqrt(beta)*pin;h[j]+=np.sqrt(beta)*(o.T@pin)
    return float(wing(seam,h[:3],beta,degree)@wing(seam,h[3:],beta,degree))


def check_pin_law():
    """Scalar six-sign control for the distinction between bare and tilted pins."""
    beta=1.1
    h=np.array([.7,-.15,.4,-.45,.7,.25])
    wing_states=np.array(list(product((-1.,1.),repeat=3)))
    trac=wing_states.prod(axis=1)
    a=np.exp(wing_states@h[:3]+beta*trac)
    b=np.exp(wing_states@h[3:]+beta*trac)
    weight=a[:,None]*b[None,:]*np.exp(beta*(np.outer(wing_states[:,0],wing_states[:,0])
                                            -np.outer(wing_states[:,2],wing_states[:,2])))
    exact=(trac@weight@trac)/weight.sum()
    nodes,weights=np.polynomial.hermite.hermgauss(42)
    pins=np.array(list(product(nodes,nodes)))*np.sqrt(2*beta)
    prior=np.outer(weights,weights).ravel()/np.pi
    ax=np.exp(pins@wing_states[:,[0,2]].T)*a
    by=np.exp((pins*[1,-1])@wing_states[:,[0,2]].T)*b
    total=ax.sum(axis=1)*by.sum(axis=1)
    conditional_means=(ax@trac)*(by@trac)/total
    tilted=(prior*total)@conditional_means/(prior@total)
    bare=prior@conditional_means
    assert abs(tilted-exact)<3e-14 and abs(bare-exact)>1e-3
    return {"enumerated_states":64,"quadrature_order":42,
            "tilted_absolute_error_below":3e-14,"bare_absolute_error_above":1e-3}


def verify_pins():
    rng=np.random.default_rng(81107513)
    def haar(shape):
        v=rng.normal(size=(*shape,4));return v/np.linalg.norm(v,axis=-1,keepdims=True)
    L=4;beta=2.299188
    arr=haar((L,L,L,L,4))
    f={(u,d):arr[u+(d,)] for u in np.ndindex(L,L,L,L) for d in range(4)}
    max_error=0;pin_values=[]
    for loc in ((0,1,2,3),(3,3,3,0)):
        for d,sign in ((0,-1),(0,1),(1,-1),(1,1)):
            x,h,o,k,words,faces=extract(f,L,loc,d,sign,beta)
            def action(v):
                return np.sum(v*h)+beta*(k@(compose(v[:3])+compose(v[3:]))+
                                      v[0]@o[0]@v[3]+v[2]@o[1]@v[5])
            original=sum(trace(f,w)*beta for w in faces)
            for _ in range(8):
                v=haar((6,));alternative=dict(f)
                for a,(key,sgn) in zip(v,words):alternative[key]=a if sgn==1 else conj(a)
                error=abs(sum(trace(alternative,w)*beta for w in faces)-original-action(v)+action(x))
                max_error=max(max_error,error)
            noise=rng.normal(size=(2,4))
            read=conditional(k,x,h,o,beta,noise)
            assert abs(read-conditional(k,x,h,o,beta,noise,32))<3e-11
            pin_values.append(read)
    assert max_error<2e-13 and np.max(abs(np.array(pin_values)))<=1
    # If one external link is Haar, its independent product is Haar.
    for b in (.25,2.299188,3.):
        h=haar((3,))*7;h[1]=0
        np.testing.assert_allclose(wing(ONE,h,b),ONE*ive(2,b)/ive(1,b),rtol=0,atol=3e-14)
    tail=F(4*6**41,factorial(41))/(1-F(6,42))
    assert tail<F(112,10**19)
    return dict(substitutions=64,actual_layouts=len(pin_values),uniform_math_tail=str(tail),
                tail_upper=1.12e-17,pin_law_control=check_pin_law())


if __name__=="__main__":print(verify_pins())
