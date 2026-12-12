"""Two direct evaluations of the variance identity and a momentum cover."""
from math import pi,log,ceil,floor,sqrt,exp
import numpy as np
from numpy.polynomial.hermite_e import hermegauss
from numpy.polynomial.legendre import leggauss
from fractions import Fraction as F

def moments(beta,H,n):
    z,w=hermegauss(n)
    w=w/(2*pi)**.5
    x=np.array([-1.,-1.,1.,1.])
    y=np.array([-1.,1.,-1.,1.])
    weights=np.exp(beta*x*y+H*(x+y))
    weights=weights/weights.sum()
    mu=sqrt(beta)*(x+y)
    df=sqrt(beta)*(x-y)*x
    def one(s):
        # Derivative with respect to the feature is computed by differentiating
        # its rational mixture, independently of the time derivative of energy.
        z1=z[None,:]+sqrt(s)*mu[:,None]
        wt=weights[:,None]*w[None,:]
        k=weights[:,None,None]*np.exp(-.5*(z1[None,:,:]-sqrt(s)*mu[:,None,None])**2)
        hist=k/k.sum(axis=0)
        def project(h):
            return (h[:,None,None]*hist).sum(axis=0)
        mean=project(x)
        a=project(df)
        b=2*sqrt(beta)*(project(y*x)-project(y)*mean)
        tangent=project(x*mu)-mean*project(mu)
        assert np.max(abs(a+b-tangent))<1e-13
        E=np.sum(wt*mean**2)-float(np.dot(weights,x))**2
        gain=np.sum(wt*tangent**2)
        linear=np.sum(wt*a**2)
        rem=np.sum(wt*b**2)
        return np.array([E,gain,linear,rem])
    var=one(1)[0]
    u,v=leggauss(48)
    acc=sum(w*one((s+1)/2)/2 for s,w in zip(u,v))
    return float(var),list(map(float,acc))

def verify():
    data=[]
    for beta,field in [(.035,0.),(.13,.12),(.25,-.18),(.42,.08)]:
        q,a=moments(beta,field,144)
        q2,b=moments(beta,field,224)
        assert np.max(abs(np.asarray(a)-b))<5e-11
        assert abs(q-a[1])<5e-11 and abs(q2-b[1])<5e-11
        assert a[3]>1e-9 and abs(a[2]-q)>1e-8
        data.append(dict(beta=beta,field=field,reflected=q,derivative=a[1],
                         current_only=a[2],omitted_square=a[3]))
    # Positive finite-rank heat kernel. Compute heat terminal contraction for
    # the four-cycle entropy with two different pairings, all prefix terms.
    from circle import make
    check=0
    for n in [2,3,4,6]:
        for seed in [2,7,11,65]:
            K,S,_=make(n,seed)
            k=K(.143)
            a=k[:,:,None,None]**2*k[None,None,:,:]**2/np.exp(2*S(.286))
            b=k[None,:,:,None]**2*k[:,None,None,:]**2/np.exp(2*S(.286))
            rho=np.sqrt(a*b)
            norm=rho.sum()
            rho=rho/norm
            D=lambda x,y: float(np.sum(x*np.log(x/y)))
            assert abs(D(rho,a)+log(norm))<1e-13 and abs(D(rho,b)+log(norm))<1e-13
            assert abs(log(norm)-S(.572)+2*S(.286))<1e-13
            for perm in ((0,1,2,3),(2,0,3,1),(3,2,1,0)):
                u,v=rho.transpose(perm),a.transpose(perm)
                prev=chi=0.
                for j in range(4):
                    x=u.reshape(n**j,n,-1).sum(axis=2)
                    y=v.reshape(n**j,n,-1).sum(axis=2)
                    X=x/x.sum(axis=1,keepdims=True)
                    Y=y/y.sum(axis=1,keepdims=True)
                    inc=np.sum(x*np.log(X/Y))
                    assert abs(prev+inc-D(x,y))<1e-13
                    prev+=inc
                    mix=.25
                    tail=np.sum(x.sum(axis=1)*np.sum(((1-mix)*X+mix/n)*np.log(((1-mix)*X+mix/n)/((1-mix)*Y+mix/n)),axis=1))
                    assert -1e-13<=tail<=(1-mix)*inc+1e-13
                    chi+=inc-tail
                assert -1e-13<=.25*D(rho,a)<=chi+1e-13
                assert abs(prev-D(rho,a))<1e-13
                check+=1
    count=0
    for length in range(8,404,4):
        for index in range(1,length//2+1):
            P=2*pi*index/length
            b=ceil(1/P)
            for j in range(index,min(2*index,length//2)+1):
                assert abs(np.sin(pi*j*b/length))>=1/3
                count+=1
    assert F(4608*4,2**17)<F(1,4)
    assert 2*np.log(2)>1
    return dict(gaussian_channel=data,four_slice_orders=check,nyquist_modes=count)
