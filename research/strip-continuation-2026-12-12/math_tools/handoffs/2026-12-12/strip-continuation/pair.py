"""Four true sections, regression in the logarithmic mean and a sharp obstruction."""
import numpy as np
from fractions import Fraction as F
from circle import make,H

def logmean(p,q):
    a=np.log(p)-np.log(q)
    m=.5*(p+q)
    eq=np.abs(a)<1e-7
    ret=m.copy()
    ret[~eq]=(p[~eq]-q[~eq])/a[~eq]
    ret[eq]=m[eq]*(1-a[eq]**2/12)
    return ret

def fit(m,l,z):
    n=len(m)
    A=np.repeat(np.eye(n),n,axis=0)
    B=np.tile(np.eye(n),(n,1))[:,:-1]
    H=np.hstack([A,B])
    coef=np.linalg.lstsq(np.sqrt(l.reshape(-1,1))*H,np.sqrt(l.ravel())*z.ravel(),rcond=None)[0]
    a,b=coef[:n,None],np.r_[coef[n:],0][None,:]
    c=np.sum(m*(b-a))/(2*np.sum(m))
    a,b=a+c,b-c
    res=l*(z-a-b)
    assert max(abs(res.sum(axis=0)))<2e-12 and max(abs(res.sum(axis=1)))<2e-12
    return a,b

def verify():
    count=0
    terms=0
    mx=0.
    lawgap=[]
    for n in range(2,7):
        for seed in (1,13,77):
            K,S,e=make(n,seed)
            rng=np.random.default_rng(89*seed+n)
            for a,b,c,d in ((.25,.75,1.,.5),(.1,.2,1.15,1.25),(.01,.5,2.,.8)):
                # p uses coordinates x, x', y, v. U is in the unaltered c-arc.
                p=K(a)[:,:,None,None]*K(b)[None,:,:,None]*K(c)[None,None,:,:]*K(d)[:,None,None,:]/np.exp(S(a+b+c+d))
                q=p.transpose(1,0,2,3)
                assert abs(p.sum()-1)<1e-13
                m=(p+q)/2
                r=(p-q)/(p+q)
                lam=logmean(p,q)
                assert np.max(abs(lam*(np.log(p)-np.log(q))-(p-q)))<1e-14
                f=rng.uniform(-1,1,size=(n,3))
                u=np.stack([K(c/2)@np.diag(v)@K(c/2)/K(c) for v in f.T],axis=2)
                # A genuine negative-arm reference, evaluated at both ends.
                p0=np.stack([K(d*.25)@np.diag(v)@K(d*.75)/K(d) for v in f.T],axis=2)
                w=p0[None,:,:,:]-p0[:,None,:,:]
                score=np.einsum('ijvl,yvl->ijyv',w,u)
                pb=p.sum(axis=2,keepdims=True)
                qb=q.sum(axis=2,keepdims=True)
                rb=(pb-qb)/(pb+qb)
                target=np.sum(np.minimum(pb,qb)*(np.sum(p*score,axis=2,keepdims=True)/pb-np.sum(q*score,axis=2,keepdims=True)/qb))
                z=2*(score-(m*score).sum(axis=2,keepdims=True)/m.sum(axis=2,keepdims=True))/(1+abs(rb))
                assert abs((m*r*z).sum()-target)<2e-13
                assert (m*z*z).sum()<=4*(p*score*score).sum()+2e-13
                charge=0.
                direct=0.
                wrong=0.
                for i in range(n):
                    for j in range(n):
                        M,L,Y=m[i,j],lam[i,j],z[i,j]
                        a0,b0=fit(M,L,Y)
                        charge+=(M*(a0**2+b0**2)).sum()
                        direct+=(M*r[i,j]*(a0+b0)).sum()
                        a1,b1=fit(M,M,Y)
                        wrong+=(M*r[i,j]*(a1+b1)).sum()
                        terms+=1
                assert abs(direct-target)<2e-13
                mx=max(mx,abs(direct-target))
                lawgap.append(abs(wrong-target))
                assert target**2<=(H(pb,qb)+H(p.sum(axis=3),q.sum(axis=3)))*charge+2e-13
                count+=1
    assert max(lawgap)>1e-10
    for j in range(1,41):
        rho=1-F(1,2**j)
        l=F(1,4)
        rm=pa=pb=cost=0
        for y in (-1,1):
            for v in (-1,1):
                m=(1+rho*y*v)/4
                rm+=m*l**2*(y-v)**2
                pa+=m*(l*(1-rho)*y)**2
                pb+=m*(l*(1-rho)*v)**2
                cost+=m*(y-rho*v)**2
        assert rm==2*l*l*(1-rho)
        assert pa+pb==(1-rho)*rm
        assert cost==1-rho*rho
    return dict(circles=count,regressions=terms,exact_obstructions=40,
                maximum_absolute_error=mx,using_arithmetic_mean_can_miss=max(lawgap))
