"""Sewing on a true closed path. Exact summation of the unobserved middle state."""
import numpy as np
from math import exp,log,sqrt,acos
from circle import make
from numpy.polynomial.legendre import leggauss

def verify():
    trials=0
    lens=[]
    errs=[]
    for l in (3,4,5):
        for s in (22,33,44):
            # A nonconstant positive potential prevents trivial stationary row sums.
            K,_,_=make(l,s)
            rng=np.random.default_rng(s)
            h=np.exp(rng.normal(size=l)*.3)
            T=h[:,None]*K(.21)*h[None,:]
            T=T/np.linalg.eigvalsh(T)[-1]
            step=lambda n:np.linalg.matrix_power(T,n)
            n=6
            z=lambda m:np.trace(step(m))
            Z0,Z1,Z2=z(2*n),z(2*n-1),z(2*n-2)
            a=Z1/sqrt(Z0*Z2)
            # Counting measure on the middle state, hence the extra factor l.
            prob=T[:,:,None]*T[None,:,:]
            O=T[:,None,:]/(l*prob)
            assert abs(np.sum(prob*O,axis=1)-T).max()<1e-13
            def vector(u):
                X=prob*O**u
                return step(2)@X.sum(axis=1)@step(2),step(2)@(X*np.log(O)).sum(axis=1)@step(2)
            x,w=leggauss(48)
            length=0
            for u,v in zip((x+1)/2,w/2):
                A,B=vector(u)
                den=(A*A).sum()
                cost=(B*B).sum()/den-((A*B).sum()/den)**2
                tang=(B-A*(A*B).sum()/den)/sqrt(den)
                errs.append(abs((tang*tang).sum()-cost))
                length+=v*np.linalg.norm(tang)
            assert acos(min(1,a))<=length+1e-11
            lens.append(length)
            for r in (.63,1.,sqrt(Z0/Z2),1.6):
                normal=Z0+2*r*Z1+r*r*Z2
                p=np.array([[Z0,r*Z1],[r*Z1,r*r*Z2]])/normal
                mean=p[1].sum()
                cov=p[1,1]-mean**2
                assert abs(log(1+cov/p[0,1]**2)+2*log(a))<1e-13
                if abs(p[0,0]-p[1,1])<1e-13:
                    assert abs(16*cov-4*(1-a)/(1+a))<2e-13
                # One outside arm and a nested pair within the marked arm.
                mixture=lambda d:step(d)+r*step(d-1)
                recip=mixture(n)
                means=lambda d:r*step(d-1)/mixture(d)
                prev=cov
                total=0.
                for d in (6,4):
                    outer=step(n-d)@recip
                    joint=np.einsum('ij,ik,kh,hj->ijkh',outer,T,mixture(d-2),T)/normal
                    assert abs(joint.sum()-1)<3e-13
                    v=means(d-2)
                    u=means(d)
                    assert abs((joint*v[None,None,:,:]).sum(axis=(2,3))-u*joint.sum(axis=(2,3))).max()<2e-13
                    var=float(np.sum(joint*(v[None,None,:,:]-mean)**2))
                    inc=float(np.sum(joint*(v[None,None,:,:]-u[:,:,None,None])**2))
                    assert abs(var-prev-inc)<3e-13
                    total+=inc
                    prev=var
                assert abs(cov-prev+total)<4e-13
                trials+=1
    return dict(label_weights=trials,derivative_checks=len(errs),speed_error=max(errs),
                largest_length=max(lens))
