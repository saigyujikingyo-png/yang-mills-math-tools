"""Finite-law checks for ordinary prefixes, posterior reports and branch bounds."""
from fractions import Fraction as Q
from itertools import product
import numpy as np
from rotations import variance
from quadrature import loss


def conditional():
    # Three states. Independent latent c in each condition. R=y-i mod 3.
    rng=np.random.default_rng(264)
    maxerr=0.
    worst_slack=1.
    for trial in range(40):
        # A positive symmetric matrix with potentially negatively signed features.
        e=rng.uniform(-1,1,(3,3))
        T=(1+e@e.T/4)
        assert np.linalg.eigvalsh(T)[0]>0
        J=T**2/np.square(T).sum()
        lam=np.linalg.eigvalsh(np.sqrt(J)@np.sqrt(J).T)[-1]
        rho=J.sum(axis=1)
        post=J/rho[:,None]
        # Independent random readout labels with given nonuniform probability.
        w=rng.uniform(.04,1,3);w/=w.sum()
        plus=np.add.outer(np.arange(3),np.arange(3))%3
        rpost=post[:,plus]*w[None,None,:]
        den=rpost.sum(axis=2)
        lab=rpost/den[:,:,None]
        assert np.max(abs(den.sum(axis=1)-1))<1e-14
        q=rpost.mean(axis=0);q/=q.sum(axis=1,keepdims=True)
        full_aff=np.sqrt(post)@np.sqrt(post).T
        read_aff=np.sqrt(den)@np.sqrt(den).T
        delta=abs(den*3-1).max()
        v=np.maximum(0.,(3*den**2).sum(axis=1)-1).max()
        if delta<1:
            assert (1-read_aff).max()<=v/(2*(1-delta))+1e-14
        pre=np.ones_like(full_aff)-read_aff
        am=pre.copy()
        for r in range(3):
            cost=1-np.sqrt(lab[:,r,:])@np.sqrt(lab[:,r,:]).T
            pre+=np.sqrt(np.outer(den[:,r],den[:,r]))*cost
            am+=(den[:,r,None]+den[None,:,r])*cost/2
        maxerr=max(maxerr,float(abs(full_aff+pre-1).max()))
        assert np.min(am-pre)>-3.e-14
        assert lam>=1-rho@am@rho-1e-13
        info=(J*np.log(post/rho[None,:])).sum()
        d0=(rho[:,None]*den*np.log(3*den)).sum()
        d1=(rho[:,None,None]*rpost*np.log(lab/q[None,:,:])).sum()
        chi=(rho[:,None,None]*den[:,:,None]*(lab-q[None,:,:])**2/q[None,:,:]).sum()
        assert -np.log(lam)<=info+1e-14 and info<=d0+d1+1e-14
        assert d0<=np.log1p(v)+1e-14 and d1<=np.log1p(chi)+1e-14
        for x,r in product(range(3),repeat=2):
            g0=lab[x,r]
            a=rng.uniform(.12,.89,3)
            joint=np.array([g0*a,g0*(1-a)])
            pi=joint.sum(axis=1)
            g=joint/pi[:,None]
            K=.45*np.eye(2)+.55*np.ones((2,1))*pi
            err0=(((g0-q[r])**2)/q[r]).sum()
            last=1.e20
            for j in (0,1,2,5,9):
                m=np.linalg.matrix_power(K,j)@g
                z=(pi[:,None]*(m-q[r])**2/q[r]).sum()
                assert err0<=z+1e-13 and z<=last+1e-13
                diff=z-err0-(pi[:,None]*(m-g0)**2/q[r]).sum()
                maxerr=max(maxerr,abs(float(diff)))
                last=z
        worst_slack=min(worst_slack,float(info+np.log(lam)))
    assert maxerr<1.e-13
    # On two states and a deterministic flip successive centered reads multiply
    # to -1. The true expectation is zero and its square is also zero.
    assert np.mean(np.array([1,-1])*np.array([-1,1]))==-1
    return dict(laws=40,branch_checks=1800,max_residual_bound='1e-13',
                info_minus_log_cost_min=round(worst_slack,10))


def fair():
    # Exact two-state swap equality with rational likelihood ratio squares.
    for k in range(1,101):
        u=Q(2*k,1+k*k)
        d=(1-u*u)/(3+u*u)
        h=(u*u+1)/(u*u+3)
        assert d==1-2*h and u*u==(1-3*d)/(1+d)
        x=Q(k*k,k*k+1)
        assert h==x/(1+2*x)+(1-x)/(1+2*(1-x))
    p=Q('.93672')
    assert (1-p*p)/(3+p*p)==Q(19149319,605850681)
    return dict(fair=100,threshold=str((1-p*p)/(3+p*p)))


def report():
    charges=[]
    for b,limit in ((Q('2.299188'),Q('2.82e-9')),(Q('2.510363'),Q('2.076e-8'))):
        v=variance(10,b)
        e=loss(10,b,3457)['one_link']
        cost=3457*v/(2*(1-e))
        assert cost<limit
        charges.append(str(limit))
    return {'fair':fair(),'rotation_charge_lt':charges,'posterior':conditional()}


if __name__=='__main__':
    print(report())
