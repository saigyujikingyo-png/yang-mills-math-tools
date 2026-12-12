"""Small nontrivial Wilson gauge quotient and the exact two-scale test."""
import itertools
from math import log,log1p,exp,cosh,acosh,asinh,sqrt
import numpy as np

def z2():
    # 2x2 periodic spatial lattice, independent directed positive bonds.
    # Fix the tree 0->1, 0->2, 1->3. Four original Haar variables remain
    # on each temporal column step, including the redundant common sign.
    signs=lambda n: np.array(list(itertools.product([1,-1],repeat=n)),dtype=np.int64)
    X=np.ones((32,8),dtype=np.int64)
    X[:,[2,4,5,6,7]]=signs(5)
    g=signs(4)
    L=g[:,np.arange(8)//2]*g[:,(np.arange(8)//2)^(1+np.arange(8)%2)]
    assert len(np.unique((X[:,None,:]*L[None,:,:]).reshape(-1,8),axis=0))==256
    M=sum((X[:,2*v]*X[:,2*(v^1)+1]*X[:,2*(v^2)]*X[:,2*v+1]<0).astype(int)
          for v in range(4))
    # exp(-beta)=1/2, each negative plaquette has weight 1/4.
    ne=(X[:,None,None,:]*L[None,:,None,:]*X[None,None,:,:]<0).sum(axis=-1)
    E=np.exp2(-2.*ne)
    W=np.exp2(-M.astype(float))
    T=W[:,None]*W[None,:]*E.mean(1)/32
    assert np.array_equal(T,T.T)
    eig=np.linalg.eigvalsh(T)
    assert eig.min()>0
    # Exactly sum the two microscopic time-gauge variables and the middle orbit.
    product=(g[:,None,:]*g[None,:,:]<0)@np.array([8,4,2,1])
    check=0
    for x,y in itertools.product([0,3,21,29],[1,4,18,30]):
        raw=E[x].T[:,:,None]*W[:,None,None]**2*E[:,:,y][:,None,:]
        rectangle=E[x,product,y]
        ins=rectangle[None,:,:]/raw
        assert np.array_equal(raw*ins,np.broadcast_to(rectangle,raw.shape))
        assert W[x]*W[y]*(raw*ins).mean()/32==T[x,y]
        check+=raw.size
    return T,eig,check

def two_scales(eig):
    vals=eig/eig.max()
    S=lambda t:log((vals**t).sum())
    checks=0
    minslack=1.
    for tau in range(5,22,2):
        prob=vals**tau/(vals**tau).sum()
        avg=prob@np.log(vals)
        var=prob@((np.log(vals)-avg)**2)
        A=lambda h: acosh(max(1.,exp((S(tau-h)+S(tau+h)-2*S(tau))/2)))
        for h in range(1,tau,2):
            assert var<=(A(h)/h)**2+1e-12
            for a in range(1,h+1):
                delta=A(h)/h-A(a)/a
                assert delta>=-3e-11,(tau,h,a,delta)
                minslack=min(minslack,delta)
                checks+=1
    eqerr=[]
    for d in (2,3,8,128):
        tau=19
        S2=lambda t:log1p(d*exp(-t*log(d)/tau))
        for h in (1,3,5,9,15):
            theta=acosh(exp(.5*(S2(tau-h)+S2(tau+h))-S2(tau)))
            eqerr.append(abs(theta/h-log(d)/(2*tau)))
    assert max(eqerr)<1e-12
    # A positive rank-one vacuum with d=2^n excited directions.
    # n increasing, R=1, a=1/n, h=1/4. The two chords share only the right end.
    wrong=[]
    for n in (16,64,256,512):
        S3=lambda t:log1p(exp(n*(1-t)*log(2)))
        J=lambda h:S3(1)+S3(1-2*h)-2*S3(1-h)
        wrong.append([n,J(1/n),J(.25)])
    assert abs(wrong[-1][2]-log(2))<1e-12 and wrong[-1][1]>.10
    return dict(scale_checks=checks,minimum_slack=minslack,sharp_cases=len(eqerr),
                equality_error=max(eqerr),same_right_endpoint=wrong)

def mixing(T):
    T=T/np.linalg.eigvalsh(T)[-1]
    total=0
    gain=[]
    for r in (.3,1.,7.):
        raw=T[:,:,None]*T[None,:,:]
        ins=r*T[:,None,:]/len(T)
        K=raw+ins
        prob=K/K.sum(axis=1,keepdims=True)
        px=K.sum(1)**2
        px/=px.sum()
        rho=px[:,None,:]*prob
        u=ins/K
        whole=lambda f:(prob*f).sum(1,keepdims=True)
        def partial(f):
            # Heat bath the last orbit bit while retaining its other four.
            blk=lambda x:x.reshape(32,16,2,32).sum(2)
            return np.repeat(blk(prob*f)/blk(prob),2,axis=1)
        mean=(u*rho).sum()
        v=whole(u)
        target=(rho*(v-mean)**2).sum()
        Z4=np.trace(np.linalg.matrix_power(T,4))
        Z3=np.trace(np.linalg.matrix_power(T,3))
        Z2=np.trace(T@T)
        pi=r*Z3/(Z4+2*r*Z3+r*r*Z2)
        assert abs(asinh(sqrt(target)/pi)-acosh(sqrt(Z4*Z2)/Z3))<2e-12
        a=.25*u+.75*partial(u)
        g1=u-partial(u)
        g2=u-v
        word=1.*(u>=.5)
        g3=word-whole(word)
        for cols,exact in (([g1],False),([g1,g2,g3,g1+g2],True)):
            G=np.array([[(rho*x*y).sum() for y in cols] for x in cols])
            b=np.array([(rho*x*a).sum() for x in cols])
            d=np.linalg.pinv(G,hermitian=True,rcond=1e-12)@b
            est=a-sum(x*y for x,y in zip(cols,d))
            assert np.max(np.abs(whole(est)-v))<1e-11
            ub=(rho*(a-mean)**2).sum()-b@d
            direct=(rho*(est-mean)**2).sum()
            assert abs(ub-direct)<3e-13 and ub+3e-13>=target
            if exact:
                assert np.linalg.matrix_rank(G)<4
                assert abs(ub-target)<3e-13
            gain.append(float((rho*(a-mean)**2).sum()-ub))
            total+=1
    return dict(full_gram_checks=total,min_reduction=min(gain),max_reduction=max(gain))

def verify():
    T,eig,n=z2()
    return dict(plaquette_evaluations=n,scale=two_scales(eig),control=mixing(T))
