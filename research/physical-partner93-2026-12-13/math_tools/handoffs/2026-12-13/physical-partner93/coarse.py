"""Independent posterior calculations on exact four-state circles."""
from fractions import Fraction as F
from itertools import permutations,product
from math import comb
from pathlib import Path
import json
import sys

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'physical-balance92'))
from rotor import logq, rootq, interval, SCALE


def disagree(P,n):
    def term(i,vs):
        w=[P[i,y] for y in vs]
        return F(1,len(P)**(n-1)*n)*(sum(w)-sum(a*a for a in w)/sum(w))
    return sum(term(i,v) for i in range(len(P))
               for v in product(range(len(P)),repeat=n))


def latent_trial(c):
    # Integer nonnegative half-period matrix, uniform diagonal of its square.
    H=np.array([np.roll(c,j) for j in range(4)],dtype=object)
    S=H@H.T
    z=(S@S).trace()
    K=F(z,sum(c)**4)
    purity=F(np.linalg.matrix_power(S,4).trace(),z*z)
    P=S**2/F(z)
    assert min(P.flat)>0 and all(P.sum(1)==F(1,4))
    Q=P.reshape(2,2,2,2).sum((1,3))
    assert all(Q.sum(1)==F(1,2))
    d=np.zeros((2,2),dtype=object)
    for i,j in np.ndindex(4,4):
        q=Q[i//2,j//2]
        a=P[i,j]/q
        d[i//2,j//2]+=a*logq(4*a)[1]
    cc=(Q*d).sum()
    assert cc>0 and K>=1
    for n in (2,3,4):
        e=disagree(Q,n)
        full=disagree(P,n)
        assert 0<full<=e and e-full<=cc
        assert e*logq(2*e*K/(n-1))[1]<=cc
        assert e*logq(e/full)[1]<=2*cc
        assert 2*K*full<=n-1
    # W is symmetric in both independent label positions. A small hidden coin
    # changes the update rate while preserving the truth of each binary posterior.
    chk=0
    for h in [0,1,2]:
        flows=np.zeros((2,2),dtype=object)
        for i,j,u,v in np.ndindex(2,2,2,2):
            A,B=Q[i,j]*Q[u,v],Q[i,v]*Q[u,j]
            c0=F(2+(i+u)*(j+v),6)
            scale=(1,c0,F(1,2))[h]
            flows[i,j]+=scale*((A*B)/(A+B) if h<2 else min(A,B))
        t=flows.sum()
        hh=flows/(t*Q)
        # Hidden shared activation per root, stationary because independent of label.
        pactive=F(3,4)
        tt=t*pactive**2
        ww=((flows/Q)**2*Q).sum()*pactive**3
        D2=ww/tt**2
        assert 1<=(hh**2*Q).sum()<=D2 and tt*tt<=ww<=tt
        assert logq(tt/purity)[1]<=2*(d*Q*hh).sum()
        assert tt<=purity or (tt-purity)**2<=8*cc*ww
        assert logq(tt/(2*purity))[1]<=32*D2*cc
        chk+=1
    # Exact full assignment weights and return-arm probability.
    sw=F(0)
    lost=F(0)
    lifted=F(0)
    for i,j,u,v in np.ndindex(4,4,4,4):
        a=F(S[i,j]*S[u,v],z)
        b=F(S[i,v]*S[u,j],z)
        r=b/a
        w=r/(1+r)
        # P=a^2, Q=b^2, M=ab. Given one more common binary latent coordinate.
        cut=(F(1+i+v,9),F(2+j+u,9))
        flows=a*b+a*a
        for l,l1 in (cut,(1-cut[0],1-cut[1])):
            pz,mz=l*a*a,l1*a*b
            y=mz/(pz+mz)
            sw+=pz*y
            lost+=(pz+mz)*(y-w)**2
            lifted+=pz*mz/(pz+mz)
        assert flows*w==a*b
    assert sw+lost==purity/2 and lifted==sw
    return chk,(interval(cc,cc),interval(purity,purity),interval(sw,sw)),P,S


def freq(P,S):
    nsteps=0
    for j,k in np.ndindex(4,4):
        Q=F((S@S)[j,k],(S@S)[0,0])
        for theta in (F(1,5),F(3,5),F(1)):
            target=F(0)
            exact=F(0)
            for i in range(4):
                den=P[i,j]+P[i,k]
                prob=2*den
                b=P[i,j]/den
                target+=prob*(F(S[i,j]*S[i,k],S[i,j]**2+S[i,k]**2)*2)
                exact+=prob*2*(1-theta)**2*b*(1-b)
            assert target==Q
            prev=F(0)
            for n in (2,3,4,6,9):
                lo=F(0)
                for i in range(4):
                    den=P[i,j]+P[i,k]
                    w=P[i,j]/den
                    for p,prior in ((theta*w,1-w),(1-theta+theta*w,w)):
                        assert 0<p<1
                        for l in range(1,n):
                            mass=2*den*prior*comb(n,l)*p**l*(1-p)**(n-l)
                            lo+=mass*2*rootq(F(l*(n-l),n*n))[0]
                assert prev<=lo<=target
                assert (target-lo)**4<=16*(exact/2+F(1,4*n))
                prev=lo
                nsteps+=1
    return nsteps


def psd(A):
    # Sylvester by all principal minors, including possible singular directions.
    assert (A==A.T).all()
    for mask in range(1,1<<len(A)):
        ix=[j for j in range(len(A)) if mask>>j&1]
        M=A[np.ix_(ix,ix)]
        det=F(0)
        for p in permutations(range(len(ix))):
            term=(-1)**sum(a>b for j,a in enumerate(p) for b in p[j+1:])
            for i,j in enumerate(p): term*=M[i,j]
            det+=term
        assert det>=0


def sweeps():
    E=np.eye(4,dtype=object)/F(1)
    H=np.zeros((4,4),dtype=object)
    H[:2,:2]=H[2:,2:]=F(1,2)
    R=np.ones((4,4),dtype=object)/F(4)
    h=np.array([-1,-1,1,1],dtype=object)
    total=0
    for i,j,u,v in product(range(4),repeat=4):
        if i==j or u==v: continue
        A=E.copy()
        A[[i,j]]=A[[j,i]]
        B=E.copy()
        B[[u,v]]=B[[v,u]]
        W=(E+A+2*B)/4
        V=W.T@W
        ell=1-(h@V@h)/4
        for a,b in ((1,2),(1,12),(6,7)):
            z=F(a,b)
            U=z*H+(1-z)*E
            P=U.T@V@U
            gamma=1-(1-z)**2
            assert 0<=ell<=1 and (P.sum(1)==1).all()
            psd((1-gamma*ell)*(E-R)-(P-R))
            c=(W@h)@(W@h)
            release=V[:2,2:].sum()/2
            assert F(1,2)-release==c/8
            total+=1
    return total


def audit():
    cases=0
    ret=0
    nsteps=0
    rows=[]
    for a in range(2,6):
        for b in range(1,a):
            for c in range(b+1):
                t,row,P,S=latent_trial([a,1,b,c])
                cases+=1
                ret+=t
                if c==0 and b==1:
                    rows.append(row)
                    nsteps+=freq(P,S)
    return dict(cases=cases,coarse_flows=ret,frequency=nsteps,
                stationary=sweeps(),scale=SCALE,coarse_fee_purity_hidden=rows)


if __name__=='__main__':
    if not __debug__: raise RuntimeError('assertions must be enabled')
    print(json.dumps(audit(),sort_keys=True))
