"""Posterior prefix tails, constrained moment and positive product heat bath checks."""
from fractions import Fraction as F
from math import exp,log,cosh,atanh,sqrt
from itertools import product,permutations
import random
import numpy as np

def kl(p,q):
    return sum(u*log(u/v) for u,v in zip(p,q))

def tests():
    rng=random.Random(30591)
    nt=nm=nn=0
    for trial in range(40):
        atoms=list(product(range(2),repeat=3))
        joint={x:[rng.randrange(1,80)**(trial%4+1) for _ in range(5)] for x in atoms}
        mass=sum(map(sum,joint.values()))
        root=[sum(a[j] for a in joint.values())/mass for j in range(5)]
        for order in permutations(range(3)):
            events=[]
            for x,a in joint.items():
                old=root
                T=0.
                for j in range(3):
                    rows=[v for y,v in joint.items() if all(y[k]==x[k] for k in order[:j+1])]
                    d=sum(map(sum,rows))
                    nextp=[sum(r[h] for r in rows)/d for h in range(5)]
                    R=log(sum(u*u/v for u,v in zip(nextp,old)))
                    c=kl(nextp,old)
                    assert -1e-13 <= c <= R+1e-13
                    T+=min(c+0.01*(j+1),R)
                    old=nextp
                events.extend((T,log(u/v),w/mass) for u,v,w in zip(old,root,a))
            for v in (0.1,0.5,0.9,1,1.25,1.5,2,2.5,3):
                for h in sorted({t for t,_,_ in events}):
                    assert v*sum(p for t,i,p in events if t<=h and i>=v)<=1+h+1e-11
                    nt+=1
                for odd in (0,1):
                    keep=[(t,p) for j,(t,i,p) in enumerate(events) if i>=v and (not odd or j%2)]
                    m=sum(p for _,p in keep)
                    if not m: continue
                    for aa in (.125,.5,.75):
                        assert sum(p*(v/(1+t))**aa for t,p in keep)<=m**(1-aa)/(1-aa)+1e-12
                    assert sum(p*log(v/(1+t)) for t,p in keep)<=m*(1-log(m))+1e-12
                    nm+=1
    for n in (4,5,6,7):
        spins=np.array(list(product((-1,1),repeat=n)))
        s=len(spins)
        def groups(cols):
            # Conditional expectation given these coordinates, in orthonormal coordinates
            same=(spins[:,None,cols]==spins[None,:,cols]).all(axis=2)
            return same
        for b in (0.12,0.31,.7,1.8):
            h=np.array([rng.random()-.5 for j in range(n)])
            mu=np.exp(b*((spins[:,1:]*spins[:,:-1]).sum(axis=1)+spins@h))
            mu/=mu.sum()
            def q(given):
                same=groups(list(given))
                m=same@mu
                return same*np.sqrt(mu[:,None]*mu[None,:])/m[:,None]
            P=(q(range(0,n,2))+q(range(1,n,2)))/2
            ev,vec=np.linalg.eigh(P)
            assert ev[0]>-2.e-14 and ev[-1]<1+2.e-14
            ev=np.clip(ev,0.,1.)
            QB=q([n-1])
            Qe=q(range(1,n))
            for sign in (-1,1):
                mask=spins[:,0]==sign
                x=np.sqrt(mu)*(mask/mu[mask].sum()-1)
                y=QB@x
                z=Qe@x
                sig=(vec.T@z)**2
                D=0.
                v=z
                columns=[]
                for l in range(n-1):
                    assert np.linalg.norm(QB@v-y)<2e-12
                    columns.append(v)
                    v=P@v
                    H=np.stack(columns,axis=1)
                    coeff=np.ones(1)
                    if l:
                        delta=H[:,1:]-H[:,:1]
                        coeff=np.linalg.lstsq(delta,-z,rcond=1.e-12)[0]
                        coeff=np.r_[1-coeff.sum(),coeff]
                    best=np.linalg.norm(H@coeff)**2
                    assert best>=y@y-2e-10
                    for a in (.001,.02,.1,.25,.5,.9):
                        den=cosh(2*l*atanh(sqrt(a)))
                        p=np.polynomial.chebyshev.chebval(2*ev/(1-a)-1,[0]*l+[1])/den
                        price=(sig*p*p).sum()
                        assert best<=price+2.e-10
                        cap=sig[ev>1-a].sum()+4*exp(-4*l*sqrt(a))*sig.sum()
                        assert price<=cap+2e-12
                        nn+=1
    # Exactly rank deficient at the endpoint and with endpoint absent.
    for u in range(1,41):
        y=F(u,u+1)
        for g in range(41):
            q0=-y/(1-y)
            q1=1/(1-y)
            assert q0+q1==1 and (q0+q1*y)**2+g*(q0+q1)**2==g
    print("SW1",nt,"SW3",nm,"SW4-5",nn,"singular",40*41)

if __name__=='__main__':
    tests()
