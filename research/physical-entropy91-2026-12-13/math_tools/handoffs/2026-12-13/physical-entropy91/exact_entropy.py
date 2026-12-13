"""Test (99)-(100) on independent spins and on coupled noncommuting examples."""
from itertools import product
from math import exp, log, log1p
import numpy as np


def bound(s, E0, q0, c, c0, h):
    last = max(0., q0-exp(s*h)*c0*E0)/(c+exp(s*h)*c0*h)
    if not last:
        return -s*E0
    value = -s*E0-q0*log1p(-c*last/q0)/c
    if E0:
        value -= E0*log1p(h*last/E0)/h
    return value


def entropy(rho):
    eig = np.linalg.eigvalsh(rho)
    assert min(eig) >= -1e-12
    return -sum(x*log(x) for x in eig if x>0)


def exact():
    count=0
    for m,a,s in product((1,6,37,972),(.1,.75,3.5),(.02,1.,4.)):
        for t in (s, s+1, s+17, 1000.):
            p=exp(-t*a)/(1+exp(-t*a))
            want=m*log1p(exp(-s*a))
            ent= -m*((p*log(p) if p else 0.)+(1-p)*log1p(-p))
            have=ent+bound(s,m*a*p,m*(1-p),1.,1./a,a)
            assert abs(have-want)<2.e-10,(have,want)
            count+=1
    return count


def star(x):
    return x.conjugate().T


def comm(jumps, plus):
    def entry(a,b):
        if plus:
            return a@star(b)-star(b)@a
        return star(a)@b-b@star(a)
    return np.linalg.norm(np.block([[entry(a,b) for b in jumps] for a in jumps]),2)


def random_case(rng,n,k):
    z=lambda shape: rng.normal(size=shape)+1j*rng.normal(size=shape)
    energy=np.arange(n)//2
    # Random band: retain one- and two-unit transfers in distinct channels.
    jumps=[z((n,n))*(energy[:,None]-energy[None,:]==1+i%2) for i in range(k)]
    Q=sum(star(x)@x for x in jumps)
    R=sum(x@star(x) for x in jumps)
    c=comm(jumps,True)
    c0=comm(jumps,False)
    # Here [R,H]=0, so the energy-weighted diagonal bound applies.
    assert np.linalg.eigvalsh(c0*np.diag(energy)-R)[0]>-1.e-10
    psi=z((n,1))
    pure=psi@star(psi)/np.linalg.norm(psi)**2
    init=z((n,n))
    mixed=init@star(init)/np.linalg.norm(init)**2
    reference=np.eye(n, dtype=float)[:,0:1]
    improvements=[]
    for s in (.18,.9):
        equilibrium=np.diag(np.exp(-s*energy))
        Z=equilibrium.trace()
        for rho in (mixed, pure, .99*reference@star(reference)+.01*mixed, equilibrium/Z):
            E0=np.trace(np.diag(energy)@rho).real
            q0=np.trace(Q@rho).real
            rhs=entropy(rho)+bound(s,E0,q0,c,c0,2.)
            assert log(Z)>rhs-2.e-11
            improvements.append(rhs-entropy(rho)+s*E0)
    return improvements


if __name__=="__main__":
    print("independent equalities",exact())
    rng=np.random.default_rng(2026121391)
    gains=sum((random_case(rng,n,k) for n,k,_ in product((6,8,10),(2,5,6),range(3))),[])
    print("coupled inequalities",len(gains),"strict improvements over initial trial",sum(bool(g>1.e-8) for g in gains))
    assert max(gains)>0.05
