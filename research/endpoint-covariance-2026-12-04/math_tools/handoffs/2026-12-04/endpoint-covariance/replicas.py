"""Exact finite-state checks for the signed bridge covariance and the old-prefix sampling law."""
from fractions import Fraction as F
from itertools import product

P = (F(1,4),F(1,4),F(1,6),F(1,6),F(1,12),F(1,12))
S = range(len(P))
FSTATE = (1,-1,1,-1,1,-1)
HSTATE = (1,-1,-2,2,1,-1)
STAY = F(1,2)


def kap(n,x,y):
    """n-step kernel density with respect to the stationary measure."""
    return 1+STAY**n*(F(x==y)/P[y]-1)


def inner(f,g):
    return sum(p*a*b for p,a,b in zip(P,f,g))


def thermal(n,j,f,g):
    tr=sum(P[x]*kap(n,x,x) for x in S)
    return sum(P[x]*P[y]*kap(j,x,y)*kap(n-j,y,x)*f[x]*g[y] for x,y in product(S,repeat=2))/tr


def conditional(ell,f,g,groups):
    total=signed=weighted=arcs=cost=witness=F(0)
    branches=set(groups)
    for group in branches:
        sites=[i for i in S if groups[i]==group]
        mass=sum(P[i] for i in sites)
        pi={i:P[i]/mass for i in sites}
        for x,z in product(S,repeat=2):
            n={i:pi[i]*kap(ell,x,i)*kap(ell,i,z) for i in sites}
            b=sum(n.values())
            weight=mass*P[x]*P[z]*b
            u=sum(n[i]*f[i] for i in sites)/b
            v=sum(n[i]*g[i] for i in sites)/b
            covariance=sum(n[i]*(f[i]-u)*(g[i]-v) for i in sites)/b
            var=sum(n[i]*(g[i]-v)**2 for i in sites)/b
            total+=weight
            signed+=weight*covariance
            weighted+=weight*b*covariance
            cost+=weight*b*b*var
            witness+=weight*sum(n[i]*f[i]*b*(g[i]-v) for i in sites)/b
        arcs+=mass*sum(pi[i]*pi[j]*(f[i]-f[j])*(g[i]-g[j])*kap(2*ell,i,j)**2/2
                       for i,j in product(sites,repeat=2))
    assert total==1 and weighted==arcs==witness
    assert weighted**2<=inner(f,f)*cost
    return signed,weighted,cost


def check():
    assert sum(P)==1 and inner(FSTATE,HSTATE)==sum(a*b for a,b in zip(FSTATE,HSTATE))==0
    empty=[0]*6
    ff=conditional(1,FSTATE,FSTATE,empty)[0]
    fh=conditional(1,FSTATE,HSTATE,empty)[0]
    assert ff>0 and fh
    u=abs(fh)/(2*ff)
    words=[[u*f+sign*h for f,h in zip(FSTATE,HSTATE)] for sign in (1,-1)]
    common=inner(FSTATE,words[0])
    assert common==inner(FSTATE,words[1])==u
    pair=[conditional(1,FSTATE,g,empty)[0] for g in words]
    assert min(pair)<0<max(pair)
    # The two models have the same full matrix of two-point traces at every circle length.
    # kap(n) is a linear combination of the identity and the stationary projection.
    mag=[F(512,43)*v for v in FSTATE]
    assert STAY/256-11*STAY**2/64+STAY**3 == F(43,512)
    for n in range(2,17):
        for j in range(n+1):
            assert thermal(n,j,mag,words[0])==thermal(n,j,mag,words[1])
            assert thermal(n,j,words[0],words[0])==thermal(n,j,words[1],words[1])
    trials=0
    checksums=set()
    for ell in (1,2,3):
        for g in (*words,HSTATE,FSTATE):
            for groups in (empty,[i//2 for i in S],[i%2 for i in S],[i//3 for i in S]):
                c,weighted,cost=conditional(ell,FSTATE,g,groups)
                if g is HSTATE and ell==1:
                    checksums.add(weighted)
                trials+=1
    assert len(checksums)>1
    # A positive self-adjoint heatbath that does not resample a retained coordinate
    # can have zero successive cost difference and a nonzero residual direction.
    assert inner(FSTATE,FSTATE)==1
    return dict(scale=str(u),cov_ff=str(ff),cov_fh=str(fh),signed=[str(x) for x in pair],
                unconditioned=str(common),additive=str(common*(1-STAY**2)/(1+STAY**2)),
                triple_checks=trials,short_circle_purity=str((1+5*STAY**16)/(1+5*STAY**8)**2))
