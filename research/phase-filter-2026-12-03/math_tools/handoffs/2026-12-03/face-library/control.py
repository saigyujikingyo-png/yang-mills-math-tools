"""Exact finite tests, independent of simulation data."""
from pathlib import Path
from fractions import Fraction as Q
from itertools import product, combinations
from math import factorial
from random import Random
import json

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]
def norm(v):
    return [Q(x,sum(v)) for x in v]
def es(v):
    e=[Q(1)]+[Q(0)]*len(v)
    for x in v:
        for j in reversed(range(1,len(e))):
            e[j]+=x*e[j-1]
    return e
def dot(x,y):
    return sum(a*b for a,b in zip(x,y))
def det(M):
    if not M:return Q(1)
    return sum((-1)**i*a*det([r[:i]+r[i+1:] for r in M[1:]]) for i,a in enumerate(M[0]))
def spectral(rng):
    ncase=[0]*4
    for n in range(2,13):
        for trial in range(6):
            hot=norm(sorted([rng.randint(1,30) for _ in range(n)],reverse=True))
            e=es(hot)
            for r in range(n+1):
                ar=(r+1)*e[r+1]/e[r] if r<n else Q()
                assert sum(hot[r:])<=ar
                for j in range(r+1):
                    assert (r+1-j)*ar<=(r+1)*sum(hot[j:])
                    ncase[0]+=1
            for s in (4,5,8):
                cold=norm([x**s for x in hot])
                u=dot(cold,cold)
                for r in range(1,n):
                    eta=sum(hot[r:])
                    assert sum(cold[2*r:])<=(eta/(1-eta))**s
                    assert r*u<=(r*hot[0]/(1-eta))**s
                    ncase[1]+=1
                    for A in (Q(2,3),Q(2)):
                        J=[i for i,p in enumerate(cold) if p*2*r<=A]
                        assert sum(cold[i] for i in range(n) if i not in J)*A<=2*r*u
                        for gain in (1,5,128):
                            cost=sum(max((cold[i] for i in J if cold[i]<=gain*x),default=0) for x in cold)
                            assert cost<=A+gain*sum(cold[2*r:])
                            ncase[2]+=1
            # Positive rational square roots of the cold probabilities at s=4.
            root=[x*x for x in hot]
            Z=dot(root,root)
            p=[x*x/Z for x in root]
            weights=[[Q(rng.randint(0,20),100) for i in p] for j in p]
            F=sum(dot(row,[Q(1)]*n)**2/p[i] for i,row in enumerate(weights))
            K=Z*sum(sum(weights[i][j]/root[i] for i in range(n))**2 for j in range(n))
            for gain in (1,3,71):
                J=[i for i in range(n) if i%3]
                u=sum(weights[i][j] for i in J for j in range(n) if p[i]<=gain*p[j])
                v=sum(sum(weights[i]) for i in range(n) if i not in J)
                R=sum(max((p[i] for i in J if p[i]<=gain*x),default=0) for x in p)
                assert u*u<=R*K and v*v<=F*sum(x for i,x in enumerate(p) if i not in J)
                ncase[3]+=1
    return ncase

def faces():
    # True reversible four-state transfer. T=I+11*, time circumference 2.
    M=[[Q(1+(i==j)) for j in range(4)] for i in range(4)]
    G=[[dot(x,y)/7 for x in M] for y in M]
    eig=norm([25,1,1,1])
    e=es(eig)
    for r in range(1,5):
        d=sum(det([[G[i][j] for j in inds] for i in inds]) for inds in product(range(4),repeat=r))
        assert d==4**r*factorial(r)*e[r]
    u=sum(x**2 for row in G for x in row)/16
    assert u==dot(eig,eig)
    cells=([0,1],[2,3])
    eta=1-sum(G[i][j] for c in cells for i in c for j in c)/8
    assert sum(eig[2:])<=eta
    # Aggregate table has diagonal 10/28, off-diagonal 4/28.
    D=[[sum(M[i][j]**2 for i in a for j in b)/28 for b in cells] for a in cells]
    coarse=Q(1,2)+8*D[0][0]*D[0][1]
    assert u<=coarse<=1
    # Scaled root density. Each output-label block contributes its own loss.
    same=Q()
    for c in cells:
        for i,j in product(c,repeat=2):
            rem=sum(sum(M[i][t]**2 for t in b)-sum(M[i][t]*M[j][t] for t in b) for b in cells)/7
            assert rem==1-G[i][j]
            same+=rem/8
    assert same==eta
    return dict(eta=str(eta),u=str(u),upper=str(coarse),tau2=str(sum(eig[2:])))

def data():
    n=spectral(Random(265))
    # Repeating a whole spectrum leaves both tests invariant.
    p=norm([25,4,1])
    for g in (1,2,7,101):
        q=[x/g for x in p for _ in range(g)]
        assert g*dot(q,q)==dot(p,p)
        assert sum(q[g:])==sum(p[1:])
    # Uniform spectrum: no buffer fails.
    for r in range(2,34):
        eta=Q(1,r+1)
        assert eta>(eta/(1-eta))**4
    # Fixed-spacing Wilson tube, beta=1/1024, m=N/4. q<352/1023<1/2.
    # eta <= m*N^3*2^(-4*m)/2 <= (1+2^m)^(-1).
    for m in range(8,81):
        assert Q(m*(4*m)**3,2*2**(4*m))<=Q(1,1+2**m)
    return dict(counts=n,faces=faces(),no_buffer_failures=32,copies=[1,2,7,101],tube_checks=73)
if __name__=='__main__':
    print(json.dumps(data(),sort_keys=True,indent=2))

