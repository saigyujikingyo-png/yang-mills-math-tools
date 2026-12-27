"""Offline checks of the ROR finite estimates. No production sampling."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import math
import os
import re
import subprocess
import sys

import numpy as np


def lean():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / 'VerifiedCore'
    release = (core / 'lean-toolchain').read_text().strip()
    assert release == 'leanprover/lean4:v4.32.0'
    libs = sorted((core / '.lake' / 'packages').glob('*/.lake/build/lib/lean'))
    if not libs:
        raise RuntimeError("Mathlib cache required for --lean")
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    path = here / 'Audit.lean'
    proc = subprocess.run(['elan', 'run', release, 'lean', '-j2',
                           '-DwarningAsError=true', str(path)],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, env=env)
    print(proc.stdout, end='')
    proc.check_returncode()
    results = re.findall(r"'Roots232\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Roots232\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 45
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)


from itertools import combinations

def subsets(n):
    for l in range(n+1):
        yield from combinations(range(n),l)

def unravel(x,n):
    return tuple((x>>i)&1 for i in range(n))

def close(x,y,atol=2e-11):
    assert math.isclose(float(x),float(y),rel_tol=atol,abs_tol=atol), (x,y)

def finite_pool():
    """All paths, with and without an inserted path, at fixed nonuniform reports."""
    arms=0
    for r in range(1,4):
        vals=list(product(range(2),repeat=r))
        for flip in range(1,5):
            d1=[F(3+i+flip,10+2*i+flip) for i in range(r)]
            q=[[a,1-a] for a in d1]
            W={s: F(math.prod(2+flip*s[i]+s[(i+1)%r]+int(s[i]==s[(i+1)%r])
                        for i in range(r))) for s in vals}
            Z=sum(W.values())
            p={s: W[s]/Z for s in vals}
            n=2
            exact=F()
            for I in subsets(r):
                marginal={t:sum(p[x] for x in vals if tuple(x[i] for i in I)==t)
                         for t in product(range(2),repeat=len(I))}
                MI=sum(a*a/math.prod(q[i][b] for i,b in zip(I,s))
                       for s,a in marginal.items())
                exact+=F((n-1)**(r-len(I)),n**r)*MI
            second=F()
            insert=F()
            select=F()
            tv=F()
            err=F()
            target={s:F() for s in vals}
            proposal={s:F() for s in vals}
            for pool in product(range(2),repeat=n*r):
                mass=math.prod(q[i//n][x] for i,x in enumerate(pool))
                zeta=F()
                paths=[]
                for a in product(range(n),repeat=r):
                    x=tuple(pool[n*i+j] for i,j in enumerate(a))
                    term=F(1,n**r)*p[x]/math.prod(q[i][b] for i,b in enumerate(x))
                    paths.append((x,term))
                    zeta+=term
                star=F()
                for a in product(range(n),repeat=r):
                    x=tuple(pool[n*i+j] for i,j in enumerate(a))
                    star+=F(1,n**r)*p[x]*math.prod(q[i][pool[n*i+(1-j)]]
                                       for i,j in enumerate(a))
                assert star==mass*zeta
                second+=mass*zeta*zeta
                insert+=star/zeta
                select+=mass*zeta
                tv+=abs(star-mass)
                err+=abs(1-zeta)*mass
                for x,c in paths:
                    target[x]+=star*c/zeta
                    proposal[x]+=mass*c/zeta
                arms+=len(paths)
            assert exact==second and insert==select==1 and err==tv
            assert target==p and sum(abs(p[x]-proposal[x]) for x in vals)<=tv
    print("ROR3,4,12,13,17,27,28   exact pool-path pairs",arms)

def mixture():
    """A third bad proposal has arbitrary auxiliaries and very small support weights."""
    count=0
    for n in range(2,8):
        for h in range(1,9):
            t=[F(i+h+1) for i in range(n)]
            t=[x/sum(t) for x in t]
            K={};Q={}
            for i in range(3):
                for x in range(n):
                    a=F(1+(x+i+2*h)%5,7)
                    K[i,x,0]=a
                    K[i,x,1]=1-a
                u={(x,y):F((x+i+2*h*y)%n+1,4096 if i==2 and x==0 else 1)
                        for x in range(n) for y in range(2)}
                for z in u:Q[(i,)+z]=u[z]/sum(u.values())
            states=list(product(range(n),product(range(2),repeat=3)))
            p={};q={};raw={}
            for z in states:
                x,b=z
                H=math.prod(K[i,x,b[i]] for i in range(3))
                p[z]=t[x]*H
                q[z]=sum(Q[i,x,b[i]]*math.prod(K[j,x,b[j]] for j in range(3) if j!=i)
                          for i in range(3))/3
                G=sum(Q[i,x,b[i]]/K[i,x,b[i]] for i in range(3))/3
                raw[z]=t[x]/G
                assert q[z]==G*H and p[z]==q[z]*raw[z]
                for i in range(3):
                    assert raw[z]<=3*t[x]*K[i,x,b[i]]/Q[i,x,b[i]]
            for c in (0,1):
                sub=[z for z in states if z[0]%2==c]
                d=sum(q[z] for z in sub)
                a=sum(p[z] for z in sub)
                weights=[sum(Q[i,x,y] for x in range(n) if x%2==c
                         for y in range(2)) for i in range(3)]
                assert sum(weights)/3==d
                assert sum((q[z]/d)*(raw[z]*d/a) for z in sub)==1
                assert sum((p[z]/a)*(a/(raw[z]*d)) for z in sub)==1
                for z in sub:
                    x,b=z
                    assert q[z]/d == sum(weights[i]/sum(weights) *
                       Q[i,x,b[i]]/weights[i] * math.prod(K[j,x,b[j]] for j in range(3)
                       if j!=i) for i in range(3))
                    count+=1
            assert sum(p.values())==sum(q.values())==1
    print("ROR19-25  exact enlarged coordinates",count)

def holder():
    """Shared hidden coordinate. Each star weight depends on a different observed set."""
    levels=[-1.25,0,.3,1.3,4.]
    rng=np.random.default_rng(1219)
    count=0
    for seed in range(96):
        p=np.exp(rng.uniform(-5,5,(2,3,2,2)))
        p/=p.sum()
        f=[p.sum(axis=s,keepdims=True) for s in [(3,),(1,2,3),(2,3),(1,3)]]
        j=np.log(f[0]*f[1]/(f[2]*f[3]))
        e=[np.exp(rng.uniform(-5,5,p.shape)) for _ in f]
        for i,s in enumerate([(3,),(1,2,3),(2,3),(1,3)]):
            e[i]/=(p*e[i]).sum(axis=s,keepdims=True)/f[i]
            close((p*e[i]).sum(),1)
        d=sum(np.log(a) for a in e)
        assert (p*np.exp(d/4)).sum()<=1+1e-12
        assert (p*np.exp((np.log(e[0])+np.log(e[1]))/2)).sum()<=1+1e-12
        for a in levels:
            for v in [.5,1,4,8,16]:
                assert (p*(j>a)).sum() <= (p*(j-d>a-v)).sum()+math.exp(-v/4)+1e-12
                assert (p*(j+d>a+v)).sum() <= (p*(j>a)).sum()+math.exp(-v/4)+1e-12
                R=np.exp(a)
                phi=lambda j,r: (p/(1+r*np.exp(-j))).sum()
                assert phi(j,R)<=phi(j-d,R*np.exp(-v))+math.exp(-v/4)+1e-12
                assert phi(j,R)>=phi(j+d,R*np.exp(v))-math.exp(-v/4)-1e-12
                count+=1
    s=F(5,9); t=F(5)
    assert (s+t)/2==F(25,9) and F(9,10)*s+F(1,10)*t==1
    assert F(9,10)*s**2+F(1,10)*t**2==F(25,9)
    for n in range(2,128):
        m=[F(n-1,n)+F(1,n*n)]+[F(1,n*n)]*(n-1)
        assert n*sum(x*x for x in m)==1+(n-1)*F(n-1,n)**2
    print("ROR6,7,29,30  shared observations and thresholds",count)

def transfer():
    """A genuine positive semigroup on a slice with a two-valued pinned part."""
    count=worst=0
    rng=np.random.default_rng(75191)
    # two, three or four cuts with gaps >= 2h
    for h in [1,2,3]:
        for m in [2,3,4]:
            for seed in range(8):
                a=rng.integers(1,10,(4,5)).astype(float)
                T=a@a.T+np.diag(rng.integers(1,26,4))
                T/=np.linalg.eigvalsh(T)[-1]
                # T^h is not assumed normalized to trace one
                D=np.linalg.matrix_power(T,h)
                Z=np.trace(D); z2=np.trace(D@D); cap=Z*Z/z2
                assert Z-1e-10<=cap<=Z**2+1e-10
                q=np.diag(D)/Z
                sq=q.reshape(2,2).sum(axis=1)
                gaps=[2*h+int(rng.integers(0,h+2)) for i in range(m)]
                L=sum(gaps)
                ZL=np.trace(np.linalg.matrix_power(T,L))
                # observe one coordinate at every cut, optionally a far full slice
                t=np.array(list(product(range(4),repeat=m)))
                mass=np.ones(4**m)
                for i,a in enumerate(gaps):
                    mass*=np.linalg.matrix_power(T,a)[t[:,i],t[:,(i+1)%m]]
                mass/=ZL
                close(mass.sum(),1)
                u=t//2
                c=(t%2)@(2**np.arange(m))
                Dmax=0
                for x,y in product(range(4),repeat=2):
                    v=(T[x,:]*T[:,y]).reshape(2,2)
                    Dmax=max(Dmax,2*np.max(v/v.sum(axis=1,keepdims=True)))
                for sub in subsets(m):
                    if not sub:continue
                    key=u[:,sub]@(2**np.arange(len(sub)))
                    p=np.zeros((2**m,2**len(sub)))
                    np.add.at(p,(c,key),mass)
                    prop=np.array([math.prod(sq[b] for b in unravel(s,len(sub)))
                          for s in range(2**len(sub))])
                    peak=np.max(p/prop,axis=1).sum()
                    moment=(p*p/(prop*p.sum(1)[:,None])).sum()
                    bound=(Dmax*Z**2)**len(sub)/ZL
                    assert moment<=peak+1e-12 and peak<=bound+1e-11
                    # with no slice pins, use joint densities directly
                    akey=t[:,sub]@(4**np.arange(len(sub)))
                    prop=np.bincount(akey,weights=mass)
                    qsub=np.array([math.prod(q[(s//(4**i))%4] for i in range(len(sub)))
                                   for s in range(len(prop))])
                    assert max(prop/qsub)<=Z**(2*len(sub))/ZL+1e-10
                    count+=1
                    worst=max(worst,moment/bound)
    print("ROR11,14-16  normalized and pinned overlap estimates",count,"peak fraction",round(worst,7))

def offset(k,h):
    r=(2*k-4*h)//(2*h)
    return [b+2*h+i*(2*k-4*h)//r for b in (0,2*k) for i in range(r+1)]

def geometry():
    count=gaps=0
    for k in range(12,321):
        for h in range(1,k//12+1):
            a=offset(k,h)
            assert sorted(set(a))==a
            for i,x in enumerate(a):
                gap=(a[(i+1)%len(a)]-x)%(4*k)
                assert 2*h<=gap<=8*h
                dist=min(x%(2*k),2*k-x%(2*k))
                assert dist>=2*h
                # neither wall contributes a complete key inside a removed region
                assert not (x-h<=2*k<=x+h)
                gaps+=1
            count+=1
    print("ROR14 geometry choices",count,"gaps",gaps)

def wilson_cells():
    # Complete 2x2x1x1 Z2 Wilson test of true four reports, including longitudinal bonds.
    dims=(2,2,1,1)
    V=math.prod(dims)
    points=list(product(*(range(n) for n in dims)))
    def shift(x,d):
        y=list(x);y[d]=(y[d]+1)%dims[d]
        return tuple(y)
    def ix(x,d):return 4*points.index(x)+d
    cfg=np.arange(2**(4*V))[:,None]
    bits=((cfg>>np.arange(4*V))&1)
    aligned=np.zeros(len(bits),dtype=int)
    for x in points:
        for i,j in combinations(range(4),2):
            loop=bits[:,[ix(x,i),ix(shift(x,i),j),ix(shift(x,j),i),ix(x,j)]]
            aligned+=(1-loop.sum(1)%2)
    w=2.**aligned
    p=w/w.sum()
    # B includes one of two t rows, X,Y the two x walls minus corners
    # (singly marked variant with nonconstant private transverse links).
    B=tuple(ix(x,d) for x in points if x[0]==0 for d in (1,2,3)
              if d!=1 or x[1]==0)
    def wall(c):
        return tuple(ix(x,d) for x in points if x[1]==c for d in (0,2,3)
                    if d==0 or x[0]!=0)
    x,y=wall(0),wall(1)
    assert len(set(B+x+y))==len(B+x+y)
    def marg(g):
        slots=bits[:,g]@(2**np.arange(len(g)))
        return np.bincount(slots,weights=p)[slots]
    F0,F1,F2,F3=map(marg,(B+x+y,B,B+x,B+y))
    j=np.log(F0*F1/(F2*F3))
    close(np.sum(p*np.exp(-j)),1)
    assert np.sum(p*j)>0
    close(np.sum(p*np.exp(-j/2)),np.sum(np.sqrt(p*(p*F2*F3/(F0*F1)))))
    print("ROR1 finite Z2 example",len(p),"states, I",round(float(p@j),9))

if __name__=="__main__":
    assert sys.argv[1:] in [[],["--lean"]]
    finite_pool()
    mixture()
    holder()
    transfer()
    geometry()
    wilson_cells()
    if "--lean" in sys.argv: lean()
