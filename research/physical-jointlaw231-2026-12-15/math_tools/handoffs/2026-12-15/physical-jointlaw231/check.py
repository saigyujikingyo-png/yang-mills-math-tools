"""Independent deterministic finite checks for JLW. No Wilson sampling."""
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
    results = re.findall(r"'Jointlaw231\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Jointlaw231\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 42
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)

from itertools import permutations, combinations
from collections import Counter
from functools import lru_cache

def partitions(items):
    if not items:
        yield ()
        return
    for p in partitions(items[1:]):
        yield ((items[0],),)+p
        for j in range(len(p)):
            yield tuple(sorted(p[:j]+((items[0],)+p[j],)+p[j+1:]))


def peel(p):
    m=p.ndim
    axes=range(m)
    base=np.ones_like(p)
    for j in axes:
        base*=p.sum(axis=tuple(i for i in axes if i!=j),keepdims=True)
    return {s:p.sum(axis=tuple(j for j in axes if j not in s),keepdims=True)/
            base.sum(axis=tuple(j for j in axes if j not in s),keepdims=True)
            for a in range(1,m+1) for s in combinations(axes,a)}


def checks_collisions():
    # JLW10. Enumerate candidate true source maps independently of the partitions.
    cnt=Counter()
    for m in (2,3,4,5):
        full=tuple(range(m))
        loc=list(product((0,1), repeat=m))
        raw={x:1+((31*(i+10)**3+3*i+21*m)%23) for i,x in enumerate(loc)}
        raw[loc[0]]+=407
        total=sum(raw.values())
        law={x:F(raw[x],total) for x in loc}
        proj=lambda x,s:tuple(x[j] for j in s)
        mar={}
        for d in range(1,m+1):
            for s in combinations(full,d):
                z=Counter()
                for x in loc:
                    z[proj(x,s)]+=law[x]
                mar[s]=z
        dens={}
        for x in loc:
            for s in mar:
                dens[x,s]=mar[s][proj(x,s)]/math.prod(mar[j,][(x[j],)] for j in s)
        for n in (1,2,3,4,5,7):
            origins=Counter()
            for v in product(range(n),repeat=m):
                ix=tuple(tuple(k for k in full if v[k]==j) for j in dict.fromkeys(v))
                origins[ix]+=1
                cnt['来源编号']+=1
            assert sum(origins.values())==n**m
            for ix in partitions(full):
                assert origins[ix]==math.prod(range(n-len(ix)+1,n+1))
            a=F(2*n+1,3)
            bad=sum(law[x] for x in loc if any(dens[x,s]>a**(len(s)-1) for s in mar))
            mass=F(0)
            for x in loc:
                u=v=F(0)
                for ix in partitions(full):
                    candidate=math.prod(mar[s][proj(x,s)] for s in ix)
                    f=dens[x,full]*math.prod(min(F(1), n**(len(s)-1)/dens[x,s]) for s in ix)
                    u+=candidate*f*origins[ix]/n**m
                    v+=law[x]*math.prod(min(F(1),dens[x,s]/n**(len(s)-1)) for s in ix)*origins[ix]/n**len(ix)
                    cnt['封顶求和']+=1
                assert u==v and u<=len(list(partitions(full)))*law[x]
                mass+=u
            assert mass<=1+(len(list(partitions(full)))-1)*(bad+a/n)
    print(dict(cnt))


def post(h):
    # Posterior by all permutations of every column except column zero.
    n=h.shape[0]; m=h.ndim
    v=np.arange(n)
    ps=list(permutations(range(n)))
    q=np.zeros_like(h)
    for rest in product(ps, repeat=m-1):
        cells=(v,*rest)
        w=np.prod(h[cells])
        q[cells]+=w
    return q/q[(0,)].sum()


def balance(h,lim=800):
    q=h.copy()
    for it in range(lim):
        for j in reversed(range(q.ndim)):
            q/=q.sum(axis=tuple(k for k in range(q.ndim) if k!=j),keepdims=True)
        if it%10==0 and max(np.max(np.abs(q.sum(axis=tuple(k for k in range(q.ndim) if k!=j))-1)) for j in range(q.ndim))<2e-13:
            return q
    raise AssertionError('scaling tolerance')


def tables():
    rng=np.random.default_rng(23120261227)
    sig=Counter()
    resid=0.
    def coin(v):
        return {i:tuple(j for j,z in enumerate(v) if z==i) for i in set(v)}
    for m,n,nt in [(2,4,30),(3,4,20),(4,3,45),(5,2,20)]:
        allaxes=tuple(range(m))
        for _ in range(nt):
            w=np.exp(rng.uniform(-2.4,2.4,size=(2,)*m))
            law=w/w.sum()
            b=peel(law)
            roots=np.array(list(product((0,1),repeat=m)))[rng.choice(w.size,size=n,p=law.ravel())]
            vals=tuple(roots.T)
            h=b[allaxes][np.ix_(*vals)]
            raw=w[np.ix_(*vals)]
            pr=post(raw)
            sc=balance(raw)
            tilt=np.exp(rng.normal(0,.04,h.shape))
            st=balance(raw*tilt)
            assert np.max(np.abs(pr-post(h)))<2e-12
            assert np.max(np.abs(sc-balance(h)))<2e-12
            ell=np.log(n)
            ell0=np.log(tilt)
            def kl(q,v):
                return np.sum(q*np.log(q/v))/n
            assert kl(pr,st)-kl(pr,sc)<=2*np.max(abs(ell0))+2e-12
            # JLW11 for P and for the scaled table as feasible witness.
            f=np.zeros_like(h)
            pterm=np.zeros_like(h)
            for v in np.ndindex(h.shape):
                parts=coin(v)
                price=sum(max(0.,np.log(np.broadcast_to(b[s],w.shape)[tuple(roots[i])])-(len(s)-1)*ell) for i,s in parts.items())
                pterm[v]=price
                f[v]=h[v]*math.exp(-price)/n**(m-1)
            for H in (pr,sc):
                v0=(np.arange(n),)*m
                target=np.mean(np.log(n**(m-1)*sc[v0]/h[v0]))
                test=kl(H,f)-kl(H,sc)-np.sum(H*pterm)/n
                resid=max(resid,abs(test-target))
                assert abs(test-target)<2e-11
                for i in range(n):
                    for subset in b:
                        kept=sum(H[v] for v in np.ndindex(h.shape) if all(v[j]==i for j in subset))
                        marginal=H.sum(axis=tuple(k for k in allaxes if k not in subset))[(i,)*len(subset)]
                        assert abs(kept-marginal)<1e-12
                        sig['子集读回']+=1
                    if m==4:
                        u=H[i].sum(axis=2)
                        a=u[i,i]
                        J=math.log(a/(u[i].sum()*u[:,i].sum()))
                        assert abs(J)<=-math.log(a)+2e-12
                        pv=law[vals[0][i]].sum(axis=2)
                        true=math.log(pv[vals[1][i],vals[2][i]]*pv.sum()/
                           (pv[vals[1][i]].sum()*pv[:,vals[2][i]].sum()))
                        def err(s):
                            c=H.sum(axis=tuple(k for k in allaxes if k not in s))[(i,)*len(s)]
                            return math.log(c*n**(len(s)-1)/np.broadcast_to(b[s],w.shape)[tuple(roots[i])])
                        assert abs(J-true-err((0,1,2))+err((0,1))+err((0,2)))<1e-11
                        sig['四列读回']+=1
                sig['配平']+=1
    print(dict(sig),'最大代数残差',format(resid,'.4g'))


def expected_small():
    # Two independent binary rows, four columns; sum through every true
    # realisation, including equal values with different slot indices.
    cnt=Counter()
    for t in (2,6,12):
        a=np.array(list(product((0,1),repeat=4)))
        x,b,y,d=a.T
        raw=(1+t*(x==b))*(1+t*(y==b))*(1+2*(d==(x^y)))
        p=raw.reshape((2,)*4)/sum(raw)
        h=peel(p)[(0,1,2,3)]
        measure=np.zeros_like(h)
        exact=np.zeros_like(h)
        for u,v in product(a,repeat=2):
            mass=p[tuple(u)]*p[tuple(v)]
            vals=np.array([u,v]).T
            e=h[np.ix_(*vals)]
            q=balance(e)
            po=post(e)
            for cell in np.ndindex(e.shape):
                actual=tuple(vals[j,i] for j,i in enumerate(cell))
                measure[actual]+=mass*q[cell]/2
                exact[actual]+=mass*po[cell]/2
                cnt['全律求和']+=1
        assert abs(measure.sum()-1)<1e-12
        assert abs(exact-p).max()<1e-12
        divergence=(measure*np.log(measure/p)).sum()
        assert -1e-14<divergence<math.log(15)+4*math.log(4)+1+4*(1+math.log(4/math.log(2)))
    print(dict(cnt))

def boundaries(length):
    # Interior cuts on the open lift, with the endpoints of the period identified.
    cuts={0:0}
    blocks=[(0,length)]
    depth=1
    while blocks:
        nxt=[]
        for a,b in blocks:
            if b-a>1:
                z=(a+b)//2
                assert z not in cuts and 0<z<length
                cuts[z]=depth
                nxt.extend(((a,z),(z,b)))
        blocks=nxt
        depth+=1
    assert sorted(cuts)==list(range(length))
    return cuts


def chamber_geometry():
    cnt=Counter()
    for k in (1,2,3,5,7,8,13,18,31,32,33,53,64,89,121):
        cy=boundaries(8*k)
        cz=boundaries(32*k)
        for rad in range(1,2*k+1):
            total=sum(1 for cuts in (cy,cz) for lev in cuts.values() if 2**lev+2<=rad)
            assert total<=4*rad
            cnt['候选切面']+=1
        # Recurrences for all rectangle types including the short last axis.
        @lru_cache(None)
        def cases(a,b,j):
            d=2**j+2
            assert max(a,b)+1<=300*k/2**j
            pairs=(4*k)**2-(2*max(0,2*k-2*d+1))**2
            assert pairs<=32*k*min(d,k)
            charge=3*3*(a+b+2)*pairs
            assert charge<=500000*k*k
            cnt['节点规格']+=1
            if a==b==1:
                return 1
            def split(s):
                return [s] if s==1 else [s//2,s-s//2]
            return sum(cases(i,l,j+1) for i,l in product(split(a),split(b)))
        assert cases(8*k,32*k,1)==256*k*k
        if k<=8:
            for j in set(cy.values())|set(cz.values()):
                d=2**j+2
                dist=lambda i:min(i,abs(2*k-i),4*k-i)
                cells=sum(min(dist(t),dist(x))<d for t,x in product(range(4*k),repeat=2))
                assert cells==(4*k)**2-(2*max(0,2*k-2*d+1))**2
                cnt['横切宽度']+=1
    print(dict(cnt))


def geometry4():
    # Exhaust all six positive faces. Stripped tangential keys, including
    # both directions along the other cut, must separate the unfixed graph.
    cnt=Counter()
    for k,ny,nz in ((2,5,7),(3,6,10),(4,9,13),(6,11,17)):
        shape=(4*k,4*k,ny,nz)
        cuts=(boundaries(ny),boundaries(nz))
        def point(i):
            return min(i,abs(i-2*k),4*k-i)
        def outside(e):
            (t,x,y,z),j=e
            if t in (0,2*k) and ((j>=2 and x<=2*k) or (j==1 and x<2*k)):
                return 1
            if x in (0,2*k) and j in (0,2,3):
                return 2
            for l in (2,3):
                if j!=l and min(point(t),point(x))>=2**cuts[l-2][(y,z)[l-2]]+2:
                    return 3
            return 0
        def nxt(a,j):
            return tuple((u+int(i==j))%shape[i] for i,u in enumerate(a))
        @lru_cache(None)
        def tag(e):
            (t,x,y,z),j=e
            fixed=outside(e)
            cnt['第四列' if fixed==3 else '前三列' if fixed else '内部']+=1
            return fixed,min((cuts[l-2][(y,z)[l-2]] for l in (2,3) if j!=l),default=99)
        markers=[{},{}]
        for a in product(*map(range,shape)):
            for i,j in combinations(range(4),2):
                edges=((a,i),(a,j),(nxt(a,i),j),(nxt(a,j),i))
                active=[(e,tag(e)[1]) for e in edges if tag(e)[0]==0]
                for depth in {-1}|{l for e,l in active}:
                    rest=[e for e,h in active if h>depth]
                    if len(rest)<2:
                        continue
                    for v in (2,3):
                        if depth<0:
                            continue
                        def side(e):
                            x=e[0][v]
                            k1=v-2
                            if (depth,x) not in markers[k1]:
                                markers[k1][depth,x]=max(j for j,d in cuts[k1].items() if j<=x and d<=depth)
                            return markers[k1][depth,x]
                        assert len({side(e) for e in rest})<=1
                        cnt['面分隔']+=1
                cnt['原面']+=1
        tag.cache_clear()
    assert cnt['第四列']>0
    print(dict(cnt))


def toy_contraction():
    # Independent exact Z2 plaquette contraction, with all internal signs summed.
    # Use extents 2 through 4, small enough for an exhaustive dense cross-check.
    cnt=Counter()
    for ly,lz in ((2,3),(3,3),(3,4),(4,3)):
        cy,cz=boundaries(ly),boundaries(lz)
        allkeys=[(y,z,j) for y in range(ly) for z in range(lz) for j in (0,1)]
        for flag in range(4):
            known={e:(-1)**(sum(e)+flag) for e in allkeys if
                ((e[0]*5+e[1]+e[2]+flag)%3==0 or
                 (cz[e[1]] if e[2]==0 else cy[e[0]])==0)}
            missing=set(allkeys)-known.keys()
            faces={}
            for y,z in product(range(ly),range(lz)):
                faces[y,z]=((y,z,0),(y,z,1),((y+1)%ly,z,1),(y,(z+1)%lz,0))
            def weight(s,q):
                return 7+3*math.prod(s[e] for e in faces[q])
            def solve(a,b,c,d,S):
                cells=list(product(range(a,b),range(c,d)))
                need=set(e for q in cells for e in faces[q])-S.keys()
                yy=(a+b)//2
                zz=(c+d)//2
                yyblocks=((a,yy),(yy,b)) if b>a+1 else [(a,b)]
                zzblocks=((c,zz),(zz,d)) if d>c+1 else [(c,d)]
                separator=[e for e in need if
                    (e[2]==0 and e[1]==zz and d>c+1) or
                    (e[2]==1 and e[0]==yy and b>a+1)]
                if len(cells)==1:
                    assert not need
                    return weight(S,cells[0])
                res=0
                for spins in product((-1,1),repeat=len(separator)):
                    s=S|dict(zip(separator,spins))
                    res+=math.prod(solve(*u,*v,s) for u,v in product(yyblocks,zzblocks))
                return res
            direct=0
            for signs in product((-1,1),repeat=len(missing)):
                s=known|dict(zip(missing,signs))
                direct+=math.prod(weight(s,q) for q in faces)
                cnt['完整赋值']+=1
            assert solve(0,ly,0,lz,known)==direct
            cnt['闭圆递归']+=1
    print(dict(cnt))


def edge_cases():
    # Exact links near short-batch obstruction and the additive mod-q witness.
    ntest=0
    for k in range(2,38):
        n=k*k
        q=k**3
        lo=F(1,n)
        hi=lo+(1-lo)*q
        assert hi+(q-1)*lo==q
        assert 1<hi<=q and hi/n>F(k,2)
        for d in range(1,51):
            p=F(d,51)
            for x,y in product((p,(1+p)/2,F(1)),repeat=2):
                assert p<=p/(x*y)<=1/p
                ntest+=1
    print('小批与加法',ntest)


if __name__=='__main__':
    if sys.argv[1:] not in ([],['--lean']):
        raise SystemExit('Use check.py [--lean]')
    for test in (checks_collisions,tables,expected_small,chamber_geometry,geometry4,
                 toy_contraction,edge_cases):
        test()
    if '--lean' in sys.argv:
        lean()
