"""Independent deterministic finite checks for RB. No Wilson sampling."""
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
    results = re.findall(r"'Ribbon217\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Ribbon217\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 34
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)

def close(x, y, scale=3.e-9):
    assert np.allclose(x, y, atol=scale, rtol=scale), (x, y)


def marginal(p, dims):
    keep=set(dims)
    return p.sum(axis=tuple(i for i in range(p.ndim) if i not in keep), keepdims=True)


def information(p, left, right, cond):
    assert not (set(left) & set(right) or set(left+right) & set(cond))
    def lp(i):
        return np.log(marginal(p, i))
    return lp(left+right+cond) + lp(cond) - lp(left+cond) - lp(right+cond)


def four_variables(rng):
    total=0
    for k in range(96):
        shape=tuple(rng.integers(2,4,8))
        p=np.exp(rng.normal(size=shape)*1.5)
        p/=p.sum()
        def i(a,b,c=()):
            return information(p,a,b,c)
        a,b,f,g,cx,cy,ax,by=[(k,) for k in range(8)]
        x,y,h=a+cx+ax,b+cy+by,cx+cy
        u0=i(a,b,f+g+h)
        u=i(x,y,f+g)
        d=i(f,g,x+y)
        w=i(x,y,f)+i(x,y,g)
        close(u,w+d+i(f,g)-i(x,y)-i(f,g,x)-i(f,g,y))
        close(u,u0+i(cx,y,f+g)+i(a+ax,cy,f+g+cx)+
              i(ax,b+by,f+g+h+a)+i(a,by,f+g+h+b))
        v0=i(f,g,a+b+h)
        close(v0-u0,i(f,g,a+h)+i(f,g,b+h)+i(a,b,h)-
              i(f,g,h)-i(a,b,f+h)-i(a,b,g+h))
        close(i(f+cx,g+cy,a), i(cx,g+cy,a)+i(f,cy,cx+a)+i(f,g,a+h))
        for s in (u0,u,v0,d,i(x,y,f),i(x,y,g)):
            close((p*np.exp(-s)).sum(),1)
        total+=p.size
    print("RB2,RB17 and four intersections, positive densities",total)


def double_fold(rng):
    # Each cell shares its four boundary words with the other cells.
    # W[a,c,b,d] is common to all four reflected quadrants.
    nt=0
    for _ in range(64):
        a,b,c,d=rng.integers(2,4,4)
        W=rng.integers(1,17,(a,b,c,d)).astype(float)
        m=W.reshape(a*b,c*d)
        l=m[:, :, None]*m[:, None, :]
        p=l[:,None,:,:]*l[None,:,:,:]
        z0=np.linalg.norm(m.T@m)**2
        close(p.sum(),z0)
        p/=z0
        # X=(A,A'), Y=(B,B'), F,F' have dim c, G,G' have dim d.
        P=p.reshape(a,b,a,b,c,d,c,d)
        xy=P.transpose(0,2,1,3,4,5,6,7).reshape(a*a,b*b,c,d,c,d)
        pg=xy.sum(axis=(4,5))
        D=information(pg,(2,),(3,),(0,1))
        Q=pg/pg.sum(axis=(2,3),keepdims=True)
        close(xy,Q[:,:,:,:,None,None]*pg[:,:,None,None,:,:])
        k=p/p.sum(axis=(0,1),keepdims=True)
        close(k,(l/l.sum(axis=0,keepdims=True))[:,None]*
              (l/l.sum(axis=0,keepdims=True))[None])
        exchange=lambda v:v.reshape(a*b,c,d,c,d).swapaxes(2,4).reshape(l.shape)/v
        r1=exchange(l)
        rc=r1[:,None]*r1[None]
        cross=p*rc
        close(cross,p.reshape(a*b,a*b,c,d,c,d).swapaxes(3,5).reshape(p.shape))
        rec=np.exp(D).reshape(a,a,b,b,c,d)
        rec=rec.transpose(0,2,1,3,4,5).reshape(a*b,a*b,c*d,1)
        close((cross*rec).sum(axis=(2,3)),p.sum(axis=(2,3)))
        A=np.minimum(1,r1)
        m2=A[:,None]*A[None]
        close((p*m2).sum(axis=(0,1)),p.sum(axis=(0,1))*
              ((A*l).sum(axis=0)/l.sum(axis=0))**2)
        assert np.all((p*m2*rec).sum(axis=(2,3))<=p.sum(axis=(2,3))+1e-10)
        crosshalf=(p*r1[:,None]).sum()
        assert 0<crosshalf<=1+1.e-10
        close(crosshalf,(p*r1[None]).sum())
        nt+=p.size
    print("RB1,5,7,8 identical quadrant fold",nt)


def ratio(m, s, t):
    a,b=s.T
    c,d=t.T
    return m[a,d]*m[b,c]/(m[a,c]*m[b,d])


def ordered_product(mm):
    y=mm[0]
    for x in mm[1:]:
        y=y@x
    return y


def circle(rng):
    count=0
    for n,reps in [(2,45),(3,18),(4,18),(5,12),(6,9),(8,4)]:
        path=np.indices((2,)*(2*n),dtype=np.int16).reshape(2*n,-1).T
        ss=[path[:,[i,i+n]] for i in range(n)]
        for _ in range(reps):
            mm=rng.integers(1,10,(n,2,2)).astype(float)
            # Different positive kernels along an arm. An independent replica shares them.
            r=np.stack([ratio(mm[i],ss[i],ss[(i+1)%n]) for i in range(n)])
            p=np.ones(path.shape[0])
            for i in range(n):
                p*=mm[i,ss[i],ss[(i+1)%n]].prod(axis=1)
            single=ordered_product(mm)
            close(p.sum(),np.trace(single)**2)
            p/=p.sum()
            theta=np.trace(single@single)/np.trace(single)**2
            for i in range(n):
                order=[(i+1+j)%n for j in range(n-1)]
                rest=ordered_product(mm[order])
                g=mm[i]*rest.T
                g/=g.sum()
                d=g/np.outer(g.sum(axis=1),g.sum(axis=0))
                tilt=d[ss[i][:,0],ss[(i+1)%n][:,0]]
                close((p*r[i]).sum(),theta)
                for j in order:
                    close((p*r[i]*r[j]).sum(),1)
                    close((p*r[i]*r[j]*tilt).sum(),1)
                    count+=p.size
                others=1-np.maximum(1-r[order],0).prod(axis=0)
                first=np.minimum(1,r[i])
                assert (p*tilt*first*others).sum()<=1+1e-9
                for u in (.2,.65,1.):
                    yes=(first>=u)&(r[order].max(axis=0)>=u)
                    assert (p*tilt*yes).sum()*u*u<=1+1e-9
                # Check a different preselected even set each time.
                subset=[i]+order[:2*(i%max(n//2,1))+1]
                close((p*tilt*r[subset].prod(axis=0)).sum(),1)
    print("RB12,14 actual ordered pair masks times paths",count)

def adaptive(rng):
    # Given endpoints, use the worst of stopping or ANY next wall.
    from functools import lru_cache
    total=0
    for length in range(2,7):
        for _ in range(4):
            m=rng.integers(1,24,(length,2,2)).astype(float)
            arc={(i,j):ordered_product(m[i:j]) for i in range(length)
                 for j in range(i+1,length+1)}
            def wt(i,j,a,b):
                h=arc[i,j]
                return h[a//2,b//2]*h[a%2,b%2]
            def survive(i,j,a,b):
                c=(b//2)+(b%2)*2
                return max(0.,1.-wt(i,j,a,c)/wt(i,j,a,b))
            @lru_cache(None)
            def envelope(ends):
                nonlocal total
                total+=1
                score=math.prod(survive(i,j,a,b) for (i,a),(j,b) in zip(ends,ends[1:]))
                best=score
                for t,((i,a),(j,b)) in enumerate(zip(ends,ends[1:])):
                    for h in range(i+1,j):
                        pred=0.
                        for k in range(4):
                            z=ends[:t+1]+((h,k),)+ends[t+1:]
                            pred+=envelope(z)*wt(i,h,a,k)*wt(h,j,k,b)/wt(i,j,a,b)
                        assert pred>=score-2.e-12
                        best=min(best,pred)
                return best
            for a,b in product(range(4),repeat=2):
                close(envelope(((0,a),(length,b))),survive(0,length,a,b))
            envelope.cache_clear()
    print("adversarial ordered cuts all states",total)


def rational():
    from fractions import Fraction
    assert F is Fraction
    count=0
    for n in (2,4,8,16):
        for mask in range(1<<n):
            indices=[i for i in range(n) if mask>>i&1]
            incident=[(i in indices or (i+1)%n in indices) for i in range(n)]
            assert sum(incident)<=2*len(indices)
            nbad=n-sum(incident)
            assert nbad*(nbad>=2)>=nbad-1
            count+=1
    print("cyclic incidence",count)
    for a,b,c,d in product(range(1,9),repeat=4):
        x=F(a*d,b*c)
        assert min(1,x)*min(1,1/x)==min(x,1/x)
        assert min(1,x)==1-max(0,1-x)
        u=F(a,b+a)
        v=F(c,d+c)
        assert (u*v)**2 <= (u**2+v**2)**2/4
    for p,w in product(range(1,101),range(101)):
        pp=F(p,100)
        ww=F(w,100)
        y=1-pp+2*ww
        if pp>2*ww:
            assert y>=0 and 0<=1-pp
        assert (2*pp+ww)**2>=8*pp*ww
    print("scalar rational ledger",8**4+10100)


def main():
    assert sys.argv[1:] in ([],['--lean'])
    rng=np.random.default_rng(217349)
    four_variables(rng)
    double_fold(rng)
    circle(rng)
    adaptive(rng)
    rational()
    if '--lean' in sys.argv:
        lean()
    print("PASS Ribbon217")


if __name__ == '__main__':
    main()
