"""Independent deterministic finite checks for PT. No Wilson sampling."""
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
    results = re.findall(r"'Port206\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Port206\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 32
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)

def close(x, y, scale=3.e-9):
    assert np.allclose(x, y, atol=scale, rtol=scale), (x, y)


def bridges():
    # Full exterior completion depends on the first and the last variable.
    # All internal bridge identities must survive it.
    from random import Random
    gen = Random(2064113)
    def w():
        return F(gen.randrange(1, 29), gen.randrange(1, 8))
    def vec(n):
        return [w() for _ in range(n)]
    def mat(m,n):
        return [vec(n) for _ in range(m)]
    def mv(row,a):
        return [sum(x*y for x,y in zip(row,c)) for c in zip(*a)]
    def mm(a,b):
        return [mv(row,b) for row in a]
    def apply(l,m,r):
        return [[l[i]*x/r[j] for j,x in enumerate(row)] for i,row in enumerate(m)]
    count = 0
    changed = 0
    for _ in range(70):
        n = gen.randint(2,4)
        m = gen.randint(2,4)
        b = gen.randint(2,4)
        c = gen.randint(2,4)
        prior, yz, yw, wj, ext = vec(n), mat(n,m), mat(m,b), mat(b,c), mat(n,c)
        l = mv(prior,yz)
        t = mv(l,yw)
        u = mv(t,wj)
        r01, r12, r23 = apply(prior,yz,l), apply(l,yw,t), apply(t,wj,u)
        r02, r03 = mm(r01,r12), mm(mm(r01,r12),r23)
        for r in (r01,r12,r23,r02,r03):
            assert all(sum(col)==1 for col in zip(*r))
        calc = [[sum(yz[x][y]*yw[y][i]*wj[i][j]*ext[x][j]
                     for y,i in product(range(m),range(b))) for j in range(c)] for x in range(n)]
        yprior = vec(m)
        den = sum(yprior)
        yprior = [z/den for z in yprior]
        center = [[yw[y][i]+yw[y][b-1-i]+yw[m-1-y][i]+yw[m-1-y][b-1-i]
                   for i in range(b)] for y in range(m)]
        cp = mv(l,center)
        rc = apply(l,center,cp)
        for x,j in product(range(n),range(c)):
            tot1 = tot2 = F(0)
            for i in range(b):
                term = loss = score = F(0)
                for y in range(m):
                    joint = yz[x][y]*yw[y][i]*wj[i][j]*ext[x][j]/calc[x][j]
                    assert joint==r01[x][y]*r12[y][i]*r23[i][j]/r03[x][j]
                    term += joint
                    loss += joint*yprior[y]/r12[y][i]
                    score += joint*yprior[y]/rc[y][i]
                    count += 1
                tot1 += term*r03[x][j]/r02[x][i]
                tot2 += term
                assert loss*r02[x][i]==term*sum(a*d for a,d in zip(r01[x],yprior))
                assert score*t[i]<=loss*cp[i]
            assert tot1==tot2==1
        for j in range(c):
            changed += int(calc[0][j]/sum(v[j] for v in calc)!=r03[0][j])
        # GT conditional likelihood on W is not the one-sided prediction.
        assert mm(yz,yw)!=mm(yz,center)
    assert changed>130
    print('PT3–9: %d rational path terms, %d differing outer marginals' % (count,changed))


def gram_audit():
    gen = np.random.default_rng(206)
    tested = collision = 0
    for n in range(2,34):
        for r in range(1,6):
            s = gen.random((n,n)) + np.eye(n)*n**2 * 2
            a = np.exp(gen.normal(size=n))
            b = np.exp(gen.normal(size=n))
            t = s*a[:,None]*b[None,:]
            z = t/np.diag(t)[:,None]
            np.fill_diagonal(z,0)
            m = s/np.diag(s)[:,None]
            np.fill_diagonal(m,0)
            norm = max(m.sum(0).max(),m.sum(1).max())
            close(max(abs(np.linalg.eigvals(z))),max(abs(np.linalg.eigvals(m))))
            assert max(abs(np.linalg.eigvals(z)))<=norm+1.e-10
            low = s.copy()
            low *= np.exp(2j*np.pi*gen.random((n,n))).real
            np.fill_diagonal(low,np.diag(s))
            for H in (low,s):
                sig = np.linalg.svd(H/np.diag(s)[:,None],compute_uv=False)
                assert min(sig)>=1-norm-1.e-10 and max(sig)<=1+norm+1.e-10
            # Independence of the four one-end rescalings of a swap test.
            close(t*t.T/(np.diag(t)[:,None]*np.diag(t)[None,:]),
                  s*s.T/(np.diag(s)[:,None]*np.diag(s)[None,:]))
            L = gen.integers(-4,5,(n,r))@gen.integers(-6,7,(r,n))
            R = gen.integers(-6,7,(n,r))@gen.integers(-4,5,(r,n))
            assert np.linalg.matrix_rank(L*R)<=r*r
            tested += 1
    # Independent roots given a common base, explicit expectation over all labels.
    for weights in product((1,2,3,5), repeat=4):
        p = np.array(weights,dtype=object).reshape(2,2)*F(1,sum(weights))
        y = p.sum(axis=1)
        v = p.sum(axis=0)
        for num in range(1,11):
            q = np.array([[F(1,num+1),F(num,num+1)],[F(num,num+1),F(1,num+1)]],
                         dtype=object)
            g = q/y[:,None]
            assert y@g@v==1
            collision += 1
    print('PT10–15: %d matrices, %d exact off-diagonal means' % (tested,collision))


def crossCheck():
    # Translation-invariant ordinary circle.  A path insertion may break symmetry.
    gen = np.random.default_rng(206154)
    count = 0
    for n,h in product((2,3,5,7),(1,2,3,4)):
        for _ in range(14):
            x = gen.random((n,n))
            step = x@x.T+np.eye(n)
            step /= np.linalg.eigvalsh(step)[-1]
            A = step*gen.random((n,n))
            K = np.trace(np.linalg.matrix_power(step,2*h))
            tr = np.trace(np.linalg.matrix_power(A@A.T,h))
            shift = np.linalg.norm(A,2)**(2*h)
            assert shift<=tr+1.e-12 and tr<=K+1.e-12
            if n<=3 and h<=3:
                explicit = sum(math.prod((A if i%2==0 else A.T)[z[i],z[(i+1)%(2*h)]]
                                         for i in range(2*h)) for z in product(range(n),repeat=2*h))
                close(explicit,tr)
            p = np.trace(A@np.linalg.matrix_power(step,2*h-1))/K
            assert tr/K+1.e-12 >= p**(2*h)
            count += 1
    print('PT17 and time reflections: %d positive cycles' % count)


def joint_blocks():
    # (X,Y,W,J) generated as a chain, two coordinates per intermediate wall.
    count=0
    gen = np.random.default_rng(206259)
    for _ in range(120):
        up = gen.integers(1,13,size=(3,4),dtype=np.int64)
        down = gen.integers(1,13,size=(4,2),dtype=np.int64)
        a,b = gen.integers(1,13,size=(2,2,2),dtype=np.int64)
        c = np.kron(a,b)
        raw = up[:,:,None,None]*c[None,:,:,None]*down[None,None,:,:]
        t = int(raw.sum())
        y=raw.sum(axis=(0,2,3)); w=raw.sum(axis=(0,1,3))
        yw=raw.sum(axis=(0,3))
        x=raw.sum(axis=(1,2,3)); j=raw.sum(axis=(0,1,2))
        xj=raw.sum(axis=(1,2))
        yj=raw.sum(axis=(0,2)); wj=raw.sum(axis=(0,1))
        xy=raw.sum(axis=(2,3))
        ywj=raw.sum(axis=0); xyj=raw.sum(axis=2)
        for f,g,v,d in product(range(3),range(4),range(4),range(2)):
            lhs=F(int(yw[g,v])*t,int(y[g])*int(w[v]))/F(int(xj[f,d])*t,int(x[f])*int(j[d]))
            rhs=(F(int(ywj[g,v,d])*int(j[d]),int(yj[g,d])*int(wj[v,d]))*
                 F(int(xyj[f,g,d])*int(x[f]),int(xy[f,g])*int(xj[f,d])))
            assert lhs==rhs
            count+=1
        cross=yw/c
        assert np.linalg.matrix_rank(cross)==1
    print('PT28–30: %d exact pointwise chain identities' % count)

def cyclic_geometry():
    # Give C on t=0,2,... .  X at x=0,1.  The boundary walls have no time edges
    # in common.  The strip moves between successive time intervals.
    tests=edges=0
    for h,jump,shift in product((2,3,4,8),(1,2,3,4),range(3)):
        n=jump*h
        # For every temporal arm divide the 1+1 projected box into 5 zones.
        # The faces of a 4D positive cell are assigned to any incident projected
        # unit square.  Every edge touching 2 zones must be retained.
        W=20
        def coords(t):
            u = (t//jump+shift)%3
            return (2+u,6+u,12+u,16+u)
        def zone(t,x):
            t %= n
            return sum(int(x>=b) for b in coords(t))
        def where(t,x):
            t %= n
            z=zone(t,x)
            return ('strip',t//jump,z) if z in (1,3) else ('inside',) if z==2 else ('outside',)
        def classify(t,x,axis):
            if axis==0:
                return 'wall' if x in coords(t) else 'free'
            if t%jump==0 and (x<9 or x>=11): return 'known'
            if axis>1 and x in coords(t): return 'wall'
            return 'free'
        for t,x,axis in product(range(n),range(W),range(4)):
            zones=set()
            for dt in ((0,) if axis==0 else (-1,0)):
                for dx in ((0,) if axis==1 else (-1,0)):
                    zones.add(where((t+dt)%n,(x+dx)%W))
            if len(zones)>1: assert classify(t,x,axis)!='free'
            edges+=1
        tests+=1
    print('PT28: %d shifted cyclic layouts, %d projected edge incidences' % (tests,edges))


def clipped_binary():
    # Check the null bound in reverse order with an arbitrarily dependent
    # baseline. Actual maximizing corruptions need no independence.
    from random import Random
    rng=Random(206302)
    tested=0
    for h in range(2,7):
        words=list(product(range(2),repeat=h))
        a=[rng.randrange(1,100) for _ in words]
        mass=dict(zip(words,[F(x,sum(a)) for x in a]))
        prefix={():F(1)}
        for x,p in mass.items():
            for i in range(h): prefix[x[:i+1]]=prefix.get(x[:i+1],F(0))+p
        for y in words:
            z=F(0)
            for x,p in mass.items():
                modified=0
                score=F(1)
                for i in range(1,h):
                    base=prefix[x[:i+1]]/prefix[x[:i]]
                    label=x[i-1]^y[i]
                    q=F(1+6*(x[i]==label),8)
                    cap=max(F(1),min(F(3),q/base))
                    score*=cap
                    modified+=int(cap==3)
                assert score>=3**max(0,modified-1)
                z+=p*score
                tested+=1
            assert z<=2**(h-1)
        # Cyclic product of good individual predictions can fail to normalize.
        z=sum(math.prod(F(9 if x[i]==x[i-1] else 1,10) for i in range(h)) for x in words)
        assert z==1+F(4,5)**h>1
    print('PT19–27: %d rational damaged-word comparisons and 5 seam traps' % tested)


def empirical():
    # Coarse rank k predictor covers its k chosen atoms in a nearly
    # deterministic joint law.  Nothing covers arbitrary crossed entries for free.
    count=0
    for m in (4,8,16,64,128,256):
        eps=F(1,m**3)
        a=1+eps
        denom=a+(m-1)*eps
        true=a/denom
        ratio=a/eps
        assert true>1-F(1,m**2)
        assert true+(1-true)*ratio**2>=(m-1)*m**3/denom
        for k in range(m+1):
            for h in (2,4,8,16):
                assert F(k,m)**(2*h) <= F(k,m)**h
                count+=1
    print('rank envelopes: %d constraints' % count)


if __name__=='__main__':
    bridges()
    gram_audit()
    crossCheck()
    joint_blocks()
    cyclic_geometry()
    clipped_binary()
    empirical()
    if '--lean' in sys.argv:
        lean()
    print('PT passed; finite checks only')
