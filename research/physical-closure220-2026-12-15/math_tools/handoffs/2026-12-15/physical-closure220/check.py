"""Independent deterministic finite checks for CL. No Wilson sampling."""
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
    results = re.findall(r"'Closure220\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Closure220\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 29
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)

def close(x, y, scale=3.e-9):
    assert np.allclose(x, y, atol=scale, rtol=scale), (x, y)


def finite_programs():
    """Every 0/1 graph on four vertices, two-direction signs and degree."""
    rng = np.random.default_rng(122408)
    n = 4
    pairs = [(i,j) for i in range(n) for j in range(i)]
    masks = []
    for bits in product((0., 1.),repeat=len(pairs)):
        f = np.zeros((n,n))
        for bit, (i,j) in zip(bits, pairs):
            f[i,j] = f[j,i] = bit
        masks.append(f)
    count = 0
    for a in range(24):
        p = rng.lognormal(0,2,size=(n,n))
        p /= p.sum()
        xi = rng.uniform(.2,1,size=n)
        xi /= xi.sum()
        mu, nu = p.sum(axis=1), p.sum(axis=0)
        w = (xi+mu+nu)/3.
        outer = np.outer(w,w)
        H = (p+p.T)/(2*np.sqrt(outer))
        sp = np.linalg.eigvalsh(H)
        assert max(abs(sp)) <= 1.5+1e-10
        for f0 in masks:
            f = f0 / (1 + (a%5))
            deg = f @ w
            t = max(deg)
            L = np.diag(deg) - np.sqrt(outer)*f
            sl = np.linalg.eigvalsh(L)
            assert sl[0] > -1e-11 and sl[-1] <= 2*t+1e-11
            v = -np.trace(H@L)
            close(v,np.sum(p*f) - np.dot(np.diag(p)/w, deg))
            assert v <= 2*t*sum(np.maximum(-sp,0.0))+1e-11
            assert np.sum(np.outer(mu,nu)*f)<=3*t+1e-11
            count += 1
    print("CL3-7 finite graph checks",count)


def signed_erasure():
    """Random positive ordered steps with actual short trace and skewed redraws."""
    rng = np.random.default_rng(220312)
    ntest = cells = deleted = trials = 0
    for n,b,rep in product((3,5,8),(1,2,3,4),range(4)):
        d = rng.uniform(.1,1.,size=(n,n))
        step = d@d.T+(2+rep*12)*np.eye(n)
        step /= np.linalg.eigvalsh(step)[-1]
        base = np.linalg.matrix_power(step,b)
        z = np.trace(base@base)
        xi = np.diag(base)/np.trace(base)
        tr = np.trace(base)**2/z
        obs = rng.uniform(.01,.99,size=(b,n,n))**(1+rep)
        st = np.stack([obs*step,(1-obs)*step],axis=1)
        redraw = np.array([[.001,.999] if (i+rep)%2 else [.3,.7] for i in range(b)])
        slots = list(product(range(2),repeat=b))
        subsets = [a for a in slots if sum(a)<b]
        nb = 2**(b+1)+1
        pp = {}
        def ordered(q):
            mat = np.eye(n)
            for m in q:
                mat = mat@m
            return mat*base/z
        for c in slots:
            pp[c] = ordered([st[j,h] for j,h in enumerate(c)])
        close(sum(pp.values()),base**2/z)
        assert np.all(sum(pp.values())<=tr*np.outer(xi,xi)+1.e-10)
        raw = {}
        total_diag = avg_ref = moment = inv = 0.
        for c in slots:
            pc = pp[c].sum()
            p = pp[c]/pc
            mu,nu = p.sum(axis=1),p.sum(axis=0)
            R = p.copy()
            mix = mu+nu+xi
            refs = []
            for s in subsets:
                full = sum(pp[u] for u in slots if all(a==v or not b0 for a,v,b0 in zip(u,c,s)))
                val = full/full.sum()
                l,r = val.sum(axis=1),val.sum(axis=0)
                jbound = np.max(val/np.outer(l,r))
                mix += l+r
                coef = math.prod(redraw[i,c[i]] for i in range(b) if not s[i])/pc
                table = full*coef
                refs.append((table,nb*jbound*table.sum()))
                R += (-1)**(b-sum(s))*table
                avg_ref += pc*jbound*table.sum()
                deleted += 1
            w = mix/nb
            close(sum(w),1.)
            raw[c] = ordered([st[i,a]-redraw[i,a]*step for i,a in enumerate(c)])
            close(R*pc,raw[c])
            T = p/np.outer(w,w)
            logscale = p/np.outer(mu,nu)
            T0 = R/np.outer(w,w)
            dag = np.diag(T0)
            V = np.maximum(0.,(T0+T0.T-dag[:,None]-dag[None,:])/2)
            total_diag += pc*sum(np.diag(p)/w)
            moment += (pp[c]*T/(1+V)).sum()
            inv += (pp[c]*(1+V)/logscale).sum()
            assert (p*np.sqrt(logscale/T)).sum() <= 1.0000001
            for cutoff in (.03,.2,.7):
                f = (np.maximum(T,T.T)>nb/cutoff).astype(float)
                assert max(f@w)<=cutoff+1e-10
                for table,cap in refs:
                    assert sum(np.diag(table)/w)<=cap+1e-7
                    assert (f*table).sum()<=cutoff*cap+1e-7
                trials+=1
            cells += n*n
        for c in slots:
            for j in range(b):
                twin = tuple(x if i!=j else 1-x for i,x in enumerate(c))
                close(raw[c]+raw[twin],np.zeros_like(base))
        assert total_diag<=nb*tr+1e-8
        assert moment<=2+nb**2*(tr+3*avg_ref)+1e-8
        assert inv<=1+nb**2*(2**b+nb*(tr+avg_ref))+1e-8
        ntest += 1
    print("CL9-19 cycles, cells, proper deletions, caps",ntest,cells,deleted,trials)

def contrast():
    """Finite XOR and bounded Walsh perturbations, tested away from the asymptotic limit."""
    exact = nt = 0
    for n in (2,4,8,16):
        for b in range(1,5):
            for theta in (F(1,10),F(2,3),F(17,18)):
                weights = [theta*int(x==0)+(1-theta)/n for x in range(n)]
                ramp = [F(int(x==0)) for x in range(n)]
                for _ in range(b):
                    ramp = [sum(ramp[q]*weights[q^x] for q in range(n)) for x in range(n)]
                assert ramp[0]-ramp[-1]==theta**b
                for g in range(1,n):
                    reward = sum(ramp[i^(i^g)^g]-ramp[i^i^g] for i in range(n))/n
                    assert reward==theta**b
                    exact+=1
    for m in (2,4,8,16,32,64):
        W = np.array([[1.]])
        while len(W)<m:
            W = np.block([[W,W],[W,-W]])
        for sig in (-1.,1.):
            N = 2*m
            H = (1+sig*np.kron(W,[[1.,-1.],[-1.,1.]])/2)/N
            close(H.sum(axis=1),1.)
            close(np.maximum(0.,-np.linalg.eigvalsh(H)).sum(),math.sqrt(m)/4)
            assert np.max(H*N)<=1.5
            nt+=1
    print("exact XOR graphs and bounded Walsh controls",exact,nt)

if __name__ == '__main__':
    finite_programs()
    signed_erasure()
    contrast()
    if '--lean' in sys.argv:
        lean()
    print('CL complete')
