"""Offline checks of the FRG finite estimates. No production sampling."""
from fractions import Fraction as F
from itertools import product, combinations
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
    results = re.findall(r"'Ribbon267\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Ribbon267\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 32
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)


def matrix(x):
    return np.array(x, dtype=object)


def eye(n):
    return matrix([[F(i == j) for j in range(n)] for i in range(n)])


def reset(n):
    return matrix([[F(1,n) for _ in range(n)] for _ in range(n)])


def tracepath():
    # Exact arithmetic. Each top ideal is a reversible heat chain on
    # (observed, private). The front removes private coordinates and
    # merges some entire ideals. The factors need not be equal.
    blocks = 0
    chains = 0
    strict_minimum = 0
    combinations_checked = 0
    for states, latent in [(2,2), (2,3), (3,2)]:
        r, u = eye(states), reset(states)
        a, b = eye(latent), reset(latent)
        for j,k in product(range(1,4),repeat=2):
            outer = u+(r-u)*F(j,4)
            hidden = b+(a-b)*F(k,4)
            trans = np.kron(outer, hidden)
            assert np.array_equal(trans,trans.T)
            for mult in (1,2,3):
                weights = [F(i+1,sum(range(1,mult+1))) for i in range(mult)]
                assert sum(weights)==1
                for i in range(mult):
                    assert (weights[i]==1)==(mult==1)
                blocks +=1
                for n in range(2,5):
                    gaps = [(l+j+2*k)%4+1 for l in range(n)]
                    d=sum(gaps)
                    full = np.trace(np.linalg.matrix_power(trans,d))*mult
                    front = np.trace(np.linalg.matrix_power(outer,d))
                    zs=F(0)
                    floor=F(0)
                    low_single=F(0)
                    prodmean=F(0)
                    ti = [np.linalg.matrix_power(trans,h) for h in gaps]
                    oi = [np.linalg.matrix_power(outer,h) for h in gaps]
                    back = np.linalg.matrix_power(trans,d-gaps[0])
                    # Full thermal density = path weight. Direct enumeration
                    # of all private fibres. Different ideal labels share
                    # one projected factor; conflicting labels force min=0.
                    for row in product(range(states),repeat=n):
                        w=F(1)
                        for l in range(n):
                            w*=oi[l][row[l],row[(l+1)%n]]
                        prodmean+=w
                        vals=[]
                        for fib in product(range(latent),repeat=n):
                            y=[latent*i+t for i,t in zip(row,fib)]
                            pr=F(1)
                            for l in range(n):
                                pr*=ti[l][y[l],y[(l+1)%n]]
                            vals.append(pr)
                        zs+=sum(vals)
                        mn = min(vals)*latent**n
                        assert mn <= w
                        if mult==1:
                            floor+=mn
                        combinations_checked+=len(vals)
                    if mult==1:
                        for x,y in product(range(states*latent),repeat=2):
                            value=min(ti[0][latent*(x//latent)+i,y] for i in range(latent))
                            low_single+=value*back[y,x]
                        assert 0<floor<=low_single<=front
                        strict_minimum+=int(floor<front)
                    else:
                        assert floor == 0
                    assert zs*mult == full and prodmean==front
                    assert 0 < front <= full
                    chains+=1
    assert strict_minimum==81
    print("FRG9-17 exact blocks",blocks,"cycles",chains,
          "path terms",combinations_checked,"strict cases",strict_minimum)


def bridge():
    # Fixed-root rank-one split, independent draws and a bounded threshold.
    rng=np.random.default_rng(267)
    count=0
    for left,right,latent in product(range(2,6),repeat=3):
        v=rng.gamma(0.7,size=(latent,left))
        w=rng.gamma(0.7,size=(latent,right))
        pi = rng.dirichlet(np.ones(latent))
        val = np.einsum('ja,jb->jab',v,w)
        val /= np.einsum('jab,j->',val,pi)
        density=np.einsum('jab,j->ab',val,pi)
        for m in (1,2,3,4):
            root=np.zeros_like(density)
            for I in product(range(latent),repeat=m):
                root += pi[list(I)].prod()*np.sqrt(val[list(I)].mean(axis=0))
            assert np.min(np.sqrt(density)-root)>-1.e-12
            for c in (.01,.1,.5,1.2,5.,10.):
                g = np.einsum('jab,j->ab',val*(val<=c*density),pi)
                assert np.min(root+(c/m)**.25*np.sqrt(density)-np.sqrt(g))>-2.e-12
                assert np.sqrt(g.sum()) <= np.linalg.norm(root)+(c/m)**.25+1.e-11
                count+=1
    print("FRG8,15 mixtures",count)


def productwindows():
    # Independent check of the positive gap product and strong intersection.
    rng=np.random.default_rng(26007)
    err=0.
    count=0
    for n in range(3,12):
        x=rng.random((n,n))
        y=x+x.T
        h=np.diag(y.sum(axis=0))-y
        lam,q=np.linalg.eigh(h)
        def heat(t):
            return (q*np.exp(-lam*t))@q.T
        for b in range(12):
            m=rng.random((3,n))>.28
            m[:,0]=1
            p=m.all(axis=0)
            rate = np.linalg.eigvalsh(h[np.ix_(p,p)])
            lengths=rng.random(5)
            lengths=lengths/lengths.sum()*2
            T=np.eye(n)
            for i,step in enumerate(lengths):
                T=T@(m[i%3,:,None]*heat(step))
            assert np.trace(T)+1.e-10>=np.exp(-2*rate).sum()
            last=np.trace(heat(2.))
            for l in (1,2,4,8,16,32,64,128,256,512):
                z=heat(2/l)[np.ix_(p,p)]
                s=np.trace(np.linalg.matrix_power(z,l))
                assert last+1.e-10>=s>=np.exp(-2*rate).sum()-1.e-10
                last=s
                count+=1
            err=max(err, abs(np.trace(heat(.8)@heat(1.2))-np.trace(heat(2.))))
    print("FRG21 compressed repetitions",count,"composition residual",err)


if __name__=='__main__':
    tracepath()
    bridge()
    productwindows()
    for name in ('single_check.py','path_forest_check.py','rp_check.py'):
        subprocess.run([sys.executable,'-IB',str(Path(__file__).with_name(name))],check=True)
    if '--lean' in sys.argv[1:]:
        lean()
    print('FRG finite checks passed. No continuum limit or physical gap certified.')
