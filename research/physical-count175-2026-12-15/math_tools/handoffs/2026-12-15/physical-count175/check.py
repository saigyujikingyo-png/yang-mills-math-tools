"""Independent deterministic finite checks for PC1–81. No Wilson sampling."""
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
    results = re.findall(r"'Count175\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Count175\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 32
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)

def geometry():
    cnt=0
    for L in range(1<<17,(1<<17)+(1<<15),8):
        m=256
        b=L//(128*m)
        i=(L+6*m-1)//(6*m)
        o=L//(4*m)
        assert 8*b < i < o and 2*o+4 < L//m
        # Every starting position has these two possible integer spacings.
        assert (55*L+m-1)//m+o<L//4 and (32-24)*L//m>2*o+4
        assert ((m//2)*L)//m==L//2
        cnt+=m
    print("PC62–72  integer positions",cnt)


def walk(rng):
    # Check compression, sign traversal and discarded-mass estimates.
    count=0
    for n in range(5,32):
        for iteration in range(10):
            k=int(rng.integers(2,n))
            phi=rng.uniform(size=(n,k))
            phi/=np.linalg.norm(phi,axis=0)
            W=rng.uniform(0,1,(n,n))
            W=W@W.T/n
            W/=np.linalg.norm(W,2)
            G=np.eye(n)-W
            F=phi.T@G@phi
            C=np.max(np.linalg.eigvalsh(F))
            assert np.linalg.eigvalsh(C*G-G@phi@phi.T@G).min()>-1e-8
            R=rng.uniform(0,1,(n,n))
            R/=np.linalg.norm(R,2)
            for g in [1,3,7]:
                T=np.linalg.matrix_power(W,g)
                norm=np.linalg.norm(R.T@T@G@phi,"fro")**2
                rhs=C*np.trace(R.T@T@G@T@R)
                assert norm<=rhs+2e-10
                assert rhs<=C*np.linalg.norm(T@G@T,'fro')*np.linalg.norm(R,'fro')+2e-10
                count+=1
            Q0=np.maximum(rng.uniform(-.1,.4,(k,k)),0.)**2
            Q=Q0+rng.uniform(-.005,.005,(k,k))
            Q=np.maximum(Q,0.)
            r0=np.sqrt(Q0).sum()
            for d in [.001,.03,.15]:
                assert Q[Q<d].sum()<=np.abs(Q0-Q).sum()+math.sqrt(d)*r0+1e-12
            b=rng.exponential(2,k)
            cut=1
            cost=0
            for t in sorted(set([1.,*b[b>1]])):
                cost+=(t-cut)*np.sum(b>=t)
                cut=t
            assert abs(cost-np.maximum(0,b-1).sum())<1e-10
    print("PC63–75  signed Bessel, excursions and pruning",count)


def spectral(rng):
    cases=0
    for n in range(3,21):
        for rank in range(1,n):
            Q=rng.normal(size=(n,n))
            A=(Q+Q.T)/2
            v=rng.normal(size=(n,rank))
            B=A-v@v.T
            for h in (.012,.4,2.):
                a=np.linalg.eigvalsh(A)
                b=np.linalg.eigvalsh(B)
                x,y=np.clip(a,-h,h),np.clip(b,-h,h)
                loss=sum(np.sum((np.maximum(0,s*x)-np.maximum(0,s*y))**2) for s in (-1,1))
                assert loss<=2*h*h*rank+1e-9
                assert loss<=np.sum((A-B)**2)+1e-9
                cases+=1
    print("PC56  spectral clipping and rank bounds",cases)


def pairing(rng):
    cases=0
    for n in range(2,65):
        for it in range(24):
            q=rng.normal(size=(n,n))**2
            q=(q+q.T)/2
            q=q/np.max(q.sum(axis=1))
            q+=np.diag(1-q.sum(axis=1))
            W=(q@q)/n
            marker=rng.random(n)
            radius=rng.uniform(.02,.32)
            ix=np.argsort(marker)
            blocks=np.split(ix,np.flatnonzero(np.diff(marker[ix])>=radius/2)+1)
            matches=0
            good=0.
            for B in blocks:
                win=W[np.ix_(B,B)]
                amount=win.sum()-np.trace(win)
                assert amount<=(len(B)-1)/n+1e-12
                good+=amount
                for a,b in zip(B[::2],B[1::2]):
                    assert abs(marker[a]-marker[b])<radius
                    matches+=1
            assert matches>=good*n/2-1e-10
            cases+=1
    print("PC77–81  reversible transport tests",cases)


if __name__=="__main__":
    rng=np.random.default_rng(1751218)
    src=Path(__file__).resolve().with_name("finite.py")
    mod={}
    exec(compile(src.read_text(),str(src),"exec"),mod)
    for name in ("exact","finite_tables","exact_blocks"):
        mod[name]()
    spectral(rng)
    geometry()
    walk(rng)
    pairing(rng)
    if "--lean" in sys.argv:
        lean()
    print("PASS finite checks only. No Wilson simulation or analytic premise is certified here.")
