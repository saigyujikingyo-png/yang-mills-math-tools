"""Offline checks of the PRY finite estimates. No production sampling."""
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
    results = re.findall(r"'Peakrelay277\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Peakrelay277\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 40
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)

def positive_matrices():
    # Pairs of unequal spectral times.  No positivity assumed for masked factors
    # as quadratic forms.  Include a zero root and nonconstant first vectors.
    cases = 0
    worst = 0.
    for scale in (0., .4, 1., 2.):
        for n in (3, 4, 5):
            rng = np.random.default_rng(4147 + n)
            for _ in range(8):
                B = rng.uniform(.01, 1., size=(n,n-1))
                W = B @ B.T + scale*np.eye(n)
                W /= np.linalg.norm(W, ord=2)
                lam, U = np.linalg.eigh(W)
                lam = np.maximum(lam, 0.)
                zz = rng.integers(0,n+2,size=(n,n))
                zz = np.triu(zz)+np.triu(zz,1).T
                mask = [zz == j for j in range(n+2)]
                q = [h*W for h in mask]
                patches = rng.integers(0, n, size=n)
                m = [np.diag((patches == j).astype(float)) for j in range(n)]
                nrm = lambda x: np.linalg.norm(x,ord='fro')
                for r in (1,2,n):
                    P = U[:,-r:] @ U[:,-r:].T
                    assert sum(nrm(P@Q@P) for Q in q) <= r+1e-12
                wp = [np.linalg.matrix_power(W,k) for k in range(21)]
                for family in (q,m):
                    D = sum((U.T@Q@U)**2 for Q in family)
                    assert np.all(D.sum(axis=0) <= 1+1e-12)
                    for a,b in ((0,2),(0,6),(2,4),(6,6),(1,19),(3,7)):
                        tr = sum(np.trace(Q@wp[a]@Q@wp[b]) for Q in family)
                        spec = (lam**a) @ D @ (lam**b)
                        worst = max(worst,abs(spec-tr))
                        assert abs(spec-tr)<1e-11
                        if a:
                            for r in (1,2):
                                P = U[:,-r:]
                                Wt = P @ np.diag(lam[-r:]**(a+b)) @ P.T
                                cut = max(np.trace(Q@wp[a+b]) for Q in m)
                                if family is m:
                                    assert (lam[-r:]**a) @ D[-r:,-r:] @ (lam[-r:]**b) <= cut*r+1e-12
                                    assert np.trace(Wt) <= np.trace(wp[a+b])+1e-12
                        cases += 1
    print("F277.4-7/P277.2-3 spectral comparisons", cases, "max error",format(worst,".2g"))


def released_positions():
    # Enumerate the *original* paths.  Each coarse length is two true steps.
    # Check the matrix identity after releasing exactly two edges of the coarse cycle.
    W=np.array([[3,1],[1,2]],dtype=np.int64)
    M=[np.diag(np.array(z,dtype=np.int64)) for z in ((1,0),(0,1))]
    N=16
    wp=[np.linalg.matrix_power(W,k) for k in range(N+1)]
    paths=np.array(list(product(range(2),repeat=N)))
    wt=W[paths,np.roll(paths,-1,axis=1)].prod(axis=1)
    assert wt.sum()==np.trace(wp[N])
    a, b=paths[:,::2],np.roll(paths[:,::2],-1,axis=1)
    checked=0
    for diag1,off,diag2 in product((0,1),repeat=3):
        label=np.array([[diag1,off],[off,diag2]])
        yes=label[a,b].astype(bool)
        Q=wp[2]*label
        power=[np.linalg.matrix_power(Q,k) for k in range(N//2+1)]
        full=yes.all(axis=1)
        assert wt[full].sum()==np.trace(power[N//2])
        for j in (3,4,5):
            loose=yes[:,[l for l in range(N//2) if l not in (0,j)]].all(axis=1)
            l,r=j-1,N//2-j-1
            assert min(l,r)>=2
            assert wt[loose].sum()==np.trace(wp[2]@power[l]@wp[2]@power[r])
            for v,vp in product((0,1),repeat=2):
                hit=paths[:,v]==paths[:,2*j+vp]
                z=sum(np.trace(wp[v]@m@wp[2-v]@power[l]@wp[vp]@m@wp[2-vp]@power[r]) for m in M)
                assert wt[hit&loose].sum()==z
                assert 0 <= z-wt[full&hit].sum() <= wt[loose].sum()-wt[full].sum()
                y=2*j+vp-v
                assert wt[hit].sum()==sum(np.trace(m@wp[y]@m@wp[N-y]) for m in M)
                checked+=1
    print("D277.4-6 paths",len(wt),"released pairs",checked)


def ordered_pairs():
    count=0
    # Exhaust small cycles, using the sharper lower bound threshold + 2h.
    for n in range(5,18):
        allsets=np.arange(1<<n)[:,None]
        bits=((allsets >> np.arange(n))&1).astype(np.int16)
        distance=np.abs(np.arange(n)[:,None]-np.arange(n))
        distance=np.minimum(distance,n-distance)
        total=bits.sum(axis=1)
        for r in range(1,(n-1)//4+1):
            D=((bits @ (distance>=r).astype(np.int16))*bits).sum(axis=1)
            for h in range(1,1+(n-r)//2):
                active=total>=r+2*h
                assert np.all(D[active] >= h*h)
                count+=int(active.sum())
    print("ordered-pair lower bounds",count)


def reset_gaps():
    # Fix a number k of iid uniform points, order them, and compare
    # the inclusion-exclusion law of the longest spacing with its two moments.
    count=0
    for k in range(2,27):
        for r in (F(1,21),F(1,12),F(1,7),F(1,3),F(2,9),F(9,20)):
            joint=[F(1)]+[max(1-j*r,0)**(k-1) for j in range(1,k+1)]
            prob=[math.comb(k,j)*sum((-1)**l*math.comb(k-j,l)*joint[j+l]
                                     for l in range(k-j+1)) for j in range(k+1)]
            assert sum(prob)==1 and min(prob)>=0
            E=sum(j*q for j,q in enumerate(prob))
            E2=sum(j*(j-1)*q for j,q in enumerate(prob))
            assert E==k*(1-r)**(k-1)
            assert E2==k*(k-1)*(1-2*r)**(k-1)
            assert (1-prob[0])*(E+E2)>=E*E
            count+=1
    print("circle spacings given number of resets",count)


def main():
    import runpy
    for name in ("relay_check.py","check_open.py","check_erasure.py"):
        runpy.run_path(str(Path(__file__).with_name(name)),run_name="__main__")
    positive_matrices()
    released_positions()
    ordered_pairs()
    reset_gaps()
    if "--lean" in sys.argv:
        lean()
    print("A/B/F/P/D277, open arc, erasure checks passed")


if __name__ == "__main__":
    main()
