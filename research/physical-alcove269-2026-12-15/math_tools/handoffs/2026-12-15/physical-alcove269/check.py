"""Offline checks of the ALV finite estimates. No production sampling."""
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
    results = re.findall(r"'Alcove269\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Alcove269\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 40
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)


def finite_scalar():
    counts = [0, 0]
    # A subprobability of mass a under a measure of total mass b.
    for b in range(1, 20):
        for a, r, h in product(range(b+1), range(17), range(17)):
            q = F(r,16)
            x = q*a + F(h,16)*(b-a)
            assert q*a <= x <= b-(1-q)*a
            assert abs(x/b-q) <= 1-F(a,b)
            counts[0] += 1
    for k, d, s in product(range(2,19), range(1,12), range(1,7)):
        # d may exceed the horizon. The shift inequality still holds.
        t = [F((j*j+11*j*s+5*s) % 41, 41) for j in range(k+d)]
        assert sum(t[d:]) >= sum(t[:k])-sum(t[:d])
        counts[1] += 1
    print('ALV rational endpoint, prefix checks', counts)


def compare_kernels():
    # Matrix family with noncommuting losses. Each segment can record an
    # extra outcome on failed paths, so the least ratio is attained exactly.
    rng = np.random.default_rng(269)
    def expm(X):
        w,U = np.linalg.eigh(X)
        return (U * np.exp(w)) @ U.T
    def compare(A,B):
        nonlocal error
        error=max(error,float(np.max(np.asarray(A)-np.asarray(B))))
    def agree(A,B):
        nonlocal error
        error=max(error,float(np.max(np.abs(np.asarray(A)-np.asarray(B)))))
    error=0.0
    subsets=0
    strict=0
    ncases=0
    for n in (3,4,5,7):
        for _ in range(8):
            W = rng.uniform(.3,1.0,(n,n))/n
            W = (W+W.T)/2
            A = W-np.diag(W.sum(axis=1))
            R = np.diag(rng.uniform(.1,.8,n))
            Z = np.diag(rng.uniform(.1,.8,n))
            def B(t):
                return expm(t*A)
            def D(t):
                return expm(t*(A-R-(t/(1+t))*Z))
            p = np.array([.08,.15,.29,.48])
            u = np.array([.125,.625,.25,0.])
            E,U = np.linalg.eigh(R+Z-A)
            lam = E[0]
            f = np.abs(U[:,0])
            e = -f@A@f
            agree((R+Z-A)@f,lam*f)
            compare(0,e)
            compare(e,lam)
            strict += int(np.linalg.norm(D(.5)@D(1.0)-D(1.0)@D(.5)) > 1e-9)
            for t in (.001, .07, .4, 1., 2., 4., 10.):
                H = B(t)
                M = D(t)
                V = np.stack([r*M+l*(H-M) for r,l in zip(p,u)])
                agree(V.sum(axis=0),H)
                agree(np.min(V/p[:,None,None],axis=0),M)
                compare(M,H)
                compare(np.exp(-lam*t)*f,M@f)
                compare(-np.log(np.linalg.norm(M,ord=2))/t,lam)
                for s in (.11,.8,1.7):
                    for g in (0., .2):
                        compare(D(t+s+g), M@B(g)@D(s))
                for mask in product((0,1),repeat=4):
                    word = np.asarray(mask)
                    L = np.tensordot(word,V,axes=1)
                    q = word@p
                    compare(q*M,L)
                    compare(L-q*M,H-M)
                    compare(abs(f@L@f/(f@H@f)-q),1-np.exp(-lam*t)/(f@H@f))
                    compare(np.abs((L-q*H)@f),(H-M)@f)
                    subsets+=1
                ncases+=1
            # ALV14-15 with a finite horizon, before any compactness limit.
            step = .25
            g = lam+.03
            tail = [np.exp(g*i*step)*D(i*step)@np.ones(n) for i in range(33)]
            Fsum = sum(tail)
            for j in (1,2,5,9,12,16):
                c = np.exp(-g*j*step)
                compare(c*(Fsum-sum(tail[:j])),D(j*step)@Fsum)
                compare(c*(1-np.linalg.norm(sum(tail[:j]))/np.linalg.norm(Fsum)),
                        Fsum@B(j*step)@Fsum/(Fsum@Fsum))
    assert strict == 32 and error < 1.e-11
    print('ALV segments, events, noncommuting, max error', ncases,subsets,strict,error)


if __name__ == '__main__':
    assert sys.argv[1:] in ([], ['--lean'])
    finite_scalar()
    compare_kernels()
    for name in ('rate_check.py','seam_check.py'):
        subprocess.run([sys.executable, '-IB', str(Path(__file__).with_name(name))],
                       check=True)
    if '--lean' in sys.argv:
        lean()
