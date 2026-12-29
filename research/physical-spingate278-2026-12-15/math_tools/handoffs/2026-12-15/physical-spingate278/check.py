"""Offline checks of the SPG finite estimates. No production sampling."""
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
    results = re.findall(r"'Spingate278\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Spingate278\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 34
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)

def ordering():
    # Work entirely modulo N in the collision detector. Use lifted coordinates
    # only to select the slot. Deliberately put some clusters astride the seam.
    rng = np.random.default_rng(278)
    totals = dict(layouts=0, anchors=0, faces=0, past=0,
                  avoided=0, collisions=0, ties=0)
    for dim in (2,3,4):
        for case in range(26):
            R = 5 + case % 2
            N = 13 * R + case % 4
            raw = {(N-1,0,0,0), (0,0,0,0), (N-1,1,0,0),
                   (0,N-1,0,0), (0,1,0,0)}
            if dim < 4:
                raw.add((0,0,0,1))
            for j in range(case % 13):
                raw.add(tuple(int(v) % N for v in rng.integers(-2, 3, size=4)))
            if case % 3 == 1:
                raw.add((N-4*R-2,0,0,0))
            raw = sorted(raw)
            offsets = np.array(raw, dtype=int)
            lifted = offsets.copy()
            for i in range(dim):
                coords = sorted(set(lifted[:,i]))
                gap,base = max(((v-u) % N if v != u else N, v)
                               for u,v in zip(coords,coords[1:]+coords[:1]))
                assert gap >= 4*R
                lifted[:,i] = (offsets[:,i] - base) % N
                assert lifted[:,i].max() <= N-4*R
            totals['layouts'] += 1
            for moment in (0,R-1):
                sign = 1 if moment == 0 else -1
                order = lambda y: (sign*int(y[1]),int(y[0]),*map(int,y[2:dim]))
                high = max(order(d) for d in lifted)
                slot = next(i for i,d in enumerate(lifted) if order(d)==high)
                totals['ties'] += sum(order(d)==high for d in lifted) - 1
                side = [range(R-1),range(1,R) if moment == 0 else range(R-1)]
                side += [range(R)] * (dim-2)
                points = [(*y,*([0]*(4-dim))) for y in product(*side)]
                assert all(sign*(y[1]-moment) > 0 for y in points)
                private = {tuple((y+offsets[slot]) % N): y for y in points}
                assert len(private) == len(points)
                totals['anchors'] += 1
                for y in points:
                    totals['faces'] += 1
                    now = 0
                    for j,d in enumerate(raw):
                        a,b,c,e = (int(t)+int(v) for t,v in zip(d,y))
                        for other in (0,-sign):
                            z = private.get((a%N,(b+other)%N,c%N,e%N))
                            if z is None:
                                continue
                            if z==y:
                                assert j==slot and other==0
                                now += 1
                            else:
                                assert order(z)<order(y)
                                totals['past'] += 1
                    assert now == 1
                for s in range(R-1):
                    for d in offsets:
                        edge = (s,moment,1 if dim>=3 else 0,1 if dim>=4 else 0)
                        assert tuple((d+edge) % N) not in private
                        totals['avoided'] += 1
    # Genuine periodic obstruction to a naive one-order proof.
    for n in (8,9,10,11,12):
        for gap in range(1,n):
            edges = [(i,(i+gap)%n) for i in range(n)]
            assert any(y>=x for x,y in edges) and any(y<x for x,y in edges)
            totals['collisions'] += n
    print('OR3 integer modular checks', totals)
    assert totals['past'] and totals['avoided'] and totals['ties']


def adapted():
    # Noncommuting increments rotated using the entire previously seen word.
    # Check the conditional trace inequality at every internal node.
    tested=0
    maxratio=0.0
    diag = np.diag([1.,0.])
    for coeff in [0.17, 2.02, 7.21, 11.11]:
        for p in [.05,.28,.48,.5]:
            a = min(p,1-p)
            def trace(B):
                return np.exp(-np.linalg.eigvalsh(B)).sum()
            level=[(1,np.zeros((2,2)))]
            for _ in range(8):
                nxt=[]
                for word,H in level:
                    ang = coeff*word
                    R=np.array([[math.cos(ang),-math.sin(ang)],[math.sin(ang),math.cos(ang)]])
                    A=R@diag@R.T
                    B=np.eye(2)-A
                    rho = (p*trace(H+A)+(1-p)*trace(H+B))/trace(H)
                    assert rho <= 1-(1-math.exp(-1))*a+2e-14
                    maxratio=max(maxratio,rho)
                    tested+=1
                    nxt += [(word*2,H+A),(word*2+1,H+B)]
                level=nxt
    print('OR5 history-dependent two-dimensional tests',tested,'max ratio',maxratio)
    assert tested == 4080


def cap_check():
    # Normalized S^3 cap radial density. Weak and saturated regimes.
    nodes,weights=np.polynomial.legendre.leggauss(192)
    count=0
    worst=1.
    for B in (1,2,10,90,1000,50000):
        theta = (1+nodes)/(2*np.sqrt(B))
        w = weights*np.sin(theta)**2
        w /= w.sum()
        for two in (1,2,3,4,12,21,64,145):
            alpha=min(1,two*(two+2)/(4*B))
            phases=np.outer(np.arange(-two,two+1,2),theta)
            for a in np.linspace(0,math.pi,23):
                terms=np.minimum(alpha,4*np.sin((a+phases)/2)**2)
                observed=np.mean(terms@w)/alpha
                assert .08 < observed <= 1+1e-12
                count+=1
                worst=min(worst,observed)
    print('XP4 finite cap checks',count,'lowest normalized average',worst)


def checks():
    import runpy
    runpy.run_path(str(Path(__file__).with_name('spin_check.py')),run_name='__main__')
    ordering()
    adapted()
    cap_check()
    if '--lean' in sys.argv:
        lean()


if __name__ == '__main__':
    checks()
