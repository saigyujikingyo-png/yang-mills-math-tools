"""Offline checks of the TRL finite estimates. No production sampling."""
from itertools import product
from pathlib import Path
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
    results = re.findall(r"'Trellis254\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Trellis254\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 7
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)







def cycle_trials():
    rng = np.random.default_rng(25419)
    count = 0
    for nx, ny, m, n in product([2,5],[3,7],[1,8],[3,9]):
        for _ in range(80):
            a,b,c,d = [rng.integers(0,6,(j,k)).astype(float) for j,k in
                       [(m,nx),(m,ny),(n,nx),(n,ny)]]
            ax,by = a@c.T,b@d.T
            root = np.sqrt(ax*by)
            left,right = a.T@b,c.T@d
            uv = left@right.T
            cross = np.trace(uv@uv)
            assert cross == np.trace(ax@by.T@ax@by.T)
            lp = np.sum((left@left.T)**2)
            rp = np.sum((right@right.T)**2)
            assert cross**2 <= lp*rp*(1+1e-12)
            cycle = np.sum((root@root.T)**2)
            assert cycle <= cross*(1+1e-12)
            assert np.linalg.norm(root,2)**4 <= cycle*(1+1e-12)
            count += 1
    return count

def gram_example():
    # Arm messages indexed by the two-element subsets of a four-element set.
    from itertools import combinations
    m = np.array([[int(j in u) for j in range(4)]
                  for u in combinations(range(4),2)])
    root = m@m.T
    joint = m.T@m
    assert np.sum(root**2) == np.sum(joint**2)
    assert (root==1).sum() == 24
    assert (joint==3).sum() == 4
    assert (root**2).sum()==48
    assert (4+np.sqrt(2))**4 > 4*3**4

def half_trials():
    rng = np.random.default_rng(25420)
    for _ in range(600):
        x,y = [rng.random((k,12)) for k in (4,7)]
        x /= x.sum(axis=1)[:,None]
        y /= y.sum(axis=1)[:,None]
        a,b = x.T@x,y.T@y
        assert (a.sum(0)@b.sum(0))**2 <= 28*np.sum(a*b)+1e-11
        w = rng.exponential(size=(9,13))
        r,t = np.linalg.norm(w,axis=1),np.linalg.norm(w,axis=0)
        z = np.linalg.norm(w)
        for h in (1,1.4,2,3):
            tail = np.where(w > h*np.outer(r,t)/z, w, 0.)
            assert np.linalg.norm(tail,2) <= z/h+1e-10
    print('one-sided Gram comparisons: 600, Schur tails: 2400')

if __name__ == '__main__':
    print('rectangular Gram cycles:', cycle_trials())
    gram_example()
    half_trials()
    if '--lean' in sys.argv:
        lean()
