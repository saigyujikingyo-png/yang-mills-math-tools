"""Offline checks of the ARC finite estimates. No production sampling."""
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
    results = re.findall(r"'Arcade248\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Arcade248\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 23
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)



from math import comb
from itertools import combinations


def spectral_filter():
    count = 0
    for n in range(16, 81, 4):
        cut = n // 2
        # Coefficients of the threshold polynomial in v/H.
        coeff = [sum((-1)**(j-i)*comb(n, i)*comb(n-i, j-i)
                     for i in range(cut, j+1)) for j in range(n+1)]
        assert not any(coeff[:4]) and sum(map(abs, coeff)) <= 3**n
        for m in range(33):
            den = 32**n
            t = sum(comb(n,i)*m**i*(32-m)**(n-i) for i in range(cut,n+1))
            assert t == sum(c*m**i*32**(n-i) for i,c in enumerate(coeff))
            assert 0 <= t <= den
            if m <= 8:
                tail = sum(comb(n-4,i)*m**i*(32-m)**(n-4-i)
                           for i in range(cut-4,n-3))
                assert t <= comb(n,4)*m**4*tail
            if m <= 8 or m >= 24:
                # Chernoff with tilt log 3 and p at most 1/4.
                assert min(t, den-t)*4**(n//2) <= den*3**(n//2)
            count += 1
    print('ARC7-9 threshold polynomials / marked quartets', count)


def identities():
    nt = 0
    for r in range(1,8):
        for a in product(range(4),repeat=r):
            sums = [sum(x**(2*i) for x in a) for i in range(1,r+1)]
            e = [1]
            for h in range(1,r+1):
                num = sum((-1)**(j-1)*e[h-j]*sums[j-1] for j in range(1,h+1))
                exact = sum(math.prod(x*x for x in z) for z in combinations(a,h))
                assert num == h*exact
                e.append(exact)
            assert sum(x>0 for x in a) == sum(x>0 for x in e[1:])
            nt += 1
    print('ARC12 diagonal Newton recursions', nt)
    nt = 0
    for r in range(1,19):
        for m in range(1,r+1):
            u = min(r-m,m)
            # All admissible independent columns through bipartite matching.
            use = min(r,2*(r-m))
            perm = [(i,m+i) for i in range(u)] + [(m+i,i) for i in range(u)]
            perm += [(i,i) for i in range(m+u,r)]
            assert len(set(a for a,_ in perm)) == len(set(b for _,b in perm)) == use
            assert all(max(a,b)>=m for a,b in perm)
            for k in range(m+1):
                for j in range(r-m+1):
                    if k <= r-m:
                        assert k+j <= use
                        nt += 1
    print('ARC13 block capacities incl. attaining partial permutations',nt)


def spins():
    import numpy as np
    from functools import lru_cache

    @lru_cache(None)
    def spin(n,a,b):
        states = list(product(range(2),repeat=n))
        index = {s:i for i,s in enumerate(states)}
        r = np.array([index[(s[0],)+s[1:][::-1]] for s in states])
        a0 = np.array(states,dtype=np.int64)
        intr = (a0==np.roll(a0,1,axis=1)).sum(axis=1)
        across = (a0[:,None,:]==a0[None,:,:]).sum(axis=2)
        # Positive Gram bond, unit diagonal, off-diagonal a^-2 or b^-2.
        u = np.power(float(a),intr-n)
        k = (u[:,None]*u[None,:])*np.power(float(b),2*(across-n))
        assert np.array_equal(r[r],np.arange(2**n))
        assert np.max(abs(k[r][:,r]-k)) < 1e-13
        assert np.linalg.eigvalsh(k).min() > -2e-12
        return k,r

    nt = 0
    for a,b in [(1.05,1.2),(1.2,1.05),(1.8,1.2),(2,3),(1.0,1.7)]:
        for length in (2,3,4):
            B,_ = spin(2*length,b,a)
            reps = np.arange(2**length)*(2**length+1)
            prev = []
            for h in (1,2,3,4):
                S,R = spin(2*h,a,b)
                ST = np.linalg.matrix_power(S,length)
                twist = ST[R,np.arange(len(R))].sum()
                fold = np.linalg.matrix_power(B,h)[np.ix_(reps,reps)].sum()
                assert abs(twist-fold) <= 2e-11*twist
                assert 0 < twist <= np.trace(ST)+1e-10
                prev.append(twist)
                if len(prev)>=3:
                    assert prev[-2]**2 <= prev[-1]*prev[-3]*(1+1e-11)
                nt += 1
    print('ARC14-16 anisotropic spin circles / repeated caps (float)',nt)

def tests():
    count = 0
    for x,y in product(range(129),repeat=2):
        for z in (0,1):
            t = z*(2*x+2*y-256)
            assert max(t,0)**2 <= 4*x*y
        t = max(2*x-128,0)+max(2*y-128,0)-128
        assert max(t,0)**2 <= 4*x*y
        count += 1
    print('ARC18 decision pairs',count)
    count = 0
    for j,t in product(range(1,32),range(1,17)):
        v = F(j,32)
        x,y = 1+4*v*v,4*v
        assert x-y == (1-2*v)**2
        assert (x**t-y**t == 0) == (v == F(1,2))
        assert x**t+y**t == sum(comb(t,i)*4**i*v**(2*i) for i in range(t+1)) + (4*v)**t
        count += 1
    print('ARC19 positive semigroup with a forbidden twisted trace',count)


if __name__ == '__main__':
    assert sys.argv[1:] in ([], ['--lean'])
    spectral_filter()
    identities()
    spins()
    tests()
    if '--lean' in sys.argv:
        lean()
    print('ARC248 finite checks passed')
