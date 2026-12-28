"""Offline checks of the HNG finite estimates. No production sampling."""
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
    results = re.findall(r"'Hinge244\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Hinge244\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 27
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)








def table(a):
    # Summing over hidden variables must always precede taking logarithms.
    n = a.ndim
    a = a.astype(float) / a.sum()
    cache = {}

    def lp(index):
        key = frozenset(index)
        if key not in cache:
            axes = tuple(i for i in range(n) if i not in key)
            cache[key] = np.log(a.sum(axis=axes, keepdims=True))
        return cache[key]

    def inf(x, y, z):
        assert not (set(x) & set(y) or set(x+y) & set(z))
        score = lp(x+y+z)+lp(z)-lp(x+z)-lp(y+z)
        assert abs(np.sum(a*np.exp(-score))-1) < 5e-12
        return score
    return lp, inf


def close(a, b):
    assert np.max(abs(a-b)) < 5e-12

def opening():
    rng = np.random.default_rng(24401)
    cases = 0
    nonzero = 0
    for n in (2, 3):
        for _ in range(60):
            mass = rng.integers(1, 1001, size=(n,) * 8).astype(float)
            mass *= mass
            p = mass/mass.sum()
            _, i = table(p)
            # D, I, J, R, Y, Hcorners, Hinside, Uextra.
            side = [4,5,7]
            cap = [6]
            d = i([2],[1,3,6],[0]+side)
            m = i([2],[4,5,6],[0,1,3])
            far = i([2],side,[0])
            first = i([2],[1,3],[0])
            extra = i([2],[7],[0,1,3,4,5,6])
            close(d + far, m + first + extra)
            assert np.sum(p * np.exp((m-d)/4)) <= (
                np.sum(p * np.exp(far/2))**0.5 + 1.e-12)
            q = [0]+side
            x = i([1],[2],q+[3])
            y = i([2],[3],q+[1])
            z = i([1],[3],q+[2])
            c = i([2],cap,q+[1,3])
            b = i([1],[3],q)
            close(x-z, i([1],[2],q)-b)
            close(y-z, i([2],[3],q)-b)
            close(d, x+y-z+b+c)
            big = i([1,2],[3,6],q)
            e = i([1],[3,6],q)
            close(x,d-big+e+z-b)
            close(big,y+c+e)
            if np.max(abs(b-z)) > .01:
                nonzero += 1
            cases += 1
    assert nonzero == cases
    print("HNG6-14", cases, "positive tables with nonvanishing correction")


def opposite():
    rng = np.random.default_rng(24402)
    cases = 0
    shared = 0
    # A_i, B_i, R_i, W_i, A_j, B_j, R_j, W_j, H_i, H_j, K, Uextra
    xyz = np.indices((2,)*12)
    for _ in range(36):
        def weight(*cols):
            a = rng.integers(1, 14, size=(2,)*len(cols)).astype(float)
            return a[tuple(xyz[t] for t in cols)]
        p = weight(3,7,8,9,10,11) * weight(0,1,2,3,8,10) * weight(4,5,6,7,9,10)
        p /= p.sum()
        _, i = table(p)
        left = right = 0
        du = i([0,4],[1,5],[2,3,6,7,11])
        for a,t,h in [(0,[7,11,6],8), (4,[3,11,2,0],9)]:
            b = a+1
            q = [a+2,a+3]
            score = i([a],[b,h],q)
            err = i([a],[10],q+[b,h])
            close(i([a],t+[6-b],q+[b,h,10]),0)
            left = left + score + err
            right = right + i([a],t,q)+i([a],[h,10],q+t+[1,5])
            shared += int(np.sum(p*err)>.00001)
        close(left-du, right)
        cases += 1
    assert shared == 2*cases
    print("HNG18", cases, "two-arm tables and", shared, "nonzero return corrections")


def odd():
    checks = 0
    for n in range(2,9):
        for x in product((0,1,2,3), repeat=n):
            a = sum(i&1 for i in x)
            b = sum(i>>1 for i in x)
            common = x.count(3)
            conflict = a*b - common
            assert a+b <= abs(a-b)+2+2*n*(conflict>0)
            checks += 1
    # Count all oriented cylinder pairs by transfer, no independence assumption.
    matrices = 0
    for m in range(2,6):
        for r in range(1,13):
            z = np.array([[1+(3*i+j*r+i*j)%7 for j in range(m)] for i in range(m)],dtype=object)
            z = z@z.T + np.eye(m,dtype=object)
            # u and its transpose are forward / backward events, with overlap.
            u = np.array([[(2*i+j+r)%5 <= r%4 for j in range(m)] for i in range(m)],dtype=object)
            b = z * u
            f = b-b.T
            for n in range(3,11):
                powers = [np.linalg.matrix_power(z,i) for i in range(n+1)]
                total = np.trace(powers[n])
                one = np.trace(b@powers[n-1])
                for k in range(1,n):
                    a, c = powers[k-1], powers[n-k-1]
                    assert np.trace(f@a@f@c) <= 0
                    if k*2 == n:
                        assert one**2 <= total*np.trace(b@a@b.T@c)
                    matrices += 1
    print("HNG19-22", checks, "oriented masks,", matrices, "reflection comparisons")


if __name__ == '__main__':
    assert sys.argv[1:] in ([], ['--lean'])
    opening()
    opposite()
    odd()
    if '--lean' in sys.argv:
        lean()
