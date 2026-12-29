"""Offline checks of the AGC finite estimates. No production sampling."""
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
    results = re.findall(r"'Gallerygate275\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Gallerygate275\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 32
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)


def quadratic():
    # AGC5 at integer values. For m + n sqrt(2) <= sqrt(2) sqrt(A)
    # one could square with sign checks. Use integral coefficients instead.
    def leq0(x, y):    # x + y sqrt(2) <= 0
        if y >= 0:
            return x <= 0 and x*x >= 2*y*y
        return x <= 0 or x*x <= 2*y*y
    count = 0
    for a, b, c, d in product(range(10), repeat=4):
        z = (a-b)*(c-d)
        A = (a*a+b*b)*(c*c+d*d)
        for x, y in ((z, a*d+b*c), (z+2*a*d, 0), (z+2*b*c, 0), (z, 0)):
            assert leq0(x, y) or leq0(x*x+2*y*y-2*A, 2*x*y)
            count += 1
    for i in range(1, 1024):
        p = F(i, 1024)
        for a2 in (F(2), F(71, 50)**2):
            det = (1-p*p)*(1-(1-p)**2-a2*p*(1-p)) - p**3*(1-p)*a2
            assert det == p*(1-p)*((1+p)*(2-p)-a2)
            if a2 == 2:
                assert det > 0
            elif i == 1:
                assert det < 0
    assert F(71, 50)**2 > 2
    swap = np.array([[0., 1.], [1., 0.]])
    assert np.linalg.norm(swap, 2) == 1 and np.linalg.eigvalsh(swap)[0] < 0
    assert np.linalg.norm(np.triu(swap)*1.0001, 2) > 1
    print('AGC5 exact', count, 'AGC7 determinants', 2046, 'larger price & indefinite mutations fail')


def finite():
    rng = np.random.default_rng(275)
    tests = moments = 0
    for n in range(2, 20):
        for _ in range(64):
            B = rng.integers(0, 10, (n, 1+n//2)).astype(float)
            P = B @ B.T
            P /= max(np.linalg.eigvalsh(P)[-1], 1)
            # Allocation across (i,j) and (j,i) is coupled, no PSD for the parts.
            C, D, F0 = np.zeros_like(P), np.zeros_like(P), np.zeros_like(P)
            for i in range(n):
                for j in range(i+1):
                    v = rng.multinomial(5, [.3, .2, .4, .1])*P[i, j]/5
                    C[i, j] = C[j, i] = v[0]
                    F0[i, j] = F0[j, i] = v[3]
                    if i != j:
                        D[i, j], D[j, i] = v[1:3]
                    else:
                        D[i, i] = (v[1]+v[2])/2
            assert np.allclose(C+D+D.T+F0, P)
            T = C+math.sqrt(2)*D
            assert np.linalg.norm(T, 2) <= 1+1e-12
            if tests % 4 == 0:
                # A cyclic path counts the unnormalised expectation, one mark per strip.
                q = int(rng.integers(1, 10))
                W = np.linalg.matrix_power(P, 3)[:, rng.permutation(n)]
                coeff = [W]
                for _ in range(q):
                    coeff = [X @ C + Y @ D for X, Y in zip(coeff+[0*W], [0*W]+coeff)]
                weights = np.trace(np.stack(coeff), axis1=1, axis2=2)
                mgf = weights @ np.exp2(np.arange(q+1)/2)
                assert abs(mgf-np.trace(W @ np.linalg.matrix_power(T, q))) < 1e-11
                z = np.linalg.norm(W, ord='nuc')
                assert all(np.sum(weights[j:]) <= z*2**(-j/2)+2e-12 for j in range(q+1))
                moments += 1
            tests += 1
    print('AGC4 numerical', tests, 'twisted distributions', moments)


def grids():
    placements = rows = covers = 0
    for a in range(2, 26):
        # Units of 1/64. Band width divisible by 8. Centers may be odd.
        width = 8*a
        for start in (0, 1, -7, 8):
            for m in range(-2*width, 2*width+1):
                target = start+m
                k = (2*m+width//2)//width
                c = start+(k*width)//2
                assert abs(c-target)*8 < 3*width
                covers += 1
                for y in (-10, 0, 11):
                    x = target+y
                    pre = (x-c, c+y)
                    assert pre[1]-pre[0] == 2*c-target
                    assert abs(pre[0]-y)*8 < 3*width
                    assert (pre[1]-c, pre[0]+c) == (y, x)
                    placements += 1
    for Y in range(2, 20):
        pts = [(y, y+b) for y in range(Y) for b in range(3)]
        diff = {x-y for y, x in pts}
        sm = {x+y for y, x in pts}
        assert len(diff) == 3 and len(sm) >= Y and len(pts) <= len(diff)*len(sm)
        assert all((y, x) == (((x+y)-(x-y))//2, ((x+y)+(x-y))//2) for y, x in pts)
        for w in (1, 2, 4, 8, 16):
            seen = set()
            for s in sm:
                c = ((32*s+w//2)//w)*w
                seen.add(c)
            assert len(seen) == len(sm)
            rows += 1
    # Match row positions to grid endpoints on ordinary odd and even lattices.
    rounded = 0
    for n in range(63, 327):
        ends = [2*round(n*(j-5)/42) for j in range(10)]
        for left, right in zip(ends, ends[1:]):
            c = (left+right)//2
            assert left < c < right and (left % 2 == right % 2 == 0)
            for y in range(-4, 5):
                for a in (left+1, c, right-1):
                    x, t = (y+c) % n, (y+c-a) % n
                    assert (x-t) % n == a % n
                    assert (x-c) % n == y % n and (2*c-a) % n == (t+c-y) % n
                    rounded += 1
    print('AGW two-grid covers', covers, 'mirrors', placements, 'two projections', rows, 'rounding', rounded)


if __name__ == '__main__':
    quadratic()
    finite()
    grids()
    subprocess.run([sys.executable, '-IB', str(Path(__file__).with_name('twisted_check.py'))], check=True)
    if '--lean' in sys.argv:
        lean()
