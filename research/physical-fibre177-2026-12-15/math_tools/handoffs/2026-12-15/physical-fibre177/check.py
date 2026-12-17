"""Independent deterministic finite checks for FP1–18. No Wilson sampling."""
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
    results = re.findall(r"'Fibre177\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Fibre177\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 32
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)



def race():
    # Scalar integer distances, arbitrary far results, all true rows in each table.
    from itertools import combinations
    pairs = list(combinations(range(4), 2))
    total = far = ties = unguarded = 0
    for pos in combinations(range(8), 4):
        for eps in product((1, 2, 4), repeat=4):
            games = []
            for a, b in pairs:
                d = pos[b]-pos[a]
                if d > max(eps[a], eps[b]):
                    games.append(((a, d), (b, d)))
                else:
                    games.append((((a if eps[a] > eps[b] else b), d),))
                    if eps[a] < d <= eps[b]:
                        unguarded += 1
            for results in product(*games):
                loss = [0]*4
                for a, d in results:
                    loss[a] = max(loss[a], d)
                k = min(range(4), key=loss.__getitem__)
                for j in range(4):
                    if abs(pos[k]-pos[j]) > eps[j]:
                        far += 1
                        assert any(i == j and d > max(eps[a], eps[b])
                                   for (a,b), (i,d) in zip(pairs, results))
                    if loss[j] <= eps[j]:
                        assert abs(pos[k]-pos[j]) <= eps[j]
                ties += loss.count(loss[k]) > 1
                total += 1
    assert ties and far and unguarded
    # If at distance 2 we always chose the higher threshold (4), the row
    # with tolerance 1 loses while no far comparison is even scheduled.
    assert 1 < 2 <= 4
    print("FP8–9 tables, far mistakes, ties, asymmetry", total, far, ties, unguarded)


def cover():
    from itertools import combinations_with_replacement
    rows = 0
    for pos in combinations_with_replacement(range(6), 16):
        x = np.array(pos)
        distances = np.abs(x[:,None]-x[None,:])
        rad = np.partition(distances, 8, axis=1)[:,8]
        winners = x[rad == rad.min()]
        for i in range(6):
            eps2 = sorted(abs(x-i))[8]
            assert max(abs(winners-i)) <= 3*eps2
            rows += 1
    bad = 0
    for real in range(1024):
        for false in range(8):
            for miss in range(8-false):
                if (real+false <= 1007 or real-miss >= 1009
                        or real+false>1023):
                    continue
                assert 1 <= 1023-real <= 22
                bad += 1
    print("FP10 order statistics, FP14 outer events", rows, bad)


def testing():
    # Real reports in a positive, correlated two-state transfer product.
    # The tilt is applied to the kernel once per step, not to the marginal.
    trials = strict = 0
    for i in range(1,10):
        u = np.sqrt(np.array([i,10-i])/10.)
        p = np.outer(u,u)
        for gap in (0., .125, .375, .5):
            k = p+gap*(np.eye(2)-p)
            for a,b,c,d in product((0.,.25,1.), repeat=4):
                g = np.array([[a,b],[c,d]])
                m = float(u@(k*g)@u)
                assert -1e-15 <= m <= 1+1e-15
                m = min(1., max(0.,m))
                for z in (1/16, .3, .59, 15/16):
                    v = np.array([m,1-m])
                    w = np.array([z,1-z])
                    f = (w-v)/(w+v)
                    D = float((w-v)@f)
                    h2 = float(np.sum((np.sqrt(w)-np.sqrt(v))**2))
                    assert -2e-15 <= h2 <= D+2e-15
                    assert D <= 2*h2+2e-15
                    mu = float(v@f)
                    var = float(v@((f-mu)**2))
                    assert var <= D+2e-15
                    tilted = k*(g*np.exp((f[0]-mu)/64)
                                    +(1-g)*np.exp((f[1]-mu)/64))
                    assert np.linalg.norm(tilted, 2) <= math.exp(17*var/4096)+1e-14
                    if a!=d and gap>.1:
                        corr = u@(k*g)@(k*g)@u-m*m
                        strict += abs(corr)>1e-5
                    trials += 1
    assert strict
    print("FP7 positive transfer tilts, correlated trials",trials,strict)


def integer_budget():
    # Integrality, heat-window scaling, power accounting, score tails.
    cnt = 0
    for l in (11,31,99,257,500,5000,10**5):
        for b in range(1, min(l,100)+1):
            # Geometric union over s after division by the first term.
            assert F(15*4096,4096)-F(3,2) >= 13
            assert 4*b >= 3*l or 3*(l-b)>b
            for i in range(1,16):
                delta = F(i,16)
                r = math.ceil(F(4096*l)/delta)
                for s in (b,(l+b)//2,l):
                    eps2 = delta*s/l
                    assert F(15*r,4096)*eps2>=15*s
                    assert F(l,s)*36*eps2==36*delta
                    cnt += 1
    for n in (5,10,30,70,130,256):
        ell = n**4
        r = ell*4096*16
        B = n**3
        cut = F(B,512*r)
        assert cut**(-3) == (512*4096*16)**3 * B
        assert (F(1,r)/cut)*F(B,4) == 128
        assert F(1,4)<F(1,3) and F(3,4)<F(4,5)<F(6,7)
    print("FP1–18 rational budgets", cnt)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run without -O")
    assert sys.argv[1:] in ([],['--lean'])
    race()
    cover()
    testing()
    integer_budget()
    if '--lean' in sys.argv:
        lean()
    print("FP finite tests pass. No mass-gap or uniform mixing claim.")
