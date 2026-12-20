"""Independent deterministic finite checks for LK. No Wilson sampling."""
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
    results = re.findall(r"'Window197\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Window197\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 22
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)






def law(seq):
    v = list(seq)
    return [F(x, sum(v)) for x in v]


def crossed():
    # Fix I,H,C*. The dependence between the two scores on each root is arbitrary.
    count = 0
    for vals in product((1, 2, 5), repeat=4):
        u = law(vals)
        for x in product((0, 1, 3), repeat=4):
            for y in ((1, 2, 0, 1), (0, 1, 0, 2), (2, 2, 3, 1)):
                e = sum(u[i] for i in range(4) if x[i] < y[i])
                eh = sum(u[i]*u[j] for i in range(4) for j in range(4) if x[i] < y[j])
                assert e*e <= 2*eh
                count += 1
    return count


def at(q, pat):
    return sum((p for row, p in q.items() if all(row[j] == x for j, x in pat.items())), F(0))


def give(q, pat, j, x):
    den = at(q, pat)
    return at(q, {**pat, j: x})/den if den else F(1, 2)


def trial(m, seed, zeros):
    # Three codewords. Use rational power prior by taking (m+1)th powers.
    grid = list(product(range(2), repeat=m+1))
    al0 = [1 + (seed+u*7) % 6 for u in range(3)]
    al = law(u**(m+1) for u in al0)
    ap = law(u**m for u in al0)
    f = [[law((1+(seed+u+b*3) % 7,
               0 if zeros and (u+b)%3 == 0 else 1+(u*5+seed+7*b)%9))
          for b in range(m+1)] for u in range(3)]
    lq = [{x: math.prod(f[u][j][b] for j, b in enumerate(x)) for x in grid}
          for u in range(3)]
    qp = {x: sum(ap[u]*lq[u][x] for u in range(3)) for x in grid}
    total = {x: sum(al[u]*lq[u][x] for u in range(3)) for x in grid}
    test = {x: law((1+sum(x[1:]), 1+(seed+sum(x[1:]))%3))[x[0]] for x in grid}
    listed = 0
    # LK20 checked in the presence of both singular rows and strictly positive rows.
    lo = {x: F(10**4) for x in grid}
    for j in range(1, m+1):
        change = F(0)
        for x in grid:
            past = dict(enumerate(x[1:j], 1))
            others = {i:x[i] for i in range(1, m+1) if i != j}
            if not qp[x]:
                continue
            qj = give(qp, others, 0, x[0])
            lo[x] = min(lo[x], test[x]/qj)
            for u in range(3):
                term = lq[u][x]*ap[u]
                if not term:
                    continue
                ratio = give(qp, past, j, x[j])/f[u][j][x[j]]
                before = ap[u]*at(lq[u], past)/at(qp, past)
                now = {**past, j:x[j]}
                after = ap[u]*at(lq[u], now)/at(qp, now)
                assert ratio*after == before
                change += term*ratio*test[x]/qj
                listed += 1
        assert change <= 1
        if not zeros:
            assert change == 1
    for t in set(lo.values()):
        score = t*sum(total[x] for x in grid if lo[x] >= t)
        assert score**m * sum(u**(m+1) for u in al0)**m <= sum(u**m for u in al0)**(m+1)
        assert score**m <= 3
    return listed, len(set(lo.values()))


def balance():
    # Likelihood and leakage telescoping; two V coordinates, gap sets of unequal size.
    num = 0
    for seed in range(1, 11):
        grid = list(product(range(2), repeat=5))
        q = dict(zip(grid, law((3*seed+u*u+seed*u)%17+1 for u in range(32))))
        for x in grid:
            full = dict(enumerate(x))
            gaps = {j:x[j] for j in range(2,5)}
            top = left = right = F(1)
            for j in gaps:
                b = (j+1)%2
                ready = {i:y for i,y in full.items() if i != b}
                before = {i:y for i,y in ready.items() if i != j}
                base = {i:y for i,y in gaps.items() if i < j}
                rem = {i:y for i,y in full.items() if i != j}
                a = give(q, ready, b, x[b])/give(q, before, b,x[b])
                b1 = give(q, rem,j,x[j])/give(q,before,j,x[j])
                assert a == b1
                top *= give(q, rem,j,x[j])
                left *= give(q,base,j,x[j])
                right *= a*give(q,before,j,x[j])
                num += 1
            assert top == right and left == at(q,gaps)
    return num


def parity():
    count = 0
    for n in (2,4,8,16):
        for m in (1,2,3):
            for y in product(range(n),repeat=m):
                a = 0
                for v in y:
                    a ^= v
                for v in range(n):
                    # Domain projected to coordinate 0. Sum of real tensor products.
                    got = sum((-1)**((w&v).bit_count()+sum((w&b).bit_count() for b in y))
                              for w in range(n))
                    assert got == n*int(a==v)
                    count += 1
    return count


if __name__ == '__main__':
    print("LK5", crossed())
    results = [trial(m,k,z) for m in range(1,6) for k in range(1,7) for z in (False, True)]
    print("LK20 LK21", len(results), tuple(map(sum, zip(*results))))
    print("LK11 LK12", balance(), "LK24",parity())
    if "--lean" in sys.argv:
        lean()
    print("LK OK")
