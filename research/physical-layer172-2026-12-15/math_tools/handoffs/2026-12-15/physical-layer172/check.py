"""Independent deterministic finite checks for LY1–24. No Wilson sampling."""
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
    results = re.findall(r"'Layer172\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    assert len(results) == 24
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)


def geometry():
    total = 0
    for J in range(0, 129):
        y = F(1, 6 * 2**J)
        a = [F(1,2) - 2**i*y for i in range(J+1)]
        d = a[0]/2
        assert a[-1] == F(1,3) and all(w > d for w in a)
        assert 4*a[-1]+F(8,3)*d-2 == -F(4,3)*y
        assert 2*d == a[0] and F(4,3)*(1+2*d) < 2
        for i in range(J):
            actual = 4*a[i] + F(4,3)*(2*d - a[i+1]) - 2
            assert actual == -F(4,3)*(2**i+1)*y < 0
            assert 2*a[i]-a[i+1] == F(1,2)
            total += 1
        if J >= 2:
            assert 4*a[0]+F(8,3)*d-2 > 0  # all rejected strictly internal sites
        if J >= 4:
            assert 4*a[0]+F(8,3)*d-a[1]-2 > 0  # take the power before averaging
    assert total == 8256
    print('LY5/10–16   129 scale lists,', total, 'refinements with exact exponents')


def partitions():
    seen = 0
    for r, ratio in product([16,19,21,32,43,64], range(7,58)):
        n = r*ratio + ratio % 7
        count = (4*n+3*r)//(6*r)
        sides = [(j*n+count//2)//count for j in range(count+1)]
        p = {}
        for offset in range(-(r//8), r//8+1):
            mesh = [0] + [u+offset for u in sides[1:-1]] + [n]
            assert all(r <= y-x <= 2*r for x,y in zip(mesh,mesh[1:]))
            for x in mesh[1:-1]:
                p[x] = p.get(x,0) + 1
            seen += 1
        assert max(p.values()) == 1
        assert F(1,2*(r//8)+1) <= F(8,r)
    print('LY8          shifted box partitions', seen)


def bidirectional():
    # Local noncommuting Q8 trial, distinguishing swapped and untouched ends.
    def mul(x,y):
        i,j = x%4,y%4
        minus = ((i == j and i != 0) or (i,j) in ((2,1),(3,2),(1,3)))
        return (i^j) + ((x^y^(4*minus))&4)
    def inv(x):
        return x if x%4 == 0 else x^4
    def action(a,u,b):
        return mul(mul(a,u),inv(b))
    group = list(range(8))
    for a,b,c in product(group, repeat=3):
        assert mul(a,mul(b,c)) == mul(mul(a,b),c)
        assert mul(a,inv(a)) == 0
    assert mul(1,2) != mul(2,1)
    total = 0
    rng = np.random.default_rng(804172)
    def w(e):
        return (37,11,7,3,1,2,5,9)[e]
    def pair(x):
        return (int(x[0]), int(x[1]))
    # A fixed endpoint z, one free interior node g and another fixed endpoint.
    for _ in range(93):
        z,b,l,r,a = [pair(x) for x in rng.integers(0,8,size=(5,2))]
        def backward(g):
            p = [action(z[k^1],l[k^1],g[k^1]) for k in range(2)]
            q = [action(g[k^1],r[k^1],b[k^1]) for k in range(2)]
            return [(action(inv(z[k]),p[k],inv(g[k])),
                     action(inv(g[k]),q[k],inv(b[k]))) for k in range(2)]
        base = backward(a)
        def weights(x,g):
            return math.prod(w(action(z[k],x[k][0],g[k]))*
                             w(action(g[k],x[k][1],b[k])) for k in range(2))
        denom = sum(weights(base,t) for t in product(group,repeat=2))
        used = set()
        acc = 0
        for g in product(group,repeat=2):
            v = tuple(mul(mul(inv(g[k]),g[k^1]),mul(inv(a[k^1]),a[k])) for k in range(2))
            gv = tuple(mul(g[k],v[k]) for k in range(2))
            used.add(gv)
            x = backward(g)
            for k in range(2):
                assert action(0,base[k][0],v[k]) == x[k][0]
                assert action(v[k],base[k][1],0) == x[k][1]
            assert weights(x,g) == weights(base,gv)
            acc += weights(x,g)
            total += 1
        assert len(used)==64 and acc==denom
    # Mixed endpoint. Normalizing without fixing the interface is wrong.
    def flat_weight(x):
        return 1 if x==0 else 3
    def density(x,y,g):
        return flat_weight(x^g)*flat_weight(y^g)
    best = F(0)
    for u,v,a,b in product(range(2),repeat=4):
        integral = F(0)
        for g,h in product(range(2),repeat=2):
            first,second = v^g^h,u^g^h
            z1=sum(density(first,a,t) for t in range(2))
            z2=sum(density(second,b,t) for t in range(2))
            integral += F(density(first,a,g)*density(second,b,h),z1*z2)
        best=max(best,integral)
    assert 1 < best <= 4
    print('LY17–20     Q8 maps',total,'mixed integral',best)


def tree():
    rng = np.random.default_rng(172317)
    # Local experiment with 3 possible positions, each weighted as a ratio.
    valid, wrong = F(1),F(1)
    for j in range(126):
        p = F(int(rng.integers(1,7)),8)
        weights = list(map(int,rng.integers(1,10,size=3)))
        flags = [F(i,sum(weights)) for i in weights]
        valid = p+(1-p)*sum(flags)*valid**2
        assert valid == 1
        if j < 5:
            wrong = p+(1-p)*3*wrong**2
    assert wrong > 10**5
    print('LY17–18     126 nested laws and missing-normalization failure')


def audit():
    here = Path(__file__).resolve().parent
    counts = []
    for name in ['REFINE','BAND','RETURN']:
        data = (here/(name+'.md')).read_text()
        counts.extend(map(int,re.findall(r'\\tag\{LY(\d+)\}',data)))
    assert counts == list(range(1,25))
    for path in here.glob('*.md'):
        for target in re.findall(r'\]\(([^)]+)\)',path.read_text()):
            if '://' not in target:
                assert (here/target.split('#')[0]).is_file(), (path,target)
    print('LY1–24     all numbers and relative sources present')


if __name__=='__main__':
    geometry()
    partitions()
    tree()
    bidirectional()
    audit()
    if '--lean' in sys.argv:
        lean()
    print('PASS finite checks only, no Wilson production ensemble.')
