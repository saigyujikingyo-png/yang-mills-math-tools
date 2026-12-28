"""Offline checks of the SLT finite estimates. No production sampling."""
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
    results = re.findall(r"'Shelter246\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Shelter246\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 30
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)

class Table:
    """Small exact laws. Each letter stands for a disjoint bit."""
    def __init__(self, keys, factors):
        self.keys = keys
        self.rows = []
        self.cache = {}
        for bits in product(range(2), repeat=len(keys)):
            k = dict(zip(keys, bits))
            w = math.prod(f[tuple(k[a] for a in s)] for s, f in factors)
            self.rows.append((k, w))
        self.mass = sum(w for k, w in self.rows)
        assert self.mass > 0

    def p(self, s):
        assert len(set(s)) == len(s)
        s = ''.join(sorted(s))
        if s not in self.cache:
            words = [tuple(k[a] for a in s) for k, _ in self.rows]
            totals = {}
            for word, (_, w) in zip(words, self.rows):
                totals[word] = totals.get(word, 0)+w
            self.cache[s] = [totals[v] for v in words]
        return self.cache[s]

    def ic(self, x, y, z=''):
        return [F(a*b, c*d) for a,b,c,d in zip(
            self.p(x+y+z), self.p(z), self.p(x+z), self.p(y+z))]

    def norm(self, v):
        return sum(F(w, self.mass) / a for (_,w), a in zip(self.rows, v))


def fac(keys, rng):
    f = {a:int(rng.integers(1, 101)) for a in product((0,1), repeat=len(keys))}
    return keys, f


def extension(rng):
    # X,Y ends; P old prefix and middle; A0,G = a,g; B,N,H inside; O outside.
    # Randomized descendant r from XP,a and n,o,h only: attach by conditional
    # weights of constant total. This is essential for the first factorization.
    channel = fac("xpanohr",rng)[1]
    for k in product((0,1), repeat=6):
        channel[k+(1,)] = 101-channel[k+(0,)]
    t = Table("xypagbnhor", [fac("xypagbnh",rng),fac("xyo",rng),("xpanohr",channel)])
    ic = t.ic
    full = ic("ag","nybho","xp")
    small = ic("ag","bh","xpny")
    extra = ic("ag","ny","xp")
    assert all(x == y*z for x,y,z in zip(full,small,extra))
    assert all(x == 1 for x in ic("ag","o","xpnybh"))
    assert t.norm(full) == t.norm(small) == t.norm(extra) == 1
    first = ic("a","nybho","xp")
    reports = "rby"
    last = ic("g","nho","xparby")
    # The terminal loss must be retained when the report is lossy.
    assert min(last) < 1 < max(last)
    worst = [F(1)]*len(full)
    for j in range(1+len(reports)):
        c1,c2 = reports[:j], reports[j:]
        head = ic("g", c1, "xpa")
        tail = ic("g", c2, "xpa"+c1)
        assert all(w == x*y*z*b for w,x,y,z,b in zip(full,first,head,tail,last))
        assert t.norm(head) == t.norm(tail) == 1
        worst = list(map(min,worst,head))
    # Ville tested at every attained threshold under the original joint law.
    acc = 0
    for x,(_,w) in sorted(zip(worst,t.rows),key=lambda q:q[0]):
        acc += w
        assert acc <= t.mass*x
    return len(full), len(full)*(1+len(reports))


def two_covers(rng):
    t = Table("zrabscd",[fac("zrabscd",rng)])
    ic = t.ic
    # R_i=r,R_j=s,A_i=a,B_i=b,A_j=c,B_j=d. See RCT14.
    left, right = ic("a","bscd","rz"),ic("c","drab","sz")
    pair = ic("ac","bd","zrs")
    terms = ic("a","s","rz"),ic("c","ra","sz"),ic("a","c","rszbd")
    for p in (left,right,pair,*terms):
        assert t.norm(p) == 1
    assert all(a*b == c*d*e*f for a,b,c,d,e,f in zip(left,right,pair,*terms))
    return len(left)


def geometry():
    nb = 0
    # Discrete strict interiors: a rational midpoint works, with free refinement.
    for T in range(4,26):
        for d in range(3,T):
            for u in range(2,d):
                for l in range(1,u):
                    lo,hi = max(d,2*l), min(T,2*u)
                    if lo < hi:
                        f = F(lo+hi,2)
                        assert l < f/2 < u and f-u < f/2 < f-l
                        assert d < f < T
                        nb += 1
    for n in range(1,257):
        assert n <= 1 + n*(n-1)//2
        # Decreasing scales, at most one hit in each sample.
        a = [F(j*j,(n+1)**2) for j in range(n+1)]
        assert sum(a[j+1]-a[j] for j in range(n)) == a[n]-a[0] <= 1
    return nb


if __name__ == '__main__':
    rng = np.random.default_rng(246102)
    n,m = zip(*(extension(rng) for _ in range(16)))
    c = sum(two_covers(rng) for _ in range(72))
    assert sum(n) == 16384 and sum(m) == 65536 and c == 9216
    print("SLT9 atoms",sum(n),"SLT10 reports",sum(m),"SLT14 atoms",c,
          "SLT13 widths",geometry())
    if "--lean" in sys.argv:
        lean()
