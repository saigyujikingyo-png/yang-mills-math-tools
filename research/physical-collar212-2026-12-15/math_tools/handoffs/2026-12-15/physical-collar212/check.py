"""Independent deterministic finite checks for CL. No Wilson sampling."""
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
    results = re.findall(r"'Collar212\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Collar212\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 40
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)

def close(x, y, scale=3.e-9):
    assert np.allclose(x, y, atol=scale, rtol=scale), (x, y)

from collections import Counter
from functools import lru_cache


def combine(*terms):
    c = Counter()
    for sign, term in terms:
        for k, v in term.items():
            c[k] += sign*v
    return {k: v for k, v in c.items() if v}


def info(x, y, w):
    assert x & y == x & w == y & w == 0
    c = Counter([x | y | w, w])
    c.subtract([x | w, y | w])
    return {k: v for k, v in c.items() if v}


class Cycle:
    """All identities are checked as integer coefficients at log marginals."""
    def __init__(self, n):
        self.n = n
        self.full = (1 << n) - 1
        self.sides = [((1 << (n//4))-1) << (i*(n//4)) for i in range(4)]
        self.pos, self.neg = [], []

    def first(self, x):
        return x & -x

    def step(self, b, s):
        return 1 << ((b.bit_length()-1+s) % self.n)

    def gap(self, a, b, s=1):
        assert a and b and not a & b
        hits = [1 << j for j in range(self.n)
                if a >> j & 1 and not self.step(1 << j, s) & a]
        assert len(hits) == 1
        t = self.step(hits[0], s)
        result = 0
        while not t & b:
            assert not t & (a | result)
            result |= t
            t = self.step(t, s)
        return result

    def U(self, x, y):
        return info(x, y, self.full ^ (x | y))

    def narrow(self, x, y, b):
        assert b & x == b and not (b & (b-1))
        e, h = self.gap(x, y), self.gap(y, x)
        assert e and h
        r = self.gap(h, b)
        s = self.gap(b, e)
        assert x == r | b | s
        lhs = combine((1, self.U(x, y)), (-1, self.U(b, y)))
        rhs = []
        for arm, middle, cond, extra in [(r,h,e | h,s), (s,e,e | h | r,0)]:
            if not arm:
                continue
            assert not arm & extra
            mid = self.first(middle & self.cores) or self.first(middle)
            assert sum(bool(mid & side) for side in self.sides) == 1
            p, q = self.gap(mid, b), self.gap(b, mid)
            if not p & arm:
                p, q = q, p
            assert p & arm == arm and q & y == y and q & extra == extra
            dl, dr = cond & p, cond & q
            assert dl | dr | mid == cond
            j = info(p,q,mid)
            negative = [info(dl, q, mid), info(arm, dr, mid | dl),
                        info(arm, extra, mid | dl | dr | y)]
            assert combine((1, j), *((-1, z) for z in negative)) == info(arm,y,cond)
            self.pos.append((b, mid, j))
            self.neg.extend(t for t in negative if t)
            rhs.append((1, info(arm,y,cond)))
        assert combine(*rhs) == lhs

    def extend(self, x, y, big):
        assert big & x == x and not y & big
        charge = info(big ^ x, y, self.full ^ (big | y))
        assert combine((1, self.U(x,y)), (1, charge)) == self.U(big,y)
        if charge:
            self.neg.append(charge)

    def move(self, x, y, b):
        if b & x:
            self.narrow(x, y, b)
        else:
            direction = 1 if b & self.gap(x,y) else -1
            big = x | self.gap(x,b,direction) | b
            self.extend(x, y, big)
            self.narrow(big, y, b)

    def transfer(self, i, j):
        self.pos.clear()
        self.neg.clear()
        x, _, y, _ = self.sides
        b, d = self.first(i & self.cores), self.first(j & self.cores)
        if b & y:
            x, y = y, x
        self.move(x, y, b)
        self.move(y, b, d)
        self.extend(b, d, i)
        self.extend(d, i, j)
        assert all(g in (b,d) for g,f,z in self.pos)
        assert len(self.pos) <= 4 and len(self.neg) <= 14
        if not (b | d) & (x | y):
            assert len(self.pos) <= 2
        assert self.U(x, y) == combine(
            (1, self.U(i,j)), *((1, t) for _,_,t in self.pos),
            *((-1, t) for t in self.neg))

    def clockwise(self, start, length):
        return sum(1 << ((start+t) % self.n) for t in range(length))


def geometry():
    rng = np.random.default_rng(104212)
    hist, npoints = Counter(), 0
    for n in (8,12,16):
        c = Cycle(3*n)
        c.cores = sum(1 << (3*t+1) for t in range(n))
        a,b,y,d = c.sides
        assert combine((1,c.U(a,y)), (-1,c.U(b,d))) == combine(
            (1,info(a,y,b)), (1,info(a,y,d)), (-1,info(a,y,0)),
            (-1,info(b,d,a)), (-1,info(b,d,y)), (1,info(b,d,0)))
        # CL18. Keep x as one tip, delete it in the open path score.
        # Frame order: x, dl, G, mid, dr, y, cap. The caps may be a whole side.
        x, y, cap = a, y, d
        bits = [1 << j for j in range(c.n) if b >> j & 1]
        for hidx in range(1, len(bits)-2):
            for midx in range(hidx+1,len(bits)):
                g, mid = bits[hidx], bits[midx]
                dl, dr = c.gap(x,mid) ^ g, c.gap(mid,y) | cap
                m = c.U(g, x | y)
                assert m == combine((1, c.U(g,x)), (1,info(g | dl, y | dr, mid)),
                                    (-1,info(dl, y | dr, mid)), (-1,info(g, dr, mid | dl)))
        if n == 8:
            codes = np.arange(2**n, dtype=np.int64)
            weights = rng.integers(1, 400, size=len(codes))
            p = weights / weights.sum()

            @lru_cache(None)
            def logm(mask):
                small = sum(((mask >> (3*t+1)) & 1) << t for t in range(n))
                w = np.bincount(codes & small, weights=p)
                return np.log(w[codes & small])

            def score(terms):
                return sum((v*logm(k) for k,v in terms.items()), np.zeros_like(p))

        for l1,l2,g in product(range(1,n),repeat=3):
            if l1+l2+g >= n:
                continue
            for start in range(n):
                i, j = c.clockwise(3*start,3*l1), c.clockwise(3*(start+l1+g),3*l2)
                c.transfer(i,j)
                hist[len(c.pos)] += 1
                if n == 8:
                    costs = [score(t) for _,_,t in c.pos]
                    tails = [score(t) for t in c.neg]
                    s0, s1 = score(c.U(a,y)), score(c.U(i,j))
                    close(s0, s1+sum(costs)-sum(tails))
                    for z in tails+costs+[s0, s1]:
                        close(p @ np.exp(-z), 1)
                    outside = ((s1 <= .25) &
                               (s0 > .25+.1*len(costs)+.07*len(tails)))
                    for z in costs:
                        outside &= z <= .1
                    for z in tails:
                        outside &= z >= -.07
                    assert not outside.any()
                    npoints += len(codes)
    assert 4 in hist
    print('CL4–10 exact cyclic layouts', sum(hist.values()), 'cost counts',
          sorted(hist.items()), 'positive table outcomes', npoints)


def approx():
    rng = np.random.default_rng(400212)
    count = 0
    for n,m in [(3,5),(5,4),(11,13),(19,16)]:
        for _ in range(16):
            p = np.exp(rng.normal(scale=2.8,size=(n,m)))
            p /= p.sum()
            mu, nu = p.sum(axis=1), p.sum(axis=0)
            lr = p / np.outer(mu,nu)
            # Nonconstant unit directions with two independent auxiliary legs.
            for dim in [1,2]:
                b = rng.normal(size=(n,dim,m,dim))
                b *= (np.sqrt(p)/np.sqrt((b*b).sum(axis=(1,3))))[:,None,:,None]
                mat = b.reshape(n*dim,-1)
                u, s, vt = np.linalg.svd(mat,full_matrices=False)
                for r in sorted(set([1,2,3,len(s)//2,len(s)])):
                    w = ((u[:,:r]*s[:r]) @ vt[:r]).reshape(b.shape)
                    norm2 = (w*w).sum(axis=(1,3))
                    err = ((np.sqrt(p)-np.sqrt(norm2))**2).sum()
                    assert err <= (s[r:]**2).sum()+1.e-12
                    for v in (1,3,10,60,2500):
                        event = lr>v
                        assert max(np.max(event @ nu), np.max(mu @ event)) <= 1/v+1.e-12
                        assert norm2[event].sum() <= r/v + 1.e-12
                        assert math.sqrt(p[event].sum()) <= math.sqrt(err)+math.sqrt(r/v)+1.e-12
                        count += 1
    for n in [2,3,4,5,8,16,64,128,256,1024]:
        hit = F(1,n) + n-1
        assert (hit+(n-1)*F(1,n))/n == 1
        assert hit/n >= 1-F(1,n)
        if n <= 4:
            # Eight single cells, six in the open path. Trace out any one.
            states = np.indices((n,)*8, dtype=np.int16)
            dens = np.where(states[:6].sum(axis=0)%n == 0, n*n-n+1, 1)
            for axis in range(6):
                assert np.all(dens.sum(axis=axis) == n*n)
            assert np.all(dens[...,0] == dens[...,1])
    print('CL12–15 Hilbert table bounds', count, 'positive missing-path controls 10')


def crossed():
    rng = np.random.default_rng(4212)
    count = 0
    for _ in range(120):
        a,b = (rng.lognormal(0, 1.4, size=(k,6)) for k in (4,5))
        a /= np.linalg.norm(a @ b.T)
        m = a @ b.T
        rho, sig = (m*m).sum(axis=1), (m*m).sum(axis=0)
        # Integrate first, square the entire kernel, then retain one arm.
        L, R = m @ b, m.T @ a
        c = (a*L).sum(axis=0)
        joint = m[:,:,None]*a[:,None,:]*b[None,:,:]
        close(joint.sum(axis=2),m*m)
        close(joint.sum(axis=(0,1)), c)
        expd = c[None,None,:]*np.sqrt(np.outer(rho,sig))[:,:,None]/(L[:,None,:]*R[None,:,:])
        assert (joint*np.sqrt(expd)).sum() <= 1+1.e-11
        # Unequal positive column norms. Reflection swaps columns and rows in pairs.
        h = rng.lognormal(0, 1.5, size=(8,8))
        rev = np.arange(8) ^ 1
        k = h+h[np.ix_(rev,rev)]
        k = k @ k.T
        mu = k**2
        mu /= mu.sum()
        fac = k[:,rev]/k
        close((mu*fac**2).sum(), 1)
        assert np.max((mu*fac).sum(axis=1)-mu.sum(axis=1)) < 2.e-12
        for _ in range(5):
            p0 = rng.random()
            theta, f = p0*rng.random(), (1-p0)*rng.random()
            z, v = rng.random(), 1+rng.random()*30
            z1 = min(1.,z+math.exp(-v))
            assert 2*math.sqrt(f*z1) <= 2*math.sqrt(f*z)+2*math.exp(-v/2)+1.e-12
            assert 0 <= theta <= p0
            count += 1
    print('EH7b DK4 NT4 positive kernels 120, CL16–17 transfer terms', count)


if __name__ == '__main__':
    if '--lean' in sys.argv:
        lean()
    geometry()
    approx()
    crossed()
