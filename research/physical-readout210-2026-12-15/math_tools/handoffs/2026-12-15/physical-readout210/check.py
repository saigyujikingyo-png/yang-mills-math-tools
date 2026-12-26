"""Independent deterministic finite checks for RA. No Wilson sampling."""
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
    results = re.findall(r"'Readout210\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Readout210\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 40
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)

def close(x, y, scale=3.e-9):
    assert np.allclose(x, y, atol=scale, rtol=scale), (x, y)


from functools import lru_cache
from itertools import permutations
from collections import Counter
import random

counts = Counter()

def hinge(a):
    return max(0, 2*a-1)

def scalar():
    for n in (2, 3, 4, 6, 24, 120):
        for _ in range(96):
            x = [rng.randrange(1, 91) for i in range(n)]
            y = [rng.randrange(0, 71) for i in range(n)]
            x[rng.randrange(n)] += sum(x)*rng.randrange(7)
            y[rng.randrange(n)] += (1+sum(y))*rng.randrange(1, 7)
            X, Y = sum(x), sum(y)
            m = sum(a*b for a,b in zip(x,y))
            assert max(2*m-X*Y, 0) <= sum(max(0,2*a-X)*max(0,2*b-Y) for a,b in zip(x,y))
            assert sum(max(0,2*a-X) for a in x) <= X
            for u in range(5, 11):
                err = sum(a*(10*b-u*Y)**2 for a,b in zip(x,y))
                variance = X*X-sum(a*a for a in x)
                assert err*X >= (u-5)**2*variance*Y*Y
                assert 2*sum(a*b*(X-a) for a,b in zip(x,y)) <= variance*Y
                counts["RA7"] += 1
            counts["RA13"] += 1

def game(n, width, steps, seed):
    # Paths are counted with repeated values. Histories can choose different next lengths.
    marks = list(permutations(range(n)))
    sites = list(product(range(width), repeat=n))
    A = []
    for i in range(steps):
        a = np.array([[rng.randrange(1,9) + int(x==y)*(1+seed)**2
                       for y in range(width)] for x in range(width)], dtype=object)
        A.append(a)
    partial = {}
    for i in range(steps):
        t = np.eye(width, dtype=object)
        for j in range(i+1, steps+1):
            t = t @ A[j-1]
            partial[i,j] = t
    right = tuple(range(n))
    def weight(i, j, x, y):
        m = partial[i,j]
        return [math.prod(m[a,y[b]] for a,b in zip(x,sigma)) for sigma in marks]

    @lru_cache(None)
    def solve(i, x, past):
        w = weight(i, steps, x, right)
        direct, allpaths = w[0], sum(w)
        p = F(direct, allpaths)
        j = min(steps, i+1+int((2*x[0]+x[-1]+past+seed)%5==0))
        num, reject, free, qv = 0, 0, 0, F(0)
        tilt = F(0)
        dh = F(0)
        for y in ([right] if j==steps else sites):
            b = weight(i,j,x,y)
            c = weight(j,steps,y,right) if j<steps else [1]+[0]*(len(marks)-1)
            nxt, den = c[0], sum(c)
            t = F(nxt,den)
            if j==steps:
                # At terminal order, sum over ALL nonidentity orders for the free variance.
                free += sum(b)
                qv += b[0]*(1-p)**2 + (sum(b)-b[0])*p**2
                tail, var = 1, F(0)
            else:
                free += b[0]*den
                tail, var = solve(j,y,(past+1+x[0])%3)
                qv += b[0]*den*((t-p)**2+var)
            reject += max(0, 2*b[0]-sum(b))*tail
            num += b[0]*nxt
            tilt += b[0]*nxt*F(sum(b)-b[0],sum(b))
            dh += (sum(b)-b[0])*nxt
            counts["ordered_edges"] += 1
        assert num==direct and free==allpaths
        assert qv==allpaths*p*(1-p)
        assert 0 <= reject <= direct and reject >= 2*direct-allpaths
        assert dh==allpaths-direct
        assert tilt <= dh
        if p>=F(3,4):
            assert tilt <= 8*direct*(1-p)
        counts["adaptive"] += 1
        return reject, qv/allpaths

    for left in sites:
        solve(0,left,0)
    # Endpoint swap odds keep their full first moment even on the finest chain.
    w = weight(0, steps, right, right)
    for j in range(steps):
        front = np.eye(width,dtype=object) if j==0 else partial[0,j]
        tail = np.eye(width,dtype=object) if j+1==steps else partial[j+1,steps]
        for sigma,expected in zip(marks,w):
            b = front @ A[j] @ tail
            actual = math.prod(b[k,sigma[k]] for k in range(n))
            assert actual == expected
            counts["raw_swap"] += 1

# Binary tetrahedral group in doubled real quaternion coordinates.
def multiply(a,b):
    x,y,z,w=a
    r,s,t,u=b
    X=(x*r-y*s-z*t-w*u,x*s+y*r+z*u-w*t,x*t+z*r+w*s-y*u,x*u+w*r+y*t-z*s)
    assert all(d%2==0 for d in X)
    return tuple(d//2 for d in X)

def conjugate(a):
    return (a[0],-a[1],-a[2],-a[3])

def faces():
    group = set(product((-1,1),repeat=4))
    for e in range(4):
        for a in (-2,2):
            group.add(tuple(a*int(i==e) for i in range(4)))
    group = sorted(group)
    assert len(group)==24 and all(multiply(a,b) in group for a in group for b in group)
    # 2 x 2 rectangle. Positions 0,5 stand for the two whole private walls.
    # Live internal links 1,2 point up, 3,4 right. Horizontal bases are common.
    pp = [(6,1,-3,0),(7,5,-4,-1),(3,2,-8,0),(4,5,-9,-2)]
    supports = [{abs(a) for a in p if abs(a)<6} for p in pp]
    # left wall, right wall each hold 2 distinct upward links
    for trial in range(100):
        G = {i:[rng.choice(group),rng.choice(group)] for i in range(14)}
        for i in range(6,10):
            G[i][1]=G[i][0]
        tables = []
        for j,p in enumerate(pp):
            def val(bits):
                valprod=1
                for copy in (0,1):
                    x=(2,0,0,0)
                    for edge in p:
                        site=abs(edge)
                        bit=((bits>>site)&1)^copy
                        key = ((10 if site==0 else 12)+(j//2)) if site in (0,5) else site
                        z=G[key][bit]
                        x = multiply(x, conjugate(z) if (edge<0 or edge==0) else z)
                    valprod *= 2**(2+x[0])
                return valprod
            tab=[val(bits) for bits in range(64)]
            assert all(tab[i]==tab[63-i] for i in range(64))
            tables.append(tab)
        minima=list(map(min,tables))
        direct,crossed=[0,0]
        for active in range(16):
            reach={0}
            for _ in pp:
                for j,s in enumerate(supports):
                    if s & reach and (active>>j)&1:
                        reach |= s
            sums=[0,0]
            for i in range(32):
                bits=2*i
                v=math.prod(t[bits]-c if (active>>j)&1 else c
                            for j,(t,c) in enumerate(zip(tables,minima)))
                sums[i>>4]+=v
                counts["orbit_terms"]+=1
            if 5 not in reach:
                assert sums[0]==sums[1]
                counts["disconnected_masks"]+=1
            direct += sums[0]
            crossed += sums[1]
        assert direct==sum(math.prod(t[i] for t in tables) for i in range(0,32,2))
        assert crossed==sum(math.prod(t[i] for t in tables) for i in range(32,64,2))
        counts["tetrahedral"]+=1

def losses():
    # Rare branch loss: all passages reveal no assignment after entering a trap.
    for i in range(1,101):
        d=F(1,i+2)
        lengths=(1,2,i+2,(i+2)**2)
        for n in lengths:
            assert d*(1-F(1,2)**n)<=d
            assert d*n/2>=d/2
            counts["trap"]+=1
    # Two identical copies of a 2-state channel, normalized swap mass vs survival.
    for a in range(1,8):
        for b in range(1,8):
            for n in range(1,28):
                mat=np.linalg.matrix_power(np.array([[a,b],[b,a]],dtype=object),n)
                x=mat[0,0]**2
                y=mat[0,1]**2
                assert abs(x-y)==abs(a*a-b*b)**n
                counts["two_state"]+=1

if __name__=='__main__':
    assert not set(sys.argv[1:])-{'--lean'}
    rng=random.Random(210132)
    scalar()
    for n,w,tests in [(2,3,10),(3,3,5),(4,4,1)]:
        for seed in range(tests):
            game(n,w,2+seed%4,seed)
    faces()
    losses()
    print('RA',dict(sorted(counts.items())))
    if '--lean' in sys.argv:
        lean()
