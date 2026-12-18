"""Independent deterministic finite checks for RU. No Wilson sampling."""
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
    results = re.findall(r"'Bundle188\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Bundle188\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 23
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)

def probability(*xs):
    return np.array(xs) / sum(xs)


def test_rows():
    rng = np.random.default_rng(18801)
    total = 0
    for m, a, b in product(range(2, 12), range(2, 6), range(2, 6)):
        n = a*b
        for _ in range(3):
            p = probability(*rng.integers(1, 100, m))
            nu = rng.integers(1, 100, (m,a,b))
            nu = nu/nu.sum((1,2))[:,None,None]
            mu = nu.sum(1)[:,None,:]*nu.sum(2)[:,:,None]
            nu, mu = nu.reshape(m,n), mu.reshape(m,n)
            de = nu-mu
            cross = lambda x,y: (x.T*p)@y
            sig = cross(de,de)
            left = np.abs(sig).sum()
            tri = cross(nu,nu)-cross(nu,mu)-cross(mu,nu)+cross(mu,mu)
            assert np.max(np.abs(tri-sig)) < 3e-14
            h = rng.normal(size=(n, 9))
            h /= np.linalg.norm(h,axis=1)[:,None]
            assert (p @ np.square(de@h).sum(1)) <= left + 5e-13
            for tests in [np.sign(de), rng.choice([-1,1], (m,n)), np.sign(de[[0]*m])]:
                g = (de@tests.T)*np.sqrt(p[:,None])
                diag = np.linalg.norm(np.diag(g))
                cost = np.square(g).sum(0).max()
                assert cost <= left+5e-13
                rank = np.linalg.matrix_rank(g)
                assert diag**2 <= rank*cost + 2e-12
                vals = np.linalg.svd(g,compute_uv=False)
                for r in (0, 1, m//2, m):
                    assert diag <= math.sqrt(r*cost)+np.linalg.norm(vals[r:])+2e-12
                    total += 1
    return total


def parity():
    cnt = 0
    for m in range(1,9):
        n = 1 << m
        # One sum variable A+B per observation. Its fibre size is n.
        h = np.array([[1-2*((i & x).bit_count()%2) for x in range(n)]
                      for i in range(1,n)],dtype=np.int64)
        assert (h@h.T == n*np.eye(n-1,dtype=int)).all()
        assert (h.sum(1)==0).all()
        sig = h.T@h
        assert np.all(sig == n*np.eye(n,dtype=int)-1)
        assert int(abs(sig).sum()) == 2*n*(n-1)
        for k in range(1,7):
            if n**k > 150000:
                continue
            for a,b in ((1,2),(5,7)):
                s = 0
                for vals in product(range(n),repeat=k):
                    s += abs(int((b+a*h[:,vals]).prod(axis=1).sum())-(n-1)*b**k)
                    cnt += 1
                assert s*n <= 2*((a+b)**k-b**k)*(n-1)*n**k
    return cnt


def schedule():
    count = 0
    for length,first,gap,second in product(range(8,30),range(1,15),range(1,6),range(1,10)):
        if first+gap+second >= length or second>first:
            continue
        a = set(range(first))
        b = set(range(first+gap,first+gap+second))
        grid = [(0,a), (0,b), (2,a), (2,b)]
        move = lambda att: [(i+(x==b),x) for i,x in att]
        sep = move(grid)
        assert [i for i,_ in sep] == [0,1,2,3]
        packed = [(i, set(range(second)) if i==3 else x) for i,x in sep]
        assert all(x.issubset(a) or x.issubset(b) for _,x in packed)
        mixed = [(i-(x==b),x) for i,x in packed]
        assert [i for i,_ in mixed] == [0,0,2,3]
        assert [i-(x==b) for i,x in sep] == [0,0,2,2]
        count+=1
    return count


def estimated_test():
    count = 0
    for a,b,c,d in product(range(1,10),repeat=4):
        p = [F(t,a+b+c+d) for t in (a,b,c,d)]
        m = [(p[2*i]+p[2*i+1])*(p[j]+p[2+j]) for i in range(2) for j in range(2)]
        tv = lambda v,w: sum(map(abs,(x-y for x,y in zip(v,w))))/2
        q = list(reversed(p))
        r = [(q[2*i]+q[2*i+1])*(q[j]+q[2+j]) for i in range(2) for j in range(2)]
        assert abs(tv(p,m)-tv(q,r))<=3*tv(p,q)
        u = [p[1],p[2],p[0],p[3]]
        t = [(u[2*i]+u[2*i+1])*(u[j]+u[2+j]) for i in range(2) for j in range(2)]
        assert abs(tv(p,m)-tv(u,t))<=3*tv(p,u)
        assert tv(p,m) == 2*abs(p[0]*p[3]-p[1]*p[2])
        count+=3
    return count


if __name__ == '__main__':
    assert not set(sys.argv[1:])-{'--lean'}
    if '--lean' in sys.argv:
        lean()
    print('RU deterministic tests',estimated_test(),'row ranks',test_rows(),
          'layouts',schedule(),'character sums',parity())
