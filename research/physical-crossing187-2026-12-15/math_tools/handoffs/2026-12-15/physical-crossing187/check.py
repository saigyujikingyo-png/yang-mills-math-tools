"""Independent deterministic finite checks for CG1–38. No Wilson sampling."""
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
    results = re.findall(r"'Crossing187\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Crossing187\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 35
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)





def check_jordan():
    count = 0
    for r, n, b in product(range(11), repeat=3):
        loss = [F((8-i)*r+i*n, 8) for i in range(9)]
        assert min(loss) == min(r,n)
        assert r-min(loss) <= max(0,r+b-n)
        if r and n:
            for a in range(r+1):
                for c in range(n+1):
                    table = [[min(r,n)*F(u,r)*F(v,n) for v in [c,n-c]]
                             for u in [a,r-a]]
                    assert sum(table[0])<=a and sum(table[1])<=r-a
                    assert sum(row[0] for row in table)<=c
                    assert sum(row[1] for row in table)<=n-c
                    assert sum(map(sum,table)) == min(r,n)
                    count+=1
    for n in range(1, 42):
        for m in range(n+1):
            p = F(m,n)
            assert min(p,1-p)<=2*p*(1-p)<=2*min(p,1-p)
            for k in range(1,7):
                vote = sum(math.comb(2*k-1,j)*p**j*(1-p)**(2*k-1-j)
                           for j in range(k,2*k))
                assert vote<=2**(2*k-1)*p**k
                count+=1
    print('CG19–25 exact posterior couplings and votes',count)


def check_census():
    count = 0
    for i,j in product(range(1,65), repeat=2):
        z = F(i,256)
        theta = F(j,128)
        t = min(z/16, theta/8)
        eta = t*z/16
        xi = t*z/2
        assert 2*t*t+2*eta <= t*z/4
        assert -t*z<=-xi and 2*t-theta <= -xi
        h0 = 2*math.ceil(3/xi)-1
        assert h0 % 2 == 1 and xi*(h0+1)/2>=3
        count += 1
    print('CG26–29 tilt ranges', count)


def check_real_slope():
    # Positive heat matrices with paired indices. Verify the exact differentiation
    # and trace substitution part of CG9–13, not the uniform constants.
    rng=np.random.default_rng(187)
    total = 0
    for d in (2,4,8,16):
        for _ in range(24):
            flip=np.eye(d)[np.arange(d)^1]
            a=rng.uniform(0,1,(d,d))/d
            a=(a+a.T)/2
            a=(a+flip@a@flip)/2
            a=a-np.diag(a.sum(1))
            roots,vec=np.linalg.eigh(a)
            def heat(t):
                return (vec*np.exp(t*roots))@vec.T
            b=rng.uniform(-1,1,(d,d))*heat(.125)
            # non-orthogonal equivariant positive columns
            v=heat(.08)
            r=v@v.T
            for p in (np.eye(d),flip):
                assert np.max(abs(p@a-a@p)) < 1e-13
                x=np.trace(b@a@p)
                j=v.T@b@v
                w=v.T@a@p@v
                diag=np.diag(j)@np.diag(w)
                err=(np.linalg.norm(b,2)*np.linalg.norm(np.eye(d)-r)
                     *np.linalg.norm(a)*(1+np.linalg.norm(r,2))
                     +np.linalg.norm(j-np.diag(np.diag(j)))*np.linalg.norm(w))
                assert abs(x-diag) <= err+1e-12
                assert np.max(abs(np.diag(w)-np.sum(v*(a@v@p),axis=0)))<1e-12
                half=np.trace(b@heat(.375)@p)
                quarter=np.trace(b@heat(.125)@p)
                assert abs(half-quarter-x/4) <= np.linalg.norm(b,2)*np.sum(roots**2)*(.375**2+.125**2)/2+1e-12
                total+=1
    print('CG9–13,34 positive equivariant heat matrices',total)


def check_slant():
    # Equality of the two deck lattices and the pulled-back alternating form.
    count=bad=0
    for q in [1,2,4,6,8]:
        for b,c in product(range(2),repeat=2):
            A=np.array([[1,0,0,0],[1,q,0,0],[b,0,q,0],[c,0,0,q]],dtype=np.int64)
            J=np.eye(4,dtype=np.int64)
            J[:,1]=[q,-1,-b,-c]
            B=A@J
            assert np.array_equal(B[:,1], [q,0,0,0])
            assert np.array_equal(J@J,np.eye(4,dtype=np.int64))
            for g in product(range(2),repeat=3):
                H=np.zeros((4,4),dtype=np.int64)
                H[1:,0]=H[0,1:]=g
                G=J.T@H@J%2
                if q%2:
                    if g[1] or g[2]:
                        assert np.any(G[1:,1:])
                        bad+=1
                        continue
                assert not np.any(G[1:,1:])
                assert tuple(G[0,1:]) == (g[0]^(b*g[1])^(c*g[2]),g[1],g[2])
                for t,x in product(range(-1,2),repeat=2):
                    for y,z in product(range(2),repeat=2):
                        u=np.array([t,x,y,z])
                        assert np.array_equal(B@(J@u),A@u)
                        assert np.array_equal((G@J@u)%2,(J.T@H@u)%2)
                        count+=1
    assert bad==24
    print('CG30–35 exact deck transformations',count,'odd magnetic controls',bad)


def check_seam():
    # A two-coordinate quotient with a wrapped spectator spin.
    # Model one bit of the spectator holonomy. An antiperiodic time seam in
    # the old basis remains antiperiodic in the new basis for even q.
    from collections import defaultdict
    def edges(q,axis,twist):
        # Periods one short step plus one spatial shift, and q long steps.
        def ref(v):
            t,x=v
            a,b=(x,t) if axis else (t,x)
            return (b-a)%q, (a*twist)%2
        W=[]
        for j in range(q):
            site=(0,j) if not axis else (j,0)
            for i,delta in enumerate([(1,0),(0,1)]):
                u,s=ref(site)
                v,t=ref(tuple(np.add(site,delta)))
                W.append((u,v,s^t,i))
        # Keep the ordered pair of spins at two common points by using
        # twice the spatial resolution in the next test.
        D=defaultdict(int)
        for w in product(range(2),repeat=q):
            z=1
            for u,v,k,i in W:
                z*=1 if w[u]^w[v]^k else (2+i)
            D[w[0]]+=z
        return D
    def slab(q,axis,twist):
        def ref(t,x):
            a,b=(x,t) if axis else (t,x)
            j=a//2
            return (a%2)*(2*q)+(b-2*j)%(2*q),j*twist%2
        W=[]
        for a,b in product(range(2),range(2*q)):
            t,x=(b,a) if axis else (a,b)
            u,s=ref(t,x)
            for j,(dt,dx) in enumerate([(1,0),(0,1)]):
                v,r=ref(t+dt,x+dx)
                W.append((u,v,s^r,2+j))
        D=defaultdict(int)
        idx=[ref(t,x)[0] for t,x in product(range(2),repeat=2)]
        for w in product(range(2),repeat=4*q):
            z=1
            for u,v,h,c in W:
                if not (w[u]^w[v]^h):
                    z*=c
            D[tuple(w[j] for j in idx)]+=z
        return dict(D)
    for q in (2,4,6,8):
        for twist in (0,1):
            assert edges(q,0,twist)==edges(q,1,twist)
    for q in (2,4):
        for twist in (0,1):
            a=slab(q,0,twist)
            b=slab(q,1,twist)
            assert a==b and len(a)==16
        assert slab(q,0,0)!=b
    print('CG33 inserted slanted spin tables',4*16,'wrong seam controls',2)


if __name__ == '__main__':
    assert __debug__
    check_jordan()
    check_census()
    check_real_slope()
    check_slant()
    check_seam()
    if '--lean' in sys.argv:
        lean()
    print('CG1–38 finite checks passed')
