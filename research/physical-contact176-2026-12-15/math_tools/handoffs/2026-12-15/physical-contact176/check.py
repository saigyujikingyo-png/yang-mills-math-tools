"""Independent deterministic finite checks for CT1–61. No Wilson sampling."""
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
    results = re.findall(r"'Contact176\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Contact176\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 40
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)


def gate():
    counts = [0,0,0]
    # m-1 other positions classified by full votes, partial votes
    # and disagreements. Enumerate feasible totals, allowing any
    # real partial votes in (0,1). Temporal arrangements are separate.
    for n in range(1,33):
        m = 128*n
        for low in (n,m-2*n):
            for full in range(low+1):
                need = max(full,low)
                sub = min(m-1,need+2*n+2)
                for pos in list(range(need,sub+1))+[m-1]:
                    if full == pos and full != low:
                        continue
                    # Among positive votes, false ones are partial or
                    # full. Distinct from failed absent votes.
                    for miss in (0,n-1):
                        fake = n-1-miss
                        min_ok = 1+max(0,pos-fake)
                        max_ok = 1+min(m-1,full+n-1)
                        if low == n:
                            assert min_ok >= 2 and max_ok <= 2*n
                            assert m-6*n-1-(n-1)>n+1
                        else:
                            assert m-min_ok <= 3*n-2
                            assert m-max_ok >= n
                            assert m-min_ok < 4*n
                        counts[low>n] += 1
        for h in range(m):
            # A radius 3n stencil touches at most two of the 16 panels.
            cuts = {((h+x)%m)//(8*n) for x in (-3*n,0,3*n)}
            assert len(cuts) <= 2
            counts[2] += 1
    # Explicit pattern motivating the two independent failures in CT18.
    n = 4
    data = [1]*(128*n)
    data[0] = data[64*n] = 2
    assert data.count(2) <= 2*n and len(set(data)) == 2
    assert data[1] != 2 and data[-1] != 2 and data[64*n] == 2
    print("gate totals and stencils",*counts)


def exact():
    cmpn = grids = scores = 0
    for r in range(2,13):
        for p,q in product(range(1,11),repeat=2):
            # rational two-point laws parametrized by unit vectors
            def v(j):
                return F(144-j*j,144+j*j), F(24*j,144+j*j)
            x,y = v(p),v(q)
            a = sum(u*w for u,w in zip(x,y))
            assert F(2)*(1-a)*a**r <= F(2,r+1)
            err = sum(math.comb(r,k)*min(x[0]**(2*k)*x[1]**(2*r-2*k),
                        y[0]**(2*k)*y[1]**(2*r-2*k)) for k in range(r+1))
            assert err <= a**r
            cmpn += 1
    for p in range(1,257):
        for q in range(1,257):
            d = F((p*p-q*q)**2,p*p+q*q)
            assert (p-q)**2 <= d <= 2*(p-q)**2
            assert -d/128+F(17,4096)*d == -F(15,4096)*d
            scores += 1
    for eta in (F(1,2),F(1,4),F(1,8),F(1,16)):
        n = math.ceil(16/eta)+2
        m = 128*n
        for delta_inv in (32*m,48*m):
            for D in (1440,4096,12000):
                for ell in (16384,32768,65536,131072):
                    length = 2**70+8*(D+ell)
                    r = math.ceil(D*ell)
                    b = length//(r*delta_inv)
                    q = 16*(length//(16*delta_inv*D*512*eta.denominator))
                    assert 2*r*b*delta_inv >= length >= r*b*delta_inv
                    assert 0 < b < q and q*256*D*delta_inv < eta*length
                    assert F(b,q)*eta*ell/8 > 8
                    assert n*eta/4 > 4
                    for h in (0,m//2,m-1):
                        y = h*length//m
                        assert length//(128*m)*8 < (length+6*m-1)//(6*m)
                        assert (length//(4*m)+2)*2 < ((h+1)*length//m-y)
                    grids += 1
    print("rational pair tests, scores, integer spacings",cmpn,scores,grids)


def report(rng):
    cnt = [0]*5
    # Symmetric semigroups with nonconstant principal eigenfunctions,
    # fast within a label and slow between labels. Test ordered,
    # nonsymmetric mark kernels as well as the unmarked powers.
    norm = np.linalg.norm
    for run in range(64):
        m = 3+run%4
        l = 2+run%3
        n = m*l
        s = np.eye(n)
        c = rng.uniform(0,.25)
        f = rng.uniform(.5,2,n)
        f /= norm(f)
        H = np.zeros((n,n))
        for i in range(n):
            for j in range(i):
                x = f[i]*s[j]-f[j]*s[i]
                scale = (500*m if i//l==j//l else 3.e-9)
                H += rng.uniform(.5,2)*scale*np.outer(x,x)
        ev,rot = np.linalg.eigh(H)
        def W(t):
            return (rot*np.exp(t*(c-ev)))@rot.T
        def mask(j,t):
            b = W(t/8)[:,j*l:(j+1)*l]
            return np.linalg.matrix_power(b@b.T,4)
        def root(M):
            eig,U = np.linalg.eigh(M)
            u = np.abs(U[:,-1])
            return eig[-1],u
        q = 1.
        b = q/4
        tau = 2.**-21
        M = [mask(j,q) for j in range(m)]
        peaks = [root(x) for x in M]
        proj = [v*np.outer(u,u) for v,u in peaks]
        A = np.column_stack([u for v,u in peaks])
        holes = np.array([W(q)-x for x in M])
        assert np.min(holes)>-1.e-10
        a = [W(t) for t in (.43,.66,.95)]
        C = [A.T@t@A for t in a]
        R = [h-np.diag(np.diag(h)) for h in C]
        tri = 0.
        for j,k,i in product(range(m),repeat=3):
            h = np.trace(proj[j]@a[0]@proj[k]@a[1]@proj[i]@a[2])
            ref = peaks[j][0]*peaks[k][0]*peaks[i][0]*C[0][j,k]*C[1][k,i]*C[2][i,j]
            if len({j,k,i})==3:
                tri += h
            assert abs(h-ref)<5.e-11
            cnt[0] += 1
        assert tri <= max(p[0] for p in peaks)**3*norm(R[0],2)*norm(R[1])*norm(R[2])+1.e-11
        e = rng.uniform(.05,.95,(n,n))
        P = W(b)
        assert P.min()>0
        Y = [P*e,P*(1-e)]
        for j in range(m):
            theta,x = peaks[j]
            D = holes[j]
            err = norm(M[j]-proj[j],2)
            r = (x>0)&(D@x<=tau*x)
            assert r.sum()==l
            Dcut = D*r[:,None]*r
            assert norm(Dcut,2)<=tau+1.e-10
            v = x*r
            v /= norm(v)
            Q = np.diag(r.astype(float))-np.outer(v,v)
            assert norm(Q@P@Q,2) <= (tau+err)**(b/q)+1.e-10
            assert norm(Q@P@Q,2) < 1/64
            S = np.diag(np.where(r,1.,1/8))
            K = S@P@S
            k,u = root(K)
            assert np.linalg.eigvalsh(K)[-2] < 3/64
            assert norm(u-x)<1.e-7
            T = np.array([S@y@S/k for y in Y])
            mu = np.array([u@t@u for t in T])
            assert abs(mu.sum()-1)<1.e-11
            cnt[1]+=1
            for t in (-1/64,-1/128,1/512,1/96,1/64):
                z = np.array([1.,-1.])
                g = z-mu@z
                var = mu@(g*g)
                mat = np.einsum("j,jab->ab",np.exp(t*g),T)
                assert norm(mat,2) <= math.exp(17*t*t*var)+1.e-10
                cnt[2]+=1
                for length in (2,4,9):
                    maskprop = np.einsum("j,jab->ab",np.exp(t*g),Y)
                    ref = v@np.linalg.matrix_power(maskprop*r[:,None]*r,length)@v
                    pay = v@np.linalg.matrix_power(mat*k,length)@v
                    assert ref<=pay+1.e-10
                    assert pay<=k**length*math.exp(17*length*t*t*var)+1.e-10
                    cnt[3]+=1
            # Reinsert arbitrary per-pair opponent tests on the inside.
            for i in range(m):
                z = Y[int(i>j)]
                omega = x@z@x/(x@P@x)
                outside = a[1]@M[i]@a[2]
                cost = np.trace(proj[j]@z@proj[j]@outside)
                ref = np.trace(proj[j]@P@proj[j]@outside)*omega
                assert abs(cost-ref)<1.e-10
                val = np.trace(proj[j]@a[0]@D@a[1]@proj[j]@a[0]@D@a[2])
                ref = theta**2*(x@a[0]@D@a[1]@x)*(x@a[0]@D@a[2]@x)
                assert abs(val-ref)<1.e-10
                cnt[4]+=1
    print("transfer, restricted, tilted, powers, reinsertion tests",*cnt)

def variable():
    counts = 0
    for a in (4,12,40,300):
        for inv in (1,2,8,64):
            for k in (600,1000,2000):
                # ell=u^7 so B=a*u^6 and r are checked as integers.
                for u in (2*a,10*a,100*a,1000*a):
                    ell = u**7
                    B = a*u**6
                    eps2 = F(B,inv*ell)
                    r = math.ceil(k*ell/eps2)
                    db = 2**20
                    L = 2**1024
                    q = 16*(B*L//(512*db*r*16))
                    b = L//(r*db)
                    assert 0<b<q and (B-4)*b>8*4*q
                    assert (q*u*u)*(2048*db*inv*k) >= L*a*a
                    assert (q*u*u)*(256*db*inv*k) <= L*a*a
                    assert 15*r*eps2>2*4096*ell
                    assert ell**6==u**42 and B**7==a**7*ell**6
                    counts += 1
    print("variable exponent and rounding tests",counts)


def hodge(rng):
    # Exact gradient localization identity on an incidence graph.
    # Edges with a hard vote change carry a=1. F0 depends only on the
    # source location. Check terms with both signs of the flux.
    n = 0
    for k in range(2,12):
        for m in range(3,20):
            law = rng.uniform(.01,1,size=(k,m))
            law /= law.sum()
            f = rng.uniform(0,1,size=(k,1,1))
            fix = rng.normal(size=(1,1,4))
            y = rng.normal(size=(1,m,4))
            F0 = f*fix+np.zeros((1,m,1))
            G = F0+(1.-f)*y
            def d(x,e):
                return np.roll(x,-1,e)-x
            def dt(x,e):
                return np.roll(x,1,e)-x
            v,w = rng.normal(size=(2,k,m,4))
            ds = (dt(v,0)+dt(w,1))/law[...,None]
            lhs = (ds*G*law[...,None]).sum()
            rhs = (v*d(G,0)).sum()+(dt(w,1)*(G-F0)).sum()
            assert abs(lhs-rhs)<1.e-10
            n += 1
    print("signed integration identities",n)


if __name__=="__main__":
    rng=np.random.default_rng(1761217)
    gate()
    exact()
    variable()
    report(rng)
    hodge(rng)
    if "--lean" in sys.argv:
        lean()
    print("PASS finite checks only. No gap theorem or Wilson input certified.")
