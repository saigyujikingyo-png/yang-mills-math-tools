"""Offline checks of the SMM finite estimates. No production sampling."""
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
    results = re.findall(r"'Summit265\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Summit265\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 44
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)



def adj(x):
    return x.conj().T


def hs(x):
    return np.linalg.norm(x)


def close(x, y):
    np.testing.assert_allclose(x, y, rtol=5e-11, atol=2e-11)


def posroot(A):
    s, u = np.linalg.eigh(A)
    assert s.min() >= -2e-10
    return (u * np.sqrt(np.maximum(0., s))) @ adj(u)


def cone():
    """Random finite CP compression, Gram correction and positive block tests."""
    rng = np.random.default_rng(1265)

    def mat(n, m):
        return rng.normal(size=(n,m)) + 1j*rng.normal(size=(n,m))

    cases = 0
    for d, mult, n in product(range(2,6), range(1,4), range(1,5)):
        u = np.linalg.qr(mat(d*mult, d*mult))[0]
        v = np.linalg.qr(mat(d, d))[0]
        b = (v * np.linspace(.3, 2., d)) @ adj(v)
        root = posroot(b)
        inv = np.linalg.inv(root)
        env = np.diag(np.arange(1., mult+1))
        env /= hs(env)
        def J0(x):
            return u @ np.kron(root @ x @ root, env) @ adj(u)
        def J(x):
            return J0(inv @ x @ inv)
        x, y = mat(d,d), mat(d,d)
        close(np.vdot(J0(x),J0(y)),np.vdot(x,b@y@b))
        close(np.vdot(J(x),J(y)),np.vdot(x,y))
        p = np.outer(v[:,0],v[:,0].conj())
        diff = J(p)@J(p)-J(np.eye(d)-p)@J(np.eye(d)-p)
        eig, vec = np.linalg.eigh(diff)
        e = (vec * (eig>0)) @ adj(vec)
        f = np.eye(len(e))-e
        close(e@J(x),J(p@x))
        close(e@J(x)@e,J(p@x@p))
        close(f@J(x)@f,J((np.eye(d)-p)@x@(np.eye(d)-p)))
        # The complementary mirror is not the complement of the first mirror.
        assert hs(f@J(x)@f-(J(x)-e@J(x)@e)) > 1e-4
        # CP in all tested matrix orders.
        m = mat(n*d,n*d)
        X = m @ adj(m)
        def amp(F, t):
            return np.block([[F(t[i*d:i*d+d,j*d:j*d+d])
                              for j in range(n)] for i in range(n)])
        assert np.linalg.eigvalsh(amp(J,X)).min() >= -1e-9
        # The 2 by 2 block estimate holds for every projection, even off support.
        m = mat(2*d*mult,d*mult)
        z = d*mult
        T = m @ adj(m)
        a, h, b2 = T[:z,:z], T[:z,z:], T[z:,z:]
        for D in (e, f, mat(z,z)):
            assert hs(D@h)**2 <= hs(D@a@adj(D))*hs(b2)+1e-8
        cases += 1
    q = np.full((2,2),.5)
    p = np.diag([1.,0.])
    close(hs(p@q-q@p)**2, .5)
    print('SMM5-14 Gram, matrix levels, opposite corners and left actions',cases)


def two_bands():
    """Exact dyadic Gaussian entries. Compare literal record sums with thermal words."""
    I = np.eye(2,dtype=complex)
    e = np.array([[1,-1j],[1j,1]])/2
    f = I-e
    g = np.array([[1,-1],[-1,1]],dtype=complex)/2
    assert np.array_equal(g@g,g) and g[0,1]<0
    for op in (e,f,g):
        assert np.array_equal(op,adj(op)) and np.array_equal(op@op, op)
    # Positive half-kernels for the two possible values of the common record.
    M = [np.array([[2,1],[1,1]]),np.array([[1,1],[1,2]])]
    N = [np.array([[3,1],[1,1]]),np.array([[1,1],[1,1]])]

    def record_tr(A, half, record):
        h = I
        for op, c in zip(A,record):
            h = h @ op @ half[c]
        return np.trace(h)

    def packed(A, B, first, second, conjugate=False):
        # A single shared record at each cut, including in the doubled bands.
        transfer = sum(np.kron(x,y) for x,y in zip(first,second))
        H = np.eye(4,dtype=complex)
        for op, other in zip(A,B):
            H = H @ np.kron(op,other.conj() if conjugate else other) @ transfer
        return np.trace(H)

    seen = wrong = 0
    for u, v in product(range(2,5),repeat=2):
        t = u+v
        left, right = [I]*t, [I]*t
        left[0], left[u] = e, f
        for i in (u//2, u+v//2):
            left[i] = right[i] = g
        records = list(product((0,1), repeat=t))
        L = np.array([record_tr(left,M,rec) for rec in records])
        R = np.array([record_tr(right,N,rec) for rec in records])
        d1, d2, joined = np.vdot(L,L), np.vdot(R,R), L@R
        # Dimension and entries are small enough for exact binary64 dyadics.
        assert d1 == packed(left,left,M,M,True)
        assert d2 == packed(right,right,N,N,True)
        assert joined == packed(left,right,M,N)
        assert abs(joined)**2 <= d1.real*d2.real+1e-7
        wrong += d1 != packed(left,left,M,M)
        seen += len(records)
    assert wrong
    # The marked and unmarked roots differ exponentially.
    for t in range(1,40):
        full = F(4)**t+1+F(1,2)**t
        marked = 1+F(1,2)**t
        assert full-marked == 4**t
    print('SMM15-17 shared records, mirror-sensitive menus, unmarked excess',seen,wrong,39)


def polynomial(nodes, h, N):
    """Newton interpolation at distinct roots, in exact rationals, low order first."""
    nodes = sorted(set(nodes))
    values = [x**(h-N) for x in nodes]
    result, basis = [F(0)]*len(nodes), [F(1)]
    for m, c in enumerate(nodes):
        for j, y in enumerate(basis):
            result[j] += y*values[0]
        values = [(values[j+1]-values[j])/(nodes[j+m+1]-nodes[j])
                  for j in range(len(values)-1)]
        basis = [u-v*c for u,v in zip([F(0)]+basis,basis+[F(0)])]
    return result


def interpolate():
    def poly(a,x):
        return sum(c*x**i for i, c in enumerate(a))
    cases = 0
    for k,h in product((8,16,40,80), (0,1)):
        eps = F(1,2**k)
        roots = [1-eps,F(1),F(1),1+eps]
        previous = None
        for N in (16,32,64,128):
            a = polynomial(roots,h,N)
            for x in roots:
                assert poly(a,x)*x**N == x**h
            # Derivative bound for divided differences up to order 2.
            bound = sum(F(math.comb(N+i-1,i))*(1-eps)**(-N-i)*(2+eps)**i
                        for i in range(3))
            assert sum(map(abs,a)) <= bound
            tail = sum(abs(poly(a,x))*x**N for x in (F(1,2),F(1,3),F(0)))
            assert tail <= bound*2*F(1,2)**N
            if previous is not None:
                assert tail < previous
            previous = tail
            cases += 1
    print('SMM18 rational repeated and clustered interpolation',cases)


def projection_tests():
    rng = np.random.default_rng(2265)
    cases = 0
    for d in range(2,10):
        def mat(n,m):
            return rng.normal(size=(n,m))+1j*rng.normal(size=(n,m))
        def proj(n):
            q = np.linalg.qr(mat(d,d))[0][:,:n]
            return q @ adj(q)
        for r in range(1,d):
            E, P, I = proj(d-r), proj(r), np.eye(d)
            A = P @ E @ P
            X = mat(d,d)
            B = P @ (X @ adj(X)) @ P
            close(hs((I-P)@E@P)**2,np.trace(A-A@A))
            close(hs(A@B-B@A)**2,2*np.trace(A@A@B@B-A@B@A@B))
            close(hs((I-E)@B@E)**2, np.trace(E@B@(I-E)@B))
            # Replace the spectral projections by long marked powers on each leg.
            C = proj(1)
            tags = [E,C,E,C]
            def word(H):
                T = I
                for op in tags:
                    T = T @ op @ H
                return np.trace(T)
            for N in (8,16,32):
                YN = P + (I-P)*2.**(-N)
                assert abs(word(YN)-word(P)) <= 4*(d-r)*2.**(-N)+1e-12
            cases += 1
    # Commuting operators need not commute after compression without SMM20.
    P = np.eye(3)-np.ones((3,3))/3.
    E, F0 = np.diag([1.,0.,0.]), np.diag([0.,1.,0.])
    close(E@F0,F0@E)
    A, B = P@E@P, P@F0@P
    close(hs(A@B-B@A)**2,2/27)
    # A fixed split is not removed by long time.
    assert (1+F(1,100))**128 > 3 and (1-F(1,100))**128 < F(1,3)
    print('SMM19-26 leakage, commutator and trace replacement',cases)


def angles():
    cases = 0
    for even in range(80,160,2):
        for n,p in product((even-1,even,even+1),range(-18,19)):
            seam = np.exp(2j*np.pi*p*(n//2)/n)
            err = abs(seam-(-1)**p)
            assert err <= np.pi*abs(p)/n + 1e-12
            if n%2==0:
                assert err < 1e-12
            cases += 1
        assert 2*(even//2)==even
        for n in range(even+3,even+13):
            w=even//2
            assert all(0<w<z<z+w<n for z in range(w+1,n-w))
            assert 2*(n-w) == 2*n-even
    flip=np.array([[0.,1.],[1.,0.]])
    K=np.diag([1.,-1.])
    def U(x):
        return np.diag(np.exp(4j*np.pi*np.array([x,-x])))
    close(flip@flip,U(.5))
    close(U(.25),-np.eye(2))
    close(flip@K.conj()@flip,-K)
    for j in range(37):
        x = j/37
        close(flip@U(x)@flip,U(-x))
        close(flip@U(x).conj()@flip,U(x))
        close(K@U(x),U(x)@K)
    for s in range(1,50):
        even = 2+F(2,3)**s
        odd = 2*F(1,2)**s+2*F(1,3)**s
        assert 1-(even-odd)/(even+odd) == 2*odd/(even+odd)
        assert 2*odd/(even+odd) <= 4*F(1,2)**s
    print('SMM27-32 principal integers and odd rounding, ±2 algebraic foil',cases)


def local_tests():
    rng = np.random.default_rng(3265)
    cases = 0
    for d,e in product(range(2,7),range(2,7)):
        def mat():
            return rng.normal(size=(d,e))+1j*rng.normal(size=(d,e))
        X,Y = mat(),mat()
        X,Y = X/hs(X),Y/hs(Y)
        A,B = posroot(X@adj(X)),posroot(Y@adj(Y))
        trace_norm = lambda z: np.linalg.svd(z,compute_uv=False).sum()
        close(trace_norm(A@B),trace_norm(adj(X)@Y))
        W = adj(X)@Y
        U, _, V = np.linalg.svd(W)
        close(np.trace(adj(U@V)@W),trace_norm(W))
        cases += 1
    # Two conjugate states remain perfectly distinguishable by a local imaginary test.
    v = np.array([1,1j])/np.sqrt(2)
    test = np.outer(v,v.conj())
    K = test-test.conj()
    close(adj(K),K)
    close(K.conj(),-K)
    close(np.linalg.eigvalsh(K),[-1.,1.])
    for n in range(2,9):
        u = v
        for _ in range(n-1):
            u = np.kron(u,v)
        W=u.reshape((2,-1))
        close(K@W,W)
        close(K@W.conj(),-W.conj())
    # Threshold polynomial for an isolated pair of clusters.
    for N in (8,16,32,64):
        def bern(x):
            return sum(math.comb(N,i)*x**i*(1-x)**(N-i) for i in range(N//2,N+1))
        for x in (F(0), F(1,2**60), F(1,8), F(1,4)):
            assert bern(x) <= 4*x*bern(F(1,4))
            assert 1-bern(1-x) <= bern(F(1,4))
    print('SMM33-37 rectangular trace norms, local imaginary test, marked filters',cases)



def center_tests():
    # P and a disjoint real center involution commute and split P into two projections.
    I = np.eye(2)
    g = np.array([[1.,-1.],[-1.,1.]])/2
    z = np.array([[0.,1.],[1.,0.]])
    p = np.kron(g,I)
    Z = np.kron(I,z)
    plus, minus = [p@(np.eye(4)+s*Z)/2 for s in (1,-1)]
    for op in (plus, minus):
        close(adj(op),op)
        close(op@op,op)
    close(plus@minus, np.zeros_like(p))
    close(plus+minus,p)
    count = 0
    for n, q, m in product(range(1000,1064),range(5,24,2),range(1,12,2)):
        d = min(range(n//q-2,n//q+4),key=lambda j:(n%2!=j%2,abs(n-j*q)))
        nn = q*d
        l = m*nn+d
        h = l-m*n
        B = 2*d
        assert n%2 == nn%2 and abs(nn-n)<=q
        assert l%B==0 and B<n and B<nn
        assert (l-h,-l-h-m*n)==(m*n,-2*l)
        assert (l-d,-l-d-m*nn)==(m*nn,-2*l)
        b, c = d//16, d//2
        assert b>0 and 0<B-c-b<B-c<B
        dhat = d+d%2
        assert (q*dhat)%2 == 0 and min(d,dhat)>b
        # RFL29, time and spatial period generators after the change of basis.
        for width in (d,dhat):
            assert q*(-width)+q*width==0
            assert q*(l*width)==l*(q*width)
        count += 1
    print('SMM38-39 center split and same-tangent parity menus',count)

if __name__ == '__main__':
    assert sys.flags.optimize == 0
    cone()
    two_bands()
    interpolate()
    projection_tests()
    angles()
    local_tests()
    center_tests()
    if '--lean' in sys.argv:
        lean()
    print('SMM checks passed')
