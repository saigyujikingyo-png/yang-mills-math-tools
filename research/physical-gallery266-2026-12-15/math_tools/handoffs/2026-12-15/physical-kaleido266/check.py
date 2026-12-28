"""Offline finite checks for KLD. No Wilson samples and no output files."""
from fractions import Fraction as F
from itertools import product
import math
import os
from pathlib import Path
import re
import subprocess
import sys

os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np


def lean():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / "VerifiedCore"
    release = (core / "lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    libs = sorted((core / ".lake" / "packages").glob("*/.lake/build/lib/lean"))
    if not libs:
        raise RuntimeError("Mathlib cache required for --lean")
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    path = here / "Audit.lean"
    proc = subprocess.run(["elan", "run", release, "lean", "-j2",
                           "-DwarningAsError=true", str(path)],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, env=env)
    print(proc.stdout, end="")
    proc.check_returncode()
    results = re.findall(r"'Kaleido266\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, "") for name in re.findall(
        r"'Kaleido266\.(\w+)' does not depend on any axioms", proc.stdout))
    names = re.findall(r"^theorem (\w+)", path.read_text(), flags=re.MULTILINE)
    assert len(names) == len(set(names)) == 28
    assert sorted(name for name, _ in results) == sorted(names)
    assert all(not ax or set(ax.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, ax in results)


def adj(a):
    return a.conj().T


def close(a, b, tol=1e-10):
    np.testing.assert_allclose(a, b, rtol=tol, atol=tol)


def trace_pair(x, y):
    return np.einsum("ij,ji->", x, y)


def hermitian(x):
    return (x + adj(x))/2


def norm2(x):
    return np.vdot(x, x).real


def projector(v):
    return np.outer(v, v.conj())


def valuation(p):
    return (p & -p).bit_length() - 1


def periods():
    count = 0
    for m in range(2, 130, 2):
        v = valuation(m)
        for n in range(0, 130, 2):
            if n and valuation(n) < v:
                continue
            freqs = [m, -m, n, -n, 0]
            for power in (1, 2):
                q = 2**(v+power)
                for s in (4, 12, 20):
                    L = s*q
                    ell = L//2
                    # (s,s), (-ell,ell) -> (s,s), (0,L).
                    assert ell % s == 0 and ell+s*(ell//s) == L
                    assert s-3*s//4 == s//4
                    for p in freqs:
                        r = (4*p//q) % 4
                        if power == 1:
                            assert r == (2 if p and valuation(p) == v else 0)
                        else:
                            assert (r % 2 == 1) == bool(p and valuation(p) == v)
                    count += 1
    print("KLD periods, mirror intervals, dyadic phases", count)


def local_filters():
    rng = np.random.default_rng(2661)
    # Three orthogonal local states, bar exchanges states 0 and 1.
    z = np.array([1, 1j, 0])/math.sqrt(2)
    single = [z, z.conj(), np.array([0, 0, 1.])]
    def tensor(xs):
        v = xs[0]
        for x in xs[1:]:
            v = np.kron(v, x)
        return v
    vectors = np.stack([tensor([v, v, v]) for v in single], axis=1)
    rev = np.arange(27).reshape(3, 3, 3).transpose(2, 1, 0).ravel()
    # Reversal includes an involution on each letter, as for oriented links.
    J = np.eye(27)[rev] @ tensor([np.diag([1., -1., 1.])]*3)
    close(J@vectors, vectors.conj())
    I = np.eye(27)
    for eps in (0, 1e-8, 1e-5, 1e-3):
        ops = []
        for i, v in enumerate(single):
            w = v + eps*(rng.normal(size=3) + 1j*rng.normal(size=3))
            factors = [np.eye(3)]*3
            factors[i] = projector(w/np.linalg.norm(w))
            ops.append(tensor(factors))
        isolated = [ops[i]@(I-ops[(i+1)%3])@(I-ops[(i+2)%3]) for i in range(3)]
        for i, j in product(range(3), repeat=2):
            close(isolated[i]@isolated[j], isolated[i] if i == j else 0.)
        K = isolated[0] - isolated[1]
        K = (K-K.conj())/2
        K = (K-J@K@J)/2
        values, cols = np.linalg.eigh(K)
        A = (cols * ((np.abs(values)>.7)*np.sign(values))) @ adj(cols)
        B = A@A
        C = I-B
        close(A.conj(), -A)
        close(J@A@J, -A)
        close(A@C, 0.)
        close(B@C, 0.)
        assert np.linalg.norm(A@vectors - vectors*[1, -1, 0]) < 10*eps+1e-10
        H = isolated[0]+isolated[1]
        values, cols = np.linalg.eigh(H.real)
        F0 = (cols * (values>.7)) @ cols.T
        close(F0@F0, F0)
        assert np.linalg.norm(F0@vectors - vectors*[1, 1, 0]) < 10*eps+1e-10
    print("KLD real and imaginary arm filters, disjoint tests and rounding", 4)


def diagonal_gram(beta,L):
    """Contract layers of fixed x-t; one interface is just eight edges."""
    assert L%8 == 0
    row = np.array(list(product([-1, 1], repeat=8)), dtype=float)
    rr, dd = row[:, :4], row[:, 4:]
    left, up = rr, np.roll(dd,-1,axis=1)
    W = np.exp(beta*(((left[:, None, :] + rr[None, :, :])
                      *(up[:, None, :] + dd[None, :, :])).sum(axis=2)))
    W /= np.linalg.norm(W)
    closure = np.linalg.matrix_power(W,L-3)
    pairs = np.array(list(product([-1,1], repeat=2)))
    G = np.empty((16,16))
    for i,j in product(range(16), repeat=2):
        # Horizontal input and vertical mirrored input are fixed on the
        # v=1,2 interfaces. The latter equals the original output bit.
        a, b = pairs[i//4], pairs[j%4]
        da, db = pairs[i%4] - a, pairs[j//4] - b
        p,q = [np.flatnonzero((rr[:,0] == a[v-1]) & (dd[:,-v] == b[v-1]))
               for v in (1,2)]
        # The opposite copies change only upper or right vertex
        # interactions, hence four single-interface diagonal factors.
        d0 = np.exp(beta*da[0]*dd[:,1])
        d1 = np.exp(beta*(da.sum()*dd[p,1]+db[0]*rr[p,-1]))
        d2 = np.exp(beta*(da[1]*dd[q,1]+db.sum()*rr[q,-2]))
        d3 = np.exp(beta*db[1]*rr[:,-3])
        path = (d1[:,None]*W[np.ix_(p,q)]) * d2
        rest = (W[q,:]*d3) @ closure @ (d0[:,None]*W[:,p])
        G[i,j] = trace_pair(path, rest)
    ident = np.eye(4).ravel()
    G /= ident@G@ident
    close(G,adj(G))
    assert np.linalg.eigvalsh(hermitian(G)).min()>-1e-10
    bad = G[:,np.arange(16).reshape(4,4).T.ravel()]
    assert np.linalg.eigvalsh(hermitian(bad)).min()<-1e-9
    return G


def edge_model(beta):
    """Independent checks of both folds on an 8 by 4 periodic binary edge model.

    At each vertex the weight is exp(beta*(left+right)*(down+up)).
    Only perpendicular adjacent edges interact. The crossed pairs on a
    diagonal reflection have the positive two-by-two Ising weight.
    """
    L = 8
    row = np.array(list(product([-1, 1], repeat=L)), dtype=float)
    prev = np.roll(row, 1, axis=1)
    pair = row + prev
    half = np.exp(beta*(pair@row.T))
    T = half@half.T
    scale = np.linalg.eigvalsh(T)[-1]
    T /= scale
    U = np.arange(2**L).reshape([2]*L).transpose(np.roll(np.arange(L), 4)).ravel()
    close(T[U][:, U], T)
    x = 4
    # One vertical edge at x is cut into its two copies. The first
    # argument is the incoming (left) value of that edge.
    gap = np.prod(2*np.cosh(beta*(pair[:, None, :] + pair[None, :, :])), axis=2)
    gap /= 2*np.cosh(beta*(pair[:, None, x] + pair[None, :, x]))
    step = {}
    for a, b in product(range(2), repeat=2):
        h = np.exp(beta*((2*b-1)*row[:, x]+(2*a-1)*prev[:, x]))
        step[a, b] = gap*np.outer(h, h)/scale
    close(step[0, 0]+step[1, 1], T)
    pieces = np.array([[step[i//2, j//2]@step[i%2, j%2] for j in range(4)]
                       for i in range(4)])
    R = np.eye(4)[[0, 2, 1, 3]]
    def direct(Y):
        return np.einsum("ij,ijab->ab", Y, pieces)
    def vertical(Y):
        # The diagonal mirror reverses position along the arm and
        # interchanges left/right copies, and conjugates the coefficient.
        return direct(R@adj(Y)@R)
    def embed(X):
        return np.kron(np.kron(np.eye(2), X), np.eye(2**(L-3)))
    def horizontal(X):
        return (T@embed(X)@T)[U]
    close(vertical(np.eye(4)), T@T)
    units = np.eye(16).reshape(16, 4, 4)
    Xs = np.array([horizontal(X) for X in units])
    Ys = np.array([vertical(Y) for Y in units])
    G = np.einsum("iab,jba->ij", Xs, Ys)
    close(G, adj(G))
    assert np.linalg.eigvalsh(hermitian(G)).min() > -2e-11
    ident = np.eye(4).ravel()
    close(G/(ident@G@ident), diagonal_gram(beta, 8))
    for period in (16, 32):
        diagonal_gram(beta, period)
    # Wrong normal orientation can produce a negative quadratic form.
    bad = np.einsum("iab,jba->ij", Xs, np.array([direct(R@Y@R) for Y in units]))
    assert np.linalg.eigvalsh(hermitian(bad)).min() < -1e-9
    # LFD6 reads the open strip with period 2*2=4, normal length L=8.
    rows4 = np.array(list(product([-1, 1], repeat=4)), dtype=float)
    span = np.exp(beta*((rows4+np.roll(rows4, 1, axis=1))@rows4.T))
    dual = np.linalg.matrix_power(span@span.T, L)/scale**4
    # Each of the two vertical transfers has scale^{-1}.
    rng = np.random.default_rng(2662)
    cases = different = 0
    for _ in range(15):
        Z = rng.normal(size=(4,4)) + 1j*rng.normal(size=(4,4))
        close(adj(vertical(Z)), vertical(R@Z.conj()@R))
        close(vertical(Z).conj(), vertical(Z.conj()))
        Q = R@adj(Z)@R
        close(norm2(vertical(Z)), trace_pair(np.kron(Q, R@Q.conj()@R), dual))
        v = rng.normal(size=2)
        F0 = projector(v/np.linalg.norm(v))
        H = sum(F0[a, b]*step[a, b] for a, b in product(range(2), repeat=2))
        B = np.kron(F0, F0)
        close(vertical(B), adj(H)@H)
        Cprime = np.kron(np.eye(2)-F0,np.eye(2)-F0)
        mix = np.eye(4)-B-Cprime
        close(vertical(Cprime), adj(T-H)@(T-H))
        close(trace_pair(vertical(B),vertical(Cprime)), norm2((T-H)@adj(H)))
        assert trace_pair(vertical(B),vertical(mix)) >= -1e-12
        # At the second fold the time circle has become the short space.
        # A single insertion pairs the open kernel with the empty half.
        short = trace_pair(np.kron(B, np.eye(4)), dual).real
        long = trace_pair(embed(B), np.linalg.matrix_power(T, 4)).real
        close(short, trace_pair(vertical(B), T@T))
        assert norm2(vertical(B)) <= short+1e-10
        if abs(short-long) > 1e-8:
            different += 1
        assert np.linalg.eigvalsh(hermitian(vertical(B))).min() > -1e-12
        A = hermitian(Z)
        A = (A-A.conj())/2
        A = (A-R@A@R)/2
        close(adj(vertical(A)), vertical(A))
        close(vertical(A).conj(), -vertical(A))
        cases += 1
    assert different > 0
    return cases


def bounds():
    """Use compressed operators, allowing genuine leakage to unused roots."""
    rng = np.random.default_rng(2663)
    count = 0
    for n, rank, kept in product((6, 10, 14), (0, 1, 2), (3, 5, 6)):
        for _ in range(20):
            Q = np.linalg.qr(rng.normal(size=(n,n)))[0]
            B0 = Q[:, :2*rank]
            A = 1j*B0@np.kron(np.eye(rank), [[0., 1.], [-1., 0.]])@B0.T
            B = A@A
            C = np.eye(n)-B
            close(A@C, 0.)
            A, B, C = [X[:kept, :kept] for X in (A,B,C)]
            p = np.exp(-rng.uniform(0., 6., size=kept))
            shift = np.eye(kept)
            for j in range(1, kept, 2):
                p[j] = p[j-1]
                x = rng.uniform(-np.pi, np.pi)
                shift[j-1:j+1,j-1:j+1] = [[np.cos(x),-np.sin(x)],
                                            [np.sin(x), np.cos(x)]]
            weights = np.diag(p)
            b = np.trace(B@weights).real
            c = np.trace(C@weights).real
            tau = p.sum()
            close(b+c, tau)
            root = np.diag(p**.25)
            def first(X):
                return shift@root@X@root
            T = [first(X) for X in (A,C)]
            gram = np.array([[np.vdot(x,y) for y in T] for x in T])
            assert np.linalg.eigvalsh(np.diag([b,c])-gram).min() >= -1e-11
            Y = hermitian(1j*rng.normal(size=(kept,kept)))
            a, w = [trace_pair(X, Y) for X in T]
            lhs = sum(abs(x)**2/v for x, v in ((a,b),(w,c)) if v>1e-14)
            assert lhs <= norm2(Y)+1e-11
            u = abs(np.trace(shift@A@weights))
            assert u <= b+1e-11
            assert norm2(hermitian(first(B))) <= b-u*u/tau+1e-11
            J = np.eye(kept)
            H = root@C@root
            loss = (J-shift)@H@adj(J-shift)/4
            gain = (J+shift)@H@adj(J+shift)/4
            close(hermitian(first(C)), gain-loss)
            chi = (J-hermitian(shift))/2
            budget = np.trace(chi@chi@weights@C).real
            assert norm2(loss) <= budget+1e-11 <= c+2e-11
            close(np.trace(chi@chi@weights),
                  np.trace((3*J-4*shift+shift@shift)@weights)/8)
            MB, MC = hermitian(first(B)), hermitian(first(C))
            S0 = np.diag(np.sqrt(p))
            W = 3*S0+MB-7*MC
            t, v = (np.trace(shift@X@weights).real for X in (B,C))
            assert norm2(W) <= 9*tau+b+49*c+6*t-42*v + 1e-10
            X = rng.normal(size=(kept,kept))
            H = X@X.T
            H *= trace_pair(S0,H)/(2*norm2(H))
            assert trace_pair(W,H).real-3*norm2(H) <= norm2(W)/12+1e-10
            paid = 90*(b-t)+42*(c+v)
            assert paid+1e-10 >= 21*np.trace((J-shift@shift)@weights)/2
            count += 1
    print("KLD compressed Bessel, skew loss and chord bound", count)


def reflected_budget():
    rng = np.random.default_rng(2664)
    count = 0
    for size,N in product((5,8,11), (1,2,4)):
        for _ in range(40):
            H = (rng.normal(size=(size,size))+1j*rng.normal(size=(size,size)))/np.sqrt(4*size)
            T = np.diag(np.r_[np.ones(N),rng.random(size-N)])
            B = adj(H)@H
            x = B[:N,:N].trace().real/N
            y = norm2(B[:,:N])/N
            q = norm2((T-H)@adj(H))/N
            assert x**1.5 <= y+np.sqrt(q*y)+1e-12
            assert y+q >= (2/3)*x-7/108-1e-12
            count += 1
    print("KLD reflected halves and quartic budget", count)


def rational():
    count = 0
    for k, i, j in product(range(1, 8), range(21), range(21)):
        b, c = F(i, 10), F(j, 10)
        tau = b+c
        assert 2*(tau*b+(k+tau)*(tau-b/2)) == 2*tau*(k+tau)+(tau-k)*b
        assert b*b+c*c-F(33,40)*(b*b+b*c) == (c-F(33,80)*b)**2+F(31,6400)*b*b
        assert F(33,40)*b**3-F(2,3)*b*b+F(7,108) == (
            F(33,40)*(b-F(160,297))**2*(b+F(80,297))+F(1021,3175524))
        assert b*b/12-(b*c-3*c*c) == (b-6*c)**2/12
        t, v = b*(1-c), c*(1-b)
        assert 9*tau+b+49*c+90*t-42*v == 100*tau-90*(b-t)-42*(c+v)
        assert 21*(1-(1-b)**2) <= min(90*b,42*(2-b))
        if b and c:
            z, w = F(i+1, 13), F(j+2, 17)
            gap = (b/2+c)*(2*z*z/b+w*w/c)-(z+w)**2
            assert gap*2*b*c == (2*c*z-b*w)**2
        if b:
            for u in (F(0), b/2, b):
                assert 0 <= u*u/(tau*b) <= 1
                if c == 0:
                    assert (b/2)*(2*u*u/b)==u*u
        count += 1
    print("KLD rational constants and zero endpoints", count)


def modular_foil():
    # Direct theta sums at a finite set of safely conditioned shapes.
    def f(t):
        n = np.arange(-80, 81)
        h2 = np.exp(1j*np.pi*t*(n+.5)**2).sum()
        a = np.exp(1j*np.pi*t*n*n)
        h3, h4 = a.sum(), (a*((-1.)**n)).sum()
        theta = (h2**8+h3**8+h4**8)/2
        return theta**6/(h2*h3*h4/2)**16
    count = 0
    for q in (4, 6, 8, 10):
        t = (1+1j)/q
        F0 = f(t)
        close(F0/f(q*1j/2), 1., tol=2e-8)
        phase = np.exp(-4j*np.pi/q)
        total = f(1j/q).real*np.exp(-4*np.pi/q)
        assert total-1 > 49/60
        if q == 4:
            close(phase, -1.)
        K = np.array([[1., -1.], [1., 1.], [2.+1j, 1.-3j]])
        gram = (K*np.array([F0,F0.conjugate()]))@adj(K)/F0.real
        close(gram, adj(gram), tol=2e-8)
        assert np.linalg.eigvalsh(hermitian(gram)).min() > -1e-8
        count += 1
    # Coefficients of theta_E8 through Q^2, measured in the integer and
    # half-integer cosets with an even coordinate sum.
    def counts(letters):
        table = {(0,0): 1}
        for _ in range(8):
            out = {}
            for (sq,p), mult in table.items():
                for n in letters:
                    key = (sq+n*n, (p+n)%4)
                    if key[0] <= 16:
                        out[key] = out.get(key,0)+mult
            table = out
        return np.array([table.get((8*i,0),0) for i in range(3)], dtype=object)
    theta = counts(range(-4,5,2)) + counts(range(-3,4,2))
    assert list(theta) == [1,240,2160]
    coeff = np.array([1,48,48*49//2+48], dtype=object)
    for _ in range(6):
        coeff = np.convolve(theta,coeff)[:3]
    assert list(coeff) == [1,1488,947304]
    print("KLD scalar modular foil, direct phases, first coefficients", count)


if __name__ == "__main__":
    assert not sys.flags.optimize
    periods()
    local_filters()
    print("KLD binary model at q=2,4,8, two folds and wrong orientation", sum(
        edge_model(beta) for beta in (.21, .35)))
    bounds()
    reflected_budget()
    rational()
    modular_foil()
    if "--lean" in sys.argv:
        lean()
    print("KLD checks passed")
