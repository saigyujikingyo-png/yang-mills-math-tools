"""Finite offline checks for EF1--69. Python 3, NumPy. No Wilson ensembles."""
from pathlib import Path
from itertools import product, combinations
from fractions import Fraction as Fr
import math
import os
import subprocess
import sys

import numpy as np


def lean():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / 'VerifiedCore'
    version = (core / 'lean-toolchain').read_text().strip()
    assert version == 'leanprover/lean4:v4.32.0'
    libraries = sorted((core / '.lake' / 'packages').glob('*/.lake/build/lib/lean'))
    if not libraries:
        raise RuntimeError("Read-only Mathlib cache required for --lean.")
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libraries)))
    proc = subprocess.run(['elan', 'run', version, 'lean', '-j2',
                           '-DwarningAsError=true', str(here / 'Audit.lean')],
                          env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True)
    print(proc.stdout, end='')
    proc.check_returncode()
    assert proc.stdout.count('depends on axioms:') == 28 and 'sorryAx' not in proc.stdout


def close(x, y, tol=2e-11):
    if not np.allclose(x, y, rtol=tol, atol=tol):
        raise AssertionError(float(np.max(np.abs(x-y))))


def times(a, b):
    a, b = np.asarray(a), np.asarray(b)
    t = a[..., :1] * b[..., :1] - (a[..., 1:]*b[..., 1:]).sum(-1, keepdims=True)
    v = a[..., :1]*b[..., 1:]+b[..., :1]*a[..., 1:]+np.cross(a[..., 1:], b[..., 1:])
    return np.concatenate((t, v), -1)


def qexp(x):
    r = np.linalg.norm(x, axis=-1, keepdims=True)
    return np.concatenate((np.cos(r), np.sinc(r/np.pi)*x), -1)


def qlog(x):
    r = np.linalg.norm(x[..., 1:], axis=-1, keepdims=True)
    return x[..., 1:]*np.divide(np.arctan2(r, x[..., :1]), r, where=r != 0, out=np.ones_like(r))


def shift(x, i):
    return x[:i]+(x[i]+1,)+x[i+1:]


def sites(n):
    return list(product(*(range(m+1) for m in n)))


def box(n):
    vertices = sites(n)
    inner = [x for x in vertices if all(0 < u < m for u, m in zip(x, n))]
    idx = dict(zip(inner, range(len(inner))))
    edges = [(x, i) for x in vertices for i in range(4)
             if x[i] < n[i] and (x in idx or shift(x, i) in idx)]
    e2i = dict(zip(edges, range(len(edges))))
    faces = []
    for x in vertices:
        for i, j in combinations(range(4), 2):
            if x[i] >= n[i] or x[j] >= n[j]:
                continue
            fixed = any(x[k] in (0, n[k]) for k in range(4) if k not in (i, j))
            cycle = [(x, i), (shift(x, i), j), (shift(x, j), i), (x, j)]
            assert fixed == all(e not in e2i for e in cycle)
            if not fixed:
                faces.append(cycle)
    G = np.zeros((len(edges), len(inner)))
    D = np.zeros((len(faces), len(edges)))
    for i, (x, k) in enumerate(edges):
        y = shift(x, k)
        if x in idx:
            G[i, idx[x]] = -1
        if y in idx:
            G[i, idx[y]] = 1
    for i, face in enumerate(faces):
        for e, sign in zip(face, (1, 1, -1, -1)):
            if e in e2i:
                D[i, e2i[e]] = sign
    return G, D, edges, faces, idx


def hodge(rng):
    for n in ((2,)*4, (3, 2, 3, 2), (3,)*4, (4,)*4):
        G, D, edges, faces, idx = box(n)
        close(D@G, 0)
        close((D**2).sum(0), 6)
        lap, L = G.T@G, G@G.T+D.T@D
        d, g = G.shape
        assert d == sum(n[i]*math.prod(n[j]-1 for j in range(4) if j != i) for i in range(4))
        assert g == math.prod(m-1 for m in n)
        assert np.linalg.eigvalsh(L).min() > 0
        inv = np.linalg.inv(L)
        assert (np.diag(inv) < 1).all()
        v = rng.normal(size=d)
        vi = dict(zip(edges, v))
        h = sum((vi.get((shift(x, k), i), 0)-vi.get((x, i), 0))**2
                for x in sites(n) for i in range(4) if x[i] < n[i]
                for k in range(4) if x[k]+int(i == k) < n[k])
        close(h, v@L@v)
        E = np.linalg.qr(G, mode='complete')[0][:, g:]
        T = (D@E).T@(D@E)
        ld = lambda A: np.linalg.slogdet(A)[1]
        close(ld(T)+ld(lap), ld(L))
        close(1.5*(ld(lap)-ld(T)), 3*ld(lap)-1.5*ld(L))
        if d > 100:
            continue
        Z = .015*E@rng.normal(size=(d-g, 3))
        close(G.T@Z, 0)
        U = qexp(Z)
        a = [idx.get(x, g) for x, k in edges]
        b = [idx.get(shift(x, k), g) for x, k in edges]
        def gauge(x):
            z = np.vstack((x.reshape((g, 3)), np.zeros(3)))
            return qlog(times(qexp(z[a]), times(U, qexp(-z[b]))))
        step = 1.e-6
        B = np.stack([((gauge(x)-gauge(-x))/(2*step)).ravel()
                      for x in step*np.eye(3*g)], axis=1)
        M = -np.kron(G.T, np.eye(3))@B
        close(M, M.T, 2.e-9)
        assert np.linalg.eigvalsh(M-.5*np.kron(lap, np.eye(3))).min() > 0
        total = np.column_stack((np.kron(E, np.eye(3)), B))
        close(ld(total), ld(M)-1.5*ld(lap), 3.e-9)
    print('EF1–8,15   four relative Hodge boxes, FP determinant and slice volume')


def quaternion(rng):
    n = 87
    z = .03*rng.normal(size=(4, n, 3))
    v = .4*rng.normal(size=z.shape)
    def plaquette(t):
        u = qexp(z*t)
        return times(times(u[0], u[1]), times(u[2], u[3]))
    h = 2.e-4
    d1 = (plaquette(h)-plaquette(-h))/(2*h)
    d2 = (plaquette(h)-2*plaquette(0.)+plaquette(-h))/h**2
    close(d1[:, 1:], z.sum(0), 1.e-9)
    bracket = sum(2*np.cross(z[i], z[j]) for i, j in combinations(range(4), 2))
    close(d2[:, 1:], bracket, 1.e-9)
    close(-d2[:, 0], (z.sum(0)**2).sum(-1), 7.e-8)
    a, b = qexp(.12*v[0]), qexp(.12*v[1])
    x = z[0]
    y = qlog(times(a, times(qexp(x), b*np.array([1., -1., -1., -1.]))))
    pure = lambda v: np.column_stack((np.zeros(n), v))
    norm = lambda x: np.linalg.norm(x, axis=-1)
    rhs = times(a, pure(x))-times(pure(y), b)
    assert (norm(b-a-rhs) < 4*(norm(x)+norm(y))*norm(b-a)).all()
    z = np.stack((v[0], v[1], -v[0], -v[1]))
    close(sum(2*np.cross(z[i], z[j]) for i, j in combinations(range(4), 2)),
          4*np.cross(v[0], v[1]))
    print('EF5,9     noncommuting group products and ordered brackets on 87 faces')


def split():
    def counts(n):
        g = math.prod(x-1 for x in n)
        d = sum(n[i]*math.prod(n[j]-1 for j in range(4) if j != i) for i in range(4))
        return d, g
    for r in range(6, 151):
        n = (r, r+1, r-1, r+3)
        parts = [(x//2, x-x//2) for x in n]
        d, g = counts(n)
        for sub in product(*parts):
            ds, gs = counts(sub)
            d, g = d-ds, g-gs
        A = sum(math.prod(n[k] for k in range(4) if k != i) for i in range(4))
        assert g <= A and 0 <= d-g and abs(d-3*A) < 140*r*r
        retained = 0
        for i in range(4):
            for a, b, c in product(*(parts[k] for k in range(4) if k != i)):
                retained += (a-2)*((b-2)*(c-1)+(b-1)*(c-2))
        assert 0 <= d-g-retained < 180*r*r
        assert abs(g-A) < 65*r*r
    for beta in (1.e6, 1.e12, 1.e30, 1.e150):
        bound = .005*beta**(1/3)
        P = lambda r: r**3*(1+math.log(beta/r**3))
        for r in (5, 19, 64, 101, 4096, int(bound)):
            if 5 <= r <= bound:
                assert r*r*math.log(beta) < 2*P(r)
                if r > 50:
                    assert 4*P((r+1)//2) < .75*P(r)
    print('EF16,22–26 145 non-cubic grids, tangent integration counts and budget')


def reflect(rng):
    for n in range(3, 8):
        v = rng.uniform(.41, .98, n)
        T = np.diag(v)
        A = rng.normal(size=T.shape)
        A *= 2.4/max(abs(np.linalg.eigvals(A)))
        for L, h in ((20, 5), (22, 5), (27, 4), (32, 3)):
            p = 2*(L//(2*h))
            Z = (v**L).sum()
            num = np.trace(A@np.linalg.matrix_power(T, L-h))
            fund = np.trace(np.linalg.matrix_power(A.T@A, p//2)@
                            np.linalg.matrix_power(T, L-p*h))
            assert abs(num/Z)**p < fund/Z
    print('EF28       reflected kernels with and without unused time steps')


def sensor(rng):
    for r in range(1, 1025):
        s = 1 << ((16*r-1).bit_length())
        assert 16*r <= s < 32*r
        t = np.arange(s)
        d = np.minimum(t, s-t)
        assert min(np.maximum(d, np.roll(d, s//2))) >= s/4 > r
    for s in range(20, 250):
        t = np.arange(s)
        hit = np.array([np.isin((t-(k*s)//5) % s, (0, 1, s-1)) for k in range(5)])
        assert hit.sum(0).max() == 1
    B = list(product(range(12), repeat=4))
    widths = (20, 22, 25, 33, 35)
    for a, v in enumerate(widths):
        b = 0 if not a else widths[a-1]
        for x in B:
            dist = [(0, 14, 20, 21, 22, 23, 25, 26, 33, 34, 35, 36)[i] for i in x]
            now = sum(t <= v for t in dist) <= a
            old = sum(t <= b for t in dist) < a if a else False
            if now and not old and a:
                assert sum(t <= b for t in dist) == a
                assert all(t <= b or t > v for t in dist)
    # EF34 tests an interval with an active high wall. A longer overlapping
    # interval has a small minimum but can have a very large maximum.
    for _ in range(1000):
        lo = rng.uniform(.1, .7)
        width = rng.uniform(.002, .03)
        weights = np.array([lo, .05, lo+width, .01])
        fq = rng.uniform(0., 1., (2, 4))
        fq[:, 0] = 1.
        z = (fq*weights).max(1)
        assert abs(z[0]-z[1]) <= width+1.e-13
    assert max(.2, .95)-max(.2, 0.) > .01  # a max over intersecting boxes is unsafe
    for _ in range(100):
        delta = .005
        p = np.array([.11, .16, .23, .5-delta**2, delta**2])
        h = np.array([delta]*4+[rng.uniform(.12, .98)])
        K = np.diag(1-h)+np.outer(h, h*p)/(p@h)
        P = np.outer(np.ones(5), p)
        close(p@K, p)
        close((p[:, None]*K).T, p[:, None]*K)
        A = np.sqrt(p[:, None]/p[None, :])*(K-P)
        assert min(np.linalg.eigvalsh(A)) > -1.e-10
        assert max(np.linalg.eigvalsh(A)) < 1.
        g = rng.normal(size=5)
        H = (p*h)@g/(p@h)
        variance = p@((g-p@g)**2)
        assert p@((g-H)**2) <= 3*variance
        assert p@((h*(H-p@g))**2) <= 4*delta**2*variance
        f = g-H
        k = K@g
        assert p@((k-p@k)**2) <= 2*variance+2*(p@f)**2*(p@((h-p@h)**2))
    print('EF32–45,49 grids, five-round coverage, reversible kernels, seam weights')


def cone(rng):
    states = np.array(list(product((-1., 1.), repeat=6)))
    spins = states[:, :-1]
    energy = (spins*states[:, 1:]).sum(1)
    p = np.exp(.69*energy+.15*spins[:, 0]-.2*states[:, -1])
    p /= p.sum()
    def cond(S):
        ext = np.delete(states, S, axis=1)
        mat = (ext[:, None, :] == ext[None, :, :]).all(-1)*p[None, :]
        return mat/mat.sum(1)[:, None]
    def KL(u, v):
        mask = u > 0
        assert np.all(v[mask] > 0)
        return (p[mask]*u[mask])@np.log(u[mask]/v[mask])
    D = cond([0, 1, 2, 3, 4])
    words = ([0, 2, 4], [1, 3], [0, 3], [1, 4], [2, 4])
    proj = [cond(S) for S in words]
    J = np.eye(len(p))
    for S, P in zip(words, proj):
        J = P@J
        block = np.eye(len(p))
        for i in S:
            block = cond([i])@block
        close(P, block)
    Jstar = J.T*p[None, :]/p[:, None]
    Jp = Jstar@J
    close(Jstar@np.ones(len(p)), 1)
    close(p@J, p)
    assert np.max(abs(Jstar-J)) > .001
    for i in range(100):
        w = rng.uniform(0, 1, len(p))**7
        w[rng.random(len(p)) < .6] = 0.
        if i % 5 == 0:
            w[states[:, -1] < 0.] = 0.
        M, u = D@w, J@w
        ent = KL(w, M)
        acc = 0.
        for S, P in zip(words, proj):
            cost = KL(w, P@w)
            acc += cost
            close(ent, cost+KL(P@w, M))
            assert cost <= sum(KL(w, cond([i])@w) for i in S)+1.e-12
        price = KL(w, u)
        cross = ent-price
        keep = proj[-1]@w
        close(cross, KL(keep, M)-KL(keep, u))
        assert -.000000001 <= ent-max(cross, 0) <= price+1.e-10
        assert price <= acc+1.e-11
        close(D@(w*(Jp@w)), D@(u**2))
        numer = D@((u-M)**2)
        jensen = p@(M*np.log1p(np.divide(numer, M**2, out=np.zeros_like(M), where=M>0)))
        assert ent-KL(w, Jp@w) <= jensen+1.e-11
        h, hp = np.sqrt(w), np.sqrt(u)
        var = p@((h-D@h)**2)
        assert var <= ent+1.e-11
        assert p@((h-hp)**2) <= price+1.e-11
        assert abs(np.sqrt(var)-np.sqrt(p@((hp-D@hp)**2))) <= np.sqrt(price)+1.e-11
        osc8 = sum(p[states[:, -1] == v].sum()*np.ptp(w[states[:, -1] == v]**.125)**8
                   for v in (-1., 1.))
        assert -1.e-12 <= ent-KL(u, M) <= 40*math.sqrt(price*(var+osc8))+1.e-11
    # A rare endpoint requires the logarithmic likelihood weight.
    for k in (9, 15, 24):
        a = 2.**(-k)
        cost = a*math.log(1/a)
        assert cost/(a*(1-a)) > .69*k
    print('EF49–59   exact conditional law on 64 states, 100 labels including zero fibres')

    # EF62–69. Work in sqrt(p) coordinates for true Hilbert adjoints.
    label = rng.permutation(len(p)) % 12
    H = np.eye(12)[label]*rng.uniform(.55, 1., (len(p), 1))
    eye = np.eye(len(p))
    V = p@(((eye-D)@H)**2)
    assert min(V) > 0
    for j in range(12):
        w = H[:, j]**2
        e = KL(w, D@w)
        b = sum(p[states[:, -1] == v].sum()*np.ptp(w[states[:, -1] == v]**.125)**8
                for v in (-1., 1.))
        assert V[j] <= e <= 5*V[j]*(1+math.log1p(b/V[j]))
    hilbert = lambda M: M*np.sqrt(p[:, None]/p[None, :])
    U = ((eye-D)@H)*np.sqrt(p[:, None]/V[None, :])
    gram = U.T@U
    close(np.trace(gram), 12)
    vals = np.linalg.eigvalsh(gram)
    assert vals[-1] <= 2+1.e-10 and np.sum(vals >= .5) >= 4
    Lc = eye-hilbert(sum(proj)/len(proj))
    e = U.T@Lc@U
    assert np.linalg.eigvalsh(2*np.diag(np.diag(e))-e).min() > -1.e-10
    retained = hilbert(proj[0])
    Us = retained@U
    K = retained@(eye-Lc)@retained
    assert np.linalg.eigvalsh(5*e-(U-Us).T@(U-Us)).min() > -1.e-10
    for m in (1, 2, 5, 15):
        cost = Us.T@(eye-np.linalg.matrix_power(K, m))@Us
        assert np.linalg.eigvalsh(12*m*e-cost).min() > -1.e-10
        close(Us.T@np.linalg.matrix_power(K, m)@Us,
              (Us.T@np.linalg.matrix_power(K, m)@Us).T)
    print('EF62–69   centered labels, Gram rank and four true wall return times')


def red():
    for r in (16, 24, 72, 1001):
        m = len(range(2, r-1, 4))**3
        assert m >= r**3/512
    for r in (1, 2, 3, 4, 6):
        p = Fr(2, 3)
        h = sum(Fr(math.comb(4*r, k))*p**k*(1-p)**(4*r-k) for k in range(r))
        assert float(h) < math.exp(-r/2)
    assert Fr(2, 1)**6/Fr(3, 1)**3 == Fr(64, 27)
    for t in (.2, .5, 1., 2.):
        lam = np.array([.1, 1.7])
        p = np.exp(-2*t*lam)*np.array([1., 3.])
        p /= p.sum()
        assert -2*(p@(lam**2)-(p@lam)**2) < 0
    assert 4*math.sin(math.pi/(2**28))**2 < 1.e-12/50
    print('EF60–61   spacing, cap-tail counts, Maxwell ratio, two-mode and beta checks')


if __name__ == '__main__':
    if len(sys.argv) > 1 and sys.argv[1:] != ['--lean']:
        raise SystemExit('usage: python3 -IB check.py [--lean]')
    rng = np.random.default_rng(171)
    hodge(rng)
    quaternion(rng)
    split()
    reflect(rng)
    sensor(rng)
    cone(rng)
    red()
    if '--lean' in sys.argv:
        lean()
    print('PASS finite checks. No Wilson sampling or continuum inference.')
