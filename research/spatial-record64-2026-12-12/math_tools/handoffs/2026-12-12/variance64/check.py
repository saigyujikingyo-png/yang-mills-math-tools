"""Finite verification for variance64. Run with python3 -B check.py and NumPy."""
from __future__ import annotations

import itertools
import math
import os
import re
from pathlib import Path

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np

rng = np.random.default_rng(64165)


def close(x, y, tol=5e-10):
    np.testing.assert_allclose(x, y, atol=tol, rtol=tol)


def le(x, y, tol=2e-9):
    assert x <= y + tol * (1 + abs(y)), (x, y)


def doc_check():
    base = Path(__file__).resolve().parent
    tags = []
    for p in base.glob("*.md"):
        s = p.read_text()
        for l, r in [(r"\(", r"\)"), (r"\[", r"\]"), (r"\begin{split}", r"\end{split}")]:
            assert s.count(l) == s.count(r), (p.name, l, s.count(l), s.count(r))
        tags.extend(int(t) for t in re.findall(r"\\tag\{(\d+)\}", s))
        for href in re.findall(r"\]\(([^() ]+)\)", s):
            if not href.startswith("../") or (base / href).parent.is_dir():
                assert (base / href).is_file(), (p, href)
    assert sorted(tags) == list(range(165, 255)), sorted(tags)


def tv(p, q):
    return np.abs(p - q).sum() / 2


def D(p, q):
    x = p + q
    return np.sum(np.divide((p-q)**2, x, out=np.zeros_like(x), where=x>0)) / 2


def KL(p, q):
    return np.sum(p * np.log(p / q))


def normalized(x):
    return x / x.sum()


def rank_mod_2(rows):
    basis = {}
    for r in rows:
        while r:
            k = r.bit_length()
            if k not in basis:
                basis[k] = r
                break
            r ^= basis[k]
    return len(basis)


def cubical(lengths, selector=None):
    """Integer bit rows of d:C^k -> C^(k+1) over F2 on a subcomplex."""
    d = len(lengths)
    cells = []
    matrices = []
    for k in range(d+1):
        ck = [(x, axes) for axes in itertools.combinations(range(d), k)
              for x in itertools.product(*(range(l) for l in lengths))
              if selector is None or selector(x, axes)]
        if k:
            old = {c: j for j, c in enumerate(cells[-1])}
            rows = []
            for x, axes in ck:
                row = 0
                for axis in axes:
                    subset = tuple(i for i in axes if i != axis)
                    y = list(x)
                    y[axis] = (y[axis] + 1) % lengths[axis]
                    row ^= 1 << old[(x, subset)]
                    row ^= 1 << old[(tuple(y), subset)]
                rows.append(row)
            matrices.append(rows)
        cells.append(ck)
    return cells, matrices


def homology():
    lengths = (5, 3, 3, 3)
    full, ds = cubical(lengths)
    ranks = [rank_mod_2(rows) for rows in ds]
    assert [len(full[i])-ranks[i-1]-ranks[i] for i in (1, 2)] == [4, 6]
    b = 2
    for membranes in (False, True):
        def choose(x, axes):
            if 0 not in axes and x[0] in (0, b):
                return True
            if not membranes or x[0] >= b:
                return False
            return any(all(i in (0, j) for i in axes)
                       and all(x[i] == 0 for i in (1, 2, 3) if i != j)
                       for j in (1, 2, 3))
        cells, maps = cubical(lengths, choose)
        a = rank_mod_2(maps[0])
        h1 = len(cells[1]) - a - rank_mod_2(maps[1])
        assert h1 == (3 if membranes else 6)
        assert len(cells[2]) == 6 * 3**3 + (b*9 if membranes else 0)
        # Stack the three spatial seam cochains with all vertex differences.
        verts = [sum(1 << i for i, r in enumerate(maps[0]) if (r >> j) & 1)
                 for j in range(len(cells[0]))]
        seams = [sum(1 << i for i, (x, dirs) in enumerate(cells[1])
                     if dirs == (k,) and x[k] == lengths[k]-1) for k in (1, 2, 3)]
        assert rank_mod_2(verts+seams)-a == 3
    print("165-174, 176, 212: 4D torus H^1,H^2=(4,6), endpoint H^1=6, three cylinders give 3")


def normalize_quaternion(q):
    return q / np.linalg.norm(q, axis=-1, keepdims=True)


def multiply(q, r):
    a, x = q[..., :1], q[..., 1:]
    b, y = r[..., :1], r[..., 1:]
    return np.concatenate((a*b-(x*y).sum(axis=-1, keepdims=True),
                           a*y + b*x + np.cross(x, y)), axis=-1)


def inv(q):
    return q * np.array([1, -1, -1, -1])


def shift(a, i):
    return np.roll(a, -1, axis=i)


def curl(z):
    return np.stack([z[..., i]+shift(z[..., j], i)-shift(z[..., i], j)-z[..., j]
                     for i, j in itertools.combinations(range(z.shape[-1]), 2)], axis=-1)


def check_su2():
    # Smooth commuting flux representatives, then noncommuting local perturbations,
    # arbitrary local frames, and random central edge signs.
    shape = (3, 4, 3, 4)
    axes = list(itertools.combinations(range(4), 2))
    x = np.indices(shape)
    for flux in itertools.product(range(2), repeat=6):
        a = np.zeros(shape+(4,))
        tau = np.zeros(shape+(6,), dtype=np.int64)
        for j, (i, k) in enumerate(axes):
            fac = np.pi*flux[j]
            a[..., k] += fac*x[i]/(shape[i]*shape[k])
            a[..., i] -= fac*x[k]/shape[k] * (x[i] == shape[i]-1)
            tau[..., j] = flux[j] * (x[i] == shape[i]-1) * (x[k] == shape[k]-1)
        U = np.zeros(a.shape+(4,))
        U[..., 0], U[..., 1] = np.cos(a), np.sin(a)
        noise = rng.normal(scale=0.002, size=U.shape)
        noise[..., 0] += 1
        U = multiply(U, normalize_quaternion(noise))
        frame = normalize_quaternion(rng.normal(size=shape+(4,)))
        for i in range(4):
            U[..., i, :] = multiply(frame, multiply(U[..., i, :], inv(shift(frame, i))))
        sign = rng.integers(2, size=a.shape)
        U *= (1-2*sign[...,None])
        start = (U[..., 0] < 0).astype(int)
        # U already includes random lifts. Recover the energy-minimizing face signs
        # of the smooth field from its quotient alone.
        V = U * (1-2*start[..., None])
        trace = []
        for i, k in axes:
            vi, vk = V[..., i, :], V[..., k, :]
            p = multiply(multiply(vi, shift(vk, i)), inv(multiply(vk, shift(vi, k))))
            trace.append(p[..., 0])
        trace = np.stack(trace, axis=-1)
        assert np.min(abs(trace)) > .9
        label = (trace < 0).astype(int)
        for i, j, k in itertools.combinations(range(4), 3):
            def derivative(k0, i0, j0):
                u = label[..., axes.index((i0, j0))]
                return shift(u, k0)-u
            assert np.all((derivative(i,j,k)-derivative(j,i,k)+derivative(k,i,j)) % 2 == 0)
        for f, (i, j) in enumerate(axes):
            assert np.all(label[..., f].sum(axis=(i,j)) % 2 == flux[f])
        # A seam lift of the chosen topological class must differ by an exact cochain.
        assert np.all((label-tau-curl(sign+start)) % 2 == 0)
        # An ordinary closed center branch is allowed to differ from the minimizer.
        assert np.allclose(1 - trace*(1-2*label), 1-abs(trace))
    print("182, 186-189: 64 noncommuting SU(2) four-dimensional flux representatives")


def check_exchange():
    # Central cochains over Z/2 and Z/3 on a sizeable torus. Two disjoint
    # exact droplets: only the first meets the observed slice.
    shape = (9, 5, 5, 5)
    for n in (2, 3):
        for j in range(12):
            z = rng.integers(n, size=shape+(4,))
            near = np.zeros_like(z)
            far = np.zeros_like(z)
            near[0, 2, 2, 2, 1] = 1
            far[4, 1, 1, 1, 1] = n-1
            gauge = rng.integers(n, size=shape)
            alpha = near + np.stack([shift(gauge, i)-gauge for i in range(4)], axis=-1)
            alpha[..., -1, 3] += rng.integers(n)
            active = curl(near) % n
            first = curl(z) % n
            second = (first + active + curl(far)) % n
            assert np.array_equal(curl(alpha) % n, active)
            first2 = curl((z+alpha) % n) % n
            second2 = (second-active) % n
            assert np.array_equal(first2, np.where(active, second, first))
            assert np.array_equal(second2, np.where(active, first, second))
            assert np.array_equal((z+alpha-alpha) % n, z)
            assert np.array_equal((second2+active) % n, second)
            phi = rng.uniform(-np.pi, np.pi, size=second.shape)
            def cost(f):
                return 1 - np.cos(phi + 2*np.pi*f/n)
            close(cost(first)+cost(second), cost(first2)+cost(second2))
            # Correct the first droplet before comparing the periods of two slices.
            for i in (1, 2, 3):
                u = (alpha-near)[..., i].sum(axis=i) % n
                assert np.unique(u).size == 1
    print("169-174, 213-215: 24 center exchanges, including order-three labels and untouched droplets")


def power(A, n):
    return np.linalg.matrix_power(A, n)


def transfer_data(beta):
    """2+1 Z4 Wilson, space 2x2. Tree gauge fixing leaves five edge coordinates."""
    vertices = list(itertools.product(range(2), repeat=2))
    edges = [(x, i) for x in vertices for i in (0, 1)]
    tree = [((0,0),0), ((0,0),1), ((1,0),1)]
    free = [edges.index(e) for e in edges if e not in tree]
    def move(x, j):
        return tuple((xi+(i == j)) % 2 for i, xi in enumerate(x))
    # Face curls and vertex gradients with one rooted vertex omitted.
    curl3 = np.zeros((4, 8), int)
    grad = np.zeros((8, 4), int)
    for k, (x, i) in enumerate(edges):
        grad[k, vertices.index(x)] = 1
        grad[k, vertices.index(move(x, i))] = -1
    for k, x in enumerate(vertices):
        for y, i, sign in [(x,0,1), (move(x,0),1,1), (move(x,1),0,-1), (x,1,-1)]:
            curl3[k, edges.index((y,i))] += sign
    assert not np.any(curl3 @ grad)
    def base_digits(base):
        digits = np.array(list(itertools.product(range(base), repeat=5)), dtype=int)
        expanded = np.zeros((len(digits), 8), int)
        expanded[:, free] = digits
        return expanded
    phases = np.array([0.0,1.0,2.0,1.0])
    face = np.exp(-beta*phases)
    states = base_digits(4)
    powers = 4**np.arange(4,-1,-1)
    ix = np.zeros((len(states), len(states)), dtype=np.int32)
    for k, idx in enumerate(free):
        x = states[:, idx]
        ix += (((x[None,:]-x[:,None]) % 4)*powers[k]).astype(np.int32)
    us = np.array(list(itertools.product(range(4), repeat=3))) @ grad[:,1:].T
    def electric(deleted=()):
        tmp = np.ones((1024,64))
        for e in range(8):
            if e not in deleted:
                tmp *= face[(states[:,e,None]+us[None,:,e]) % 4]
        return (tmp.sum(axis=1) / 4**8)[ix]
    K = electric()
    group = np.array(list(itertools.product(range(2), repeat=4)), dtype=int)
    binary = 2**np.arange(3,-1,-1)
    qstates = base_digits(2)
    Qlen = len(qstates)
    # All-v transfer on the quotient spatial tree and the four magnetic sign bits.
    qs = np.array(list(itertools.product(range(2), repeat=3))) @ grad[:,1:].T
    vset = np.array(list(itertools.product(range(2), repeat=8)))
    ev = (vset @ curl3.T % 2) @ binary
    vweight = np.zeros((Qlen, Qlen, 16))
    for a in range(Qlen):
        local = qstates - qstates[a]
        for ds in range(16):
            v = vset[ev == ds]
            if not len(v):
                continue
            angles = (qs[:,None,:] + 2*v[None,:,:]).reshape(-1, 8)
            arr = np.ones((Qlen, angles.shape[0]))
            for z in range(8):
                arr *= face[(local[:,z,None]+angles[None,:,z]) % 4]
            vweight[a,:,ds] = arr.sum(axis=1)/2**16
    qid = np.repeat(np.arange(32), 16)
    bid = np.tile(np.arange(16), 32)
    marker = np.prod(face[((qstates[qid] @ curl3.T) + 2*group[bid]) % 4], axis=1)**.5
    T = vweight[qid[:,None],qid[None,:], np.bitwise_xor(bid[:,None],bid[None,:])]
    T = marker[:,None]*T*marker[None,:]
    close(T,T.T)
    charges = []
    # Magnetic twists are added at vertex (1,1), away from the probe at (0,0).
    zero = None
    bulk = None
    for m in (0,1):
        twist = np.array([0,0,0,m])
        pi = (states @ curl3.T + 2*twist) % 4
        mag = np.prod(face[pi],axis=1)**.5
        raw = K * mag[:,None] * mag[None,:]
        if m == 0:
            zero = raw
            bulk = np.max(raw.sum(axis=1))
        # The exact magnetic-center parity equals m. Four lifts per quotient state.
        qbase = (states[:, free] % 2) @ (2**np.arange(4,-1,-1))
        B = ((states//2) @ curl3.T + twist) % 2
        state_ids = qbase*16 + B @ binary
        support, counts = np.unique(state_ids,return_counts=True)
        assert len(support)==256 and np.all(counts==4)
        orbit = np.argsort(state_ids).reshape(256,4)
        # Restrict the true transfer to the flat-center-invariant subspace.
        compressed = raw[np.ix_(orbit[:,0],orbit.ravel())].reshape(256,256,4).sum(axis=2)
        close(compressed*1e4,T[np.ix_(support,support)]*1e4)
        perms = []
        for e in itertools.product(range(2), repeat=2):
            shifts = [2*e[i]*(x[i] == 1) for x,i in edges]
            assert np.all((curl3 @ shifts) % 4 == 0)
            perm = ((states[:,free]+np.array(shifts)[free]) % 4) @ powers
            close(raw[np.ix_(perm,perm)],raw)
            perms.append(perm)
        charges.append((raw,mag,perms))
    return T, zero, charges, face, electric, bulk


def tiny_torus():
    cases = 0
    for beta in (0.6, 1.45):
        T, plain, blocks, weight, electric, bulk = transfer_data(beta)
        T /= bulk
        # Compare moments, including odd periods, at fixed beta and spatial sizes.
        ev = np.linalg.eigvalsh(T)
        assert ev[0] >= -1e-12
        size = len(plain)
        z = weight.mean()
        records = []
        for raw,mag,orders in blocks:
            # Diagonalize only the order-four spatial flat-center translations.
            # This keeps all sectors for the trace products and avoids 1024^3 BLAS calls.
            representatives = np.unique(np.min(orders, axis=0))
            assert len(representatives) == size//4
            ys = np.array([perm[representatives] for perm in orders])
            elts = np.array(list(itertools.product(range(2),repeat=2)))
            characters = 1-2*((elts@elts.T)%2)
            def split(mat):
                bank = mat[representatives[None,:,None],ys[:,None,:]]
                return np.einsum('ke,eij->kij',characters,bank)
            X = split(raw/bulk)
            Y = np.tile(np.eye(size//4), (4,1,1))
            data = {}
            deletes = []
            for j in range(1,6):
                # electric subsets can occupy any time layer
                delset = tuple(sorted(rng.choice(8,size=j%4,replace=False)))
                Z = electric(delset)*mag[:,None]*mag[None,:] / bulk
                Y = Y @ split(Z)
                deletes.extend(delset)
                if j >= 3:
                    F = power(X,j)
                    values = characters @ np.trace(F, axis1=-2, axis2=-1)
                    assert np.all(values > 0)
                    le(values.max(),values[0])
                    deleted = characters @ np.trace(Y, axis1=-2, axis2=-1)
                    le(deleted.max()*z**len(deletes),values[0])
                    data[j] = values
                    cases += 4
            records.append(data)
        # Characters of H=(Z/2)^2. Check the complete positive
        # charge costs in genuine finite-volume Wilson sectors.
        vals = np.array([records[0][j] for j in range(3,6)])
        full_charge_costs(vals @ characters.T/4)
        factors = [np.array([1.,0.,0.,0.]), np.array([5.,1.,1.,1.])/8]
        for j in range(3,6):
            values = np.array([rec[j] for rec in records])
            le(values.max(),values[0,0])
            close(values.sum()/4,(ev**j).sum(),1e-9)
            indices = np.array([i for i in range(512) if (i % 16).bit_count() % 2 == 0])
            el_block = T[np.ix_(indices,indices)]
            close(np.trace(power(el_block,j)),values[0].mean(),1e-10)
            assert el_block.min() > 0
            assert np.max(np.ptp(np.log(el_block).reshape(32,8,32,8),axis=(1,3))) <= 24*beta
            le(values[0,0],4*values[0].mean())
        def curv(traces):
            return math.log(traces[0]*traces[2]/traces[1]**2)
        bare = curv([r[0] for r in records[0].values()])
        for lam, mix in zip([1.,0.5], factors):
            J = curv([sum(row[j]@mix for row in records) for j in (3,4,5)])
            le(bare,2*math.log1p((4/lam)*math.expm1(J/2)))
            le(bare,4*J/lam)
        # Test the exact four-end identity used for the upper side of (229)
        # at r=1, b=4,c=5 and compare with the antipodal spectral angle.
        A = power(T,2)
        B = power(T,3)
        C = np.sqrt(A*B)
        Zt = lambda n: (ev**n).sum()
        H4 = 2-2*np.sum(C*(A@C@A))/math.sqrt(Zt(8)*Zt(10))
        H2 = 2-2*Zt(9)/math.sqrt(Zt(8)*Zt(10))
        assert H2 > 1e-10
        le(H2,H4)
        le(H4,14*math.sinh(0.5*math.log(Zt(4)*Zt(14)/Zt(9)**2)))
    print(f"182-185, 225-230, 242-245: Z4/Z2 on a 2x2 spatial torus, 1024 original, 512 quotient states, {cases} deleted traces")


def positive_kernel(size):
    G = rng.lognormal(mean=-3.5, sigma=.6, size=(size, size))
    G += np.diag(rng.uniform(.75,1.15,size))
    T = G@G.T
    return T/np.linalg.eigvalsh(T)[-1]


def schatten(A, p):
    return np.linalg.norm(np.linalg.svd(A, compute_uv=False), ord=p)


def thermal_moments():
    # Finite center-invariant transfer algebra. Full positive measures have
    # two magnetic tags and four temporal twists. This is not a Wilson simulation.
    elts = np.array(list(itertools.product(range(2), repeat=2)))
    order = np.array([[2*z[0]+z[1] for z in ((elts+e)%2)] for e in elts])
    group = np.array([(3*x[:,None]+np.arange(3)).ravel() for x in order])
    max_interp = 0
    for _ in range(60):
        M0 = positive_kernel(12)
        M0 = sum(M0[np.ix_(j,j)] for j in group)/4
        M0 /= np.linalg.eigvalsh(M0)[-1]
        M1 = M0*rng.uniform(.55,.99)
        T = np.zeros((6,6))
        T[:3,:3] = M0[:3].reshape(3,4,3).sum(axis=1)
        T[3:,3:] = M1[:3].reshape(3,4,3).sum(axis=1)
        R = int(rng.choice([16,20,24,28,32]))
        t = int(rng.integers(1,R//4-1))
        S = R/2-2
        ev,U = np.linalg.eigh(T)
        assert np.min(ev)>0
        Z = lambda s: (ev**s).sum()
        G = lambda s: (U*(ev**s)[None,:]) @ U.T
        marker = rng.uniform(-1,1,(3,3))
        B = T*np.tile(marker,(2,2))
        B0 = M0*np.tile(marker,(4,4))
        X = (T@B-B@T)/2
        X0 = (M0@B0-B0@M0)/2
        le(schatten(B,R)**R,Z(R))
        le(schatten(X,R/2)**(R/2),Z(R))
        close(Z(R),sum(power(F,R)[np.arange(12),p].sum() for F in (M0,M1)
                       for p in group)/4)
        Xev = U.T@X@U
        Bev = U.T@B@U
        cross = (ev[:,None] * ev[None,:])**S
        mid = np.sum(cross*Xev**2)/Z(R)
        close(mid,np.linalg.norm(G(S/2)@X@G(S/2))**2/Z(R))
        aa = (ev[None,:]**(R-2))*Bev**2/Z(R)
        bb = (ev[:,None]**(R-2))*Bev**2/Z(R)
        ex = (R-2)/R
        f = rng.exponential(size=6)
        nu = normalized(ev**R)
        le(np.sum(aa*f[None,:]**ex),(nu@f)**ex)
        le(np.sum(bb*f[:,None]**ex),(nu@f)**ex)
        for s in [R-2, R-.03125, R+1, R/2]:
            h2 = np.sum((np.sqrt(normalized(ev**s))-np.sqrt(nu))**2)
            star = max(1., 2/abs(R-s))**2*h2
            le(mid,star**(S/R))
            Rdiff = np.sqrt(normalized(ev**s)/nu)
            delta = 1 - np.exp(-np.abs(np.subtract.outer(np.log(ev),np.log(ev))))
            assert np.max(delta-max(1.,2/abs(R-s))*np.add.outer(abs(Rdiff-1),abs(Rdiff-1))) < 1e-10
            for v in (t,S*.73,S):
                p = R/(2+v)
                val = schatten(G(v/2)@X@G(v/2),p)/Z(R)**(1/p)
                le(val,mid**(v/(2*S)))
                if v < S:
                    max_interp = max(max_interp,val/mid**(v/(2*S)))
            q = np.trace(X0.T@power(M0,t)@X0@power(M0,R-4-t))/np.trace(power(M0,R))
            count = R//(4+2*t)
            le(q*q,8*(1/count+(1-1/count)*star**(2*t/R)))
            vals = np.linalg.eigvalsh(T[:3,:3])
            el_star = np.sum((np.sqrt(normalized(vals**R))-np.sqrt(normalized(vals**s)))**2)
            el_star *= max(1.,2/abs(R-s))**2
            le(q*q,4*(1/count+(1-1/count)*el_star**(2*t/R)))
            for d in range(1,count):
                start = d*(4+2*t)
                cross = np.trace(X.T@G(t)@X@G(start-4-t)@X.T@G(t)@X@G(R-start-4-t))/Z(R)
                le(abs(cross),star**(2*t/R))
    print(f"200-211: 60 full/twisted transfer families, 240 temperatures, max. interpolation ratio={max_interp:.8f}")


def pressure_tests():
    for _ in range(75):
        T = positive_kernel(int(rng.integers(3,10)))
        r = int(rng.integers(1,5))
        b = 2*r + int(rng.integers(3,9))
        c = b+int(rng.integers(1,4))
        n = b+c
        ev = np.linalg.eigvalsh(T)
        Z = lambda j: np.sum(ev**j)
        K = lambda j: power(T,j)
        J = lambda i,j: math.log(Z(2*i)*Z(2*j)/Z(i+j)**2)
        u = Z(n)/math.sqrt(Z(2*b)*Z(2*c))
        s = K(b)*K(c)/Z(n)
        pairs = []
        for B in (b,c):
            p = K(B)**2/Z(2*B)
            pairs.append(D(p,s))
            l,i,j = B+2*r,B-2*r,n-B-2*r
            p1 = normalized(K(l)*K(i))
            q1 = normalized(K(l)*K(j))
            l2 = np.linalg.norm(np.sqrt(p1)-np.sqrt(q1))**2
            le(D(p,s),D(p1,q1))
            le(D(p1,q1),l2)
            def d(i,j):
                return np.linalg.norm(K(i)/math.sqrt(Z(2*i))-K(j)/math.sqrt(Z(2*j)))
            bound = .5*math.exp((J(l,i)+J(l,j))/4)*d(i,j)*(d(i,j)+d(l,i)+d(l,j))
            le(l2,bound)
            big = J(b-2*r,c+2*r)
            le(bound,1.5*math.exp(big/2)*big)
            single = max(math.log(Z(z-1)*Z(z+1)/Z(z)**2) for z in range(2*b-4*r+1,2*c+4*r))
            le(big,(c-b+4*r)**2*single)
        v = sum(pairs)/2
        le((1-3*v)/(1-v),u)
        # Half-reconnection with two short circles and a four-quarter circle.
        j = K(b)
        p = j**2/Z(2*b)
        M = p[:,:,None,None]*p[None,None,:,:]
        long = np.sqrt(M*M.swapaxes(1,3))
        pur = Z(4*b)/Z(2*b)**2
        close(long.sum(),pur)
        d0 = D(M,long/pur)
        le(1-2*d0/(1-d0),pur)
    print("175-181, 216: 75 positive transfers, 150 extended common arcs, and short-circle purities")


def nullspace_binary(rows, width):
    # Enumerate the code of closed two-cochains via triangular GF(2) reduction.
    piv = {}
    for row in rows:
        while row:
            i = row.bit_length()-1
            if i in piv:
                row ^= piv[i]
            else:
                piv[i] = row
                break
    basis = []
    for i in range(width):
        if i not in piv:
            x = 1 << i
            for col,row in sorted(piv.items()):
                if (x & row).bit_count() % 2:
                    x |= 1 << col
            basis.append(x)
    vals = np.zeros(1,dtype=np.int64)
    for basis_row in basis:
        vals = np.concatenate([vals,vals^basis_row])
    return vals


def prefix_gas():
    # In three dimensions 2^3 sites give exactly 2^17 closed face cochains.
    # Use a radius-one adjacency neighbourhood here, to force a nonzero
    # local conditional error. The checks use direct finite probabilities,
    # not the weak-coupling constants of (187).
    cells, ds = cubical((2,2,2))
    faces = len(cells[2])
    vals = nullspace_binary(ds[2],faces)
    assert len(vals)==2**17
    states = ((vals[:,None] >> np.arange(faces)) & 1).astype(float)
    I = np.array([[bool(row & (1<<i)) for i in range(faces)] for row in ds[2]],dtype=int)
    assert np.all((states @ I.T) % 2 == 0)
    adj = I.T@I > 0
    masks = np.array([sum(1<<int(j) for j in np.flatnonzero(neighbors)) for neighbors in adj])
    # The exact sector is the kernel of all three face periods.
    periods = []
    for pair in itertools.combinations(range(3),2):
        rem = list(set(range(3))-set(pair))[0]
        periods.append([dirs==pair and x[rem]==0 for x,dirs in cells[2]])
    sectors = ((states @ np.array(periods).T) % 2) @ [4,2,1]
    close(np.bincount(sectors.astype(int)),np.full(8,len(states)//8))
    delta = rng.uniform(.4,1.85,size=faces)
    weights = np.exp(-(states @ delta))
    total = weights.sum()
    err = []
    for _ in range(8):
        available = np.arange(len(vals))
        chain = short = bound = 0.
        for i0 in rng.permutation(faces):
            i = int(i0)
            ww = weights[available]
            live = vals[available]
            local = (live & ~masks[i]) == 0
            zero = (live & (1<<i)) == 0
            G = ww[zero].sum()/ww.sum()
            L = ww[zero & local].sum()/ww[local].sum()
            # If local and full configurations disagree at the root,
            # the union has a component reaching the boundary, or the
            # local swap preserves both weights. The conditional drift is
            # bounded by the former event. A crude computable envelope uses
            # the nonempty-support probability at the root.
            le(abs(G-L),1-G*L)
            local_states = live[local]
            global_p = ww/ww.sum()
            local_p = normalized(ww[local])
            rootdiff = ~zero
            # Average exact swap over all joint configurations using the
            # support component of the root. Enumerate for the last few
            # prefixes, when the entire paired space stays small.
            if live.size * local_states.size <= 2500:
                pglobal = dict(zip(map(int,live),global_p))
                plocal = dict(zip(map(int,local_states),local_p))
                bad = 0
                for a, pa in pglobal.items():
                    for b,pb in plocal.items():
                        union = a | b
                        comp = (1<<i) & union
                        while True:
                            edge = comp
                            for bit in range(faces):
                                if comp & (1<<bit):
                                    edge |= int(masks[bit])
                            nxt = edge & union
                            if nxt == comp:
                                break
                            comp = nxt
                        if comp & ~int(masks[i]):
                            bad += pa*pb
                        else:
                            dx = (a^b)&comp
                            close(pa*pb,pglobal[a^dx]*plocal[b^dx])
                le(abs(G-L),bad)
            chain -= math.log(G)
            short -= math.log(L)
            bound += abs(G-L)/min(G,L)
            available = available[zero]
        close(chain,math.log(total))
        le(abs(short-chain),bound)
        err.append(abs(short-chain))
    assert min(err)>1e-5
    # A two-step toy product checks the normalization of inserting the
    # same scalar and volume factor in the discrete pressure curvature.
    f = np.array([math.log(weights[sectors==j].sum()) for j in range(3)])
    close(np.diff(f,n=2),np.diff(f+(3-3*np.arange(44,47))*math.log(2),n=2))
    print(f"186-196: {len(vals)} closed cochains, 8 prefix orders and all local swaps on short prefixes")


def markov_reconstruction():
    m = 7
    patterns = np.array(list(itertools.product(range(2),repeat=m)))
    states = np.array(list(itertools.product(range(4),repeat=m)))
    codes = 2**np.arange(m-1,-1,-1)
    index = (states//2)@codes
    def model():
        # Hidden lift bits couple weakly to the separately observed bits.
        core = rng.uniform(.5,1.,size=(2,2))
        T = np.repeat(np.repeat(core,2,axis=0),2,axis=1)
        T *= np.exp(.07*rng.normal(size=(4,4)))
        z = normalized(np.prod(T[states,np.roll(states,-1,axis=1)],axis=1))
        probs = np.bincount(index,weights=z)
        def marginal(ix):
            q = patterns[:,ix] @ (2**np.arange(len(ix)-1,-1,-1))
            return np.bincount(q,weights=probs)[q],q
        hat = marginal([0,1])[0].copy()
        eps = 0.
        cost = 0.
        triples = []
        for j in range(1,m-1):
            pair,pid = marginal([0,j])
            triple,tid = marginal([0,j,j+1])
            cond = triple/pair
            triples.append((tid,cond))
            hat *= cond
            # Joint law of hidden letters at 0,j and all observations.
            w = ((states[:,0]%2)*2+states[:,j]%2)
            joint = np.bincount(index*4+w,weights=z,minlength=4*len(probs)).reshape(-1,4)
            p_w = np.zeros((4,4))
            np.add.at(p_w,pid,joint)
            p_w /= p_w.sum(axis=1,keepdims=True)
            ci = probs[:,None]*p_w[pid]
            e = tv(joint,ci)
            eps = max(eps,e)
            bound = -e*math.log(e)-(1-e)*math.log1p(-e)+math.log(4)*e
            le(KL(joint,ci),bound)
            cost += bound
        close(hat.sum(),1.)
        le(KL(probs,hat),cost)
        le(tv(probs,hat),2*(m-2)*eps)
        for ids,_ in triples:
            close(np.bincount(ids,weights=hat),np.bincount(ids,weights=probs))
        return probs,hat,triples,marginal([0,1])[0]
    for _ in range(24):
        p,pp,triples,root = model()
        q,qq,others,base = model()
        le(abs(D(p,q)-D(pp,qq)),3*(tv(p,pp)+tv(q,qq)))
        close(KL(pp,qq),np.sum(p*np.log(root/base))
              +sum(np.sum(p*np.log(x/y)) for (_,x),(_,y) in zip(triples,others)))
        # A single uniform relative center tag and a second nonuniform one.
        u = np.full((len(p),8),1/8)
        v = rng.exponential(size=(len(p),8))
        v /= v.sum(axis=1,keepdims=True)
        d0 = D(p[:,None]*u,q[:,None]*v)-D(p,q)
        le(d0,.5*np.sum(q[:,None]*(u-v)**2/u))
        r = (p-q)/(p+q)
        close(d0,np.sum((p+q)[:,None]*(1-r[:,None]**2)**2/4*(u-v)**2/
                      ((1+r[:,None])*u+(1-r[:,None])*v)))
    print("197-199, 217-224: 48 hidden Markov circles, 24 prior pairs and uniform order-eight tags")


def positive_chain_tests():
    """Direct conditional enumeration for (233)-(235), (239)-(241), (245)-(246)."""
    Y, W = 3, 2
    for repeat in range(45):
        m = 3 + repeat % 3
        y = np.array(list(itertools.product(range(Y), repeat=m)))
        w = np.array(list(itertools.product(range(W), repeat=m)))
        x = y[:,None,:]*W+w[None,:,:]
        R = rng.uniform(.3,.7,size=(Y,W))
        R /= R.sum(axis=1,keepdims=True)
        H = -np.sum(R*np.log(R),axis=1)
        prodR = np.prod(R[y[:,None,:],w[None,:,:]],axis=-1)
        close(prodR.sum(axis=1), 1.)
        def build(c, sig):
            logk = np.log(c[:,None,:,None]) + .5*np.log(R[:,:,None,None]*R[None,None,:,:])
            logk += sig*rng.normal(size=(Y,W,Y,W))
            avg = np.einsum('iw,jv,iwjv->ij',R,R,logk) + .5*np.add.outer(H,H)
            return logk.reshape(Y*W,Y*W), avg, np.max(np.ptp(logk,axis=(1,3)))
        logs = np.zeros(x.shape[:2])
        avg = np.zeros(len(y))
        osc = 0.
        for i in range(m):
            logk, a, height = build(rng.uniform(.5,1.5,size=(Y,Y)), .025)
            j = (i+1) % m
            logs += logk[x[:,:,i],x[:,:,j]]
            avg += a[y[:,i],y[:,j]]
            osc = max(osc,height)
        G = np.exp(logs).sum(axis=1)
        P = np.exp(logs)/G[:,None]
        reverse = np.sum(prodR*np.log(prodR/P),axis=1)
        close(np.log(G)-reverse,avg)
        gap = np.log(G.sum())-np.log(np.exp(avg).sum())
        eps = 0.
        for i in range(m):
            j = (i+1) % m
            for single in (True,False):
                ids = w[:,i] if single else W*w[:,i]+w[:,j]
                classes = W if single else W**2
                diff = (P-prodR) @ np.eye(classes)[ids]
                eps = max(eps, .5*normalized(G)@np.abs(diff).sum(axis=1)/(1 if single else 2))
        h2 = -eps*math.log(eps)-(1-eps)*math.log1p(-eps)
        le(0,gap)
        le(gap,normalized(G)@reverse)
        le(normalized(G)@reverse,m*(h2+(math.log(W)+2*osc)*eps))
        # Four directed kernels admit a signed affinity identity even
        # without reversal symmetry. Ensure J>=0 only where used.
        g = rng.uniform(.5,1.0,size=(Y,Y))
        g = g + g.T
        b = np.exp(build(g+2*np.eye(Y),.03)[0])
        c = np.exp(build(g+.2*np.eye(Y),.03)[0])
        raw = [b*b.T,c*c.T,b*c.T,c*b.T]
        u = raw[2].sum()/math.sqrt(raw[0].sum()*raw[1].sum())
        assert u < 1
        def affinity(P,Q):
            return np.sqrt(P*Q).sum()
        laws = list(map(normalized,raw))
        close(affinity(*laws[:2]),u*affinity(*laws[2:]))
        obs = [law.reshape(Y,W,Y,W).sum(axis=(1,3)) for law in laws]
        rho = max(tv(law.reshape(Y,W,Y,W),por[:,None,:,None]*R[:,:,None,None]*R[None,None,:,:])
                  for law,por in zip(laws,obs))
        a0,a1 = affinity(*obs[:2]),affinity(*obs[2:])
        le(abs(a0-u*a1),2*math.sqrt(2*rho))
        le(abs(2*(a1-a0)-2*(1-u)*a1),4*math.sqrt(2*rho))
    print("231-241, 245-246: 45 directed chains, 45 four-layout affinity identities, and conditional reverse KL costs")


def full_charge_costs(Z):
    """Three rows for n-1,n,n+1. First column is the neutral weight."""
    assert Z.shape[0]==3 and Z.min() > -1e-9
    B = Z.shape[1]
    Z = np.maximum(Z,0.)
    assert Z[:,0].min() > 0
    full = np.sum(Z,axis=1)
    N = Z[:,0]
    le(np.max(Z/N[:,None]),1)
    u = full[1]/math.sqrt(full[0]*full[2])
    v = N[1]/math.sqrt(N[0]*N[2])
    R = Z/N[:,None]
    G = .5*(R[0]+R[2])-v*R[1]
    le(0,np.min(G))
    le(1-u,G.sum())
    le(G.sum(),B**2*(1-u))
    data = Z[:,0:1]/full[:,None]
    a,b = math.sqrt(data[0,0]),math.sqrt(data[2,0])
    close(G.sum(),(1-u)/(a*b)+.5*((a-b)/(a*b))**2)
    return G


def charge_tests():
    # Abelian lifts of orders two, three, four and eight. Taking complex
    # characters allows tests of signs and orientations beyond Z/2.
    for j in range(80):
        B = (2,3,4,8)[j%4]
        Y = 3
        n = 4 + j % 5
        chi = np.exp(-2j*np.pi*np.outer(np.arange(B),np.arange(B))/B)
        tags = np.arange(B*Y) % B
        q = np.arange(B*Y) // B
        def kernel():
            c = rng.lognormal(size=(Y,Y,B),sigma=.6)
            mat = c[q[:,None],q[None,:],(tags[None,:]-tags[:,None]) % B]
            by_charge = np.einsum("ijh,ah->aij",c,chi)
            return mat,by_charge
        all_adj = np.eye(B*Y)
        reduced = np.tile(np.eye(Y),(B,1,1))
        for _ in range(n):
            mat,fourier = kernel()
            all_adj = all_adj@mat
            reduced = reduced@fourier
        twisted = np.array([np.sum(all_adj[np.arange(B*Y),B*q+((tags+e)%B)])
                            for e in range(B)])
        close(chi@twisted/(B*twisted[0]),np.trace(reduced,axis1=1,axis2=2)/twisted[0])
        # Synthetic paired sector energies give nonnegative time
        # twists and a nonzero neutral lower fraction. Perturb the twisted
        # integrals one-sidedly to check the volume-independent expenses.
        energies = rng.exponential(size=(B,5))
        energies = energies[0,:]+.2*(energies+energies[(-np.arange(B))%B])
        energies[0] = 0
        # A common large ground multiplicity makes all twists positive.
        charge = np.stack([np.exp(-energies*k).sum(axis=1) for k in (n-1,n,n+1)])
        charge[:,0] += 5*B
        tax = full_charge_costs(charge)
        true = np.real(charge @ chi.conj())
        assert np.min(true) > 0
        e = .0001
        hat = true * (1 - e*rng.uniform(size=true.shape))
        zhat = np.real(hat@chi.T)/B
        rr = zhat/zhat[:,0:1]
        vv = min(1.,zhat[1,0]/math.sqrt(zhat[0,0]*zhat[2,0]))
        gh = np.maximum(0,.5*(rr[0]+rr[2])-vv*rr[1])
        eta = e*B
        le(np.max(abs(tax-gh)),4*eta+eta/(1-eta))
    print("247-254: 80 Fourier transfers, real Wilson charge costs and neutral-normalized perturbations")


def limitations():
    for n in range(3,15):
        r = rng.uniform(.05,.98)
        T = .5*np.array([[1+r,1-r],[1-r,1+r]])
        X = np.array([[0.,1.],[1.,0.]])
        for j in (n-1,n,n+1):
            close(np.trace(power(T,j)),1+r**j)
            close(np.trace(X@power(T,j)),1-r**j)
        costs = full_charge_costs(np.array([[1.,r**j] for j in (n-1,n,n+1)]))
        close(costs[1],r**(n-1)*(1-r)**2/2)
        R = normalized(rng.uniform(.2,.8,4))
        f = rng.uniform(-.75,.75,4)
        k = np.sqrt(np.outer(R,R))*np.exp(np.subtract.outer(f,f))
        close(np.trace(power(k,n)),1.)
        close(R@np.log(k)@R-R@np.log(R),0.)
        assert np.sqrt(R)@k@np.sqrt(R)>1
    print("Audit: 12 hidden-letter and 12 charge counterexamples")


def main():
    doc_check()
    homology()
    check_su2()
    check_exchange()
    tiny_torus()
    thermal_moments()
    pressure_tests()
    prefix_gas()
    markov_reconstruction()
    positive_chain_tests()
    charge_tests()
    limitations()
    print("variance64 checks passed")


if __name__ == "__main__":
    main()

