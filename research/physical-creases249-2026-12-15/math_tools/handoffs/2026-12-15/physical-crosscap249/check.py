"""Offline checks of the XCP finite estimates. No production sampling."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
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
    results = re.findall(r"'Crosscap249\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Crosscap249\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 40
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)


def mp(a, n):
    return np.linalg.matrix_power(a, n)


def compatible_gauges():
    """A point gauge with values diag(i,-i)^a represented by a mod 4."""
    ncases = 0
    for n in range(2, 26):
        for c in range(n):
            r = lambda i: (c-i) % n
            fixed = {i for i in range(n) if r(i) == i}
            seams = list(range(n)) if fixed else [next(
                j for j in range(n) if r(j+1) == j)]
            for j in seams:
                d = [int(i == j) ^ int(i == r(j+1)) for i in range(n)]
                a = [0]
                for bit in d:
                    a.append(a[-1] ^ bit)
                assert a[0] == a[-1]
                assert all(a[r(i)] == a[i] for i in range(n))
                assert all((a[i]+a[r(i)]-2*a[i]) % 4 == 0 for i in range(n))
                assert all((a[i]+a[r(i)]-a[i+1]-a[r(i+1)]+2*d[i]) % 4 == 0
                           for i in range(n))
                ncases += 1
    return ncases


def cyclic_gauge():
    """Exact two-dimensional abelian plaquette model on counting coordinates."""
    count = odd = mixed = 0
    for n in range(4, 15, 2):
        idx = np.arange(n)
        eye = np.eye(n, dtype=object)
        # This is a strictly positive convolution matrix with positive roots.
        K = 5*eye + 1 + np.roll(eye, 1, axis=0) + np.roll(eye, -1, axis=0)
        X = eye[(idx + n//2) % n]
        for sign in (1, -1):  # transverse automorphism h(a)=sign*a
            R = eye[(-sign*idx) % n]
            b = np.bincount(((1+sign)*idx) % n, minlength=n).astype(object)
            for T in range(1, 6):
                H = mp(K, 2*T)
                vals = [[], [], []]
                for m in range(2, 10):
                    S = mp(mp(K, 2*m), T)
                    D = int(np.trace(R @ S))
                    E = int(np.trace(X @ R @ S))
                    assert n*D == b @ mp(H, m) @ b
                    assert n*E == b @ X @ mp(H, m) @ b
                    assert D >= E > 0
                    vals[0].append(D)
                    vals[1].append(D-E)
                    vals[2].append(D+E)
                    for eps in (1, -1):
                        v = H @ (b + eps * X @ b)
                        assert 2*n*(D + eps*E) == v @ mp(H, m-2) @ v
                    if m >= 3:
                        f = b * np.array([x % 3 - 1 for x in range(n)], dtype=object)
                        g = b-X @ b
                        lhs = (f @ mp(H, m) @ g)**2
                        rhs = 2*(f @ mp(H, m+1) @ f)*(b @ mp(H, m-1) @ g)
                        assert 0 <= lhs <= rhs
                        assert f @ mp(H, m+1) @ f <= b @ mp(H, m+1) @ b
                        mixed += 1
                    count += 1
                    odd += int(D > E)
                for seq in vals:
                    assert all(b1*b1 <= a*c for a, b1, c in zip(seq, seq[1:], seq[2:]))
    assert 0 < odd < count
    return count, odd, mixed


def poplut(n):
    return np.array([x.bit_count() for x in range(1 << n)], dtype=np.int64)


def xspin(m, twist):
    """Compute the exact x-sewn partition as a 36x36 pair histogram.
    T=2 sites, 2m time slices. Equal spins have weight 4, others 1."""
    n = 2*m
    cols = np.arange(1 << n, dtype=np.int64)
    mask = (1 << n)-1
    bits = ((cols[:, None] >> np.arange(n)) & 1)
    same = n-poplut(n)[cols ^ (((cols << 1) & mask) | (cols >> (n-1)))]
    where = np.arange(n)
    if twist == 2:
        ix = (where+m) % n  # half-turn seam
        other = bits[:, ix]
    else:
        other = bits[:, -where % n] ^ twist  # R or a global flip times R
    seam = other @ (1 << where)
    t = n-poplut(n)[cols[:, None] ^ cols[None, :]]
    z = same[:, None]+same[None, :]+t+t[seam, :]
    def feature(j):
        return 3*bits[:, j] + bits[:, (j-1) % n] + bits[:, (j+1) % n]
    code = feature(0)*6+feature(m)
    key = (code[:, None]*36 + code[None, :])*(4*n+1)+z
    hist = np.bincount(key.ravel(), minlength=36**2*(4*n+1)).reshape(36, 36, -1)
    # Python integers throughout the weighted summation, including n=10.
    return hist.astype(object) @ np.array([4**j for j in range(4*n+1)], dtype=object)


def tspin():
    """Independently assemble the 4-site ordinary time transfer and boundary data."""
    states = list(product((0, 1), repeat=4))
    def d(x):
        return 2**sum(a == b for a, b in zip(x, x[1:]+x[:1]))
    H = np.array([[d(x)*d(y)*4**sum(a == b for a, b in zip(x, y))
                   for y in states] for x in states], dtype=object)
    shift = [states.index(x[2:]+x[:2]) for x in states]
    def endpoint(phi, flip):
        v = np.zeros((4, 16), dtype=object)
        for i, x in enumerate(states):
            if any(x[j+2] != (x[j] ^ flip) for j in (0, 1)):
                continue
            for m1, y in enumerate(states):
                f, g = [phi[3*x[j]+y[j]+(y[j+2] ^ flip)] for j in (0, 1)]
                v[:, m1] += H[i, m1] * np.array([1, f, g, f*g], dtype=object)
        return v
    def shear(phi):
        # A joint insertion across the two copies. The time cut lies in a gap.
        Z = np.zeros((16, 16), dtype=object)
        for i, x in enumerate(states):
            for j, y in enumerate(states):
                for k, z in enumerate(states):
                    p = [phi[3*x[l]+y[l]+z[(l+2) % 4]] for l in range(4)]
                    Z[j, k] += H[i, j]*H[k, shift[i]]*(2+p[0]*p[2])*(2+p[1]*p[3])
        return Z
    return H, endpoint, shear


def spins():
    n = cv = 0
    H, endpoint, shear = tspin()
    ts = {m: mp(H, m-2) for m in range(2, 6)}
    xs = {(m, h): xspin(m, h) for m, h in product(ts, range(3))}
    # phi is symmetric in the two neighbours. Reversal in t thus fixes it.
    menu = list(product((-1, 0, 1), repeat=6))[::23] + [(1,)*6, (0,)*6]
    for phi in menu:
        test = np.array([2+a*b for a in phi for b in phi], dtype=object)
        for h in range(3):
            zs = []
            if h == 2:
                P = shear(phi)
            else:
                v = endpoint(phi, h)
            for m, C in ts.items():
                full = test @ xs[m, h] @ test
                if h == 2:
                    folded = np.sum(P*C)
                else:
                    folded = sum(w*(u @ C @ u) for w, u in zip([4, 2, 2, 1], v))
                assert isinstance(full, int) and full == folded and full > 0
                zs.append(full)
                n += 1
            if h != 2:
                for a, b, c in zip(zs, zs[1:], zs[2:]):
                    assert b*b <= a*c
                    cv += 1
    return n, cv


def admissibility():
    count = 0
    for gap in (F(1, 3), F(1, 2), F(3, 4)):
        for b, g in ((F(15, 16), F(1, 16)), (F(1), F(1, 6)), (F(1, 2), F(1, 20))):
            small = gap*g/4
            a = lambda u: 1+(b-g)*u
            z = lambda u: 1+(b-5*g)*u
            for j in range(9):
                u = small*(1+F(j, 8))
                assert a(u)*z(small) >= z(u)*a(small) > 1
                for k in range(81):
                    y = F(k, 80)
                    assert -(gap-u)*y*y+2*u*y <= g*u
                    count += 1
    return count


def selected():
    """Unequal inner response in the selected pair and the fixed block.
    All comparisons below use rational entries or squared discriminants."""
    q = lambda x: np.array(x, dtype=object)
    B = q([[F(3, 4), F(1, 4)], [F(1, 4), F(3, 4)]])
    V = B.copy()
    V[1, 1] -= F(1, 8)
    assert np.sum(V)/2 == F(15, 16)
    count = 0
    for j in range(1, 17):
        u = F(j, 1024)
        A, Z = B+u*V, (1+u/2)*B
        tr = np.trace(A)
        discr = (A[0, 0]-A[1, 1])**2 + 4*A[0, 1]**2
        assert tr > 0 and tr*tr > discr
        assert (2*(1+F(15, 16)*u)-tr)**2 <= discr
        assert tr > 2*(1+u/2) or discr > (2*(1+u/2)-tr)**2
        # A's lower root is below 1+u/2 by its min diagonal.
        assert A[1, 1] < 1+u/2
        K = np.zeros((6, 6), dtype=object)
        K[:2, :2] = K[2:4, 2:4] = A
        K[4:, 4:] = Z
        R = np.eye(6, dtype=object)[[2, 3, 0, 1, 4, 5]]
        for m in range(1, 14):
            assert np.trace(R @ mp(K, m)) == np.trace(mp(Z, m))
            assert np.trace(mp(K, m)) == 2*np.trace(mp(A, m))+np.trace(mp(Z, m))
            count += 1
    return count


def paired_ideal():
    """One pair of exchanged blocks, one internally acted upon, one fixed."""
    rng = np.random.default_rng(249041)
    eye = np.eye(9, dtype=object)
    R = eye[[2, 3, 0, 1, 4, 5, 6, 7, 8]].copy()
    R[5, 5] = R[6, 6] = -1
    J = eye[[0, 1, 2, 3, 5, 4, 7, 6, 8]].copy()
    J[2, 2] = J[3, 3] = -1
    M = eye.copy()
    M[-1, -1] = 0
    assert np.array_equal((J @ R + R @ J) @ M, 0*M)
    assert np.array_equal(J.T @ J, eye)
    n = 0
    for _ in range(128):
        Z = np.zeros_like(eye)
        Z[:2, :2], Z[2:4, 2:4], v = rng.integers(-4, 5, size=(3, 2, 2)).astype(object)
        Z[4:8, 4:8] = np.kron(v, np.eye(2, dtype=object))
        Z[-1, -1] = 3
        assert np.array_equal(J @ Z, Z @ J)
        assert np.trace(R @ M @ Z) == 0 and np.trace(R @ Z) == 3
        n += 1
    return n


def dual_word_counts(alphabet, width):
    """Exact energy multiplicities from adjoining one tensor factor at a time."""
    tab = {0: 1}
    for _ in range(width):
        nxt = {}
        for e, n in tab.items():
            for x in alphabet:
                nxt[e+x] = nxt.get(e+x, 0)+n
        tab = nxt
    return tab


def spectra():
    tests = 0
    for r, j, T in product((3, 4), (None, 3, 8, 11), range(1, 8)):
        letters = [0]+[2]*4+([] if j is None else [j])
        levels = [letters] + [[1]*4]*(r-1)
        tables = [dual_word_counts(w, T) for w in levels]
        doubled = [dual_word_counts(w, 2*T) for w in levels]
        signs = [1]*3 if r == 3 else [1, 1, -1, -1]
        f = r-2
        eye = np.eye(r, dtype=object)
        R = eye[(-np.arange(r)) % r]
        C = eye if r == 3 else eye[(np.arange(r)+2) % 4]
        for v in (F(1, 8), F(1, 3), F(1, 2), F(3, 4), F(7, 8)):
            a = 1+4*v*v + (0 if j is None else v**j)
            b = 4*v
            P = F(1, r)*np.ones((r, r), dtype=object)
            S = a*P+b*(eye-P)
            assert np.min(S) >= 0
            assert (np.min(S) == 0) == (v == F(1, 2) and j is None)
            K = mp(S, T)
            word = [sum(mult*v**e for e, mult in tab.items()) for tab in tables]
            # A half-time transition on a matched double word has energy 2E at s/2.
            # Verify all matched pairs fit inside the full 2T tensor spectrum.
            for tab, full in zip(tables, doubled):
                assert all(full[2*e] >= mult for e, mult in tab.items())
            assert np.trace(K) == sum(word)
            assert np.trace(C @ K) == sum(x*w for x, w in zip(signs, word))
            assert np.trace(R @ K) == sum(word[:f])
            assert np.trace(C @ R @ K) == sum(x*w for x, w in zip(signs[:f], word[:f]))
            if T <= 2:
                # Direct enumeration of the x half-shift on each double word.
                shear = cross = center = 0
                for block, alphabet in enumerate(levels):
                    for w in product(range(len(alphabet)), repeat=2*T):
                        if w[:T] == w[T:]:
                            mass = v**sum(alphabet[k] for k in w[:T])
                            shear += mass
                            if block < f:
                                cross += mass
                                center += signs[block]*mass
                assert shear == np.trace(K)
                assert cross == np.trace(R @ K)
                assert center == np.trace(C @ R @ K)
            if r == 4:
                for sig in (1, -1):
                    proj = F(1, 4)*(eye-C) @ (eye+sig*R)
                    assert np.trace(proj) == 1
                    assert np.array_equal(S @ proj, b*proj)
            tests += 1
    return tests


if __name__ == "__main__":
    print("exact involutive gauges", compatible_gauges())
    print("cyclic gauge folds, nonzero odd folds, unequal arms", cyclic_gauge())
    print("weighted spins including shear, log convex inequalities", spins())
    print("threshold checks", admissibility())
    print("selection checks", selected())
    print("ideal checks", paired_ideal())
    print("three/four-column dual tables", spectra())
    if "--lean" in sys.argv:
        lean()

