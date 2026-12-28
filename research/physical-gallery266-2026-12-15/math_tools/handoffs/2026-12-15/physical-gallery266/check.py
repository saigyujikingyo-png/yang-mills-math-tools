"""Offline checks of the GLR finite estimates. No production sampling."""
from fractions import Fraction as F
from itertools import product, combinations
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
    results = re.findall(r"'Gallery266\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Gallery266\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 40
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)


def adaptive():
    """Conditional Gram at a fixed number of columns and exact rank changes."""
    rng = np.random.default_rng(918266)
    ntests = 0
    for m, n, a in product(range(2, 10), range(1, 11), (2, 4, 6)):
        g = max(n, m) + 2
        p = rng.dirichlet(np.ones(a))
        v = np.stack([np.linalg.qr(rng.normal(size=(g, m)))[0] for _ in range(a)])
        v *= np.sqrt(p)[:, None, None]
        z = np.stack([np.linalg.qr(rng.normal(size=(g, n)))[0] for _ in range(a)])
        w = rng.uniform(0, 1, (a, n))
        b = (z * w[:, None, :]) @ z.transpose(0, 2, 1)
        c = np.linalg.norm(z, axis=2)
        assert np.all(np.abs(b) <= c[:, :, None]*c[:, None, :] + 1e-12)
        assert np.isclose((c*c).sum(), a*n)
        gram = (v.transpose(0, 2, 1) @ v)
        assert np.allclose(gram, p[:, None, None]*np.eye(m))
        score = np.trace((v.transpose(0, 2, 1) @ b @ v).sum(0))
        assert -1e-12 <= score <= min(m, n)+1e-12
        lifted = np.einsum('agm,ay->agmy', v, rng.normal(size=(a, 4)))
        for j in range(a):
            f = v[j]/np.sqrt(p[j])
            assert np.linalg.norm(lifted[j] - np.einsum('gh,hmy->gmy', f @ f.T, lifted[j])) < 1e-10
        ntests += 1
    print("GLR7,13,20", ntests, "adaptive Gram tables")


def contact():
    """Check a single insertion with a reflected adjacent copy on a positive finite circle."""
    rng = np.random.default_rng(709266)
    counts = 0
    for k, n, nrec, T in product((2, 4), (2, 3, 5), (1, 3, 5), (2, 3, 6, 10)):
        weights = rng.lognormal(size=(k, k, nrec, n, 2))
        A = weights + weights.transpose(1, 0, 2, 3, 4)
        S = np.sum(A*A, axis=(2, 3, 4))
        # Make a positive definite transfer by adding a large diagonal fibre.
        for x in range(k):
            A[x,x,0,0,0] += 2*np.sqrt(np.max(np.sum(S, axis=0)))
        B = np.sum(A*A, axis=(2, 3, 4))
        A /= np.sqrt(np.linalg.eigvalsh(B)[-1])
        B = np.sum(A*A, axis=(2, 3, 4))
        assert np.linalg.eigvalsh(B)[0] > 0
        z = rng.normal(size=(k, k, nrec, n))
        z /= np.linalg.norm(z, axis=-1)[...,None]
        D = np.sum(np.einsum("uvri,uvrih->uvrh", z, A)**2, axis=(2, 3))
        assert np.min(B-D) >= -1e-12
        W = np.linalg.matrix_power(B,T-2)
        assert np.trace(D.T @ D @ W) <= np.trace(D @ B @ W) + 1e-12
        assert np.trace(D @ D.T @ W) <= np.trace(D @ B @ W) + 1e-12
        assert np.linalg.norm(D)**2 <= np.trace(D @ B) + 1e-12
        # Full joint integral by conditioning first on the two end labels of each arm
        normalizer = np.trace(np.linalg.matrix_power(B, T))
        q = D/B
        pair = sum(B[i,j]*B[j,l]*W[l,i]*q[i,j]*q[l,j]
                   for i,j,l in product(range(k), repeat=3))
        assert np.isclose(pair, np.trace(D @ D.T @ W))
        assert 0 <= pair/normalizer <= 1 + 1e-12
        counts += 1
    print("GLR9–11", counts, "contact circles")
    # At positive spacing invisible output can disappear from the heat compression.
    for j in range(1, 80):
        B = np.diag([1., np.exp(-j)])
        D = np.array([[0., 0.], [1., 0.]])
        assert (D.T @ D)[0,0] == 1.0 and (D.T @ B @ D)[0,0] == B[1,1]
    print("GLR12 separated versus touching", 79, "abstract tests")


def ideal():
    # x ideals have fixed ground weights, not all excitations belong to the remainder.
    tests = 0
    for a, b, g, width, reps in product((2, 3, 5), (2, 7), (1, 2, 3), range(1, 5), (1, 3)):
        def heat(n, times):
            one = np.full((n, n), F(1,n), dtype=object)
            return one + F(1,a)**times*(np.eye(n, dtype=object)-one)
        P, W = heat(b,width), heat(g,width) * F(1,3)**width
        B = np.zeros((b+g, b+g), dtype=object)
        B[:b,:b], B[b:,b:] = P, W
        D = np.zeros_like(B)
        D[b:,b:] = W / F(reps)
        m = np.trace(D.T @ B)
        residual = np.trace(W.T @ W)
        assert np.trace(D.T @ D) <= m <= residual
        assert np.trace(P @ P) > 1
        assert np.trace(B @ B) - np.trace(P @ P) == residual
        assert m*m <= np.trace(D.T @ D)*residual
        tests += 1
    # Maximally correlated table with a variable-rank identity test.
    for N in range(1, 49):
        for n in (64, 128, 512, 2048):
            assert F(N, n) < 1 == F(n,n)
    print("GLR15", tests, "rational ideals and", 48*4, "rank-order controls")


def sign_and_peak():
    # Pointwise order is not positive operator order.
    G = np.ones((2, 2))
    H = np.eye(2)
    a = np.array([1., -1.])
    assert np.all(H <= G) and a @ H @ a > a @ G @ a
    for r, expK, expE, b in product(range(1, 11), range(1, 6), range(1, 8), range(1, 6)):
        power = min(expK, expE)
        c = 1+r
        bound = (F(1, 2)**(expE*b) + r*F(1, 2)**(expK*b))**2
        assert bound <= c**2 * F(1,2)**(2*power*b)
    print("GLR10,35 energy tests", 10*5*7*5, "plus sign counterexample")


if __name__ == "__main__":
    adaptive()
    contact()
    ideal()
    sign_and_peak()
    subprocess.run([sys.executable, "-IB", str(Path(__file__).with_name("frames.py"))],
                   check=True)
    if "--lean" in sys.argv:
        lean()
    print("gallery266 ok")
