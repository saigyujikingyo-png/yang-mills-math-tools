"""Offline checks of the SEC finite estimates. No production sampling."""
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
    results = re.findall(r"'Sectors238\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Sectors238\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 32
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)





errors = []
def close(x, y, tol=3e-10):
    loss = np.max(np.abs(np.asarray(x) - np.asarray(y)))
    errors.append(loss)
    assert loss <= tol, (loss, x, y)


def rankone(x):
    return x[:, None] * x[None, :]


def hs(a):
    return np.sum(a * a)


def random_orth(rng, d):
    return np.linalg.qr(rng.normal(size=(d, d)))[0]


def sym(A):
    return (A + A.T) / 2


def apply(A, f):
    w, v = np.linalg.eigh(sym(A))
    return (v * f(w)) @ v.T


def heated(H, t):
    return apply(H, lambda w: np.exp(-t * w))


def chain():
    # Hidden finite-time Markov state i and conditionally iid, freshly sampled
    # microscopic coordinates y.  Exact compressed mean, distinct-time trace
    # and the collision correction are all computed in different bases.
    cases = different = 0
    rng = np.random.default_rng(2381)
    for sizes in product(range(2, 6), range(2, 5)):
        d, r = sizes
        for rep in range(10):
            g = rng.uniform(.02, .2, size=(d, d))
            h = np.diag(sym(g).sum(axis=1)) - sym(g) + np.diag(rng.random(d))
            q = rng.uniform(.1, 1, size=(d, r))
            q /= q.sum(axis=1, keepdims=True)
            U = np.vstack([np.outer(np.sqrt(q[i]), np.eye(d)[i])
                           for i in range(d)])
            close(U.T @ U, np.eye(d))
            a = rng.uniform(-1, 1, size=d*r)
            a1 = U.T @ (a[:, None] * U)
            a2 = U.T @ ((a*a)[:, None] * U)
            z = np.trace(heated(h, 4.))
            different += int(np.trace(a2 - a1 @ a1) > 1.e-8)
            for n in (1, 2, 5, 8):
                stride = .5 / n
                E2 = 0.
                reduced = 0.
                for i in range(n):
                    for j in range(n):
                        t = abs(i-j)*stride
                        L = U @ heated(h, 4.-t) @ U.T
                        S = U @ heated(h, t) @ U.T if t else np.eye(d*r)
                        E2 += np.trace((S * a) @ (L * a))
                        ins = (a1 @ heated(h, t) @ a1 if t else a2)
                        reduced += np.trace(ins @ heated(h, 4.-t))
                close(E2/n**2/z, reduced/n**2/z)
                zeno = np.trace((a2/n + (1.-1./n)*(a1 @ a1)) @ heated(h, 4.))/z
                assert abs(zeno-np.trace(a1 @ a1 @ heated(h, 4.))/z) <= 1/n
                cases += 1
    assert different == 120
    print("SEC7-8 finite rows", cases, "nonmultiplicative", different)


def palindromes():
    rng = np.random.default_rng(2382)
    cases = 0
    for d in range(4, 12):
        for r in range(1, d-1):
            for _ in range(4):
                Q = random_orth(rng, d)
                P = Q[:, :r] @ Q[:, :r].T
                arms = Q[:, r:]
                w = rng.uniform(.2, .8)
                v1 = arms[:, 0]
                v2 = w * v1 + np.sqrt(1-w*w) * arms[:, 1]
                E = P + rankone(v1)
                F = P + rankone(v2)
                assert hs(E@F-F@E) > .01
                prod = (F@E).T @ (F@E)
                for h in (1, 3, 9, 37):
                    close(np.linalg.matrix_power(prod, h), P+w**(2*h)*rankone(v1))
                    cases += 1
    print("SEC10-11 noncommuting palindromes", cases)


def zeno():
    rng = np.random.default_rng(2383)
    cases = lost = gaps = 0
    for d in range(3, 14):
        for r in range(1, d):
            for _ in range(3):
                V = random_orth(rng, d)
                H = np.diag(np.sort(rng.random(d)))
                G = heated(H, 2.)
                D = np.zeros_like(G)
                K = hs(G)
                mass = 0.
                residual = 0.
                for U in (V[:, :r], V[:, r:]):
                    b, w = np.linalg.eigh(U.T @ H @ U)
                    Y = U @ w
                    D += (Y * np.exp(-2*b)) @ Y.T
                    eig = np.exp(-4*b)
                    mass += np.sum(eig)
                    residual += np.sum(((G@Y)*np.exp(2*b)-Y)**2*eig)
                    last = np.zeros(len(b))
                    for n in (1, 2, 4, 9, 21, 183, 1031):
                        step = U.T @ heated(H, 4./n) @ U
                        a = (1-np.linalg.eigvalsh(step)[::-1])*n/4
                        assert np.all(a+5.e-12 >= last) and np.all(a <= b+5.e-12)
                        assert np.all((1-4*a/n)**n + 5.e-11 >= eig)
                        if n == 9:
                            gaps += int(np.sum((1-4*a/n)**n-eig) > 1.e-7)
                        if n < 30:
                            close(np.trace(np.linalg.matrix_power(step, n)),
                                  np.sum((1-4*a/n)**n))
                        last = a
                        cases += 1
                assert mass <= K + 1.e-12
                close(hs(G-D), residual)
                assert residual <= K-mass+1.e-12
                A = (V * np.r_[np.ones(r), -np.ones(d-r)]) @ V.T
                close(hs(D@A-A@D), 0.)
                assert hs(G@A-A@G) <= 4*(K-mass)+1.e-12
                lost += int(mass < K - 1.e-8)
    print("SEC12-19 compressed spectrum", cases, "trace loss", lost, "strict", gaps)


def parity():
    # A finite classical secret. All x-proper words see the same open law
    # in every parity class. The two real roots are coherent states.
    cases = 0
    for d in (2, 3, 4):
        for n in range(2, 6):
            states = np.array(list(product(range(d), repeat=n)))
            labels = states.sum(axis=1) % d
            U = np.eye(d)[labels] / d**((n-1)/2)
            close(U.T@U, np.eye(d))
            count = len(states)
            for mask in range((1 << n)-1):
                idx = [j for j in range(n) if mask & (1 << j)]
                words, inv = np.unique(states[:, idx], axis=0, return_inverse=True)
                inv = inv.ravel()
                joint = np.bincount(inv*d+labels, minlength=len(words)*d)
                assert np.all(joint == count//(len(words)*d))
                test = np.cos(1.21*np.arange(len(words)))[inv]
                close(U.T @ (test[:, None]*U), np.eye(d)*np.mean(test))
                cases += 1
            full = np.cos(np.pi*2/d*labels)
            assert np.linalg.norm(U.T @ (full[:, None]*U)) > .9
    # Equal diagonal entries alone miss the off-diagonal transition.
    V = np.array([[1.,1.],[1.,-1.]])/np.sqrt(2.)
    A = V.T @ np.diag([1.,-1.]) @ V
    close(np.diag(A), 0.)
    close(A@A, np.eye(2))
    print("SEC24-30 uniform missing-site laws", cases)


def pruning():
    rng = np.random.default_rng(2384)
    trials = checked = 0
    for n in range(4, 19):
        for delta in (.002, .0001, 1.e-5):
            for k in range(6):
                # Select exponentially small leakage by rotating across
                # a fixed-energy cut, then compress the actual residual.
                eps = np.sqrt(delta)
                e = np.r_[.1 + .5*delta*rng.random(n), np.ones(n)]
                base = np.eye(2*n, n)
                base[n:] = rng.normal(size=(n,n))*delta/(4*np.sqrt(n))
                u = np.linalg.qr(base)[0]
                H = np.diag(e)
                resid = (np.exp(.2-2*e)-1)[:,None]*u
                w, v = np.linalg.eigh(resid.T@resid)
                keep = w <= 2*w.mean()
                assert keep.sum() >= n/2 and w[keep].max() <= 18*delta**2
                B = u @ v[:, keep]
                proj = (abs(e-.1) <= eps)
                V = np.linalg.qr(B*proj[:,None])[0]
                sine = np.linalg.norm(V - u@(u.T@V), 2)
                assert sine <= 6*delta/eps
                P = u@u.T
                avg = np.zeros((V.shape[1],)*2)
                for j in range(5):
                    M = (np.eye(2*n)-P) @ np.diag(rng.uniform(-1,1,2*n)) @ (np.eye(2*n)-P)
                    avg += (M@V).T@(M@V)/5
                    checked += 1
                assert np.linalg.eigvalsh(avg)[-1] <= 36*(delta/eps)**2
                trials += 1
    print("SEC20-31 bin and singular pruning", trials, "tests", checked)


def scalars():
    count = 0
    for n in range(1, 71):
        for j in range(n+1):
            p = F(j,n)
            for m in range(1,32):
                x = 1-p/m
                assert 0 <= x**m <= 1/(1+p)
                assert m*(1-x) == p
                assert (1-x**m) <= p
                count += 1
    print("SEC14 rational checks", count)


if __name__ == "__main__":
    assert sys.argv[1:] in ([], ["--lean"])
    chain()
    palindromes()
    zeno()
    parity()
    pruning()
    scalars()
    print("SEC residual %.3g" % max(errors))
    if "--lean" in sys.argv[1:]:
        lean()
