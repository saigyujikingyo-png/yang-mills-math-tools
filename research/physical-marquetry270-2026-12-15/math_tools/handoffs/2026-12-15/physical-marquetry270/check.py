"""Offline checks of the MQR finite estimates. No production sampling."""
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
    results = re.findall(r"'Marquetry270\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Marquetry270\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 40
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)


def kernel_tests():
    """Sub-Markov test kernels with noncommuting widths."""
    from functools import lru_cache
    rng = np.random.default_rng(270)
    errs, violations = [], []
    n_split, n_tel, n_pair, n_norm, n_weight = 0, 0, 0, 0, 0
    comms, last = [], []

    def le(x, y):
        violations.append(float(np.max(x-y)))
        assert violations[-1] < 2e-10

    def same(x, y):
        errs.append(float(np.max(np.abs(x-y))))
        assert errs[-1] < 2e-10

    for dim, idx in product((2, 3, 4, 7), range(6)):
        W = rng.uniform(.003, 1.0, size=(dim, dim))
        W = (W+W.T)/(2*dim)
        A = W - np.diag(W.sum(1))
        R = np.diag(rng.uniform(.03, .57, size=dim))
        Z = np.diag(rng.uniform(.02, 1.4, size=dim))
        eye = np.eye(dim)
        xi = np.ones(dim)/math.sqrt(dim)
        proj = np.outer(xi, xi)

        @lru_cache(maxsize=None)
        def step(t, mode="D"):
            Q = A.copy()
            if mode != "B":
                Q -= R
            if mode == "D":
                Q -= (t/(1+t))*Z
            vals, U = np.linalg.eigh(t*Q)
            return (U*np.exp(vals))@U.T

        def B(t):
            return step(t, "B")

        def G(t):
            return step(t, "G")

        def D(t):
            return step(t)

        comms.append(np.linalg.norm(D(.2)@D(.7)-D(.7)@D(.2)))
        for a, b, g in product((.03, .37, .85), (.01, .4), (.2, .57)):
            le(D(a+b), D(a)@D(b))
            le(D(a)@D(b), G(a+b))
            le(G(a+b), B(a+b))
            le(D(a+g+b), D(a)@B(g)@D(b))
            same(G(a+b), G(a)@G(b))
            n_pair += 1
        for a in (.21, .74):
            for v in (rng.normal(size=dim), rng.normal(size=dim)+1j*rng.normal(size=dim)):
                le((v.conj()@(eye-B(a))@v).real, 2*(v.conj()@(eye-G(a))@v).real)
                le(np.abs(v)@(eye-B(a))@np.abs(v), np.abs(v)@(eye-G(a))@np.abs(v))
                n_norm += 1
        b, g = 1.32, .71
        for m in (4, 8, 15, 41, 119):
            seg = rng.uniform(.4, 1.5, size=m)
            target = b*(1+(-1)**m/m)
            seg *= target/seg.sum()
            Y = eye
            for width in seg:
                Y = Y@D(width)
            le(D(target), Y)
            le(Y, G(target))
            error = np.linalg.norm(Y-G(target), ord=2)
            le(error, np.max(Z)*np.sum(seg**2))
            le(np.linalg.norm(Y-G(b), ord=2), np.max(Z)*np.sum(seg**2) +
               np.linalg.norm(A-R, ord=2)*abs(target-b))
            if m == 119:
                last.append(error)
            n_split += 1

        # Compare the ordered sum of seam terms with its trace estimate.
        S = np.zeros_like(eye)
        cap = np.zeros_like(eye)
        for level in range(7):
            m = 1 << level
            h = b/m
            more = D(h/2)@D(h/2)
            coarse = D(h)
            diff = more-coarse
            le(0, diff)
            old = eye
            pre = [eye]
            for _ in range(m):
                pre.append(pre[-1]@coarse)
            for k in range(m):
                at = old@diff@pre[m-1-k]
                le(0, at)
                le(at, B(k*h)@diff@B((m-1-k)*h))
                S += at
                old = old@more
                n_tel += 1
            same(S, old-D(b))
            le(S, G(b)-D(b))
            cap += m*diff@B(b+g-h)
            for F4 in (eye, proj):
                le(np.trace(F4@S@B(g)), np.trace(F4@cap))
                n_weight += 1
        c0 = xi@D(b)@xi
        for h in (b/4, b/9, b/17, b/64):
            N = math.floor(b/(2*h))
            L = B(h/2)@D(h)@B(h/2)
            v = np.zeros_like(xi)
            y = xi.copy()
            for _ in range(N):
                v += y/N
                y = L@y
                le(c0, xi@y)
            u = B(h/2)@v
            le(c0, xi@u)
            le(v@(eye-B(2*h))@v, v@(eye-L)@v)
            same(v@(eye-L)@v, v@(xi-y)/N)
            le(u@(-A)@u, 1/(h*N))
            le(xi@u-(1-c0)/N, xi@D(h)@u)
    assert min(comms) > 1e-7
    flip = np.array([[0, 1], [1, 0]])
    v = np.array([1, -1])
    assert v@(np.eye(2)-flip)@v == 2*(v@v)
    print("MQR pairs=%d variable_mesh=%d dyadic_terms=%d traces=%d forms=%d" %
          (n_pair, n_split, n_tel, n_weight, n_norm))
    print("MQR max_residual=%.3g max_excess=%.3g smallest_commutator=%.3g max_last_err=%.3g" %
          (max(errs), max(0, max(violations)), min(comms), max(last)))


def rational_tests():
    n = 0
    for a, b, c in product(range(1, 17), range(1, 11), range(1, 13)):
        h = F(a, 65)
        count = 1//(2*h)
        assert h*count >= F(1, 4)
        w, u = F(b, 10), F(c, 12)
        for x in (w/2, 1-u, F(1)):
            assert x*x <= int(w <= u) + x*w/u
            n += 1
    print("MQR rational=%d; two-state signed ratio=2" % n)


if __name__ == "__main__":
    assert set(sys.argv[1:]) <= {"--lean"}
    kernel_tests()
    rational_tests()
    for name in ("frame_check.py", "mirror_check.py"):
        subprocess.run([sys.executable, "-IB", str(Path(__file__).with_name(name))], check=True)
    if "--lean" in sys.argv[1:]:
        lean()
