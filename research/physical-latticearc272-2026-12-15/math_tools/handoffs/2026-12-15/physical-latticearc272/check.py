"""Offline checks of the LAC finite estimates. No production sampling."""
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
    results = re.findall(r"'Latticearc272\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Latticearc272\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 41
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)


def compression():
    """LAC6-8. The extra classical column is allowed to depend on the row."""
    gen = np.random.default_rng(272)
    ntests = 0
    for rows, bv, bw, blocks in product((2, 3, 7, 18), (2, 6, 8), (2, 4, 9), (1, 3)):
        for trial in range(8):
            V = gen.random((blocks, rows, bv))**3
            W = gen.random((blocks, rows, bw))**4
            if trial % 2:
                V[:, 0] = 0
            if trial % 3 == 1:
                W[:, -1] = 0
            V /= np.linalg.norm(V)
            W /= np.linalg.norm(W)
            rank = 1 + (trial % min(bv, bw))
            aff = trace = loss_v = loss_w = kept = 0.
            for v, w in zip(V, W):
                a = np.linalg.norm(v, axis=1)
                b = np.linalg.norm(w, axis=1)
                z = v / np.where(a, a, 1)[:, None]
                y = w / np.where(b, b, 1)[:, None]
                p = a * b
                Z = np.einsum("ra,rb->rab", z, y).reshape(rows, -1)
                M = Z.T @ (p[:, None] * Z)
                cross = v.T @ w
                assert np.sum(M * M) <= np.sum(cross * cross) + 1e-13
                R, S = [np.linalg.svd(A, full_matrices=False)[2][:rank] for A in (v, w)]
                RS = np.kron(R, S)
                seen = np.trace(RS @ M @ RS.T)
                assert seen <= rank * np.linalg.norm(cross) + 1e-13
                loss_v += np.sum((v - v @ R.T @ R)**2)
                loss_w += np.sum((w - w @ S.T @ S)**2)
                trace += np.linalg.norm(cross, ord="nuc")
                aff += p.sum()
                kept += seen
            loss = math.sqrt(loss_v) + math.sqrt(loss_w)
            assert aff <= loss + kept + 2e-13
            assert kept <= rank * trace + 2e-13
            pv, pw = (np.sum(v*v, axis=2) for v in (V, W))
            select = pv >= pw
            assert pv[~select].sum() + pw[select].sum() <= aff + 1e-13
            ntests += 1
    for n in (*range(1, 33), 64, 128, 256):
        V = np.zeros((n, n+1))
        V[:, -1] = n**-.5
        W = np.eye(n, n+1) * n**-.5
        assert abs(np.linalg.norm(V.T @ W, ord="nuc") - n**-.5) <= 1e-13
        assert np.array_equal(np.sum(V*V, axis=1), np.sum(W*W, axis=1))
        assert (V*W).sum() == 0
    print("LAC6-8 rectangular families", ntests, "one-sided traps", 35)


def windows():
    count = 0
    for bits in range(256):
        grid = [j for j in range(8) if bits & 2**j]
        gaps = [F(b-a, 2) for a, b in zip(grid, grid[1:] + [grid[0]+8])] if grid else []
        for n in (2, 4, 8, 16, 32):
            m = math.lcm(8, n)
            hits = []
            for j in range(m):
                loc = {(2*(a*m//8 + j)+1) * n // (2*m) % n for a in grid}
                hits.append(loc)
            h = F(4, n)
            hit = F(sum(0 in S for S in hits), m)
            only = F(sum(S == {0} for S in hits), m)
            assert F(sum(map(len, hits)), m) == n * hit
            assert F(sum(len(S) == 1 for S in hits), m) == n * only
            assert hit == sum(min(g, h) for g in gaps) / 4
            assert only == max(0, h - 4 + max(gaps, default=0)) / 4
            count += 1
    assert count == 1280
    print("LCV10,17 configurations", count)


def resolvent():
    from decimal import Decimal as D, localcontext
    tol = D('1e-50')
    count = 0
    with localcontext() as ctx:
        ctx.prec = 60
        for spectrum, weights in product(((0, 1, 4), (0, 1, 9), (0, 4, 16)),
                                         ((1, 1, 1), (3, 2, 1), (1, 3, 4))):
            table = [(D(x), D(a)/sum(weights)) for x, a in zip(spectrum, weights)]
            lam = sum(x*p for x, p in table)
            K = sum((-4*x).exp() for x, _ in table)
            def avg(fn):
                return sum(p * fn(x) for x, p in table) / K
            dp = avg(lambda x: (-2*(x+lam)).exp() * (lam-x))
            MA = sum(x * (-2*x).exp() for x, _ in table) / K
            MAC = avg(lambda x: (-2*(x+lam)).exp() * (x+lam)**2)
            for k in range(11):
                h = D(2)**-k
                d = 1 - avg(lambda x: (-(4-h)*x-h*lam).exp())
                g = avg(lambda x: (-(4-h)*lam-h*x).exp() - (-4*lam).exp())
                c = 1/(1+h*lam)
                r = sum((-4*x).exp()*(1/(1+h*x)-p*c) for x, p in table)/K
                w = avg(lambda x: (-4*lam).exp()*(1/(1+h*x)-c))
                t = avg(lambda x: (-2*(x+lam)).exp()*(1/(1+h*x)-c))/h
                rhs = avg(lambda x: (-2*(x+lam)).exp()*(lam-x)*c/(1+h*x))
                assert abs(t-rhs) <= tol and r*w+tol >= h*h*t*t
                assert -tol <= r <= d+h*MA+tol
                assert abs(t-dp) <= h*MAC+tol
                assert -tol <= w <= 2*g+tol
                assert 2*(d+h*MA)*g+tol >= h*h*max(dp-h*MAC, 0)**2
                count += 1
    assert count == 99
    print("LCV6-9 Decimal 60 configurations", count)

def flanks():
    """LLP4 mixed differences on the discrete circle and LSP7 interval coefficients."""
    configs = 0
    for stride in (1, 2):
        # blocks of three cells, with one gap separating successive blocks
        for states in product((False, True), repeat=4*stride):
            signed = 0
            for flags in product((0, 1), repeat=2*stride):
                empty = all(not any(states[4*j+1-flags[2*j]:4*j+2+flags[2*j+1]])
                            for j in range(stride))
                signed += (-1)**sum(flags) * empty
            assert signed == all(states[4*j] and states[4*j+2] and not states[4*j+1]
                                 for j in range(stride))
            configs += 1
    moments = 0
    for n in range(3, 48):
        for k in range(1, n):
            for j in (1, 2, 3, -7, 12):
                if j % n == 0:
                    continue
                # Piecewise constant indicator. Include exact Fourier integral over each cell.
                z = np.exp(2j * np.pi * j / n)
                a = sum(z**i for i in range(k))*(z-1)/(2j*np.pi*j)
                assert abs(abs(a)**2-(np.sin(np.pi*j*k/n)/(np.pi*j))**2) <= 4e-14
                moments += 1
    print("LLP4 flank masks", configs, "LSP7 arc coefficients", moments)


def heat_derivative():
    gen = np.random.default_rng(273)
    total = 0
    for n in range(3, 10):
        for k in range(1, n):
            Q = np.linalg.qr(gen.standard_normal((n, k)))[0]
            mu = gen.uniform(0, 3, n)
            H = np.diag(mu)
            lam, b = np.linalg.eigh(Q.T @ H @ Q)
            W = Q @ b
            C = W @ np.diag(lam) @ W.T
            for h in (0.125, 1., 2., 3.875):
                S = (W*np.exp(-h*lam)) @ W.T
                B = np.diag(np.exp(-(4-h)*mu))
                dd = np.trace((C@C@S-2*C@S@H+S@H@H) @ B)
                rhs = np.sum((W**2)*(mu[:, None]-lam[None, :])**2
                             * np.exp(-h*lam[None, :]-(4-h)*mu[:, None]))
                assert abs(dd-rhs) < 3e-13 and rhs >= 0
                total += 1
    print("LSP3 heat differentiations", total)


if __name__ == "__main__":
    compression()
    windows()
    resolvent()
    flanks()
    heat_derivative()
    if "--lean" in sys.argv:
        lean()
