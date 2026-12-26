"""Independent deterministic finite checks for BA. No Wilson sampling."""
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
    results = re.findall(r"'Balance209\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Balance209\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 32
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)

def close(x, y, scale=3.e-9):
    assert np.allclose(x, y, atol=scale, rtol=scale), (x, y)


def dv(x, y):
    nz = x > 0
    assert (y[nz] > 0).all()
    return (x[nz] * np.log(x[nz]/y[nz])).sum()


def row(U, nu, t):
    m = np.log(U) + np.array([0., t])
    m -= m.max(1, keepdims=True)
    r = np.exp(m)
    return r / (r @ nu)[:, None]


def saddle(p, U, b):
    # Two right letters. Every event gets a feasible primal transport
    # and a feasible log-potential. U equals J**theta.
    nu = p.sum(0)
    opt1, opt2, opt3 = 0., 0., 0.
    threshold = np.exp(b)
    kink = []
    for x, y in U:
        if 1/threshold > nu[0]:
            kink.append(math.log(x*(1/threshold-nu[0])/(y*nu[1])))
        if 1/threshold > nu[1]:
            kink.append(math.log(x*nu[0]/(y*(1/threshold-nu[1]))))
    for code in range(1, 1 << p.size):
        cut = (code >> np.arange(p.size) & 1).reshape(p.shape)*p
        def data(t):
            R = row(U, nu, t)
            logR = np.log(R)
            D = cut * (np.array([0., 1.]) - (nu[1]*R[:, 1])[:, None])
            return R, logR, D
        # Derivative is nonincreasing. Choose the primal mass fraction
        # freely at a kink so columns agree.
        lo, hi = -55., 55.
        for _ in range(56):
            m = (lo+hi)/2
            _, L, d = data(m)
            if (d*(L < b)).sum() > 0:
                lo = m
            else:
                hi = m
        t = (lo+hi)/2
        for k in kink:
            if abs(k-t) < 1.e-10:
                t = k
        R, L, d = data(t)
        s = cut*(L < b-1.e-10)
        r = ((L < b-1.e-10)*d).sum()
        for i, j in zip(*np.where(abs(L-b) <= 1.e-10)):
            if r*d[i, j] < 0:
                a = min(1., -r/d[i, j])
                s[i, j] += cut[i, j]*a
                r += d[i, j]*a
        assert abs(r) < 2.e-10 and np.all((s >= 0) & (s <= cut))
        if t < -54 and (cut[:, 1] == 0).all():
            s = cut * (-np.log(nu[0]) <= b)
        if t > 54 and (cut[:, 0] == 0).all():
            s = cut * (-np.log(nu[1]) <= b)
        # Repair round-off by filling residual column mass.
        m = s.sum(1)
        q = m[:, None]*nu*R
        if min(s.sum(0)) < 1.e-13:
            q = s.copy()
        else:
            z = s[:, 1].sum() - q[:, 1].sum()
            j = int(z < 0)
            i = q[:, j].argmax()
            q[i, j] -= abs(z)
            q[i, 1-j] += abs(z)
        assert (q >= 0).all()
        close(q.sum(0), s.sum(0), 2.e-11)
        close(q.sum(1), s.sum(1), 2.e-11)
        a = b*(cut-s).sum() + dv(q, m[:, None]*nu) + ((s-q)*np.log(U)).sum()
        lower = (cut*np.minimum(b, L)).sum()
        direct = (p*np.clip(L, 0, b)).sum()
        close(a, lower)
        opt1, opt2, opt3 = max(opt1, a), max(opt2, lower), max(opt3, direct)
    close(opt1, opt2)
    close(opt1, opt3)
    assert -1.e-10 <= opt1 <= b+1.e-10
    return opt1


def game(rng):
    count = 0
    for m in (2, 3, 4):
        for _ in range(4):
            p = rng.integers(1, 20, (m, 2)).astype(float)
            p /= p.sum()
            U = rng.integers(1, 30, p.shape).astype(float)
            for b in (.21, .51, 1.25):
                ans = saddle(p, U, b)
                y = U*rng.integers(1, 21, (m, 1))*rng.integers(1, 13, (1, 2))
                close(ans, saddle(p, y, b))
                count += 2*((1 << p.size)-1)
    print("BA7-10 two-sided event optima", count)


def auxiliary(rng):
    n, bound = 0, 0
    for _ in range(120):
        d, m, ncols = rng.integers(2, 7, 3)
        p = np.exp(rng.normal(0, 2, (d, m, ncols)))
        p /= p.sum()
        u = p.sum((1, 2))
        a, c = p.sum(2)/u[:, None], p.sum(1)/u[:, None]
        z = a[:, :, None]*c[:, None, :]
        nu = p.sum((0, 1))
        ell = np.log(c/nu)[:, None, :]
        S = rng.normal(0, 12, (m, ncols))
        t = S - (a@S)[:, None, :] - (c@S.T)[:, :, None]
        T = t - (t*z).sum((1, 2))[:, None, None]
        op = np.linalg.svd(T*np.sqrt(z), compute_uv=False)[:, 0]
        for theta in (.125, .25, .375):
            M = np.exp(theta*S + rng.normal(0, 1, (1, ncols)))
            logR = np.log(M/(M@nu)[:, None])
            for b, s in ((.7, .45), (1.3, .8), (3., 2.), (9., 8.)):
                success = logR >= b
                bad = ell + theta*T > b-s
                f = success & ~bad
                r = (f*p).sum((1, 2))/u
                g = (f*p).sum(2)/u[:, None]
                h = (f*p).sum(1)/u[:, None]
                gh = g[:, :, None]*h[:, None, :]
                cross = (gh*T).sum((1, 2))/np.where(r > 0, r, 1.)
                assert np.all(abs(cross) <= (1-r)*op + 1.e-10)
                H = np.where(r > 0, -r*np.log(np.maximum(r, 1.e-150)), 0)
                lhs = (f*p*logR).sum()
                rhs = (f*p*(ell+theta*T)).sum() + u@(H-theta*cross)
                assert lhs <= rhs+1.e-10
                ceiling = (bad*p).sum()+np.sqrt(
                    2*np.exp(-s/2)+2*((theta*T < -s/2)*z*u[:, None, None]).sum())
                prob = (success*p).sum()
                assert prob <= ceiling + 1.e-10
                bound += int(ceiling < 1)
                p2 = (p/u[:, None, None]).reshape(d, -1)
                v = theta*(S[:, :, None, None]+S[None, None, :, :]
                           -S[:, None, None, :]-S.T[None, :, :, None])
                X = ((v.reshape(S.size, -1) >= 2*s)*p2[:, :, None]*p2[:, None, :]).sum((1, 2))
                assert max(0, prob-((ell > b-2*s)*p).sum())**2 <= u@X+2*np.exp(-s)+1.e-10
                n += 1
    print("BA13-19 random auxiliaries", n, "BA16 bounds below one", bound)

def bridges(rng):
    n, rows = 0, 0
    for _ in range(60):
        d, k = 4, 10
        B = np.exp(rng.normal(0, 1.1, (k-1, d, d)))
        M = [None]*(k-1)+[np.exp(rng.normal(0, 1, (d, d)))]
        for i in reversed(range(k-1)):
            M[i] = B[i]@M[i+1]
        nu = rng.random(d)
        nu /= nu.sum()
        v = np.exp(rng.normal(0, 3, d))
        for theta in (.25, .49, 1.):
            for plus in (False, True):
                H = np.array([m+m[:, ::-1] if plus else m for m in M])
                R = H**theta*v
                R /= (R@nu)[:, :, None]
                for c in range(d):
                    p = np.eye(d)
                    hit = np.zeros(d)
                    bar = np.exp(-.05)*R[0, :, c]
                    for i in range(k-1):
                        q = B[i]*H[i+1, :, c]/H[i, :, c, None]
                        close(q.sum(1), 1.)
                        inv = q@(1/R[i+1, :, c])
                        assert np.all(inv <= (1+1.e-11)/R[i, :, c])
                        if theta == 1.:
                            close(inv, 1/R[i, :, c])
                        rows += d
                        p = p@q
                        crossed = R[i+1, None, :, c] < bar[:, None]
                        hit += (p*crossed).sum(1)
                        p[crossed] = 0.
                    close(hit+p.sum(1), 1.)
                    assert np.max(hit) <= np.exp(-.05)+1.e-11
                    n += d
    print("BA20-22 bridge rows", rows, "first drops", n)


def controls():
    for n in (4, 8, 16, 32, 64, 128):
        g = np.repeat([0, 1], n)
        U = np.where((g[:, None] != g) | np.eye(2*n, dtype=bool), 1., n**-4)
        h = np.where(g, n**-3, 1.)
        R = U*h/(U@h)[:, None]*(2*n)
        p = np.eye(2*n)*(1-n**-3)/(2*n)+n**-3/(2*n)**2
        q = (g[:, None] != g)/(2*n*n)
        close(q.sum(0), p.sum(0))
        assert dv(q, np.outer(p.sum(1), p.sum(0)))+((p-q)*np.log(U)).sum() <= math.log(2)+1.e-12
        assert np.min(np.diag(R)[:n]) > n
        W = np.ones((1, 1))
        while W.shape[0] < n:
            W = np.kron(W, [[1., 1.], [1., -1.]])
        proj = np.eye(n)-np.ones((n, n))/n
        s = np.linalg.svd(proj@W@proj/n, compute_uv=False)
        close(s[:n-2], 1/np.sqrt(n))
        x = np.linalg.svd(2*math.log(n)*proj/n, compute_uv=False)
        close(x[:n-1], 2*math.log(n)/n)
    print("BA11 & section 5 positive controls", 18)


if __name__ == '__main__':
    assert sys.argv[1:] in ([], ['--lean'])
    rng = np.random.default_rng(209042)
    game(rng)
    auxiliary(rng)
    bridges(rng)
    controls()
    if '--lean' in sys.argv:
        lean()
