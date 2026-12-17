"""Independent deterministic finite checks for CR1–52. No Wilson sampling."""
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
    results = re.findall(r"'Cross181\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Cross181\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 30
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)



TOL = 2e-9


def atmost(x, y):
    assert np.max(np.asarray(x)-y) <= TOL*(1+np.max(np.abs(y))), (x, y)


def close(x, y):
    np.testing.assert_allclose(x, y, rtol=TOL, atol=TOL)


def pair_table(p, row, col):
    # p masses on an arbitrary list of elementary outcomes.
    _, ir = np.unique(row, return_inverse=True)
    _, ic = np.unique(col, return_inverse=True)
    nr, nc = max(ir)+1, max(ic)+1
    P = np.bincount(ir*nc+ic, p, minlength=nr*nc).reshape(nr, nc)
    alpha, lam = P.sum(axis=1), P.sum(axis=0)
    L = P / np.outer(alpha, lam)
    assert L.min() > 0
    diag = L[ir, ic]
    swap = L[ir[:, None], ic[None, :]]
    D = np.outer(diag, diag)/(swap*swap.T)
    close((1/D)@p, 1/diag)
    return diag, D


def avg(p, f):
    return np.dot(p, f@p)


def instance(seed):
    rg = np.random.default_rng(931041+seed)
    M = 2+seed % 6
    shape = (2, 2, 2, 2, M)  # U, m, V, H2, Y
    u, m, v, w, y = np.indices(shape).reshape(5, -1)
    fn = rg.integers(0, M, size=shape[:4])
    # Four types including a very rare conditional stratum with order-one error.
    if seed % 4 == 1:
        fn = (np.indices(shape[:4])[2]+seed) % M
    if seed % 4 == 2:
        fn = np.indices(shape[:4])[3] % M
    good = y == fn[u, m, v, w]
    wt = np.exp(rg.uniform(-3, 3, size=len(m)))
    scale = 10.**(1+seed % 8)
    if seed % 4 == 3:
        wt[m == 1] *= 1/scale
        wt[(m == 0) & ~good] /= scale
    else:
        wt[~good] /= scale
    p = wt/wt.sum()
    e = p@(~good)
    py = np.bincount(y, p)
    p0 = py@py
    ell, c = -math.log(p0), max(1., py.max()/p0)
    P = p.reshape(shape).sum(axis=(0, 3))
    post = P / P.sum(axis=-1, keepdims=True)
    R = post[m, v, y]
    q = -np.log(R)
    q2 = np.minimum(ell, q)
    q1 = ell-q2
    eta = 1-P.max(axis=-1).sum()
    first, D1 = pair_table(p, 4*u+2*m+v, y)
    L1 = np.log(D1)
    close(p@(R/first), p0)
    atmost(avg(p, np.sqrt(np.outer(R/py[y], R/py[y])/D1)), 1)
    atmost(avg(p, np.exp((np.add.outer(q1, q1)-L1)/2)), 2*c)
    J1 = avg(p, np.clip(L1, 0, 2*ell))
    J2 = cerr = 0.
    vals = []
    second = np.zeros_like(p)
    for idx in range(2):
        ix = m == idx
        pm = p[ix].sum()
        prob = p[ix]/pm
        second[ix], D2 = pair_table(prob, 2*u[ix]+w[ix], M*v[ix]+y[ix])
        crossing = fn[u[ix,None], idx, v[ix][None,:], w[ix,None]] != y[ix][None,:]
        gg = good[ix,None] & good[ix][None,:]
        both = gg & crossing & crossing.T
        badcount = crossing.astype(int)+crossing.T
        base = 1/np.sqrt(np.outer(R[ix], R[ix])*D2)
        local = prob@(~good[ix])
        atmost(avg(prob, both*base), local)
        atmost(avg(prob, gg*crossing*base), math.sqrt(local))
        atmost(avg(prob, gg*base*np.exp((ell/2)*badcount)), 1+(math.exp(ell)-1)*local)
        cerr += pm*avg(prob, badcount)
        J2 += pm*avg(prob, np.clip(np.log(D2), 0, 4*ell))
        vals.append((ix, pm, prob, D2))
    atmost(2*eta, cerr)
    atmost(p@(good/(R*second)), 1.)
    atmost(p@(good/np.sqrt(first*second)), math.sqrt(p0))
    cost1 = 2*math.log(2*c)+2
    C2 = 1+(math.exp(ell)-1)*e
    cost2 = 2*math.log(C2)+2+8*ell*e
    atmost(2*(p@q1)-cost1, J1)
    atmost(2*(p@q2)+2*ell*eta-cost2, J2)
    atmost(2*ell-J1-cost1-cost2 +
           ell*max(0, 2*ell-J1-cost1-2*math.log(2))/math.log(M), J2)
    for h in (0.02, 0.1, .4, .85):
        k1 = math.exp(ell*(2-h))
        k2 = math.exp(2*h*ell)
        pi = p@(R > h)
        t1 = avg(p, D1 > k1)
        t2 = sb = pi2 = 0.
        for ix, pm, prob, D2 in vals:
            local_pi = prob@(R[ix] > h)
            sb += pm*avg(prob, D2 > k2)
            t2 += pm*(1-local_pi)**2
            pi2 += pm*local_pi**2
        atmost(pi*pi-py.max()*math.sqrt(k1)/h, t1)
        atmost(t2-2*e-2*h-e*h*math.sqrt(k2), sb)
        atmost(1-pi2-2*e-2*h-2*math.sqrt(e*k2*h), sb)
        atmost(2*pi-pi*pi-2*math.sqrt(py.max()*k1/h), t1)
    return 4


def ordered_rows():
    count = 0
    for n in range(2, 72):
        sum1 = sum(F(2*i*i, n-1)-F(i*i, n-1) for i in range(n))/n**2
        assert sum1 == F(1, 3)-F(1, 6*n)
    # Independent direct integer sums. Include ties at the threshold.
    levels = np.arange(-2, 3)
    z = np.add.outer(levels, levels)
    tests = [(z > t).astype(int) for t in range(-5, 5)]
    rg = np.random.default_rng(211861)
    for batch in range(200):
        n = 2+batch % 9
        for _ in range(40):
            counts = np.array([rg.multinomial(24, rg.dirichlet(np.full(5, .29)))
                               for j in range(n)], dtype=np.int64)
            sums = counts.sum(axis=0)
            diff = np.outer(sums, sums)-n*(counts.T@counts)
            for mask in tests:
                assert abs(int((diff*mask).sum()))*3 <= (24*n)**2
                count += 1
    return count



def lists():
    # Product-given-label synthetic trials use row (A_1,...,A_b), column Y.
    # The true experiment is changed by a small full-support perturbation.
    rg = np.random.default_rng(318181)
    runs = 0
    for trial in range(240):
        M = 3+trial % 4
        h = 2+trial % 2
        b = 4 if h == 2 else 3
        n = 2+(trial//2) % 2
        rows = np.array(list(product(range(h), repeat=b)))
        p = rg.dirichlet(np.full(M, 2.))
        mu = rg.dirichlet(np.full(h, .5), size=M)
        ref = p * mu[:, rows].prod(axis=-1).T
        mixed = .002 * rg.dirichlet(np.ones(ref.size)).reshape(ref.shape)+.998 * ref
        p = mixed.sum(axis=0)
        mu = np.array([mixed[rows[:, 0] == j].sum(axis=0)/p for j in range(h)]).T
        ref = p * mu[:, rows].prod(axis=-1).T
        cost = np.abs(mixed-ref).sum()/2
        q = mixed.sum(axis=1)
        R = ((mu.T*p)/(mu.T@p)[:, None])[rows[:, 0]]
        tau = rg.uniform(.08, .84)
        threshold = rg.uniform(.03, .6)
        target = (R > tau)
        hits = ((mu.T*p)/(mu.T@p)[:, None] > tau)
        repeated = hits[rows].sum(axis=1) >= n
        low = mu @ hits.astype(float) <= threshold
        reject = repeated @ low.T
        ef = (reject*mixed).sum()
        atmost(ef, math.comb(b, n)*M*threshold**n + cost)
        xi = (n-1)/b+cost+(p@p)/(threshold*tau)
        atmost(((target*mixed).sum(axis=1)*((~reject)@p)).sum(), xi)
        ii, jj = np.indices(mixed.shape).reshape(2, -1)
        mass = mixed.ravel()
        _, D = pair_table(mass, ii, jj)
        err = reject[ii[:, None], jj[None, :]]
        ratio = (R/p).ravel()
        atmost(avg(mass, (err & err.T)*np.sqrt(np.outer(ratio,ratio)/D)), ef)
        atmost(avg(mass, err*np.sqrt(ratio[:, None]/D)), math.sqrt(ef))
        for k in (1., M**1.5, M**2.9):
            pi = (target*mixed).sum()
            atmost(pi*pi-2*xi-ef*p.max()*math.sqrt(k)/tau, avg(mass, D>k))
            runs += 1
    return runs


if __name__ == '__main__':
    assert sys.argv[1:] in ([], ['--lean'])
    total = sum(instance(seed) for seed in range(384))
    print('CR1-52: 384 positive joint tables,', total,
          'thresholds,', ordered_rows(), 'integer comparisons, 70 rational sharp cases')
    print('CR44-52:', lists(), 'list thresholds on 240 perturbed tables')
    if '--lean' in sys.argv:
        lean()
