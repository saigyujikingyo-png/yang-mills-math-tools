"""Offline checks of the STK finite estimates. No production sampling."""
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
    results = re.findall(r"'Stack237\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Stack237\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 28
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)





from math import exp, log, ceil
from numpy.linalg import eigh, eigvalsh, norm

rng = np.random.default_rng(237020)
err = {}
counts = {}


def record(name, value, limit=8e-11):
    m = float(np.max(np.abs(value)))
    assert np.isfinite(m) and m <= limit, (name, m)
    err[name] = max(err.get(name, 0.), m)
    counts[name] = counts.get(name, 0) + 1


def le(name, left, right):
    record(name, np.maximum(np.asarray(left) - right, 0))


def transfer(n):
    a = np.exp(rng.normal(0, .6, (n, n)))
    s = a.T @ a + n * np.diag(rng.uniform(.01, 1, n))
    s /= eigvalsh(s)[-1]
    assert s.min() > 0 and eigvalsh(s)[0] > 0
    return s


def kl(x, y):
    keep = x > 0
    assert np.all(y[keep] > 0)
    return np.sum(x[keep] * np.log(x[keep] / y[keep]))


def marginal(t, axes):
    return t.sum(axis=tuple(i for i in range(t.ndim) if i not in axes))


def path_test():
    # M is a cyclic event on the complete skeleton. Crossing Q may change every wall.
    positive = asym = clipped = nonlinear = 0
    for n, m, rep in product((2, 3, 4), (1, 2, 3, 4, 5), range(30)):
        s = transfer(n)
        rows = tuple(np.indices((n,) * (m+1)))
        pairs = list(zip(rows, rows[1:]))
        d = np.sqrt(np.diag(s))
        z = np.trace(np.linalg.matrix_power(s, m+1))
        raw = np.ones_like(rows[0], dtype=float) * s[rows[-1], rows[0]] / z
        q = raw.copy()
        taps = []
        for x, y in pairs:
            w = rng.uniform(.12, 1, (n, n))
            if rep % 4 == 0:
                w = np.ones_like(s)
            if rep % 4 == 1:
                w[0, -1] = 0
            raw *= s[x, y]
            t = s*w
            taps.append(t)
            q *= t[x, y]
            asym += int(np.max(abs(t - t.T)) > 1e-6)
        record('circle', raw.sum() - 1)
        mark = (sum(rows) % 2 == 0)
        M = raw * mark
        p = M.sum()
        f = np.sqrt(marginal(M, (0,))/p)
        eta = np.maximum(M - q, 0).sum()
        clipped += eta > 1e-9
        low = np.minimum(M, q)
        b = low.sum()
        assert b > 0
        r = low/b
        record('meet', b + eta - p)
        marg = [marginal(r, (j,)) for j in range(m+1)]
        joints = [marginal(r, (j,j+1)) for j in range(m)]
        logloss = pairkl = 0.
        approx = np.ones_like(raw)
        for j, ((x, y), t, joint) in enumerate(zip(pairs, taps, joints)):
            record('translation', marginal(M, (j,)) - p*f*f)
            le('root', norm(np.sqrt(marg[j]) - f)**2, 2*eta/p)
            C = np.sqrt(np.outer(marg[j], marg[j+1])) * t
            w = C.sum()
            logloss -= log(w)
            pairkl += kl(joint, C/w)
            le('TV', .5*np.sum(abs(joint - C/w))**2, kl(joint, C/w))
            approx *= joint[x,y]
            if j:
                denominator = marg[j][x]
                approx /= np.where(denominator > 0, denominator, 1)
            le('unclip', np.sum(abs(np.outer(f,f)*t-C)), 2*np.sqrt(2*eta/p))
        z1 = np.trace(s)
        omega = d*d/z1
        ends = (kl(marg[0], omega)+kl(marg[m], omega))/2
        los = np.sum(r * np.log(d[rows[0]]*d[rows[m]] / s[rows[-1],rows[0]]))
        cmi = kl(r, approx)
        residual = -kl(r, q/b)
        le('positive', 0, min(cmi, los, residual, pairkl, ends, logloss))
        nonlinear += cmi > 1e-6
        record('STK9', logloss+pairkl+ends+los+cmi+residual-log(z1/(b*z)))
        if rep % 4 == 0:
            positive += 1
            record('no_cut', eta)
            le('STK12', m*(1-f @ s @ f), log(z1/(z*p)))
    assert positive and clipped and asym and nonlinear
    print('cyclic', positive, 'mass clipped', clipped, 'nonreversible insertions', asym,
          'non-Markov', nonlinear)


def bridge_test():
    # STK15. Public data involve both adjacent endpoints and an extra internal point.
    for n, m in product((2,3), range(45)):
        s = transfer(n)
        a,b,c,d,e = np.indices((n,)*5)
        z = np.trace(np.linalg.matrix_power(s, 5))
        p = s[a,b]*s[b,c]*s[c,d]*s[d,e]*s[e,a]/z
        taps = rng.uniform(.005,1,(2,n,n,n))
        q1 = s[:,:,None]*s[None,:,:]*taps[0]
        q2 = s[:,:,None]*s[None,:,:]*taps[1]
        q = q1[a,b,c]*q2[c,d,e]*s[e,a]/z
        r = np.minimum(p*(((a+b+c+d+e) % n)==m % n), q)
        r /= r.sum()
        t1,t2 = q1.sum(axis=1),q2.sum(axis=1)
        R = marginal(r, (0,2,4))
        Q = marginal(q, (0,2,4))
        J = R[a,c,e]*(q1[a,b,c]/t1[a,c])*(q2[c,d,e]/t2[c,e])
        record('STK15', kl(r,q)-kl(R,Q)-kl(r,J))
        k1,k2 = marginal(r,(0,1,2)),marginal(r,(2,3,4))
        le('public', kl(k1,marginal(J,(0,1,2)))+kl(k2,marginal(J,(2,3,4))),
           kl(r,J))

def compressed():
    for n in range(2,11):
        for _ in range(60):
            s = transfer(n)
            vals, U = eigh(s)
            f = np.sqrt(rng.dirichlet(np.ones(n)))
            k = int(rng.integers(11,60))
            D = rng.uniform(.1, 3.)*k
            v = U[:,vals >= exp(-D/k)]
            pv = v @ v.T
            Q = min(1., np.sqrt(max(0, 1.-f@s@f)/(1-exp(-D/k))))
            le('STK26', norm(f-pv@f), Q)
            rates = []
            G = np.zeros_like(s)
            H = np.zeros_like(s)
            error = 0.
            normed = rng.dirichlet(np.ones(4))
            taps = []
            C = 0.
            for a in normed:
                b = int(rng.integers(0,6))
                g = int(rng.integers(1,12))
                c = k/(g+2*b)
                T = rng.uniform(.01,1,(n,n))*np.linalg.matrix_power(s,g)
                L = np.linalg.matrix_power(s,b)
                A = L @ ((T+T.T)/2) @ L
                H += a*c*A
                G += a*c*(np.eye(n)-A)
                C += a*c
                error += 2*a*c*exp(-D*b/k)
                le('STK19', norm(A-pv@A@pv,2),2*exp(-D*b/k))
                rates.append(c)
                taps.append((g+2*b,L@T@L))
            minimum = eigvalsh(v.T @ G @ v)[0]
            val = f @ G @ f
            le('STK20', minimum, C)
            le('compressed', minimum - Q*error, val)
            le('STK27', np.sqrt(max(0,minimum*(1-Q*Q))),
               np.sqrt(max(0,val))+Q*np.sqrt(2*C))
            le('mixture', 1-val/C, eigvalsh(H/C)[-1])
            if n<=4:
                coins = np.array(rates)*normed/C
                A = H/C
                for j in (2,4):
                    # Exact word sum for either direction with variable total length
                    total = 0.
                    for labels in product(range(8), repeat=j):
                        P = np.eye(n)
                        weight = 1.
                        W = 0
                        for label in labels:
                            u, side = divmod(label,2)
                            g,T = taps[u]
                            W += g
                            P = P @ (T.T if side else T)
                            weight *= coins[u]/2
                        z = float(np.sum(vals**W))
                        p = np.trace(P) / z
                        le('pathmass', p, 1)
                        total += weight*z*p
                    record('STK22', total - np.sum(eigvalsh(A)**j))
                    le('stationary', max(0,1-val/C)**j, total)


def exact():
    count = 0
    for d in range(2,180):
        for n in range(1,d):
            length = F(n,d)
            m = ceil(2/length)-1
            assert F(4,3)<=m*length<2 and F(1,m)<=3*length/4
            count += 1
    print('rational widths', count)
    for r in [F(1,10),F(1,100),F(1,10000)]:
        s = np.array([[1-float(r),float(r)], [float(r),1-float(r)]])
        a = s @ np.diag([1.,0.]) @ s
        b = s @ np.diag([0.,1.]) @ s
        record('two', eigvalsh((a+b)/2)[-1] - .5)
        le('inconsistent', (1-2*float(r)), eigvalsh(a)[-1])
    for n,m in product((2,3,4,5), range(1,12)):
        s = transfer(n)
        v = np.diag(rng.uniform(size=n))
        traces = [np.trace(v @ np.linalg.matrix_power(s,j) @ v
                           @ np.linalg.matrix_power(s,2*m-j))
                  for j in range(2*m+1)]
        le('STK16', traces[m], min(traces))
    print('separate top eigenvalues approach 1, mixture 1/2')


if __name__ == "__main__":
    assert sys.argv[1:] in ([], ['--lean'])
    path_test()
    bridge_test()
    compressed()
    exact()
    print('checks', sum(counts.values()), 'groups', len(counts), 'max err', max(err.values()))
    print('STK finite estimates OK')
    if '--lean' in sys.argv[1:]:
        lean()
