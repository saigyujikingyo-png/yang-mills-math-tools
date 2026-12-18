"""Independent deterministic finite checks for IW. No Wilson sampling."""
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
    results = re.findall(r"'Window190\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Window190\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 27
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)

def divergence(a, b):
    sel = a > 0
    return a[sel] @ (np.log(a[sel])-np.log(b[sel]))


def orbit_information():
    rng = np.random.default_rng(190204)
    cases = 0
    bad = 0.
    mx = 0.
    for d, n, k in product((3, 4, 6), (2, 4, 8), (1, 2, 3, 4)):
        flip = np.arange(d)[::-1]
        for rep in range(5):
            t = rng.dirichlet(np.ones(d)*(.2+rep), size=n//2)
            t = np.concatenate([t, t[:, flip]], axis=0)
            # True weights match across the involution. Subsets need not match.
            a = np.tile(rng.uniform(.2, 1, n//2), 2)
            b = a*rng.random(n)
            if rep % 2 == 0:
                b[n//2:] = 0.
            D = b.sum()
            pi = b/D
            selected = pi > 0
            H = -pi[selected]@np.log(pi[selected])
            diff = t-t[:, flip]
            tv = np.abs(diff).sum(axis=1)/2
            phi = .5*((1.+tv)*np.log1p(tv)+(1.-tv)*np.log1p(-tv))
            js = np.array([divergence(x, (x+x[flip])/2) for x in t])
            assert np.all(phi <= js+1.e-12) and np.all(js <= math.log(2)*tv+1.e-12)
            isum = 0.
            budget = 0.
            orbit = 0.
            penalty = 0.
            for j in range(k):
                for path in product(range(d), repeat=j):
                    v = np.prod(t[:, list(path)], axis=1)
                    prob = v@pi
                    posterior = v*pi/prob
                    pred = posterior@t
                    sr = pred-pred[flip]
                    event = (sr > 0).astype(float)
                    R = .5*np.abs(sr).sum()
                    gram = diff.T@((a*v)[:, None]*diff)
                    g = event@gram@event
                    assert D*prob*R**2 <= g+1.e-13 and g <= np.abs(gram).sum()+1.e-13
                    coarse = .5*(t+t[:, flip])
                    ip = posterior@np.array([divergence(y, pred) for y in t])
                    io = posterior@np.array([divergence(y, posterior@coarse) for y in coarse])
                    js_pred = divergence(pred, (pred+pred[flip])/2)
                    mx = max(mx, abs((ip-io)-(posterior@js-js_pred)))
                    assert ip+math.log(1+R)+1.e-12 >= posterior@phi
                    assert ip-io+math.log(2)*R+1.e-12 >= posterior@js
                    isum += prob*ip
                    budget += prob*R**2
                    orbit += prob*io
                    penalty += prob*js_pred
                    bad = max(bad, js_pred-math.log(2)*R**2)
                    cases += 1
            assert isum <= H+1.e-11
            assert pi@js <= (isum-orbit)/k+math.log(1+math.sqrt(budget/k))+1.e-11
            assert abs(k*(pi@js)-penalty-(isum-orbit)) < 2.e-11
    assert bad > .01 and mx < 5.e-13
    print(f'{cases} asymmetric posterior prefixes, JS error < 5e-13, quadratic JS shortcut fails')


def long_ring():
    # q disjoint label pairs. A center-flip chain is an exactly commuting transfer.
    # Add Perron jumps to get strict positive kernel. Volume subtraction shifts all.
    rng = np.random.default_rng(190831)
    cases = probes = 0
    for q in (1, 3, 6, 9):
        n = 2*q
        flip = np.arange(n)^1
        C = np.eye(n)[flip]
        reset = np.ones((n, n))/n
        plus = .5*(np.eye(n)+C)
        minus = .5*(np.eye(n)-C)
        rho = rng.uniform(.03, .15, q).repeat(2)/math.sqrt(q)
        t = rng.uniform(0., 1., q)
        p = np.zeros(n)
        p[::2], p[1::2] = t, 1.-t
        row = np.column_stack([p, 1.-p])
        w, s = .17, .11
        for a, c in product((.0, .14), (.05, .19)):
            def W(u):
                return math.exp(a*u)*(reset+math.exp(-c*u)*(plus-reset)+
                                      np.exp(-u*(2*rho+c))[:, None]*minus)
            L = a*np.eye(n)+c*(reset-np.eye(n))-2*rho[:, None]*minus
            assert np.min(W(1)) > 0 and np.allclose(C@W(1), W(1)@C)
            norm = lambda M: float(np.linalg.norm(M, ord=2))
            nuc = lambda M: float(np.linalg.norm(M, ord='nuc'))
            H = [W(w/2)@np.diag(column)@W(w/2) for column in row.T]
            assert norm(H[0]+H[1]-W(w)) < 2.e-14
            product_law = np.ones((1, n))
            arc = [None]
            for j in range(7):
                copies = [y if m is None else m@W(s)@y for m in arc for y in H]
                ell = w*(j+1)+s*j
                product_law = (product_law[:, None, :]*row.T).reshape((-1, n))
                assert np.max(np.abs(sum(copies)-W(ell))) < 2.e-13
                h = 1+s*j
                T = ell+w+h+2
                gap = W(1+h)-W(1)
                residual = norm(W(1))
                diff_g = []
                for M in copies:
                    def actual(N):
                        r = np.trace(M@W(1+h)@N@W(1)@C)
                        r0 = np.trace(M@W(1)@N@W(1+h)@C)
                        d1 = np.trace(M@gap@N@W(1)@C-M@W(1)@N@gap@C)
                        assert abs(r-r0-d1) < 2.e-12
                        return (r-r0)/h
                    diff_g.append([actual(N) for N in H])
                obs = np.array(diff_g)
                # Trace and HS norms paid BEFORE tensor contraction.
                signed = np.array([[np.trace((M@L@N-M@N@L)@C)
                                    for N in H] for M in copies])
                cost = 2*norm(W(ell))*norm(W(w))*(
                    np.linalg.norm(gap/h)*np.linalg.norm(W(1)-np.eye(n))+nuc(gap/h-L))
                assert np.abs(obs-signed).sum() <= cost+1.e-11
                diag = np.diagonal(np.array(copies), axis1=1, axis2=2)
                predicted = (product_law*L[np.arange(n), flip])@(row[flip]-row)
                flip_last = np.arange(len(copies))^1
                zz = predicted-predicted[flip_last]
                prefix = product_law[::2]+product_law[1::2]
                new = np.einsum('ji,il,ip,i->jlp', prefix, row-row[flip], row-row[flip],
                                L[np.arange(n), flip])
                assert np.max(np.abs(zz+new.reshape((-1, 2)))) < 1.e-13
                assert np.max(np.abs(obs+obs[:, ::-1])) < 2.e-12
                z = np.array([float(np.abs((W(s)-np.outer(e,e)))@W(w)@e @
                                        (W(ell-w-s)@e)) for e in np.eye(n)]) if j else np.zeros(n)
                if j:
                    pred = np.array([np.diag(y) for m in arc for y in [
                        m@np.diag(row[:,0]), m@np.diag(row[:,1])]])
                    ee = np.linalg.norm(np.abs(diag-pred).sum(axis=0))
                    sep = np.linalg.norm(np.abs(np.array([np.diag(y) for y in H])-row.T).sum(axis=0))
                    assert ee <= np.linalg.norm(z)+math.exp(a*(ell-w-s))*sep+1.e-11
                probes += 2*len(copies)
                arc = copies
                cases += 1
    print(f'{cases} exact-length semigroup comparisons, {probes} signed path probes')

def curvature():
    rng = np.random.default_rng(190903)
    count = 0
    for N in (2, 7, 20, 100):
        for T in (2., 3.4, 5., 11., 90., 121.):
            for _ in range(24):
                v = rng.uniform(-.8, .02, N)
                s = rng.choice([-1, 1], N)
                A = max(0., v.max())
                F0 = s@np.exp(v)
                F1 = s@np.exp(2*v)
                exact = s@np.exp(T*v)
                B = v**2@np.exp(v)
                c = (T-1)*abs(F1-F0)+.5*((T-1)*math.exp(A)+
                     (T-1)**2*math.exp(A*(T-1)))*B
                assert abs(exact-F0) <= c+2.e-12
                count += 1
    print(f'{count} signed moment Taylor bounds')


def exact_tests():
    count = 0
    for n in range(1, 29):
        for v in range(n+1):
            for w in range(1, 16):
                t = F(v, n)
                y = F(w, 16)
                assert (1+t)**2/(1+y*t) <= (1+t)/y
                assert (1+t)*y <= 1+y*t
                assert (t-y)**2*t <= (t-y)**2
                assert t*(1-y)**2+(1-t)*y**2-(t-y)**2 == t*(1-t)
                count += 1
    print(f'{count} exact rational prefix and gap inequalities')


if __name__ == '__main__':
    assert sys.argv[1:] in ([], ['--lean'])
    exact_tests()
    curvature()
    orbit_information()
    long_ring()
    if '--lean' in sys.argv:
        lean()
