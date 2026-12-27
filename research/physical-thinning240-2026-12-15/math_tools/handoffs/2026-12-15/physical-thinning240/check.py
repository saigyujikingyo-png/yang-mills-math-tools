"""Offline checks of the THN finite estimates. No production sampling."""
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
    results = re.findall(r"'Thinning240\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Thinning240\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 45
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)







def check_orbits():
    # True dyadic group, two characters in each direction may have a common kernel.
    gen = np.random.default_rng(159240)
    tests = nontrivial = 0
    for dim, size in [(1, 256), (2, 32), (3, 16)]:
        x = np.array(list(product(range(size), repeat=dim)), dtype=int)
        order_two = np.all((2*x % size) == 0, axis=1) & (x.sum(axis=1) > 0)
        for _ in range(24):
            mat = gen.integers(-3, 4, (dim, dim+1))
            if _ % 4 == 0:
                mat[:, :dim] = np.eye(dim, dtype=int)
            r = gen.random(dim+1)
            r = r/np.linalg.norm(r)
            v = np.exp(2j*np.pi*(x @ mat % size)/size)*r
            alpha = np.min(np.linalg.norm(v[order_two]-r, axis=1))/2
            for move in [0, 0.01, 0.1, 0.4]:
                d = np.sort(np.linalg.norm(v - r*np.exp(1j*move*gen.random(dim+1)), axis=1))
                for R in [.15, .25, .5, .8, 1.]:
                    for z in np.geomspace(.002*R, R, 24):
                        m = np.searchsorted(d, z, side="right")
                        M = np.searchsorted(d, R, side="right")
                        lhs = alpha**dim*m
                        rhs = size**(dim-1) + (16*z/R)**dim * M
                        assert lhs <= rhs + 1e-7
                        tests += 1
                        nontrivial += int(alpha*R > 16*z and m > 0)
    assert nontrivial >= 80
    return tests, nontrivial


def check_spectrum():
    rng = np.random.default_rng(130240)
    count = 0
    for d in [3, 6, 12, 24]:
        for t in range(20):
            R = rng.random((3*d, d))**(1+(t % 4))
            R = R/np.linalg.norm(R, axis=1)[:, None]
            p = rng.random(3*d)
            p /= p.sum()
            w, V = np.linalg.eigh(R.T @ (R*p[:, None]))
            assert np.min(w) > 0
            ell = -np.log(w)
            n = R @ V
            c = (n*n)
            assert np.max(abs(c.T @ p-w)) < 1e-12
            for L in [1, 4, 12, 45]:
                loss = c @ np.minimum(ell, L)
                tail = w @ np.maximum(ell-L, 0)
                assert tail <= 2*math.exp(-L/2)*np.sqrt(w).sum()
                weights = p*rng.random(3*d)
                mass = weights.sum()
                pick = np.minimum(np.maximum(mass-np.r_[0, np.cumsum(w[::-1])[:-1]], 0), w[::-1])
                H = pick @ ell[::-1] / mass
                assert weights @ loss >= H*mass-tail-2e-12
                assert weights @ loss >= w @ ell-tail-L*(1-mass)-2e-12
                for s in (.05, .5, 1., 2.):
                    assert H*s >= math.log(mass)-math.log((w**(1+s)).sum())-2e-12
                vals = np.unique(np.r_[0, np.minimum(ell, L)])
                a = c @ (ell[:, None] >= vals[None, :])
                for z in [.0001, .01, .05, .11, .2, .49]:
                    near = np.linalg.norm(R[:, None]-R[None, :], axis=-1) <= z
                    assert np.all(near @ p <= 4*np.exp(2-loss+4*L*z*z))
                    for dim in [1, 2, 3]:
                        k = 1+dim/2
                        score = np.where(a+1e-14 >= 4*z*z,
                                         vals+k*np.log(np.maximum(a, 1e-300)), -1e5)
                        assert np.all(loss <= score.max(axis=1)+k+4*L*z*z+5e-10)
                        count += 3*d
    return count


def check_real_band():
    rng = np.random.default_rng(591240)
    count = 0
    for d in range(2, 12):
        for _ in range(8):
            A = rng.random((d, d))
            S = A.T @ A + (.1+_)*np.eye(d)
            S /= np.linalg.eigvalsh(S).max()
            for N in (8, 12, 20):
                power = [np.linalg.matrix_power(S, i) for i in range(N+1)]
                Z = power[N].trace()
                pi = np.diag(power[N])/Z
                Q = np.outer(pi, pi)
                feat = power[N//2]/np.sqrt(Z*pi)[:, None]
                assert np.max(abs((feat**2).sum(axis=1)-1)) < 2e-12
                for step in range(1, N//2+1):
                    X, Y = power[step], power[N-step]
                    P = X*Y/Z
                    F0 = X/np.sqrt(Q)
                    F1 = Y/np.sqrt(Q)
                    I = np.log(P/Q)
                    assert np.max(abs(P.sum(axis=0)-pi)) < 1e-11
                    assert np.max(abs(np.log(F0)+np.log(F1/Z)-I)) < 1e-11
                    assert np.sum(Q*F0) <= 1+1e-11
                    ratio = np.diag(Y)/np.diag(power[N])
                    assert np.all(F1/Z <= np.sqrt(np.outer(ratio, ratio))+1e-11)
                    sub = P*rng.random((d,d))
                    assert np.sum(sub*np.log(F1/Z)) <= sub.sum()*math.log(Y.trace()/Z/sub.sum())+1e-11
                    count += 1
    return count


def check_dtc():
    # Tuple order C1 C2 C3 E M Z, the true C are independent given M,Z.
    rng = np.random.default_rng(409612)
    def marginal(x, S):
        return x.sum(axis=tuple(i for i in range(x.ndim) if i not in S), keepdims=True)
    def weighted(p, x):
        return float(np.sum(p*x))
    def cond(x, I, J):
        return marginal(x, I+J)/marginal(x, J)
    def info(x, I, J, Z):
        return weighted(x, np.log(cond(x, I, J+Z)/cond(x, I, Z)))
    def dtc(P, S, I, J):
        return sum(weighted(S, np.log(cond(P,[i],[j for j in I if j != i]+J)))
                   for i in I)-weighted(S, np.log(cond(P, I, J)))
    for seed in range(120):
        C, E, M, Z = [0,1,2], [3,4,5], [6], [7]
        field = lambda: rng.random((2,)*8)**(1+seed % 5) + .001
        x = field()
        P = marginal(x, M+Z)
        for j in range(3):
            P = P * cond(x,[E[j]],M+Z) * cond(x,[j],[E[j]]+Z)
        assert np.max(abs(cond(P,M,C+E+Z)-cond(P,M,E+Z))) < 2e-12
        P = P/P.sum()
        S = P*field()
        S = S/S.sum()
        a = weighted(S, np.log(S/P))
        dC = weighted(S, np.log(cond(S,C,Z)/cond(P,C,Z)))
        dM = weighted(S, np.log(cond(S,M,C+E+Z)/cond(P,M,C+E+Z)))
        true = dtc(P, S, C, Z)
        assert true <= dtc(S,S,C,Z)+dC+2e-11
        assert dtc(S,S,C,M+Z) <= 2*a+2e-11
        assert dtc(S,S,C,Z) <= info(S,C,M,Z)+dtc(S,S,C,M+Z)+2e-11
        assert dC+dM <= a+2e-11
        assert true <= info(S,M,E,Z)+3*a+2e-11
        rem = weighted(S, np.log(cond(S,M,E+Z)/cond(P,M,E+Z)))
        pred = weighted(S, np.log(cond(S,M,C+E+Z)/cond(S,M,Z)))
        assert abs(pred-dM-info(S,M,E,Z)+rem) < 2e-11
    return 120

def check_open_fit():
    rng = np.random.default_rng(119240)
    trials = tests = 0
    for r, d in [(1,2), (1,3), (2,2)]:
        labels = np.array(list(product(range(r), *([[0,1]]*d))))
        N = len(labels)
        parity = (-1.)**labels[:,1:].sum(axis=1)
        block = labels[:,0,None] == labels[:,0][None,:]
        Q = np.ones((N,N))/N**2
        B = Q*block*r
        for level, delta in product([.1,.5,.9,.995], [.001,.01,.2]):
            G = B*(1+level*np.outer(parity, parity))*(1-delta)
            P = G + delta*Q
            assert abs(G.sum()-(1-delta)) < 1e-13
            W = r*G[:,:,None,None]*G[None,None,:,:]*(labels[:,0,None,None,None] ==
                                                          labels[:,0][None,None,:,None])/(1-delta)
            assert np.max(abs(W.sum(axis=(2,3))-G)) < 1e-13
            assert np.max(abs(W.sum(axis=(1,2))-(1-delta)*B)) < 1e-13
            assert np.all(W <= 2*r*P[:,:,None,None]*P[None,None,:,:]+1e-12)
            I = np.log(P/Q)
            def cross(f):
                return (f[:,:,None,None]+f[None,None,:,:]
                        -f[:,None,None,:]-f.T[None,:,:,None])
            lower = np.sum(G*I)-(1-delta)*math.log(r)+delta*math.log(delta)
            for _ in range(10):
                L = np.zeros_like(P)
                for i in range(1,d+1):
                    _, vals = np.unique(np.delete(labels,i,axis=1),axis=0,return_inverse=True)
                    vals = vals.reshape(-1)
                    part = rng.normal(size=P.shape)[vals]
                    L += part if rng.random() < .5 else part.T
                    assert abs(np.sum(W*cross(part))) < 1e-12
                    tests += 1
                L += rng.normal(size=N)[None,:]+rng.normal(size=N)[:,None]
                logfit = L-math.log(np.sum(Q*np.exp(L)))
                assert abs(np.sum(W*cross(logfit))) < 1e-11
                D = np.sum(P*(I-logfit))
                assert D >= lower-1e-11
                lhs = np.sum(P[:,:,None,None]*P[None,None,:,:]*np.maximum(cross(I-L), 0))
                assert r*lhs >= np.sum(G*I)-(1-delta)*math.log(r)-1e-11
                trials += 1
    return trials, tests


def exact_erasures():
    # Uniform alphabet, two equal-class replicas. Keeping one endpoint and
    # deleting ANY coordinate of the other destroys the sum constraint.
    count = 0
    for m,d in product([2,3,4], [2,3]):
        A = list(product(range(m),repeat=d))
        for k in [1,2,3,5]:
            coeff = F(k,k+1)
            def joint(x,y):
                return (1+coeff*(m*int((sum(x)-sum(y)) % m == 0)-1))/len(A)**2
            for i in range(d):
                for L in product(range(m),repeat=d-1):
                    for y in A:
                        s = sum(joint(L[:i]+(v,)+L[i:],y) for v in range(m))
                        assert s == F(m,len(A)**2)
                        count += 1
    return count


if __name__ == "__main__":
    assert sys.argv[1:] in ([], ['--lean'])
    out = (check_orbits(), check_spectrum(), check_real_band(), check_dtc(),
           check_open_fit(), exact_erasures())
    if '--lean' in sys.argv:
        lean()
    print('THN240 dyadic (incl. small balls), entropy, bands, selected DTC, open (fits, terms), exact erasures:', out)
