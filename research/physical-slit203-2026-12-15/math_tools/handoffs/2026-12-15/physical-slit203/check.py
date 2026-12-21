"""Independent deterministic finite checks for SL. No Wilson sampling."""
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
    results = re.findall(r"'Slit203\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Slit203\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 39
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)

def close(x, y, scale=3.e-9):
    assert np.allclose(x, y, atol=scale, rtol=scale), (x, y)


def common():
    path = Path(__file__).resolve().parent
    tags = [int(i) for i in re.findall(r'\\tag\{SL(\d+)\}', (path/'README.md').read_text())]
    assert tags == list(range(1, 33)), tags
    for link in re.findall(r'\]\(([^)]+\.md)\)', (path/'README.md').read_text()):
        if '://' not in link:
            assert (path/link).exists(), link


def elementary():
    n = 0
    for a, d, e, x in product(range(1, 23), range(1, 12), range(1, 7), range(8)):
        b = F(3*a)
        q, h = F(x, d), F(1, e)
        jj = 2*b*b*d+2*b*d
        v4 = b*b*d*(d+2)
        assert jj <= 3*b*b*d and v4 <= 3*b*b*d*d
        assert (jj*v4) <= 9*b**4*d**3
        assert F(q, 1+q/h) <= h and q/(1+q)**2 <= F(1, 4)
        assert a*e/(a*e+x*x) <= 1
        n += 1
    assert F(2, 192//48-1)+1 == F(5, 3)
    return n


def transfer(rng):
    """Finite positive circles. Both adjacent kernels keep the other arc."""
    cases = 0
    for dim, N, rep in product([4, 6, 8, 12], [4, 6, 10], range(4)):
        x = rng.normal(size=(dim,dim))
        x /= np.linalg.norm(x,axis=1)[:, None]
        S = np.exp((x @ x.T - 1) * (.2+rep))
        t = np.exp(rng.normal(size=dim)*.15)
        S *= t[:,None]*t[None,:]
        z, phi = np.linalg.eigh(S)
        z = z[::-1]/z[-1]
        phi = phi[:, ::-1]
        S /= np.linalg.eigvalsh(S)[-1]
        K = np.sum(z**N)
        delta = np.sum(z**(N-1))/K - 1
        joint = S*np.linalg.matrix_power(S,N-1)/K
        pi = joint.sum(axis=1)
        close(pi, joint.sum(axis=0))
        F0 = phi * z**(N/2) / np.sqrt(K*pi[:, None])
        close((F0*F0).sum(axis=1),1)
        close((F0.T*pi)@F0,np.diag(z**N/K))
        dist = np.sum(joint*(2-2*F0@F0.T))
        assert dist <= 12*delta+1.e-10
        for groups in [1,2,dim//2]:
            e_full = 0.
            for k in range(groups):
                sel = np.arange(k,dim,groups)
                J = joint[sel]/pi[sel].sum()
                m, v = J.sum(axis=1), J.sum(axis=0)
                A = J / np.sqrt(m[:,None]*v)
                R = A@A.T
                w, L = np.linalg.eigh(R)
                assert w.min() > -1.e-12 and w.max() < 1+1.e-12
                close(R@np.sqrt(m),np.sqrt(m))
                Y = np.sqrt(m[:,None])*F0[sel]
                C = Y.T@Y
                close(np.trace(C),1)
                e = np.trace(Y.T@(np.eye(len(sel))-R)@Y)
                e_full += pi[sel].sum()*e
                f1 = (J.T@F0[sel])/v[:,None]
                err = np.sum(J[:,:,None]*(F0[sel,None,:]-f1[None,:,:])**2)
                close(err,e)
                for t in [.8, N*.45, N*.97]:
                    z0 = N*(1-w) <= t
                    captured = np.linalg.norm(L[:,z0].T@Y)**2
                    top = np.linalg.eigvalsh(C)[::-1][:sum(z0)].sum()
                    assert captured <= top+1.e-10
                    assert 1 <= top+N*e/t+1.e-10
                    cases += 1
            assert e_full <= dist+1.e-10
    return cases


def moments():
    """Exact Haar integration on S^3.
    q=1+b z+c(2z^2-1/2), z=x[0]. Use polynomial p=q^4,
    clearing denominators in all integrated fourth-order products.
    """
    from fractions import Fraction as Rat

    def add(*args):
        return [sum(s[i] for s in args if i < len(s))
                for i in range(max(map(len,args)))]

    def mul(*args):
        out = [Rat(1)]
        for poly in args:
            new = [Rat(0)] * (len(out)+len(poly)-1)
            for i,a in enumerate(out):
                for j,b in enumerate(poly):
                    new[i+j] += a*b
            out = new
        return out

    def der(p):
        return [(i+1)*b for i,b in enumerate(p[1:])] or [Rat(0)]

    def E(p):
        w = Rat(1)
        total = 0
        for k in range(0,len(p),2):
            total += w*p[k]
            w *= Rat(k+1,k+4)
        return total

    cases = 0
    z = [0,1]
    t = [1,0,-1]
    for i,j in product(range(-6,7),range(6)):
        q = [1-Rat(j,32),Rat(i,16),Rat(j,8)]
        d = der(q)
        # S = score^2 times q^2, W = angular Hess times q^2
        S = mul([16],d,d,t)
        W = mul([-4],z,d,q)
        V = add(W,mul([4],t,add(mul(der(d),q),mul([-1],d,d))))
        tr = add(V,W,W)
        J = add(tr,S)
        e2 = E(mul(S,q,q))
        assert E(mul(J,q,q)) == 0
        assert E(mul(S,S)) + E(mul(tr,S)) + 2*E(mul(V,S)) == 0
        assert E(mul(J,S)) == -2*E(mul(V,S))
        assert E(mul(J,J)) == E(mul(V,V))+2*E(mul(W,W))+2*e2-E(mul(V,S))
        assert E(mul(V,V))+2*E(mul(W,W)) == E(mul(J,J))-2*e2-E(mul(J,S))/2
        cases += 1
    return cases

def metric(rng):
    count = 0
    incorrect = 0
    for j,d,l in product([1,3,5], [3,5,7,11], range(15)):
        n = 12
        p = rng.random(n)
        p /= p.sum()
        logits = rng.normal(size=(n,d))
        scores = logits-p@logits
        ys = rng.normal(size=(n,j))
        if l%3 == 0:
            ys[:,-1] = ys[:,0] if j>1 else 1.
        Z = p @ ys
        y = ys-Z
        C = (scores.T*p)@scores
        D = (y.T*p)@scores
        Sigma = (y.T*p)@y
        # Independent finite-difference response under a log tilt
        def obs(u):
            m = p * np.exp(logits@u)
            return (m@ys)/m.sum()
        step = np.eye(d)*2.e-5
        close(D, np.array([(obs(t)-obs(-t))/(4.e-5) for t in step]).T)
        eps, beta, h = .01, 2.25, .16
        V = Sigma+eps*np.eye(j)
        Q = D.T@np.linalg.solve(V,D)
        assert np.linalg.eigvalsh(C-Q).min() >= -1.e-9
        A = np.eye(d)+Q/(beta*h)
        M = np.linalg.inv(A)
        assert np.linalg.matrix_rank(np.eye(d)-M,tol=1.e-9) <= j
        assert np.trace(Q)**2 <= j*np.linalg.norm(C)**2+1.e-8
        for length in [1,d//2,d]:
            g = np.arange(length)
            cut = np.linalg.inv(A[np.ix_(g,g)])
            restricted = D[:,g]
            lhs = restricted@cut@restricted.T
            assert np.linalg.eigvalsh(beta*h*V-lhs).min() > -1.e-8
            wrong = M[np.ix_(g,g)]
            assert np.linalg.eigvalsh(wrong-cut).min() > -1.e-8
            incorrect += np.linalg.eigvalsh(beta*h*V-restricted@wrong@restricted.T).min() < -1.e-7
            J = rng.normal(size=restricted.shape)
            charge = np.trace(J@Q[np.ix_(g,g)]@J.T)
            assert np.sum(J*restricted)**2 <= np.trace(V)*charge+1.e-8
            count += 1
    assert incorrect >= 1
    return count, int(incorrect)


def relative(rng):
    count = 0
    for n, modes, rep in product([4,8,12],[1,3,5],range(24)):
        p = rng.random(n)
        p /= p.sum()
        w = rng.exponential(size=(n,modes))
        if rep%2:
            w[w<.7] *= .001
        mass = w.sum(axis=1)
        l = p@mass
        tilted = p[:,None]*w/l
        theta = tilted.sum(axis=0)
        tiltU = tilted.sum(axis=1)
        D = np.sum(tiltU*np.log(tiltU/p))
        info = np.sum(tilted*np.log(tilted/(tiltU[:,None]*theta)))
        total = np.sum(tilted*np.log(tilted/(p[:,None]*theta)))
        close(total,D+info)
        assert l*D <= np.max(mass)/math.e+1.e-9
        assert info <= math.log(modes)+1.e-9
        C = rng.random((n,modes))*5
        C = np.log(1+(2/3)*C/(p@C))*192
        close(p@np.exp(C/192),5/3)
        assert np.sum(tilted*C) <= 192*(total+math.log(5/3))+1.e-9
        count += 1
    return count


def audit():
    common()
    rng = np.random.default_rng(203021)
    print('SL1-32 scalars',elementary(),'finite trace tests',transfer(rng),
          'S^3 exact moments',moments(), 'metrics, reversed failures',metric(rng),
          'weighted entropy',relative(rng))


if __name__ == '__main__':
    if sys.argv[1:] not in ([], ['--lean']):
        raise SystemExit('usage: python3 -IB check.py [--lean]')
    audit()
    if sys.argv[1:]:
        lean()
