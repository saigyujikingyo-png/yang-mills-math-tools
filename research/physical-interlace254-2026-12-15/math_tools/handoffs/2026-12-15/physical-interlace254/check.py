"""Offline checks of the ILC finite estimates. No production sampling."""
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
    results = re.findall(r"'Interlace254\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Interlace254\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 23
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)








def adj(x):
    return x.conj().T


def hs(x):
    return np.linalg.norm(x)


def polar_tests():
    rng = np.random.default_rng(13791)
    nums = 0
    for d, n in product(range(2, 7), range(1, 6)):
        for rep in range(9):
            def mat(l):
                return rng.normal(size=(l,l)) + 1j*rng.normal(size=(l,l))
            w = mat(n*d)
            W = w + adj(w)
            eig, U = np.linalg.eigh(W)
            pos = (U * np.maximum(eig, 0)) @ adj(U)
            neg = (U * np.maximum(-eig, 0)) @ adj(U)
            b = (neg + pos).reshape(n,d,n,d).trace(axis1=0,axis2=2)
            bd = np.kron(np.eye(n), b)
            for y in (pos, neg):
                assert np.linalg.eigvalsh(n*bd-y).min() >= -1e-10
            ew, U = np.linalg.eigh(b)
            inv = np.kron(np.eye(n), (U*(ew**(-.5))) @ adj(U))
            L = inv @ neg @ inv
            assert np.linalg.norm(bd@L)**2 <= n**1.5*hs(b)*hs(neg)+1e-9
            M = mat(d)
            A = np.kron(np.eye(n), M+adj(M))
            A /= np.linalg.norm(A,ord=2)
            def cost(T):
                return np.vdot(T, T-A@T@A).real
            assert cost(W) + 1e-7 >= cost(pos) + cost(neg)
            # Block transpose on the right. The full inner product must be positive.
            X0 = mat(n*d)
            X = X0 @ adj(X0)
            value = np.trace(L @ bd @ X @ bd)
            blocks = L.reshape(n,d,n,d)
            xb = X.reshape(n,d,n,d)
            both = sum(np.trace(adj(b @ blocks[i,:,j,:]) @ xb[i,:,j,:] @ b)
                       for i,j in product(range(n),repeat=2))
            np.testing.assert_allclose(value, both, rtol=1e-10, atol=1e-7)
            assert value.real >= -1e-8
            nums += 1
    print("ILC5-11 dense block tests", nums)


def transpose_tests():
    for d in range(2,13):
        omega = np.eye(d).reshape(-1)
        state = np.outer(omega,omega)
        trans = state.reshape((d,)*4).transpose(0,3,2,1).reshape(d*d,d*d)
        for v, sign in [(state,1),(trans,-1)]:
            eig = np.linalg.eigvalsh(v)
            if sign == 1:
                assert eig.min() >= -1e-10
            else:
                assert sum(eig < -.5) == d*(d-1)//2
                anti = np.zeros(d*d)
                anti[1],anti[d] = 1,-1
                assert np.array_equal(v @ anti, -anti)
        if d%2 == 0:
            J = np.kron(np.eye(d//2), [[0,1],[-1,0]])
            assert np.trace(np.kron(J,J) @ trans) == -d
    print("ILC21-23 partial transpose in dimensions 2..12")


def loop_tables():
    # Additive labels on a finite circle, or on a product of two such circles.
    # Delta group-law constraint is an abstract data table, not the Wilson law.
    count = pairs = neg = 0
    for a,b in product(range(1,9),range(1,9)):
        Z = list(product(range(a),range(b)))
        N = a*b
        inv = np.array([Z.index((-x%a,-y%b)) for x,y in Z])
        U = np.array([[np.exp(2j*math.pi*(i*k/a+j*l/b)) for k,l in Z]
                      for i,j in Z])/math.sqrt(N)
        np.testing.assert_allclose(adj(U)@U,np.eye(N),atol=1e-11)
        np.testing.assert_allclose(U[inv], U.conj(),atol=1e-11)
        for i,j in Z:
            if 2*i%a or 2*j%b:
                continue
            tau = np.array([Z.index(((x+i)%a,(y+j)%b)) for x,y in Z])
            signs = np.array([round(math.cos(2*math.pi*(i*k/a+j*l/b))) for k,l in Z])
            np.testing.assert_allclose(U[tau], U*signs, atol=1e-11)
            fixed = lambda p: int(sum(p==np.arange(N)))
            assert fixed(inv) - fixed(inv[tau]) == 2*sum(
                (inv==np.arange(N)) & (signs==-1))
            assert N - fixed(tau) == 2*sum(signs==-1)
            count+=1
        rng = np.random.default_rng(193*a+712*b)
        f = rng.normal(size=(5,N))
        coeff = f@U
        coeff = coeff.reshape(5,a,b)
        cov = np.fft.ifft2(abs(coeff)**2,axes=(-2,-1)).real.reshape(5,N)
        # Positive arm q_i: draw c uniform; report c and c+i.
        T = np.array([adj(U)@np.diag(x)@U for x in cov])
        assert np.max(abs(T.imag))<1e-10 and T.real.min()>=-1e-10
        for q in range(N):
            for w in range(N):
                i,j = Z[q]
                k,l = Z[w]
                z = Z.index(((k-i)%a,(l-j)%b))
                assert np.allclose(T[:,q,w],abs(coeff[:,Z[z][0],Z[z][1]])**2/N)
                pairs += 1
        neg += int(cov.min() < 0)
    assert neg >= 50
    print("ILC25-29 center choices, ordered atom pairs, signed data",
          count,pairs,neg)


if __name__ == "__main__":
    assert sys.argv[1:] in ([], ["--lean"])
    polar_tests()
    transpose_tests()
    loop_tables()
    if "--lean" in sys.argv:
        lean()
    print("ILC254 finite audit passed")
