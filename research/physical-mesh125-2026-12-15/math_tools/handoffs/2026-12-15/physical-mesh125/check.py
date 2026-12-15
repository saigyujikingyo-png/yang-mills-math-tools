"""Finite checks for MH. Original Wilson input and limiting estimates are not inferred."""
from pathlib import Path
from fractions import Fraction as F
import itertools as it
import os
import re
import subprocess
import sys
import numpy as np

BASE = Path(__file__).resolve().parent


def certify():
    md = (BASE / "README.md").read_text()
    assert sorted(map(int, re.findall(r"\\tag\{MH(\d+)\}", md))) == list(range(1, 14))
    for link in re.findall(r"\]\((\.\./.*?)\)", md):
        assert (BASE / link).is_file(), link


def table_rows():
    # All exact binary experiments. Reset to a shared arm with probability h/3.
    count = 0
    for r, a, b, h in it.product(range(1, 8), range(8), range(8), range(4)):
        p = [F(r, 8), 1 - F(r, 8)]
        v = abs(p[0] - F(1, 2))
        c = [[F(x, 7), 1-F(x, 7)] for x in (a, b)]
        t = F(h, 3)
        pi = [sum(p[i] * c[i][x] for i in range(2)) for x in range(2)]
        pred = [max(range(2), key=lambda i: p[i] * c[i][x]) for x in range(2)]
        e = 1 - sum(p[pred[x]] * c[pred[x]][x] for x in range(2))
        P, Q, R = {}, {}, {}
        for x, y in it.product(range(2), repeat=2):
            Q[x,y] = sum(p[i] * c[i][x] * c[i][y] for i in range(2))
            R[x,y] = pi[x] * pi[y]
            P[x,y] = (1-t)*Q[x,y] + (t*pi[x] if x == y else 0)
        tau = sum(abs(P[j]-Q[j]) for j in P)/2
        m2 = sum(Q[j]**2/R[j] for j in R if R[j])
        m1 = sum(p[i]*c[i][x]**2/pi[x] for x in range(2) if pi[x] for i in range(2))
        assert m2 <= m1 <= 2*(1-e+v)
        remaining, psi = F(1,2), F(0)
        for j in sorted((j for j in R if R[j]), key=lambda j: -P[j]/R[j]):
            weight = min(remaining, R[j])
            psi += weight*P[j]/R[j]
            remaining -= weight
        assert 1-3*e-v <= psi and max(psi-tau, 0)**2 <= m2/2
        for out in it.product(range(2), repeat=2):
            w = sum(P[x,y] for x,y in P if out[x] != out[y])
            vi = abs(sum(pi[x] for x in range(2) if out[x]==0) - F(1,2))
            assert e <= 2*(w+tau)+2*v+vi
        for bnd in (1, 2, 5, 17):
            assert sum(min(P[j],bnd*R[j]) for j in P) == min(
                sum(bnd*R[j] if j in cut else P[j] for j in P)
                for cut in it.chain.from_iterable(it.combinations(P,k) for k in range(5)))
        count += 1
    print("MH2–5,13:",count,"exact experiments")


def center():
    rng = np.random.default_rng(12502)
    count = 0
    for n in [1,2,4,7,9]:
        size = 4*n
        indices = np.arange(size)
        perms = [indices ^ k for k in range(4)]
        proj = sum(np.eye(size)[p] for p in perms)/4
        for _ in range(48):
            u = np.exp(5*rng.normal(size=(size, size)))
            p = sum(u[np.ix_(v,v)] for v in perms)
            p /= p.sum()
            pc, pa = p.sum(axis=1), p.sum(axis=0)
            V = p/np.sqrt(np.outer(pc,pa))
            D = V@V.T
            assert np.max(np.abs(proj@D-D@proj)) < 1e-12
            m = int(rng.integers(2,size+1))
            # Arbitrary compressed labels, typically not closed under the group.
            idx = rng.integers(0,m,size=size)
            idx[:m] = rng.permutation(m)
            E = np.eye(m)[idx]*np.sqrt(pc[:,None])
            E /= np.linalg.norm(E,axis=0,keepdims=True)
            K = E.T@D@E
            val = np.trace(K@K)/m
            vals = np.linalg.eigvalsh(proj@D@proj)
            for j in [1,2,3,12]:
                left = np.trace(E.T@proj@np.linalg.matrix_power(D,2*j)@E)
                assert left+1e-10 >= m*val**j/4
                for theta in [.125,.25,.5,.75,.9375]:
                    rank = np.sum(vals>theta)
                    assert left <= rank+(m-rank)*theta**(2*j)+1e-10
            count += 1
    print("MH6:",count,"non-equivariant compressions")


def lists():
    rng = np.random.default_rng(12503)
    count = 0
    for m in (4,7,11,27):
        for _ in range(64):
            n = 3*m
            p = rng.uniform(.8,1.2,size=m)
            p /= p.sum()
            nu = np.exp(rng.normal(size=(m,n))*4)
            nu /= nu.sum(axis=1,keepdims=True)
            pi = p@nu
            pi0 = rng.uniform(size=n)
            pi0 /= pi0.sum()
            a = np.minimum(pi,pi0)/pi
            phi = rng.integers(m,size=m)
            Q = nu.T@(p[:,None]*nu)
            f = (Q > rng.uniform(.5,10)*np.outer(pi0,pi0)).astype(float)
            g = f*np.outer(a,a)
            err = np.abs(pi-pi0).sum()
            assert np.sum(g*Q)+err+1e-12 >= np.sum(f*Q)
            assert pi@g@pi <= pi0@f@pi0+1e-12
            score = g@nu.T
            w = p[:,None]*nu
            for k in (1,m//2,m-1):
                order = np.argsort(-score,axis=1)[:,:k]
                inside = np.any(phi[order][:,:,None]==phi[None,None,:],axis=1)
                miss = np.sum(w.T*(~inside))
                assert miss <= 1-np.sum(f*Q)+err+2*m/k*(pi0@f@pi0)+1e-10
                count += 1
    print("MH12:",count,"lists with merged classes and common parts")


def blocks():
    # t=1,2,3 fixed closed circle. T_1=I*(1-k^-4)+P0*k^-4.
    for k in range(2, 201):
        m = k*k
        a = 1-F(1,k**4)
        Z = 1+(m-1)*a**3
        off = (1-a)*(1-a*a)/(m*m*Z)
        match = 1-m*(m-k)*off
        assert match >= 1-F(3,k**4)
        assert (1-match)/(1-F(1,k)) <= 1
        assert match/k <= F(1,k)
    print("MH separation: 199 exact, strictly positive semigroups")


if __name__ == "__main__":
    certify()
    table_rows()
    center()
    lists()
    blocks()
    for other in ("weave","unilateral","corner"):
        folder = BASE.parent/("physical-"+other+"125")
        print("Checking",folder.name,flush=True)
        subprocess.run([sys.executable,"-I","-B","check.py"],cwd=folder,
                       env={**os.environ,"OPENBLAS_NUM_THREADS":"1"},check=True)
