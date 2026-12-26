"""Independent deterministic finite checks for RT. No Wilson sampling."""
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
    results = re.findall(r"'Return207\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Return207\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 32
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)

def close(x, y, scale=3.e-9):
    assert np.allclose(x, y, atol=scale, rtol=scale), (x, y)


def size(A, m):
    return np.sum(np.linalg.svd(A, compute_uv=False)**(2*m))**(1/(2*m))


def odd(A, m):
    return A @ np.linalg.matrix_power(A.T @ A, m-1)


def odd_as_density(A, m, l, r):
    return odd(A, m) / np.sqrt(l[:, None]*r[None, :])


def test_chain(rng):
    tally = step = subs = 0
    for i in range(120):
        n = 2+i%4
        dims = rng.integers(2, 6, n+1)
        # Several letter-conditioned, inhomogeneous chains. Propagate both outer laws.
        d = [rng.uniform(.01, 2, size=(a,b))**4 for a,b in zip(dims,dims[1:])]
        l, r = [rng.random(dims[0])+.03], [rng.random(dims[-1])+.03]
        for a in d:
            l.append(l[-1]@a)
        for a in reversed(d):
            r.insert(0,a@r[0])
        z = l[0]@r[0]
        mu = [a*b/z for a,b in zip(l,r)]
        p = [l[j][:,None]*a*r[j+1][None,:]/z for j,a in enumerate(d)]
        A = [a/np.sqrt(mu[j][:,None]*mu[j+1][None,:]) for j,a in enumerate(p)]
        orig = np.linalg.multi_dot(A)
        close(orig*np.sqrt(np.outer(mu[0],mu[-1])),
              l[0][:,None]*np.linalg.multi_dot(d)*r[-1][None,:]/z)
        B = [x/np.sqrt(mu[j][:,None]*mu[j+1][None,:]) for j,x in enumerate(A)]
        end = orig/np.sqrt(np.outer(mu[0],mu[-1]))
        for j,x in enumerate(A):
            close(p[j].sum(0), mu[j+1])
            close(p[j].sum(1), mu[j])
            for m in range(1,n+2):
                y = odd_as_density(x,m,mu[j],mu[j+1])
                close(y@mu[j+1],np.ones(dims[j]))
                close(mu[j]@y,np.ones(dims[j+1]))
                mask = rng.random(x.shape)**2
                if i%2:
                    mask = (mask > .4).astype(float)
                assert size(mask*x,m)**(2*m) <= np.sum(p[j]*y*mask**(2*m))+1.e-9
                assert size(x/y**(1/(2*m)),m) <= 1+1.e-10
                step += 1
        # Compare the full discrete path sum with the two-end contraction.
        probs, endij = [], []
        for inds in product(*[range(int(a)) for a in dims]):
            probs.append(np.prod([d[j][a,b] for j,(a,b) in
                enumerate(zip(inds,inds[1:]))])*l[0][inds[0]]*r[-1][inds[-1]]/z)
            endij.append(inds)
        close(sum(probs),1.)
        tally += len(probs)
        ids = np.array(endij).T
        joint = end[ids[0],ids[-1]]
        laws = [[(i,m) for i in J] for m in range(1,n+1)
                for J in __import__('itertools').combinations(range(n),m)]
        if n>=3:
            laws += [[(0,2),(1,3),(2,6)]]
        for pattern in laws:
            T = A.copy()
            weight = np.sqrt(joint)
            for j,m in pattern:
                y = odd_as_density(A[j],m,mu[j],mu[j+1])
                T[j] = A[j]/y**(1/(2*m))
                weight = weight/y[ids[j],ids[j+1]]**(1/(2*m))
            out = np.linalg.multi_dot(T)
            close(probs@weight, np.sum(out*np.sqrt(end*np.outer(mu[0],mu[-1]))))
            assert probs@weight <= np.linalg.norm(out)+1.e-10 <= 1+1.e-9
            subs += 1
    print("RT1–12 paths, masked moments, selected products",tally,step,subs)


def kl(p, q):
    return np.sum(p*np.log(p/q))


def test_dual(rng):
    runs = configurations = 0
    for j in range(90):
        a,b = 2+j%2,2+(j//2)%2
        B = rng.uniform(.08,1.3,(a,b))**1.8
        for m in (1,2,3,4):
            # Create the original truth from the cyclic measure of a test table.
            # With counting measure as ambient space there is no base factor here.
            T = B/size(B,m)
            p = T*odd(T,m)
            u,v = p.sum(1), p.sum(0)
            H = np.sqrt(np.outer(u,v))
            K = p/H
            close(p.sum(),1)
            r = odd_as_density(K,m,u,v)
            I = kl(p,H*H)
            cost = 2*m*np.sum(p*np.log(K/T))
            assert -1.e-9 <= cost <= min(I,np.sum(p*np.log(r)),
                    2*m*math.log(size(K,m))) + 1.e-8
            G = rng.uniform(.2,1.25,(a,b))
            G = G/size(G,m)
            J = 2*m*np.sum(p*np.log(K/G))
            uu = np.asarray(list(product(range(a), repeat=m)))
            vv = np.asarray(list(product(range(b), repeat=m)))
            A = np.repeat(uu,len(vv),axis=0)
            D = np.tile(vv,(len(uu),1))
            F = np.roll(A,-1, axis=1)
            def cycle(W):
                return np.prod(W[A,D]*W[F,D],axis=1)
            c, e = cycle(T), cycle(G)
            close([c.sum(),e.sum()],[1,1])
            for l in range(m):
                for LL in (A,F):
                    tab = np.zeros_like(p)
                    np.add.at(tab,(LL[:,l],D[:,l]),c)
                    close(tab,p)
            base = np.prod(u[A]*v[D],axis=1)
            close(cost,2*m*I-kl(c,base))
            close(J-cost,kl(c,e))
            # Tensor additivity and the coarse-law test via the compressed operator.
            T2 = np.kron(T,T)
            close(size(T2,m),1.)
            close(T2*odd(T2,m),np.kron(p,p))
            grouped = np.arange(a) % 2
            L = np.eye(2)[grouped].T
            reduced = L@p
            root = np.sqrt(np.outer(L@u,v))
            Tc = (L@(T*H))/root
            assert size(Tc,m) <= 1+1.e-9
            assert 2*m*kl(reduced,Tc*root) <= cost+1.e-9
            runs += 1
            configurations += len(c)
    print("RT13–19 dual tables, cycles",runs,configurations)


def test_red():
    cases = 0
    for q,d in [(2,1),(2,2),(3,1),(3,2),(4,1),(5,1)]:
        w = 2**d
        N = w**q
        states = np.asarray(list(product(range(w), repeat=q)))
        A = (states[:,None,:]==states[None,:,0,None]).sum(-1)*w/(q*N)
        B = np.ones_like(A)/N
        P = (states[:,None,0]==states[None,:,0]).astype(float)*w/N
        close(A.T@A,B+(P-B)/q)
        for noise in (0.,.001,.4):
            for op in (A,A.T):
                T = (1-noise)*op+noise*B
                close(np.linalg.svd(T,compute_uv=False)[1],(1-noise)/math.sqrt(q))
                for m in range(1,7):
                    close(odd(T,m),B+q**(1-m)*(1-noise)**(2*m-1)*(op-B))
                    cases += 1
    n = 0
    for q in range(2,75):
        N = q**q
        for k in range(1,q+1):
            t = F(N,q**k)
            pair = F((N//q)*(N//q-1),N*(N-1))**k
            var = t+N*(N-1)*pair-t*t
            assert 0 <= var <= t
            if q >= 8 and 2*k <= q:
                assert t/2 > k*q+3*q
            n += 1
    print("RT20–23 odd transfers, exact survival counts",cases,n)


def main():
    path = Path(__file__).resolve().parent
    paper = (path/'README.md').read_text()
    labels = list(map(int,re.findall(r'\\tag\{RT(\d+)\}',paper)))
    assert labels==list(range(1,24))
    refs = re.findall(r'\]\(([^)]+)\)',paper)
    assert all((path/f).is_file() for f in refs)
    rng = np.random.default_rng(207083)
    test_chain(rng)
    test_dual(rng)
    test_red()
    if '--lean' in sys.argv:
        lean()

if __name__ == '__main__':
    main()
