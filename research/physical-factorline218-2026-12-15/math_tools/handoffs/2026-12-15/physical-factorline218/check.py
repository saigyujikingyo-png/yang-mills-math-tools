"""Independent deterministic finite checks for FL. No Wilson sampling."""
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
    results = re.findall(r"'Factorline218\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Factorline218\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 55
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)

def close(x, y, scale=3.e-9):
    assert np.allclose(x, y, atol=scale, rtol=scale), (x, y)

from itertools import permutations, combinations
from functools import lru_cache


@lru_cache(maxsize=None)
def perms(m):
    return tuple(permutations(range(m)))


def enumerate_lists():
    """Exact integer FL2–8 sums over marked arrays. The visible table can contain ties."""
    count = 0
    for n in range(1, 6):
        orders = np.array(perms(n), dtype=int)
        oo = np.arange(n)
        for a, b, c, d in ((5, 1, 1, 5), (7, 2, 1, 4), (1, 1, 1, 1),
                           (1, 11, 7, 1), (5, 3, 4, 2)):
            w = np.array([[a, b], [c, d]], dtype=np.int64)
            z = int(w.sum())
            base = np.outer(w.sum(axis=1), w.sum(axis=0))
            for num, den in ((1, 3), (1, 1), (3, 2), (2, 1), (7, 2)):
                cap = den*w*z <= num*base
                s = 1 if n <= 3 or num == 1 else 2
                fac = [0]*(n+1)
                ratio = F(0)
                high = 0
                collision = F(0)
                crossed = F(0)
                total = 0
                for nl in range(n+1):
                    for nr in range(n+1):
                        i = np.arange(n) < nl
                        j = np.arange(n) < nr
                        mult = math.comb(n, nl)*math.comb(n, nr)
                        src = i.astype(int)[:, None]
                        tgt = j.astype(int)[None, :]
                        W = w[src, tgt]
                        weights = W[oo, orders].prod(axis=1)
                        light = cap[src, tgt]
                        Z = int(weights.sum())
                        table = np.einsum('k,kij->ij', weights, orders[:, :, None] == oo)
                        assert np.all(table.sum(axis=0) == Z)
                        assert np.all(table.sum(axis=1) == Z)
                        J = np.argsort(table, axis=1)[:, -s:]
                        inc = (orders[:, :, None] == J).any(axis=2)
                        yes = (inc & light[oo, orders]).sum(axis=1)
                        for k in range(n+1):
                            fac[k] += mult*sum(int(weights[t])*math.comb(int(u), k)
                                               for t, u in enumerate(yes))
                        high += mult*int(table[~light].sum())
                        total += mult*Z
                        collision += F(mult*sum(int(x)**2 for x in table.flat), Z)
                        crossed += F(mult*sum(int(x)*(Z-int(x)) for x in table[~light]), Z)
                        ratio += F(mult*sum(int(x)**2 for x in table[light]), Z)
                        count += len(weights)
                assert total == math.factorial(n)*z**n
                assert F(high, n*total) == F(int(w[~cap].sum()), z)
                assert collision == high+ratio-crossed
                for k, v in enumerate(fac):
                    assert v*den**k*math.factorial(k) <= total*math.comb(n, k)*(num*s)**k
                assert crossed <= F(n*total*(n-1)*den, num)
                assert float(ratio/(n*total)) <= 4/math.log(5)*math.sqrt(num/(den*n))
    print('FL2-8 integer orbit count', count)


def information(pi, norm):
    return np.where(pi > 0, pi * np.log(np.maximum(pi / norm, 1.e-100)), 0.).sum()


def leak(rng):
    """FL5/16 and FL17: finite three-variable environment, exact marginalization."""
    count = 0
    for _ in range(36):
        W = rng.integers(1, 16, (2, 2, 2)).astype(float)
        Q = rng.integers(1, 7, (2,)).astype(float)
        Q /= Q.sum()
        j = W*Q[None, None, :]
        j /= j.sum()
        xy = j.sum(axis=2)
        pur = j / xy[..., None]
        p = (j*(pur/Q)).sum()-1
        for K in [1, 2, 3, 4]:
            columns = np.array(list(product(range(2), repeat=K)))
            qa = Q[columns].prod(axis=1)
            score = W[:, :, columns].mean(axis=-1)
            tab = qa * score
            tab /= tab.sum()
            close(tab.sum(axis=2), xy)
            true_list = (pur / Q)[:, :, columns].mean(axis=3)
            close(true_list*xy[..., None]*qa, tab)
            cost = information(tab, xy[..., None]*qa)
            assert cost <= p/K+3.e-14
            R = 0.
            A = 0.
            D = 0.
            L = 0.
            for x, y, a, b in product(range(2), repeat=4):
                vote = np.stack([np.outer(tab[x, a], tab[y, b]),
                                 np.outer(tab[x, b], tab[y, a])]) / 2
                prior = vote.sum(axis=(1,2))
                pa = prior/prior.sum()
                weight = vote.sum(axis=0)
                post = vote/weight
                joint = np.stack([np.outer(score[x, a], score[y, b]),
                                  np.outer(score[x, b], score[y, a])])
                close(joint/joint.sum(axis=0), post)
                R += (post*vote).sum()
                A += (prior*pa).sum()
                D += (weight*(post-pa[:,None,None])**2).sum()
                L += information(vote, weight*pa[:,None,None])
                count += 2*len(qa)**2
            close(R-A, D)
            assert 0 <= D and L <= 2*cost+1.e-12
    print('FL5/16-20 hidden candidate positions', count)


def law_finite(rng):
    tests = 0
    for size in (2, 3, 4, 5):
        n = size*size
        for p in (0.02, 0.1, 0.15, 0.65, 0.93, 0.99):
            for depth in range(1, 5):
                A = rng.integers(1, 100, (size, size))
                B = rng.integers(1, 100, (size, size))
                a = (A/A.sum()).flatten()
                b = (B/B.sum()).flatten()
                x = p*a+(1-p)*b
                y = p*a/x
                e = information(np.stack([p*a,(1-p)*b]), np.stack([p*x, (1-p)*x]))
                assert e <= math.log(2)+1.e-9
                res = np.stack([y, 1-y])
                close((x*res).sum(axis=1), [p,1-p])
                for mm in [1, 2, 3, 5]:
                    for t in (p, 1/p, 2., 10.):
                        c = n*mm*t
                        tail = [math.comb(n, k)*(mm*t)**k/math.factorial(k) for k in range(n+1)]
                        assert math.log(sum(tail)) <= 2*math.sqrt(c)+1.e-12
                        tests += 1
    for j in range(2, 150):
        n = j*j
        x = sum(F(math.comb(n-1, k), (1+(j-1)*j**6)**k)*math.factorial(k+1)
                for k in range(1, min(n, 24)))
        u = F(n, j**6)
        assert x < 1/(1-u)**2-1 <= 3*u
        for B in (1, 2, 5):
            n = B*j*j
            a = (1/j)*(1-1/n)**(n-1)
            assert a >= math.exp(-1)/j-1.e-13
            tests += 1
    print('FL4/10 finite comparisons', tests)


def quat(a, b):
    a = np.asarray(a)
    b = np.asarray(b)
    s = a[..., 0] * b[..., 0] - (a[..., 1:]*b[..., 1:]).sum(axis=-1)
    xyz = (a[..., :1]*b[..., 1:] + b[..., :1]*a[..., 1:] +
           np.cross(a[..., 1:], b[..., 1:]))
    return np.concatenate([s[..., None], xyz], axis=-1)


def star(a):
    return a*np.array([1., -1., -1., -1.])


def unit(rng, shape):
    a = rng.normal(size=(*shape, 4))
    return a/np.linalg.norm(a, axis=-1, keepdims=True)


def faces(u, ij):
    res = []
    for i, j in combinations(range(4), 2):
        left = quat(u[:, i], u[:, j, ij[:, i]])
        right = quat(u[:, j], u[:, i, ij[:, j]])
        res.append((left*right).sum(axis=-1))
    return np.array(res)


def four_d(rng):
    T = 0
    for dims in ((4, 4, 3, 4), (4, 6, 4, 3), (6, 8, 4, 4)):
        coords = np.array(list(product(*(range(x) for x in dims))))
        V = len(coords)
        N = 5
        t, x, _, _ = coords.T
        ij = np.array([np.ravel_multi_index(((coords+e) % dims).T, dims)
                       for e in np.eye(4, dtype=int)]).T
        U = unit(rng, (N,4,V))
        key = np.zeros((N,V,4))
        key[...,0] = 1.
        key[:,t==1] = U[:,0,t==0]
        key[:,t==dims[0]-1] = star(U[:,0,t==dims[0]-1])
        A = quat(quat(key[:,None], U), star(key[:,ij.T]))
        close(faces(A,ij), faces(U,ij), 1.e-13)
        close(A[:,0,(t==0)|(t==dims[0]-1)], np.array([1.,0.,0.,0.]))
        inv = quat(quat(star(key[:,None]), A), key[:,ij.T])
        close(inv,U,1.e-13)
        for ell in range(2, dims[1]-1):
            Fmask = np.zeros((4,V),dtype=bool)
            Fmask[1] = (t==0)&(x<ell)
            Fmask[2:] = (t==0)&(x>0)&(x<ell)
            fixed = np.zeros_like(Fmask)
            fixed[0] = (t==0)|(t==dims[0]-1)
            hidden = ~(Fmask|fixed)
            touched = np.zeros_like(Fmask,dtype=int)
            mf = []
            nf = []
            for i,j in combinations(range(4),2):
                left = np.arange(V)
                rows = [(i,left),(j,ij[:,i]),(i,ij[:,j]),(j,left)]
                a = sum(Fmask[g,h].astype(int) for g,h in rows)
                c = sum(hidden[g,h].astype(int) for g,h in rows)
                assert np.all(c[a>0] <= 1)
                for g,h in rows:
                    np.add.at(touched[g], h, (a>0)&hidden[g,h])
                mf.append(a>0)
                nf.append((a>0)&(c>0))
            assert touched.max() == 1
            assert sum(touched[i].sum() for i in range(4)) == np.sum(nf)
            wall = np.zeros_like(Fmask)
            wall[[0,2,3]] = (x==0)|(x==ell)
            assert (touched*(~wall)).sum() == 2*Fmask.sum()
            reps = np.broadcast_to(A[:1],A.shape).copy()
            reps[:,hidden] = A[:,hidden]
            f = faces(reps,ij)
            W = ~np.array(mf)
            for _ in range(12):
                sh = np.argsort(rng.random((N,4,V)), axis=0)
                sh[:,wall&(x==0)] = np.arange(N)[:,None]
                sh[:,wall&(x==ell)] = rng.permutation(N)[:,None]
                B = np.take_along_axis(reps, sh[...,None], axis=0)
                g = faces(B,ij)
                close((f-g).sum(axis=1)[~W],0.,2.e-13)
                close((f-g).sum(), (f-g).sum(axis=1)[W].sum(), 5.e-11)
                T += f.size
    print('FL12-13 exact graph audit and SU2 exposed face comparisons',T)

def hopf(d):
    p, weights = np.polynomial.legendre.leggauss((d+2)//2)
    p = ((p+1)/2)[:,None,None]
    angle = np.arange(d+1)*2*math.pi/(d+1)
    x = np.sqrt(p)*np.exp(1j*angle[None,:,None])
    y = np.sqrt(1-p)*np.exp(1j*angle[None,None,:])
    x,y = np.broadcast_arrays(x,y)
    z = np.stack([x.real,x.imag,y.real,y.imag],axis=-1).reshape(-1,4)
    return z, np.repeat(weights/2/(d+1)**2,(d+1)**2)


def integrals(rng):
    tests = 0
    # SU2 normalized Haar moments by independent radial integration
    p,w = np.polynomial.legendre.leggauss(120)
    a = (p+1)*math.pi/2
    sq = np.sin(a)**2*w
    def partition(t):
        return np.dot(np.exp(t*np.cos(a)),sq)
    for d in range(2,18):
        z,u = hopf(d)
        c = unit(rng,())
        a1 = z@c
        for i in range(d+1):
            close(u@(a1**i),sq@np.cos(a)**i,4.e-14)
            tests += 1
    err = 0.
    for beta in (0.,.25,.5,1.,2.,4.):
        s = math.ceil((14*beta+math.log(512)) / math.log(2))
        z,u = hopf(s)
        for _ in range(10):
            x = unit(rng,())
            v = unit(rng,())
            w = unit(rng,())
            j = rng.choice(len(u),p=u)
            R = quat(x,star(z[j]))
            U = quat(R,z)
            close(U[j],x,1.e-13)
            tilted = u*np.exp(beta*(U@v))
            C = tilted.sum()
            close(C,partition(beta),3.e-12)
            A = (tilted/C)@np.exp(6*beta*(U@w))
            B = partition(np.linalg.norm(beta*v+6*beta*w))/partition(beta)
            err = max(err,abs(math.log(A/B)))
            tests += 1
            assert abs(math.log(A/B)) < 1./64
    print('FL26a Hopf moments and tilted rules',tests, 'log error', '%.3g'%err)


def discrete_gauss(rng):
    C = 0
    err = 0.
    for m in (1.,5.,15.,32.):
        for _ in range(8):
            # A one-angle positive model, keeping a free outside endpoint
            A = rng.normal(0, 1, (5,4))
            def value(s):
                z,u = np.polynomial.legendre.leggauss(s)
                phi = (1+z)*math.pi/2
                a = u*np.sin(phi)
                a /= a.sum()
                B = (A * np.array([1.,.5,.25,.25]))@np.stack(
                    [np.cos(phi),np.sin(phi),np.cos(2*phi),np.sin(2*phi)])
                B = B.reshape(1,5,s)
                D = np.exp(B*m)
                E = np.stack([D,D**.4],axis=2).reshape(5,2,s)
                P = E/E.sum(axis=(0,1))[None,None,:]
                J = P.sum(axis=0)[None,:,:]*P.sum(axis=1)[:,None,:]
                L = P/J
                scores = []
                for b in (-300.,-10.,-1.,0.,1.,10.,300.):
                    f = L/(L+math.exp(b))
                    g = math.exp(b)/(L+math.exp(b))
                    scores += [(P*f).sum(axis=(0,1))@a,(P*g).sum(axis=(0,1))@a]
                return np.log(scores)
            a = value(252)
            b = value(360)
            delta = np.max(np.abs(a-b))
            assert delta < 3.e-4, (m,delta)
            C += len(a)
            err = max(err,delta)
    print('FL22-26 moving thresholds, paired readouts',C,'log difference','%.4g'%err)


def ribbon(rng):
    count = 0
    for _ in range(27):
        S = rng.integers(1,14,(2,2,3)).astype(float)
        U = rng.integers(1,14,(2,2,3)).astype(float)
        for m in (1.,2.,3.):
            A,B = S**m,U**m
            W = A*B
            W /= W.sum(axis=(1,2))[:,None,None]
            for z in range(2):
                E = 0.
                Q = 0.
                P = W[z]
                J = np.outer(P.sum(axis=1),P.sum(axis=0))
                for i,j,a,b in product(range(2),range(3),range(2),range(3)):
                    r = A[z,i,b]*A[z,a,j]/(A[z,i,j]*A[z,a,b])
                    t = B[z,i,b]*B[z,a,j]/(B[z,i,j]*B[z,a,b])
                    s = P[i,j]*P[a,b]*P[i,j]/J[i,j]
                    E += s*r*t
                    Q += s*min(1,r)*min(1,t)
                    count += 1
                close(E,1.)
                assert Q <= 1+1.e-12
    print('FL27 full-return reflection factors', count)


def main():
    assert sys.argv[1:] in ([],['--lean'])
    rng = np.random.default_rng(218453)
    enumerate_lists()
    leak(rng)
    law_finite(rng)
    four_d(rng)
    integrals(rng)
    discrete_gauss(rng)
    ribbon(rng)
    if '--lean' in sys.argv:
        lean()
    print("PASS Factorline218")


if __name__ == '__main__':
    main()
