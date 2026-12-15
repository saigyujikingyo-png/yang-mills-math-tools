#!/usr/bin/env python3
"""Independent finite controls for CT1–32. No samples of the Wilson measure."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import exp, log, sqrt
from pathlib import Path
from random import Random
import subprocess
import sys

import numpy as np


def require(p, context):
    if not p:
        raise AssertionError(context)


def close(x, y, context):
    require(abs(float(x) - float(y)) < 3e-10, (context, x, y))


def dist(x, y):
    return sum(abs(a-b) for a, b in zip(x, y)) / 2


def normalize(x):
    return [F(v, sum(x)) for v in x]


def swap_experiment():
    rng = Random(502)
    mcount = states = 0
    for n in range(1, 7):
        words = list(product(range(2), repeat=n))
        for k in range(16):
            px = normalize([rng.randrange(1, 50) for _ in words])
            root = np.sqrt(np.asarray(px, dtype=float)).reshape((2,) * n)
            two = np.multiply.outer(root, root)
            total = 0.
            for mask in product(range(2), repeat=n):
                j = [i for i, b in enumerate(mask) if b]
                c = [i for i, b in enumerate(mask) if not b]
                perm = [i+b*n for i,b in enumerate(mask)] + [i+(1-b)*n for i,b in enumerate(mask)]
                q = np.transpose(two, perm)
                left = np.transpose(root, j+c).reshape(1 << len(j), -1)
                rho = left @ left.T
                overlap = np.sum(two*q)
                tv = np.abs(two**2-q**2).sum()/2
                tv1 = np.abs(left**2-np.outer((left**2).sum(1),(left**2).sum(0))).sum()/2
                close(overlap, (rho**2).sum(), "CT8 swap identity")
                require(overlap + tv >= 1-1e-12 and tv1 <= tv+1e-12, "CT2")
                total += overlap
                mcount += 1
            # Construct an actual product by discarding all but the first
            # Schmidt term successively. The same induction works for it.
            v, retained = root.copy(), 1.
            for depth in range(n-1):
                _, sv, V = np.linalg.svd(v.reshape(2, -1), full_matrices=False)
                retained *= sv[0]**2
                v = V[0].reshape((2,)*(n-1-depth))
            require(3*total/(1 << n) <= 2+retained**2+1e-10, "CT8")
            states += 1
    for j in range(2, 121):
        m = j*j
        d = F(1, j)
        require(2*d*(1-d) <= 2*d, "swap")
        require((1-d)**m+d**m < F(1, j), "true marginal obstruction")
    print("CT1–8:", states, "states,", mcount, "mask swaps, 119 rare mixtures")


def product_distribution(q, n):
    return np.array([np.prod([q[t] for t in v]) for v in product(range(len(q)), repeat=n)])


def selected():
    # Exchangeability only holds before the joint event. Selection may
    # distinguish measures arbitrarily. It is fixed as we vary the tests.
    rng = Random(358)
    checks = 0
    for k in range(1, 13):
        for trial in range(12):
            alpha, beta = normalize([rng.randint(1, 8), rng.randint(1, 8)])
            q = [normalize([rng.randint(1, 11), rng.randint(1, 11)]) for _ in range(2)]
            P = np.array([product_distribution(list(map(float,v)), k) for v in q])
            g = np.array([rng.random() for _ in range(1 << k)])
            row_weight = [float(alpha), float(beta)]
            w = np.diag(row_weight)@P*g
            fitted = w.sum(1)@np.array(q, dtype=float)
            single = (w.sum(0).reshape((-1, 2))).sum(0)
            sym = np.zeros(2)
            ids = np.array([t.bit_count()/k for t in range(1 << k)])
            sym[1] = w.sum(0)@ids
            sym[0] = w.sum()-sym[1]
            require(dist(sym, fitted) <= .5/sqrt(k)+1e-12, "CT9 mean")
            require(dist(single, fitted) <= dist(single, sym)+.5/sqrt(k)+1e-12, "CT9 shift")
            close(sum(fitted), w.sum(), "CT9 weights")
            checks += 1
    print("CT9–13:", checks, "selected laws with test-independent masses")


def marginal(table, keys):
    result = defaultdict(F)
    for word, w in table.items():
        result[tuple(word[i] for i in keys)] += w
    return result


def table_value(table, i):
    return table[tuple(i)]


def exact_ratios():
    rng = Random(35951)
    n = 0
    for T in range(31):
        letters = list(product(range(2), repeat=5))
        P, R = [{a:b for a,b in zip(letters,normalize([rng.randrange(1, 25) for _ in letters]))}
                for _ in range(2)]
        # 0=M, 1=D1, 2=E, 3=D2, 4=U
        cache = {}
        for t in [P, R]:
            for mask in range(32):
                keys = tuple(i for i in range(5) if (mask >> i)&1)
                cache[id(t), mask] = keys, marginal(t, keys)
        def get(t, mask):
            keys, values = cache[id(t), mask]
            return table_value(values, [a[i] for i in keys])
        def rho(mask):
            return get(P, mask)
        def r(mask):
            return get(R, mask)
        def I(j,k,c=0):
            return r(j|k|c)*r(c)/r(j|c)/r(k|c)
        for a in letters:
            prod = (r(15)/rho(15))*(rho(15)*rho(16)/rho(31))*(rho(31)*rho(16)/rho(19)/rho(28))
            prod *= (rho(19)/rho(16)/r(3))*(rho(28)/rho(16)/r(12))
            require(prod == I(3, 12), "CT17")
            require(prod == I(1, 4, 10)*I(2,8)*I(1,8,2)*I(4,2,8), "CT16")
            require(I(1,2,12) == I(1,4,10)/I(1,4,8)*I(1,2,8), "CT23")
            n += 1
    print("CT14–17 and CT23:", n, "exact likelihood factorizations")


def toy_components():
    # Independent modules with a one-time pad distributed over a chain
    # of private signs. M and E are independent before all signs are known.
    n = 0
    for d in range(1,7):
        for q in range(2,7):
            rate = F(1, q*d+1)
            words = list(product(range(2), repeat=d+2))
            P = {x:(rate if sum(x)%2 else (1-rate))/2**(d+1) for x in words}
            require(sum(P.values()) == 1, "normalization")
            for mask in range(1 << d):
                if mask == (1 << d)-1:
                    continue
                inds = [0,1]+[2+i for i in range(d) if mask & (1 << i)]
                pp = marginal(P, inds)
                require(set(pp.values()) == {F(1,2**len(inds))}, "all holes")
                n += 1
            measured = sum(float(w)*log(float(w*2**(d+2))) for w in P.values())
            single = log(2)+float(rate)*log(float(rate))+float(1-rate)*log(float(1-rate))
            close(measured, single, "CT19")
            for m in [2,3,6,17]:
                tot = 0.
                from math import comb
                for k in range(m+1):
                    p = rate**k*(1-rate)**(m-k)
                    tot += comb(m,k)*float(p)*log(float(2**m*p))
                close(tot, single*m, "tensor value")
    print("CT18–26:", n, "proper masks, 120 product informations")


def bridge_check():
    sample = Random(12)
    cnt = 0
    for u, j in product(range(1,9), range(3,18)):
        # Fix Z, enumerate the conditional law of the gap B, and keep
        # a nontrivial extra degree of freedom in the conditionally resampled path.
        H = np.array([[sample.randint(1,25) for _ in range(j)] for _ in range(u+1)], dtype=float)
        p = np.array([float(v) for v in normalize([sample.randint(1,12) for _ in range(u+1)])])
        k = H/H.sum(1, keepdims=True)
        joint = k*p[:, None]
        i = np.log(k/(p@k))
        v = np.sqrt(k)
        ind = (p@v)@(p@v)
        K = k@((joint/joint.sum(0)).T)
        adj = (K.T*p[None,:])/p[:,None]
        close(np.einsum("i,ij,ik,jk->", p, adj@K, v, v), np.sum(p[:,None]*(K@v)**2), "CT29")
        close(np.sum(p[:,None]*(K@v)**2)-ind, np.sum(p[:,None]*(K@(v-p@v))**2), "CT29 loss")
        b = j%(u+1)
        a = (b+1)%(u+1)
        l = np.arange(j)
        l2 = (l+1)%j
        X = H[a, l]*H[b, l2]/(H[a, l2]*H[b, l])
        close(np.abs(np.log(X)-(i[a,l]+i[b,l2]-i[b,l]-i[a,l2])).max(), 0, "CT27")
        for cut in [.25,1.,1.5]:
            large = joint[i >= cut].sum()
            require(sqrt(ind) <= exp(-cut/2)+sqrt(max(0., 1-large))+1e-10, "CT29 cut")
        cnt += 1
    # Integrated mixed derivative without a direct term
    z,w = np.polynomial.legendre.leggauss(32)
    for _ in range(22):
        a,b,c = [np.asarray([sample.uniform(-1.,1.) for _ in range(7)]) for _ in range(3)]
        p = np.exp(c+a*z[:,None,None]+b*z[None,:,None])
        p /= p.sum(axis=-1,keepdims=True)
        cov = p@(a*b)-(p@a)*(p@b)
        close(w@cov@w, sum(i*j*log(np.exp(c+a*i+b*j).sum()) for i,j in product((-1,1),repeat=2)), "CT28")
    print("CT27–29:", cnt, "finite bridges, 22 conditional covariance integrals")


def prefix_experiment():
    rng = Random(77421)
    count = paths = 0
    for n in range(2, 7):
        states = np.array(list(product((0, 1), repeat=n)))
        for run in range(6):
            size = 3 + run
            p = np.asarray([[rng.randrange(1, 32) for _ in range(size)] for _ in states], float)
            p /= p.sum()
            gain = np.log(p/(p.sum(1)[:,None]*p.sum(0)))
            local = np.zeros_like(p)
            total = np.zeros_like(p)
            fractions_of_bits = np.zeros(n)
            local_max = np.full_like(p, -np.inf)
            def descend(ind, left, depth):
                nonlocal paths
                if not left:
                    require(len(ind) == 1, "leaf")
                    paths += 1
                    return
                # Branch-specific order chosen only from the previously exposed bits.
                i = rng.choice(left)
                jp = np.stack([p[ind[states[ind,i]==k]].sum(0) for k in range(2)])
                mass = jp.sum()
                jp /= mass
                prod = jp.sum(1)[:,None]*jp.sum(0)
                lr = np.log(jp/prod)
                fractions_of_bits[depth] += mass*np.sum(lr*jp)
                log_joint = np.log(jp)
                cross = log_joint[:,:,None,None]+log_joint[None,None,:,:]
                cross -= log_joint[:,None,None,:] + log_joint.T[None,:,:,None]
                close(np.sum(cross*jp[:,:,None,None]*jp[None,None,:,:]),
                      2*np.sum((jp-prod)*lr), "CT32 Jeffreys")
                for k in range(2):
                    dest = ind[states[ind,i] == k]
                    local[dest] += lr[k]
                    total[dest] += np.maximum(0.,lr[k]-.01)
                    local_max[dest] = np.maximum(local_max[dest], lr[k])
                    descend(dest,[j for j in left if j != i],depth+1)
            descend(np.arange(len(states)),list(range(n)),0)
            close(np.abs(local-gain).max(), 0., "CT30 adaptive chain")
            close(fractions_of_bits.sum(), (p*gain).sum(), "CT30 conditional")
            require((gain<=n*local_max+1e-12).all(), "CT30 worst actual")
            require((total>=np.maximum(gain-n*.01,0.)-1e-12).all(), "CT31 clipping")
            count += 1
    print("CT30–32:",count,"adaptive tables,",paths,"paths")


if __name__ == "__main__":
    swap_experiment()
    selected()
    exact_ratios()
    toy_components()
    bridge_check()
    prefix_experiment()
    sys.stdout.flush()
    for name in ("axis", "defect", "shape"):
        sub = Path(__file__).resolve().parent.parent / ("physical-" + name + "127")
        subprocess.run([sys.executable, "-B", "check.py"], cwd=sub, check=True)
