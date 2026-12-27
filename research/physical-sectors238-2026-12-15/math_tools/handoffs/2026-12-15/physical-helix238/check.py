"""Deterministic checks for EHX. No production fields or remote data."""
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import comb, exp, sqrt
from pathlib import Path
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
    libraries = sorted((core / '.lake' / 'packages').glob('*/.lake/build/lib/lean'))
    assert libraries, "Mathlib cache required for --lean"
    source = here / 'Audit.lean'
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libraries)))
    r = subprocess.run(['elan', 'run', release, 'lean', '-j2',
                        '-DwarningAsError=true', str(source)], env=env, text=True,
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    print(r.stdout, end='')
    r.check_returncode()
    result = re.findall(r"'Helix238\.(\w+)' depends on axioms: \[([^\]]+)\]", r.stdout)
    result += [(n, '') for n in re.findall(
        r"'Helix238\.(\w+)' does not depend on any axioms", r.stdout)]
    names = re.findall(r'^theorem (\w+)', source.read_text(), re.MULTILINE)
    assert len(result) == len(names) == 42
    assert sorted(n for n, _ in result) == sorted(names)
    assert all(not a or set(a.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, a in result)


rng = np.random.default_rng(238_440)
errors = defaultdict(float)
counts = defaultdict(int)


def check(name, x, y=0, le=False):
    values = np.asarray(x) - y
    residual = np.maximum(values, 0) if le else np.abs(values)
    err = float(np.max(residual))
    assert np.isfinite(err) and err < 4.e-10, (name, err)
    errors[name] = max(err, errors[name])
    counts[name] += int(residual.size)


def bound(name, x, y):
    check(name, x, y, True)


def enumerate_square():
    # Each bond has integer weight 2 for agreement and 1 otherwise. An
    # ordinary square computed directly, then by two slant layers at a time.
    n = 4
    spins = (np.arange(1 << (n*n))[:, None] >> np.arange(n*n) & 1).reshape(-1,n,n)
    hits = sum((spins == np.roll(spins, 1, axis=axis)).sum(axis=(1,2))
               for axis in [1, 2])
    weight = np.left_shift(1, hits)
    count = int(weight.sum())
    boundary = spins.diagonal(axis1=1, axis2=2) @ (1 << np.arange(n))
    states = (np.arange(1 << n)[:, None] >> np.arange(n) & 1)
    shift = np.roll(states, n//2, axis=1) @ (1 << np.arange(n))
    common = (states[:, None, :] == states[None, :, :]).sum(axis=2)
    side = (states[:, None, :] == np.roll(states, 1, axis=1)[None, :, :]).sum(axis=2)
    half = np.left_shift(1, common + side)
    k = half @ half.T
    assert np.array_equal(k[shift], k[:, shift])
    seam = (k @ k)[:,shift]
    assert int(np.trace(seam)) == count
    assert int(np.trace(k @ k)) != count
    hx, ht = spins[:,0,:].sum(axis=1) >= 3, spins[:,:,0].sum(axis=1) >= 3
    assert np.any(hx != ht)
    for y in range(1 << n):
        mask = boundary == y
        assert int(weight[mask].sum()) == seam[y,y]
        assert weight[mask & hx].sum() == weight[mask & ht].sum()
    # EHX15, exact equality of one-cut posteriors, no equality of indicators.
    mis = sum(min(weight[(boundary == y) & hx].sum(), weight[(boundary == y) & ~hx].sum())
              for y in range(1 << n))
    assert mis >= weight[hx & ~ht].sum() > 0
    print('square', len(spins), 'direct / twisted', count, 'untwisted', np.trace(k @ k))
    for m in (3, 4):
        weights = {}
        for s in product((-1,1), repeat=m):
            w = 1
            for a, b in zip(s, s[1:] + (-s[0],)):
                w *= 3 if a == b else 1
            weights[s] = w
        pp = Fraction(sum(w for s,w in weights.items() if s[1] == -s[-1] == 1),
                      sum(weights.values()))
        corr = Fraction(sum(-w*s[1]*s[-1] for s,w in weights.items()), sum(weights.values()))
        assert pp == (Fraction(5,28) if m == 3 else Fraction(1,4))
        assert corr == 4*pp - 1
        print('seam countertest', m, pp, corr)


def geometry():
    # Check folds, the two sides of every xt face, and true deck translation.
    total = 0
    for n in (4,8,12,16,20,24,32):
        def cut(x,t):
            u = (x-t) % n
            v = (2*t+u) % (2*n)
            return u, v
        images = set()
        for x,t in product(range(n), repeat=2):
            u,v = cut(x,t)
            images.add((u,v))
            assert ((u+v)//2 % n, (v-u)//2 % n) == (x,t)
            assert cut(t+u,x-u) == (u,v)
            assert cut(x+1,t+1) == (u,(v+2) % (2*n))
            assert cut(x+1,t)[0] == (u+1) % n and cut(x,t+1)[0] == (u-1) % n
            assert cut(x+n//2, t+n//2) == (u,(v+n) % (2*n))
            assert cut(x+1,t)[1] == (v+1 + n*(u==n-1)) % (2*n)
            total += 1
        assert len(images) == n*n
    for _ in range(200):
        a,b = rng.normal(size=(2,4))
        a /= np.linalg.norm(a)
        b /= np.linalg.norm(b)
        beta = rng.uniform(.1,12.)
        check('EHX2', beta * ((a+b) @ (a+b))/2 - 2*beta, -beta*(1-a @ b))
    # EHX19. At all four kinds of boundary links account for start-point
    # and midpoint offsets, including one layer of adjacent plaquettes.
    for s in range(128, 1025):
        d = s//8
        h = max(1, d//8)
        assert 4*h+2 < d
        for side in (-1,1):
            for offset in (-1,0,1):
                x = side*2*d + offset
                assert abs(x)+1 < s and abs(x) > d+4*h
                t = side*2*s + offset
                assert min(abs(x0-t) for x0 in (-2*d-1, 2*d+1)) > s+1
    print('faces / tall boxes', total, 897)


def exact_interpolation():
    # Integer coefficients of T_j(2x-1) and the full binomial expansion.
    polys = [[1],[-1,2]]
    for n in range(2,73):
        p = [0]*(n+1)
        for i,a in enumerate(polys[-1]):
            p[i] -= 2*a
            p[i+1] += 4*a
        for i,a in enumerate(polys[-2]):
            p[i] -= a
        polys.append(p)
    total = 0
    for L in range(1,73):
        p = [0]*(L+1)
        terms = 0
        for d in range(L+1):
            weight = (1+(d>0))*comb(2*L,L+d)
            terms += weight
            for i, c in enumerate(polys[d]):
                p[i] += c*weight
            assert sum(map(abs,p)) <= 7**d * 4**L
            assert float(1-Fraction(terms, 4**L)) <= 2*exp(-d*d/L)
            total += 1
        assert p == [0]*L+[4**L]
    grid = 0
    for g in range(8,401):
        for d in range(1,g//8+1):
            h = g//(4*d)
            for tau in (g,g+1,g+h,2*g-1,7*g+4):
                L = d + (tau-g+h-1)//h
                start = tau-h*L
                assert g <= 2*start and start + d*h <= g
                assert 8*d*tau >= g*L and h >= 1
                grid += 1
    print('exact Chebyshev truncations / step triples', total, grid)


class Chain:
    """Symmetric positive transfer and a commuting nontrivial involution."""
    def __init__(self, n, c):
        self.n = n
        self.j = np.arange(n)[::-1]
        x = rng.exponential(1., (n,n))
        a = x.T @ x + np.diag(rng.uniform(.3,2.,n))
        a = (a + a[self.j][:,self.j])/2
        rate = rng.uniform(.002,.6)
        self.k = (1-rate)*np.eye(n) + rate*a/np.linalg.eigvalsh(a)[-1]
        diag = np.diag(np.linalg.matrix_power(self.k,c))
        self.C = float(diag.sum())
        self.mu = diag/self.C
        self.outer = self.mu[:,None]*self.mu[None,:]
        assert self.k.min() > 0 and np.linalg.eigvalsh(self.k)[0] > 0

    @lru_cache(maxsize=300)
    def step(self, j, twisted=False):
        a = np.linalg.matrix_power(self.k, j)
        if twisted:
            a = a[:, self.j]
        return a/np.sqrt(self.outer)

    def mass(self, m):
        return float(self.mu @ np.diag(self.step(m,True)))


def kernel_test():
    ncase = 0
    for n in range(2,8):
        for g in (8,17,32,64,127):
            c = max(1, g//4)
            model = Chain(n,c)
            C,mu,outer = model.C,model.mu,model.outer
            for twisted in (True, False):
                for _ in range(10):
                    D = rng.uniform(size=(n,n)) * rng.binomial(1,.6,size=(n,n))
                    def f(s):
                        return float(np.sum(outer * D * model.step(s,twisted)))
                    for s in ((g+1)//2, (g+1)//2+2, g-1, g):
                        u = model.step(s,twisted)
                        h = D*u
                        Q = float(np.sum(outer*h*u))
                        r = float(np.sum(outer*h*((h*mu) @ model.step(g-s))))
                        Z = np.trace(np.linalg.matrix_power(model.k, 3*s-g))
                        bound('EHX6', u, C)
                        bound('EHX7', f(s)**4, C*C*f(g))
                        bound('EHX8-Q', Q**2, Z*r)
                        bound('EHX8-r', r, C*f(g))
                    for t in (g+1, 2*g+3):
                        d = g//8
                        bound('EHX9', f(t), 7**d*sqrt(C)*f(g)**.25
                              + 2*sqrt(C)*exp(-d*g/(8*t)))
                    ncase += 1
    print('kernel tests', ncase)


def glue_test():
    different, zero = 0,0
    for n,l,r in product((2,3,4,5), (0,1,8,11), range(14)):
        a,b,g = 3+r%5,4+r%6,8+2*r
        model = Chain(n,1)
        k,mu,C = model.step,model.mu,model.C
        m = a+b+l+g
        Z = model.mass(m)
        z,x,y,w = np.indices((n,)*4)
        A = k(a)[z,x]
        L = k(l)[x,y]
        B = k(b)[y,w]
        T = k(g+b,True)[z,y]
        U = k(g+a,True)[w,x]
        H = k(g+a+b,True)[x,y]
        weight = mu[z]*mu[x]*mu[y]*mu[w]
        base = A*L*B
        P = weight*base*k(g,True)[z,w]/Z
        P0 = weight*base*T*U/H/Z
        check('EHX11-sum', [P.sum(),P0.sum()], 1.)
        check('EHX11-left', P.sum(axis=3), P0.sum(axis=3))
        check('EHX11-right', P.sum(axis=0), P0.sum(axis=0))
        left = P.sum(axis=3,keepdims=True)
        right = P.sum(axis=0,keepdims=True)
        mid = P.sum(axis=(0,3),keepdims=True)
        check('independent', left*right, P0*mid)
        different += float(np.abs(P-P0).sum()) > 1.e-6
        zero += l==0
        event = rng.uniform(0,1,P.shape)
        D = (mu[x]*mu[y]*event*base).sum(axis=(1,2))
        DD = (mu[x]*mu[y]*event*base*T*U).sum(axis=(1,2))
        bound('EHX13-D', D, C)
        bound('EHX13-a', DD, C*C*D)
        bound('EHX13-b', DD, C*C*k(g+2*b,True))
        v = float(np.sum(model.outer*D*k(g+2*b,True)))
        bound('EHX13-int', np.sum(model.outer*DD), C**2*sqrt(v))
        genuine = float((P*event).sum())*Z
        indep = float((P0*event).sum())*Z
        check('EHX11-integral', genuine, np.sum(model.outer*D*k(g,True)))
        for delta in (.05,.3,.6):
            bound('EHX12-first', indep, delta+C*C*sqrt(v)/delta)
        f1 = rng.integers(0,2,(n,n,n,1))
        f2 = rng.integers(0,2,(1,n,n,n))
        target = rng.integers(0,2,(n,n,n,n))
        e1 = float((P*(f1 != target)).sum())
        e2 = float((P*(f2 != target)).sum())
        best = np.minimum((P*target).sum(axis=(0,3)), (P*(1-target)).sum(axis=(0,3))).sum()
        bound('EHX16', best, e1 + (P0*(f1!=f2)).sum())
        bound('EHX16-triangle', (P*(f1 != f2)).sum(), e1+e2)
        if l == 0:
            a1 = np.diag((P*f1).sum(axis=(0,3)))
            a2 = np.diag((P*f2).sum(axis=(0,3)))
            p = float(np.minimum(a1,a2).sum())
            bound('EHX28', p**2,(P0*f1*f2).sum())
    assert different > 0 and zero > 0
    print('conditional gluing', 4*4*14, 'one-cut', zero, 'changed law', different)


def graph_test():
    """EHX31--34, interleaved insertions. Include jointly read, nonfactored scores."""
    ncase, additions = 0, 0
    for m in range(2,6):
        for n in (2,3):
            for rep in range(4):
                model = Chain(n,1)
                k,mu,C = model.step,model.mu,model.C
                starts = np.arange(m)*13 + 3
                ends = starts+3
                M = int(ends[-1]+3)
                # Node 0 is the root. Each adjacent pair of nodes bounds one readout.
                states = np.indices((n,)*(2*m+1),dtype=np.int16).reshape(2*m+1,-1)
                y = states[0]
                volume = mu[states].prod(axis=0)
                words = []
                for color in (0,1):
                    slots = [q for i in range(color,m,2) for q in (2*i+1,2*i+2)]
                    idx = np.ravel_multi_index(tuple(states[slots]), (n,)*len(slots))
                    table = rng.uniform(size=n**len(slots))
                    if rep % 2:
                        table = (table > .45).astype(float)
                    words.append(table[idx])
                def arc_weight(which):
                    result = np.ones_like(volume)
                    last, time = 0, 0
                    for i in which:
                        u,v = 2*i+1,2*i+2
                        result *= k(int(starts[i]-time))[states[last],states[u]]
                        result *= k(int(ends[i]-starts[i]))[states[u],states[v]]
                        last,time = v,ends[i]
                    result *= k(int(M-time),True)[states[last],y]
                    return result
                cycles = [arc_weight(range(i,m,2)) for i in (0,1)]
                weight = cycles[0]*cycles[1]*words[0]*words[1]
                W = [np.bincount(y, weights=volume*cycles[i]*words[i],
                                 minlength=n)/mu for i in (0,1)]
                check('EHX31', np.sum(volume*weight), np.sum(mu*W[0]*W[1]))
                bound('EHX31-CS', np.sum(mu*np.minimum(*W))**2,np.sum(volume*weight))
                ordinary = arc_weight(range(m))
                check('ordinary trace', np.sum(volume*ordinary), model.mass(M))
                for i in range(m-1):
                    z = states[2*i+2]
                    w = states[2*i+3]
                    g = int(starts[i+1]-ends[i])
                    tau = int(starts[i+1]+ends[i])
                    B = C**(2*m+2+i)
                    D = np.bincount(n*z+w, weights=volume*weight,
                                    minlength=n*n).reshape(n,n)/model.outer
                    bound('EHX32-a', D, B)
                    bound('EHX32-b', D, B*k(tau))
                    G = np.sum(volume*weight)
                    check('partial contraction', G, np.sum(D*model.outer))
                    bound('EHX32-CS', (G/B)**2, np.sum(model.outer*(D/B)*k(tau)))
                    weight *= k(g)[z,w]
                    swapped = np.sum(volume*weight)
                    check('EHX33-step', swapped/B, np.sum(model.outer*D*k(g))/B)
                    additions += 1
                joint = np.sum(volume*ordinary*words[0]*words[1])
                bound('EHX34', np.sum(volume*weight)/C**m, joint)
                ncase += 1
    print('two-colour cycles / missing edges', ncase, additions)


def swap_test():
    """Two true replicas on a positive nearest-neighbour ring. The integrated
    exchange score only uses the four remaining seam endpoints."""
    n = 12
    bits = np.arange(2**n,dtype=np.int32)
    rows = (bits[:,None] >> np.arange(n)) & 1
    weights = rng.uniform(.1,1.,(n,2,2))
    p = np.prod(weights[np.arange(n),rows,np.roll(rows,-1,axis=1)],axis=1)
    p /= p.sum()
    def code(slots):
        return rows[:,slots] @ (1 << np.arange(len(slots)))
    previous = None
    levels = []
    for h in (2,1):
        cuts = [3-h,3+h,9-h,9+h]
        keep = [x for x in range(n) if all(abs(x-j)>=h for j in (3,9))]
        middle = sum(1<<i for i,x in enumerate(keep) if 3<=x<9)
        keys, mapping = code(keep), code(cuts)
        endpoint = np.bincount(mapping, weights=p)
        z = np.bincount(keys, weights=p)
        ii = np.arange(len(z),dtype=np.int32)
        i,j = ii[:,None],ii[None,:]
        mask = (i^j) & middle
        w = z[i]*z[j]
        wc = z[i^mask]*z[j^mask]
        q = (w-wc)/(w+wc)
        # Coarsen to seam endpoints. Their marginal may be used for this
        # comparison because it is a true Markov ring and whole middle arc.
        representatives = np.zeros(len(z),dtype=np.int32)
        representatives[keys] = bits
        a,b = mapping[representatives[i]],mapping[representatives[j]]
        flip = (a^b) & 0b0110
        u,v = endpoint[a]*endpoint[b],endpoint[a^flip]*endpoint[b^flip]
        check('EHX22-walls',q,(u-v)/(u+v))
        check('EHX22-odd',q+q[i^mask,j^mask])
        check('EHX22-proj',np.sum(w*q),np.sum(w*q**2))
        levels.append(float(np.sum(w*(1-q)**2)))
        if previous is not None:
            oldslots,oldq = previous
            oldkey = code(oldslots)[representatives]
            coarse = oldq[oldkey[i],oldkey[j]]
            check('EHX23-telescope',np.sum(w*(q-coarse)**2),levels[0]-levels[1])
        previous = (keep,q)
    assert 0 < levels[1] < levels[0] < 1
    for r in range(2,14):
        for _ in range(25):
            weights = rng.uniform(.01,1.,r)
            weights /= weights.sum()
            q = 1 - (r/np.sum(1/weights))/weights
            check('cycle-orthogonal',q.sum())
            check('cycle-project',weights @ (q**2),weights @ q)
            bound('cycle-amplitude',np.abs(q),r-1)
    print('two projected seam levels', levels)


def stack_check():
    # Entropy upper bound for the probability square root of a tilted
    # periodic transfer with the actual seam. Use a shift-invariant event.
    count = 0
    for n,m in ((2,8),(2,12),(3,6),(4,4)):
        nodes = np.indices((n,)*m).reshape(m,-1)
        for _ in range(10):
            model = Chain(n,1)
            k,j = model.k,model.j
            w = np.prod(k[nodes[:-1],nodes[1:]],axis=0)*k[nodes[-1],j[nodes[0]]]
            check('EHX25-trace',w.sum(),model.mass(m))
            jumps = ((nodes[:-1]!=nodes[1:]).sum(axis=0)+(nodes[-1]!=j[nodes[0]]))
            chosen = w*(jumps<=1)
            assert chosen.sum()>0
            f = np.sqrt(np.bincount(nodes[0],weights=chosen,minlength=n)/chosen.sum())
            for site in nodes[1:]:
                check('EHX25-stationary',np.bincount(site,weights=chosen,minlength=n)
                      /chosen.sum(),f*f)
            check('EHX25-seam',f,f[j])
            B = np.log(np.trace(np.linalg.matrix_power(k,m//2))/chosen.sum())
            bound('EHX25', (m//2)*(1-f@k@f),B)
            count += 1
    print('tilted common slice checks',count)



def mark_pair_test():
    # Distinct reversed marks on one twisted chain with identical single-site
    # posteriors. Retain full bridge data, including endpoints and interior.
    n,m = 4,8
    states = np.indices((n,)*m).reshape(m,-1)
    observed = 0
    for _ in range(7):
        model = Chain(n,1)
        k,j = model.k,model.j
        dst = np.vstack((states[1:],j[states[0]]))
        q = np.prod(k[states,dst],axis=0)
        phi = np.zeros((n,n))
        phi[0,1] = phi[3,2] = 1
        flow = np.sum(phi[states,dst]-phi[dst,states],axis=0)
        marks = [q*(flow>=0),q*(flow<=0)]
        p = marks[0].sum()
        check('pair-mass',marks[1].sum(),p)
        assert np.any(marks[0]!=marks[1]) and p>0
        f = np.sqrt(np.bincount(states[0],weights=marks[0]/p,minlength=n))
        B = np.log(np.trace(np.linalg.matrix_power(k,m//2))/p)
        for mark in marks:
            for i in range(m):
                check('pair-posterior',np.bincount(states[i],weights=mark/p,minlength=n),
                      f**2)
        for s in range(1,m//2+1):
            each = B/((m//2)//s)
            shape = (n,)*(s+1)
            keys = np.ravel_multi_index(tuple(states[:s+1]),shape)
            nodes = np.indices(shape).reshape(s+1,-1)
            path_weights = f[nodes[0]]*np.prod(k[nodes[:-1],nodes[1:]],axis=0)*f[nodes[-1]]
            P = [np.bincount(keys,weights=mark/p,minlength=n**(s+1)) for mark in marks]
            w = path_weights.sum()
            score = rng.uniform(size=len(path_weights))
            v = path_weights @ score
            for law in P:
                pos = law>0
                kl = law[pos] @ np.log(law[pos]/path_weights[pos])
                bound('EHX27a',kl,each)
                bound('EHX27c',law @ (1-score),each+np.log(np.e*w-(np.e-1)*v))
                observed += 1
            bound('EHX27b',np.sum(np.abs(P[0]-P[1]))**2/4,2*(each+np.log(w)))
            affinity = np.sqrt(P[0]*P[1]).sum()
            bound('EHX30b',max(0.,2*np.exp(-each)/w-1),affinity)
            success = (P[0]>0).astype(float)
            bound('EHX27d',P[1] @ (1-success), np.e*each)
            joint_pass = success * (P[1]>0)
            for law in P:
                bound('EHX30f', affinity**2,law @ joint_pass)
            for q in range(1,(m-1)//s+1):
                g = m-q*s
                Bg = np.log(np.trace(np.linalg.matrix_power(k,g))/p)
                bound('EHX30b-g',max(0.,2*np.exp(-Bg/q)/w-1),affinity)
    print('full path comparisons',observed)


def private_test():
    # Conditional labels Y, public refinements A and private fair bits.
    # H=W can make E(ZW|Y) as small as a^2, even with no budget loss.
    half = Fraction(1,2)
    assert half*half == Fraction(1,4) < half
    assert sum(half*w*(1-w) for w in (0,1)) == 0
    total = 0
    for _ in range(400):
        mu = rng.dirichlet(np.ones(5))
        weights = rng.dirichlet(np.ones(4),size=5)
        h = rng.uniform(size=(5,4))
        z = h+(1-h)*rng.uniform(size=h.shape)
        a = np.sum(weights*h,axis=1)
        p = mu@a
        # W=H at a private Bernoulli draw with conditional mean h.
        mixed = np.sum(weights*z*h,axis=1)
        shared = np.sum(weights*z,axis=1)
        bound('EHX30a-Jensen',a**2,mixed)
        bound('EHX30a-cubic',p**3,mu@(shared*mixed))
        bound('EHX30a-quartic',p**4,mu@(mixed**2))
        # Unequal public scores and private errors, with an explicit deficit.
        z,w = rng.uniform(size=(2,*h.shape))
        err = np.maximum(h-z,0)+np.maximum(h-w,0)
        bound('EHX30a-loss',h**2,z*w+err)
        bound('EHX30a-sum',a**2,np.sum(weights*(z*w+err),axis=1))
        base = rng.dirichlet(np.ones(len(mu)))
        R = mu/base
        for d1,d2 in ((1,1),(1,2),(2,2)):
            x,y = (mixed if d==2 else shared for d in (d1,d2))
            bound('EHX31-sharp',p**(d1+d2),base@(R**2*x*y))
            total += 1
    print('private mark powers',total)
    # O and the public field A are nonnested. Each mark is a private
    # Bernoulli draw with exact success probability p, averaged over A,O.
    for _ in range(160):
        mu = rng.dirichlet(np.ones(5))
        r = []
        for e in (0,1):
            B = mu[:,None]*rng.dirichlet(np.ones(4),size=5)
            H = rng.uniform(size=B.shape)
            H *= .22/np.sum(H*B)
            if H.max()>1:
                H += .22-H
            p = float((H*B).sum())
            a = (H*B).sum(axis=1)/mu
            h = (H*B).sum(axis=0)/B.sum(axis=0)
            z = h + (1-h)*rng.uniform(size=4)
            # With public-only score Z the conditional expectation may
            # be much less than E(H|O). Use W=H in the mixed example.
            t = (B*H/z).sum(axis=1)/mu
            u = (B*H*z).sum(axis=1)/mu
            bound('EHX30c-CS',a**2,u*t)
            bound('EHX30c-public',mu@t,1)
            r.append((a,u))
        affinity = (mu@np.sqrt(r[0][0]*r[1][0]))/p
        for d in ((1,1),(1,2),(2,1),(2,2)):
            U,V = [r[i][d[i]-1] for i in (0,1)]
            bound('EHX30d',p**sum(d)*affinity**4,mu@(U*V))
            if sum(d)==2:
                bound('EHX30d-pure',p**2*affinity**2,mu@(U*V))
    print('nonnested common path cases',160*4)


if __name__ == '__main__':
    assert sys.argv[1:] in ([],['--lean'])
    enumerate_square()
    geometry()
    exact_interpolation()
    kernel_test()
    glue_test()
    graph_test()
    swap_test()
    stack_check()
    mark_pair_test()
    private_test()
    print('numerical checks',sum(counts.values()),'groups',len(counts),
          'max residual',max(errors.values()))
    if '--lean' in sys.argv[1:]:
        lean()
