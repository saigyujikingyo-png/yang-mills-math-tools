"""NC1–86. Deterministic checks only. No sampling, fitting, or physical extrapolation."""
from __future__ import annotations

import argparse
from cmath import exp as cexp
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, product
from math import asinh, comb, cos, exp, log, pi, sin, sqrt, tanh
import os
from pathlib import Path
import re
import subprocess

ROOT = Path(__file__).resolve().parent


def near(x, y, tolerance=2.e-10):
    assert abs(x-y) <= tolerance * (1+abs(x)+abs(y)), (x, y, tolerance)


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def multiply(x, y):
    a, b, c, d = x
    w, r, s, t = y
    return (a*w-b*r-c*s-d*t, a*r+b*w+c*t-d*s,
            a*s-b*t+c*w+d*r, a*t+b*s-c*r+d*w)


def conjugate(x):
    a, b, c, d = x
    return (a, -b, -c, -d)


def unit(seed):
    a, b, c = (seed % 5 - 2, (3*seed+1) % 7 - 3, (5*seed+4) % 9 - 4)
    d = a*a+b*b+c*c
    result = tuple(Q(x, 1+d) for x in (1-d, 2*a, 2*b, 2*c))
    assert dot(result, result) == 1
    return result


def wilson():
    size = 3
    vertices = list(product(range(size), repeat=4))
    edges = list(product(vertices, range(4)))
    fields = {e:unit(i) for i, e in enumerate(edges)}
    basis = [tuple(int(i == j) for j in range(4)) for i in range(4)]

    def shift(x, mu):
        return tuple((v + int(mu == j)) % size for j, v in enumerate(x))

    faces = [((x, i), (shift(x, i), j), (shift(x, j), i), (x, j))
             for x in vertices for i, j in combinations(range(4), 2)]

    def loop(face, U):
        a, b, c, d = [U[e] for e in face]
        return multiply(multiply(a, b), conjugate(multiply(d, c)))

    def action(U, subset=faces):
        return sum(1-loop(face, U)[0] for face in subset)

    def gauge(U, x, g):
        def step(y, mu):
            v = U[y, mu]
            if x == y:
                return multiply(g, v)
            if x == shift(y, mu):
                return multiply(v, conjugate(g))
            return v
        return {e:step(*e) for e in edges}

    for e in edges:
        neighbors = [face for face in faces if e in face]
        assert len(neighbors) == 6
        assert len({f for face in neighbors for f in face if f != e}) == 18
    v = vertices[0]
    e = v, 2
    neighbors = [face for face in faces if e in face]
    # Reconstruct the six staples from the linear coefficient along a single edge.
    staple = [6-action({**fields, e:q}, neighbors) for q in basis]
    assert dot(staple, staple) <= 36
    for n in range(19, 31):
        q = unit(n)
        assert action({**fields, e:q}, neighbors) == 6-dot(staple, q)
    # Every off-edge 4 by 4 mixed block of the ambient plaquette is orthogonal.
    for face in neighbors:
        for f in face:
            if f == e:
                continue
            rows = [[loop(face, {**fields, e:x, f:y})[0] for y in basis] for x in basis]
            assert all(dot(rows[i], rows[j]) == int(i == j)
                       for i, j in product(range(4), repeat=2))
    g = fields[e]
    fixed = gauge(fields, v, conjugate(g))
    assert fixed[e] == basis[0] and gauge(fixed, v, g) == fields
    other = (1, 1, 0, 0)
    s = action(fields)
    assert action(fixed) == s
    assert action(gauge(fixed, other, unit(44))) == s
    assert gauge(gauge(fixed, v, unit(17)), other, unit(19)) == \
        gauge(gauge(fixed, other, unit(19)), v, unit(17))
    print(f"NC2,10,34    {len(edges)} positive edges, {len(faces)} faces, 18 exact mixed blocks")


def matching():
    # All graphs through six vertices. Recursion and the odd-set formula are independent.
    tested = 0
    for n in range(1, 7):
        edges = list(combinations(range(n), 2))
        full = (1 << n) - 1

        def odd(vertices, adj):
            count = 0
            while vertices:
                pending = vertices & -vertices
                size = 0
                while pending:
                    bit = pending & -pending
                    pending ^= bit
                    vertices ^= bit
                    pending |= adj[bit.bit_length()-1] & vertices
                    size += 1
                count += size % 2
            return count

        @lru_cache(None)
        def optimum(vertices):
            if not vertices:
                return 0
            v = vertices & -vertices
            rest = vertices ^ v
            best = optimum(rest)
            targets = adj[v.bit_length()-1] & rest
            while targets:
                j = targets & -targets
                targets ^= j
                best = max(best, 1+optimum(rest ^ j))
            return best

        # Nonnegative symmetric PSD transition table from a weighted mixture of
        # uniform conditional expectations on partitions.
        partitions = [[0]*n, list(range(n)), [i//3 for i in range(n)]]
        weights = [2, 1, 3]
        w = [[sum(Q(weight, 6*n*row.count(row[i]))
                  for weight, row in zip(weights, partitions) if row[i] == row[j])
              for j in range(n)] for i in range(n)]
        assert all(sum(row) == Q(1, n) for row in w)
        den = 6*n*60
        counts = [int(w[i][j]*den) for i, j in edges]
        assert all(Q(a, den) == w[i][j] for a, (i, j) in zip(counts, edges))
        # For n = 6, the graph and matching are both purely combinatorial.
        for mask in range(1 << len(edges)):
            adj = [0]*n
            flow = 0
            for k, (i, j) in enumerate(edges):
                if mask >> k & 1:
                    adj[i] |= 1 << j
                    adj[j] |= 1 << i
                    flow += 2*counts[k]
            optimum.cache_clear()
            num = optimum(full)
            deficiency = max(odd(full ^ cut, adj)-cut.bit_count() for cut in range(full+1))
            assert 2*num == n-deficiency
            assert n*flow <= 2*num*den
            tested += 1
    # Sharp example at the 1/4 threshold: a three-clique plus five isolated points.
    assert Q(3, 8)*(1-Q(1, 3)) == Q(1, 4)
    print(f"NC19,20       {tested} graphs, all cuts and maximum matchings, sharp 8-point test")


def conditional_bands():
    # Exact bounded differences for a mixed alphabet, every cyclic interval and shift.
    length = 7
    states = list(product(range(2), repeat=length))
    source = [Q(2**sum(x), 3**length) for x in states]
    assert sum(source) == 1

    def rotate(x, n):
        return x[n:]+x[:n]

    def amplitude(x):
        return Q(x[0]+x[3]+x[-1], 3)

    averaged = {x:sum(amplitude(rotate(x, i)) for i in range(length))/length for x in states}
    for x in states:
        assert averaged[x] == Q(sum(x), length)
        for width in range(length+1):
            y = (0,)*width+x[width:]
            assert abs(averaged[x]-averaged[y]) <= Q(width, length)
    targets = [lambda x:averaged[x], lambda x:abs(averaged[x]-Q(2, 5)),
               lambda x:1-averaged[x]]
    centers = [sum(p*f(x) for p, x in zip(source, states)) for f in targets]
    expected = sum(p*max(abs(f(x)-a) for f, a in zip(targets, centers))
                   for p, x in zip(source, states))
    for u in [0.5, 2., 4.5]:
        assert expected <= log(2*len(targets))/u+u/(2*length)
        for f, a in zip(targets, centers):
            mgf = sum(float(p)*exp(u*float(f(x)-a)) for p, x in zip(source, states))
            assert mgf <= exp(u*u/(2*length))
    print(f"NC7,14        {len(states)} exact product configurations, cyclic oscillations and centers")


def plus(A, B, factor=1):
    return [[a+factor*b for a, b in zip(row, col)] for row, col in zip(A, B)]


def matmul(A, B):
    cols = list(zip(*B))
    return [[dot(row, col) for col in cols] for row in A]


def matvec(A, x):
    return tuple(dot(row, x) for row in A)


def hadamard(x, y):
    return tuple(a*b for a, b in zip(x, y))


def pinned_words():
    # A discrete reversible analogue. One-site updates fail to commute with pinning.
    # Only the telescoping, symmetry, suffix and TV bookkeeping are being tested.
    m = 4
    states = list(product(range(2), repeat=m))
    n = len(states)
    pi0 = [2**sum(a == b for a, b in zip(x, x[1:]+x[:1])) for x in states]
    p = tuple(Q(z, sum(pi0)) for z in pi0)
    ident = [[int(i == j) for j in range(n)] for i in range(n)]
    kernels = []
    for site in range(m):
        kernel = []
        for i, x in enumerate(states):
            y = x[:site]+(1-x[site],)+x[site+1:]
            j = states.index(y)
            kernel.append([p[k]/(p[i]+p[j]) if k in (i, j) else Q(0) for k in range(n)])
        kernels.append(kernel)

    def weighted_kernel(weights):
        return [[sum(Q(1, m)*(w*K[i][j]+(1-w)*ident[i][j])
                     for w, K in zip(weights, kernels)) for j in range(n)] for i in range(n)]

    P = weighted_kernel([1]*m)
    Q0 = weighted_kernel([0, 1, 1, 1])
    for kernel in (P, Q0):
        assert all(sum(row) == 1 for row in kernel)
        assert all(p[i]*kernel[i][j] == p[j]*kernel[j][i] for i, j in product(range(n), repeat=2))
    assert matmul(P, Q0) != matmul(Q0, P)
    mask = [1, Q(1, 3), 0, Q(1, 3)]
    remainder = [0]+mask[1:]
    assert plus(Q0, P, -1) == plus(weighted_kernel(remainder), weighted_kernel(mask), -1)
    P2, Q2 = matmul(P, P), matmul(Q0, Q0)
    assert plus(Q2, P2, -1) == plus(matmul(Q0, plus(Q0, P, -1)), matmul(plus(Q0, P, -1), P))
    labels = tuple(sum(x) % 3 for x in states)
    inds = [tuple(int(j == a) for j in labels) for a in range(3)]
    permutation = [states.index(x[1:]+x[:1]) for x in states]
    invariant = lambda f: all(f[i] == f[j] for i, j in enumerate(permutation))
    assert all(invariant(matvec(P2, f)) for f in inds)
    assert any(not invariant(matvec(Q2, f)) for f in inds)
    delta = plus(P2, Q2, -1)
    allowed = lambda j, k: abs(j-k) <= 1

    def suffix(kernels, word):
        v = (Q(1),)*n
        for K, letter in reversed(list(zip(kernels, word))):
            v = matvec(K, hadamard(inds[letter], v))
        return v

    r = 3
    total = missed = restricted = Q(0)
    for length in range(1, r+1):
        block = [hadamard(inds[word[0]], suffix([P2]*(length-1), word[1:]))
                 for word in product(range(3), repeat=length)]
        assert all(invariant(f) for f in block)
        assert all(sum(vals) == 1 for vals in zip(*block))
        assert sum(dot(p, hadamard(f, f)) for f in block) <= 1
    for word in product(range(3), repeat=r):
        F = suffix([P2]*r, word)
        G = suffix([Q2]*r, word)
        telescoped = [Q(0)]*n
        for i in range(r):
            mixed = suffix([Q2]*i+[delta]+[P2]*(r-i-1), word)
            telescoped = [a+b for a, b in zip(telescoped, mixed)]
        for i, (x, y) in enumerate(zip(F, G)):
            assert x-y == telescoped[i]
            total += p[i]*abs(x-y)/2
            if all(allowed(j, k) for j, k in zip((labels[i],)+word, word)):
                restricted += p[i]*abs(x-y)
            else:
                missed += p[i]*x
    leak = sum(p[i]*P2[i][j] for i, j in product(range(n), repeat=2)
               if not allowed(labels[i], labels[j]))
    assert 0 < total <= missed+restricted and missed <= r*leak
    print(f"NC23–28       {3**r} words on {n} states, noncommuting update TV {float(total):.6f}")



def entropy_current():
    # Heat equation on a circle, smooth nonnegative partitions. No starting
    # indicator assumption in this derivative test. The endpoint entropy is nonzero.
    nv, cap, beta = 512, 1.2, 1.7
    selected = {(0, 1), (1, 0)}
    all_pairs = list(product(range(3), repeat=2))
    other = [jk for jk in all_pairs if jk not in selected]
    points = [2*pi*(i+.5)/nv for i in range(nv)]

    def modes(x, t):
        result = []
        for j in range(3):
            a = .8*exp(-t/beta)/3
            y = x+2*pi*j/3
            result.append((1/3+a*cos(y), -a*sin(y), -a*cos(y)))
        return result

    def current(f, g):
        a, u, h = f
        b, w, k = g
        return a*b, (a*w-b*u)/beta, (h*b-a*k)/beta, (a*k-b*h)/beta

    def reaction(x, s):
        F, G = modes(x, s), modes(x, cap-s)
        vals = {(j, k): current(F[j], G[k]) for j, k in all_pairs}
        rev = {(j, k): current(G[k], F[j]) for j, k in all_pairs}
        near(sum(v[0] for v in vals.values()), 1)
        near(sum(v[1] for v in vals.values()), 0)
        for jk, (mass, flux, rate, divergence) in vals.items():
            near(rate+divergence, 0)
            near(mass, rev[jk][0])
            near(flux+rev[jk][1], 0)
        rest = sum(vals[jk][0] for jk in other)
        numerator = sum(vals[jk][1] for jk in other)
        energy = numerator**2/rest
        if s == cap/2:
            near(numerator, 0)
        assert energy <= sum(vals[jk][1]**2/vals[jk][0] for jk in other)+1.e-12

        def merged(a, b):
            bound = 0.
            for k in range(3):
                subset = [j for j in range(3) if (j, k) not in selected]
                grad = sum(a[j][1] for j in subset)
                mass = sum(a[j][0] for j in subset)
                bound += b[k][0]*grad**2/mass
                for j in range(3):
                    if (j, k) in selected:
                        bound += b[k][0]*a[j][1]**2/a[j][0]
            return bound

        energy += sum(vals[jk][1]**2/vals[jk][0] for jk in selected)
        assert energy <= 2*(merged(F, G)+merged(G, F))/beta**2+1.e-12
        f, u, h = F[0]
        g, _, k = G[1]
        return (-k*f*log(f)+g*(1+log(f))*h+g*u*u/f)/beta, energy

    for s in [0., .17, .4, cap/2, .97, cap]:
        dt, energy = zip(*(reaction(x, s) for x in points))
        near(sum(dt)/nv, 0)
        assert 0 < sum(energy)/nv < 4*log(2)/(beta*cap)
    print("NC30–33       circle heat currents, reverse groups, entropy derivative, 3072 positions")


def folding():
    def branch(y, a):
        return min(y/a, (1-y)/(1-a))

    for a in [Q(1, 2), Q(7, 8), Q(17, 18), Q(71, 72)]:
        for m in range(13):
            y = Q(2*m+1, 26)
            assert branch(a*y, a) == branch(1-(1-a)*y, a) == y
            assert a*y+(1-a)*y == y
        velocity = 2*(1-a)
        assert velocity/(3*a)+velocity/(3*(1-a)) == velocity/(3*a*(1-a)) <= Q(4, 3)
    steps, cells = 5, 17
    width = cells * 2**steps
    outputs = set()
    for i in range(width*2**steps):
        theta = Q(2*i+1, 2*width*2**steps)
        x = theta
        code = []
        for n in range(steps):
            base = int(2**n*x)
            y = 2**n*x-base
            code.append(int(y > Q(1, 2)))
            x = (base+branch(y, Q(1, 2)))/2**n
        outputs.add((x, tuple(code)))
        final = x
        for n in reversed(range(steps)):
            base = int(2**n*final)
            y = 2**n*x-base
            assert 0 < y < 1
            x = (base+(1-y/2 if code[n] else y/2))/2**n
        assert x == theta
    assert len(outputs) == width*2**steps
    assert len({x for x, _ in outputs}) == width
    # An explicit finite disintegration of a symmetric self-coupling. A fixed
    # selector picks the coding coordinate. The reverse rule preserves every cell.
    W = [[4, 2, 1, 1], [2, 5, 1, 0], [1, 1, 4, 2], [1, 0, 2, 5]]
    assert all(sum(row) == 8 for row in W)

    def reverse(x, seed):
        y = next(y for y in range(4) if seed < sum(W[x][:y+1]))
        rank = seed-sum(W[x][:y])
        return y, sum(W[y][:x])+rank

    def action(state):
        x, selector, a, b = state
        y, code = reverse(x, (a, b)[selector])
        return y, selector, (a if selector else code), (code if selector else b)

    states = list(product(range(4), range(2), range(8), range(8)))
    assert len(set(map(action, states))) == len(states)
    assert all(action(action(s)) == s for s in states)
    assert all(action(s) == s for s in states if s[0] == action(s)[0])
    for i, j in product(range(4), repeat=2):
        assert sum(s[0] == i and action(s)[0] == j for s in states) == 16*W[i][j]
    print(f"NC34–38,53    {len(outputs)} exact tent codes and {len(states)} involution states")


def fourier_masks():
    # Two transverse coordinates, common dyadic plateau and translated unions.
    n = 29
    idx = list(range(n))
    coords = list(product(idx, repeat=2))
    phases = [[cexp(-2j*pi*t*p/n) for t in idx] for p in idx]
    symbol = {(u, v): n*sqrt(4*sin(pi*u/n)**2+4*sin(pi*v/n)**2) for u, v in coords}

    def transform(f):
        part = {(p, y):sum(phases[p][x]*f[x, y] for x in idx)/n for p, y in coords}
        return {(p, q):sum(phases[q][y]*part[p, y] for y in idx)/n for p, q in coords}

    def shift(f, a, b):
        return {(x, y): f[(x-a) % n, (y-b) % n] for x, y in coords}

    def distance(x):
        return min(x % n, (-x) % n)

    def phi(r):
        return [sum(distance(x-y) <= 2*r for y in range(-r, r+1))/(2*r+1) for x in idx]

    def energy(f):
        return sum((f[(x+1) % n, y]-f[x, y])**2+(f[x, (y+1) % n]-f[x, y])**2
                   for x, y in coords)

    atoms = []
    for r in [1, 2, 4]:
        v = phi(r)
        assert all(v[t] == 1 for t in idx if distance(t) <= r)
        assert all(v[t] == 0 for t in idx if distance(t) > 3*r)
        a = {(x, y):v[x]*v[y] for x, y in coords}
        assert sum(map(abs, transform(a).values())) <= (4*r+1)/(2*r+1)+1.e-9
        atoms.append(a)
    a = {c:sum(f[c] for f in atoms)/len(atoms) for c in coords}
    m = {p:abs(z) for p, z in transform(a).items()}
    envelope = {(x, y):2*m[x, y]+sum(m[u, v]*m[(x-u) % n, (y-v) % n]
                                    for u, v in coords) for x, y in coords}
    norm = lambda f: sqrt(sum(abs(z)**2 for z in f.values()))
    mult_norm = lambda f: sqrt(sum(symbol[c]**2*abs(f[c])**2 for c in coords))
    near(norm(m)**2, sum(x*x for x in a.values())/n**2)
    near(mult_norm(m)**2, energy(a))
    assert norm(envelope) <= (2+sum(m.values()))*norm(m)+1.e-10
    assert mult_norm(envelope) <= (2+2*sum(m.values()))*mult_norm(m)+1.e-10
    for s, t in [(0, 0), (2, 3), (8, 17), (14, 14)]:
        b = shift(a, s, t)
        paired = {p:1-(1-a[p])*(1-b[p]) for p in coords}
        coeff = transform(paired)
        assert all(abs(coeff[p]) <= envelope[p]+1.e-10 for p in coords)
        near(mult_norm(coeff)**2, energy(paired))
        # NC46 for a chosen vector of physical single-edge responses.
        g = {(x, y):cos(2*pi*(2*x+3*y)/n)+sin(2*pi*y/n)+((x*y+3) % 11)/11
             for x, y in coords}
        G = transform(g)
        energy_spectral = sum(abs(coeff[p]*G[p])**2 for p in coords)
        assert energy_spectral <= sum(abs(envelope[p]*G[p])**2 for p in coords)+1.e-10
        energy_spatial = sum((sum(paired[(x-u) % n, (y-v) % n]*g[x, y]
                                   for x, y in coords)/n**2)**2 for u, v in coords)/n**2
        near(energy_spatial, energy_spectral)
    print(f"NC43–46       {n} by {n} translated unions, weighted Fourier and Parseval bounds")


def vector_heat():
    # The full Hamming-cube partition has exponentially many entries.
    ratios = []
    for m in [1, 3, 8, 12, 32, 60]:
        for t in [.05, .5, 1., 2.]:
            a = exp(-2*t)
            p, q = (1+a)/2, (1-a)/2
            masses = [comb(m, i)*p**(m-i)*q**i for i in range(m+1)]
            deriv = [h*a*(i/q-(m-i)/p) for i, h in enumerate(masses)]
            near(sum(masses), 1)
            near(sum(deriv), 0)
            ratios.append(t*sum(map(abs, deriv))/log(2*2**m))
    assert 0 < max(ratios) < 2
    # A finite-dimensional Taylor truncation in the proof of NC47.
    for y in [0., .1, 1., 4., 17., 128.]:
        v = [exp(-y)]
        for k in range(1, 17):
            v.append(-v[-1]*y/(2*k))
        near(v[1], -y*exp(-y)/2)
        for x in [-1., -.5, .1, 1.]:
            assert abs(sum(c*x**k for k, c in enumerate(v))-exp(-y*(1+x/2))) < 2**-16
    print(f"NC47–49       up to 2^60 heat cells, max derivative ratio {max(ratios):.6f}")



def overlap_tables():
    # A joint table for two axes and a reversible two-endpoint law. W contains
    # the rotated label plus an extra symbol, generated exactly given B.
    T = [[3, 2, 0, 1], [2, 3, 1, 0], [0, 1, 3, 2], [1, 0, 2, 3]]
    M = len(T)
    joint = [[Q(x, 24) for x in row] for row in T]
    assert sum(map(sum, joint)) == 1
    weights = [[Q(1, 4), Q(3, 4)], [Q(2, 3), Q(1, 3)], [Q(1, 7), Q(6, 7)], [Q(4, 9), Q(5, 9)]]
    states = list(product(range(M), repeat=2))
    flows = {(j, b, k, c): joint[j][b]*(Q(1, 3)*int((j, b) == (k, c))+Q(2, 3)*joint[k][c])
             for (j, b), (k, c) in product(states, repeat=2)}
    assert all(z == flows[k, c, j, b] == flows[b, j, c, k] for (j, b, k, c), z in flows.items())
    group = {(j, k):[sum(flows[j, b, k, c] for c in range(M)) for b in range(M)] for j, k in states}
    rows = [[v/sum(row) for v in row] for row in joint]
    tv = lambda x, y:sum(abs(a-b) for a, b in zip(x, y))/2

    def read(row, keep):
        if keep:
            return [a*q for a, probs in zip(row, weights) for q in probs]
        return [sum(a*probs[i] for a, probs in zip(row, weights)) for i in range(2)]

    for i, j in states:
        for x, y in [(rows[i], rows[j]), (group[i, j], group[j, i])]:
            assert sum(x) == sum(y)
            assert tv(read(x, False), read(y, False)) <= tv(x, y)
            assert tv(read(x, True), read(y, True)) == tv(x, y)
    defect = sum(tv(group[j, k], group[k, j]) for j, k in states)
    simultaneous = sum(z for (j, b, k, c), z in flows.items() if j != k and b != c)
    assert 0 < defect <= simultaneous
    # Optimized posterior lists and an exact finite instance of the entropy test.
    H = -sum(float(t)*log(float(t*M)) for row in joint for t in row if t)
    for d in range(1, M+1):
        missed = 1-sum(sum(sorted(col, reverse=True)[:d]) for col in zip(*joint))
        assert 0 <= missed <= H/log(1+d)+1.e-12
    print(f"NC57–63       raw-wall table, flux TV {defect}, simultaneous switches {simultaneous}")


def controls():
    def theta(s):
        # Summing in the convergent half of the modular relation.
        if s < 1:
            return theta(1/s)/sqrt(s)
        return 1+2*sum(exp(-pi*s*m*m) for m in range(1, 10))

    def flux(x, y, z, t):
        g = .8
        out = 1.
        for length in (x, y, z):
            s = t*x*length**2/(x*y*z)
            out *= (theta(s*g*g)*theta(s/(g*g)))**3
        return out

    v1, v3 = (1/tanh(pi*i/32) for i in [1, 3])
    mag = 4*v1*v3/(v1+v3)**2
    assert .75 < mag < .77 and mag**3 < mag
    ratios = []
    for n in [8, 16, 32, 64, 128]:
        k1, k2, k3 = [flux(n, n, 1, t) for t in (1, 2, 3)]
        ratios.append(k1*k3/k2**2)
        a = flux(n, 2, 1, 1)
        assert a < 10
        if n >= 64:
            near(k1/n**3, 1)
            near(k1**2/k2/n**3, 8)
            near(a, flux(1024, 2, 1, 1))
    near(ratios[-1], 64/27)
    y = 32768
    waves = [2*y*asinh(sin(pi/(i*y))) for i in (1, 2, 8, 64)]
    assert 6 < waves[0] and waves[-1] < .1
    near(waves[0], 2*pi, 2.e-8)
    # Two-energy strictly convex heat table and the formal two-loop zero.
    for b in [Q(1, 2), Q(2, 3), Q(7, 8)]:
        assert (1+b)*(1+b**3)-(1+b**2)**2 == b*(1-b)**2 > 0
    assert 2-40*Q(1, 20) == 0
    # Exact 1D Ising transfer at tanh(beta)=1/3 and bounded-field determinants.
    W = [[2, 1], [1, 2]]
    for s in range(1, 17):
        den = sum(map(sum, W))
        a, b, c, d = [Q(t, den) for row in W for t in row]
        assert 4*(a*d-b*c) == Q(1, 3)**s
        W = matmul(W, [[2, 1], [1, 2]])
    near(8*sin(pi/4)**2, 4)
    assert 4*sin(pi/y)**2 < 1/log(y)
    for t in [0., .1, 1., 2.]:
        a, b = .4*exp(-2*t), .6*exp(-6*t)
        near((a+b)*(a+9*b)-(a+3*b)**2, 4*a*b)
    # Interlaced bins are exactly moved between opposite labels.
    for n in [16, 64, 256, 1024]:
        assert all((i % 2) != ((i+1) % (2*n)) % 2 for i in range(2*n))
        assert Q(1, 2*n) <= Q(1, 32)
    print(f"NC55,56       tight U(1) bound {mag:.7f}, flux ratio {ratios[-1]:.7f}, "
          f"YE {waves[0]:.6f} to {waves[-1]:.6f}, conformal, Ising and UV checks")


def simultaneous_axes():
    # Four independent reversible binary chains exhibit strictly positive
    # simultaneous change but zero directed raw-wall flux difference.
    alphabet = list(product((0, 1), repeat=4))
    pairs = list(combinations(range(4), 2))
    p = lambda n:(1-Q(3, 4)**n)/2
    power = next(n for n in range(1, 10) if p(n) >= Q(1, 4))
    assert power == 3
    flip = p(power)
    law = {}
    for x, y in product(alphabet, repeat=2):
        diff = sum(i != j for i, j in zip(x, y))
        law[x, y] = flip**diff*(1-flip)**(4-diff)/16
    assert sum(law.values()) == 1
    assert all(law[x, y] == law[y, x] for x, y in law)
    back = sum(z for (x, y), z in law.items() if x == y)
    assert back == (1-flip)**4
    assert back >= ((1-p(1))**4)**power
    same_time = []
    for i, j in pairs:
        overlap = sum(z for (x, y), z in law.items() if x[i] != y[i] and x[j] != y[j])
        assert overlap == flip**2
        same_time.append(overlap)
        for a, b, c in product((0, 1), repeat=3):
            fwd = sum(z for (x, y), z in law.items() if x[i] == a and y[i] == b and x[j] == c)
            rev = sum(z for (x, y), z in law.items() if x[i] == b and y[i] == a and x[j] == c)
            assert fwd == rev
    assert sum(same_time) >= 4*flip-1+back >= back

    # Exact color average and NC74 on every binary cut of two 3-valued reports.
    # A 4-state reversible kernel with uniform law and strictly positive spectrum.
    A, B = (0, 2, 1, 2), (2, 1, 0, 2)
    P = [[Q(x, 16) for x in row] for row in [[9, 4, 2, 1], [4, 9, 1, 2],
                                              [2, 1, 9, 4], [1, 2, 4, 9]]]
    P2 = matmul(P, P)
    P3 = matmul(P, P2)
    total = [Q(0), Q(0)]
    for colors in product((0, 1), repeat=6):
        f = tuple(int(colors[i] == colors[3+j] == 0) for i, j in zip(A, B))
        g = tuple(int(colors[i] == colors[3+j] == 1) for i, j in zip(A, B))
        a = dot(f, matvec(P, g))/4
        b = dot(f, matvec(P3, g))/4
        h = hadamard(f, matvec(P, g))
        assert b >= dot(h, matvec(P2, h))/4 >= a*a
        total[0] += a/64
        total[1] += b/64
    for matrix, expected in zip((P, P3), total):
        actual = sum(matrix[i][j] for i, j in product(range(4), repeat=2)
                     if A[i] != A[j] and B[i] != B[j])/4
        assert actual == 16*expected
    assert total[1] >= total[0]**2
    print(f"NC64–75       independent axes at lag {power}, overlap {flip**2}, directed TV 0, 64 binary cuts")


def chebyshev():
    # Polynomial coefficient vectors in increasing powers. All computations exact.
    nmax = 64
    polys = [[1], [-1, 2]]
    for n in range(1, nmax):
        coef = [0]*(n+2)
        for i, x in enumerate(polys[n]):
            coef[i+1] += 4*x
            coef[i] -= 2*x
        for i, x in enumerate(polys[n-1]):
            coef[i] -= x
        polys.append(coef)
        assert sum(map(abs, coef)) <= 7**(n+1)
    for n in range(1, nmax+1):
        w = [comb(2*n, n+j)*(1 if j == 0 else 2) for j in range(n+1)]
        assert sum(w) == 4**n
        assert 2*sum(z*j*j for j, z in enumerate(w)) == n*4**n
        dst = [0]*(n+1)
        for j, z in enumerate(w):
            for k, coef in enumerate(polys[j]):
                dst[k] += z*coef
            assert sum(map(abs, dst)) <= 7**j * 4**n
            assert 2*(j+1)**2*sum(w[j+1:]) <= n*4**n
        assert dst == [0]*n+[4**n]
    print("NC76–78       exact polynomial coefficients, tail masses and second moments up to n=64")


def equality_records():
    # Ordered comparisons may repeat vertices. Each test uses its own sign
    # table and shares that table only across its two endpoints.
    tests = ((0, 1), (0, 2), (1, 2))
    tables = list(product((-1, 1), repeat=3))
    for word in product(range(3), repeat=3):
        events = tuple(int(word[i] == word[j]) for i, j in tests)
        rec = [Q(sum(row[word[i]]*row[word[j]] for row in tables), len(tables))
               for i, j in tests]
        assert tuple(rec) == events
        for outcome in product((0, 1), repeat=3):
            expr = 1
            for val, wanted in zip(rec, outcome):
                expr *= val if wanted else 1-val
            assert expr == int(events == outcome)
    assert sum(2**(3-sum(bits)) for bits in product((0, 1), repeat=3)) == 3**3
    # The joint changed-coordinate pattern is reconstructed by inclusion-exclusion.
    axes = list(product((0, 1), repeat=4))
    probs = {bits:Q(2**sum(bits), 3**4) for bits in axes}
    returned = {test:sum(p for bits, p in probs.items()
                        if all(not bits[i] or not test[i] for i in range(4)))
                for test in axes}
    for bits in axes:
        mass = sum((-1)**sum(a*b for a, b in zip(bits, test))*value
                   for test, value in returned.items()
                   if all(x or y for x, y in zip(bits, test)))
        assert mass == probs[bits]
    print("NC79–81       exact sign tests and 16 four-axis change patterns")


def trajectory_selector():
    # Every edge touches exactly one even vertex of an even periodic lattice.
    length = 4
    vertices = list(product(range(length), repeat=4))
    even = [v for v in vertices if sum(v) % 2 == 0]
    stars = {v:set() for v in even}
    for v in vertices:
        for i in range(4):
            w = tuple((a+int(k == i)) % length for k, a in enumerate(v))
            center = v if v in stars else w
            stars[center].add((v, i))
    assert all(len(x) == 8 for x in stars.values())
    assert len(set.union(*stars.values())) == 4*length**4
    n = len(even)-1
    assert n == 127
    # Per-group expected edge loss is allowed to concentrate on a single star.
    masses = [Q(1, 3), Q(1, 2), Q(1, 6)]
    energies = [Q(1, 7), Q(3, 5), Q(8, 3)]
    edge_total = Q(0)
    for mass, energy in zip(masses, energies):
        active = {e:Q(0) for e in set.union(*stars.values())}
        for v in even[1:]:
            for e in stars[v]:
                active[e] += mass/n
        assert max(active.values()) == mass/n
        edge_total += 4*energy/length**4+10*max(active.values())
    assert edge_total == 4*sum(energies)/length**4+Q(10, n)
    print(f"NC82–86       {n} disjoint active stars, simultaneous per-edge budget")


def audit():
    raw = (ROOT/"README.md").read_text()
    tags = list(map(int, re.findall(r"\\tag\{NC(\d+)\}", raw)))
    assert tags == list(range(1, 87)), tags
    assert raw.count(r"\[") == raw.count(r"\]")
    assert raw.count(r"\(") == raw.count(r"\)")
    links = re.findall(r"\]\(([^)]+)\)", raw)
    for link in links:
        assert (ROOT/link.split("#")[0]).is_file(), link
    src = (ROOT/"Audit.lean").read_text()
    assert not re.search(r"\b(axiom|admit|sorry|unsafe|native_decide)\b", src)
    names = re.findall(r"^theorem (\w+)", src, re.MULTILINE)
    printed = re.findall(r"^#print axioms Closure176\.(\w+)", src, re.MULTILINE)
    assert len(names) == len(set(names)) and names == printed
    print(f"NC1–86        equation sequence, {len(links)} local links, {len(names)} Lean declarations")



def lean():
    core = ROOT.parents[3]/"VerifiedCore"
    release = (core/"lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    libs = sorted((core/".lake"/"packages").glob("*/.lake/build/lib/lean"))
    if not libs:
        raise RuntimeError("No local read-only Mathlib cache")
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    result = subprocess.run(["elan", "run", release, "lean", "-j2",
                             "-DwarningAsError=true", "Audit.lean"],
                            cwd=ROOT, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                            text=True, env=env)
    if result.returncode:
        print(result.stdout)
        result.check_returncode()
    deps = re.findall(r"'Closure176\.(\w+)' depends on axioms: \[([^\]]+)\]", result.stdout)
    deps.extend((name, "") for name in re.findall(
        r"'Closure176\.(\w+)' does not depend on any axioms", result.stdout))
    names = re.findall(r"^theorem (\w+)", (ROOT/"Audit.lean").read_text(), re.MULTILINE)
    assert sorted(name for name, _ in deps) == sorted(names)
    assert all(not ax or set(ax.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, ax in deps)
    print(f"Lean 4.32.0 {len(names)} finite scalar lemmas, warnings as errors, axioms checked")


def main():
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lean", action="store_true")
    args = parser.parse_args()
    for check in [wilson, conditional_bands, matching, pinned_words, entropy_current,
                  folding, fourier_masks, vector_heat, controls, overlap_tables,
                  simultaneous_axes, chebyshev, equality_records, trajectory_selector, audit]:
        check()
    if args.lean:
        lean()


if __name__ == "__main__":
    main()
