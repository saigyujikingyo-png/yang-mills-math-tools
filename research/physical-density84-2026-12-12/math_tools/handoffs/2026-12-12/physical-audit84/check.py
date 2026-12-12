#!/usr/bin/env python3
"""Finite calculations and an optional read-only source audit for physical-audit84.
Uses only the Python standard library. These are regression checks, not Lean proofs.
"""
import argparse
from bisect import bisect_right
from collections import defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations, product
from math import comb, exp, fsum, log, sqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent


def check(cond, *data):
    if not cond:
        raise AssertionError(data)


def close(x, y, eps=3e-11):
    check(abs(x - y) <= eps * max(1, abs(x), abs(y)), x, y)


def normalize(values):
    z = sum(values.values())
    return {x: w/z for x, w in values.items()}


def marginal(law, index):
    out = defaultdict(int)
    for x, w in law.items():
        out[tuple(x[i] for i in index)] += w
    return dict(out)


def kl(p, r):
    return fsum(float(w)*log(w/r[x]) for x, w in p.items() if w)


def subsets(xs):
    return (z for n in range(len(xs)+1) for z in combinations(xs, n))


def check_signed():
    # Inventory, actual support and a signed coefficient. The first group
    # loses four orders of magnitude to cancellation before long labels.
    def label(inventory, extra, weight):
        return (frozenset(inventory), frozenset(inventory + extra), weight)

    groups = [
        [label([0], [], Q(1, 2)), label([1], [], Q(1, 3)),
         label([0, 1], [], -Q(1, 6) + Q(1, 100000))],
        [label([4], [5], Q(1, 2)), label([4], [], -Q(1, 5))],
        [label([8], [10], Q(2, 5)), label([9], [], Q(1, 2)),
         label([8, 9], [], -Q(1, 10))],
    ]
    long = [
        label([1, 4], [], Q(1, 10**9)), label([0], [5], -Q(1, 10**9)),
        label([8], [2], Q(1, 10**8)), label([9, 1], [], -Q(1, 10**9)),
        label([8, 4], [7], Q(1, 10**7)),
    ]
    short = sum(groups, [])
    flags = frozenset().union(*(a[0] for a in short))

    def coeff(batch, required):
        value, seen, support = Q(1), set(), set()
        for inv, sup, weight in batch:
            if support & sup or sup & flags != inv:
                return Q(0)
            value *= weight
            seen.update(inv)
            support.update(sup)
        return value if seen == required else Q(0)

    def partition(batch, required):
        return sum(coeff(z, required) for z in subsets(batch))

    denom = partition(short, flags)
    check(denom == Q(3, 10**7))
    touch = []
    for _, sup, _ in long:
        touch.append({i for i, group in enumerate(groups)
                      if any(sup & a[1] for a in group)})
    neighbors = [{j for j in range(len(long))
                  if touch[i] & touch[j] or long[i][1] & long[j][1]}
                 for i in range(len(long))]
    ratio = {}
    for chosen in subsets(range(len(long))):
        labels = tuple(long[i] for i in chosen)
        ratio[chosen] = sum(coeff(z+labels, flags) for z in subsets(short))/denom
        unseen, value = set(chosen), Q(1)
        while unseen:
            component = {unseen.pop()}
            while True:
                add = unseen & set().union(*(neighbors[i] for i in component))
                if not add:
                    break
                component |= add
                unseen -= add
            value *= ratio[tuple(sorted(component))]
        check(ratio[chosen] == value, chosen)
    check(sum(ratio.values()) == partition(short+long, flags)/denom)
    check(any(x < 0 for x in ratio.values()))
    check(sum(abs(x) for x in ratio.values()) > sum(ratio.values()) > 0)
    print("P10, U2    signed groups and 32 long-label patterns checked exactly")


def betti(boundary, n):
    # One unit edge interval or vertex per axis, boundary over F_2.
    cells = [[] for _ in range(5)]
    for k in range(5):
        for axes in combinations(range(4), k):
            sizes = [range(n if i in axes or not boundary else n+1)
                     for i in range(4)]
            for base in product(*sizes):
                if (not boundary or
                        any(i not in axes and base[i] in (0, n) for i in range(4))):
                    cells[k].append((axes, base))

    def rank(k):
        lookup = {c: i for i, c in enumerate(cells[k-1])}
        pivots = {}
        for axes, base in cells[k]:
            row = 0
            for i in axes:
                face = tuple(j for j in axes if j != i)
                high = list(base)
                high[i] += 1
                if not boundary:
                    high[i] %= n
                for pos in (base, tuple(high)):
                    row ^= 1 << lookup[face, pos]
            while row:
                bit = row.bit_length()-1
                if bit not in pivots:
                    pivots[bit] = row
                    break
                row ^= pivots[bit]
        return len(pivots)

    ranks = [0] + [rank(k) for k in range(1, 5)] + [0]
    return [len(cells[k])-ranks[k]-ranks[k+1] for k in range(5)]


def check_geometry():
    for n in (2, 3):
        check(betti(True, n) == [1, 0, 0, 1, 0])
        check(betti(False, n) == [1, 4, 6, 4, 1])
    for length in (3, 5, 7):
        shifts = list(product(range(length), repeat=4))
        used = []
        for direction in range(4):
            # Fine edge on a coarse sheet with the given tangent direction.
            for sheet in combinations(range(4), 2):
                if direction not in sheet:
                    continue
                hits = sum(all(s[i] == 0 for i in range(4) if i not in sheet)
                           for s in shifts)
                used.append(hits)
        check(set(used) == {length**2})
    print("A24        cubical 3-sphere vs 4-torus, shifted sheets checked")


def check_conditioning():
    law = normalize({u: Q(1 + sum((3+i)*u[i] for i in range(8))
                                + 91*(u[0] == u[5] == u[7])
                                + 37*(u[1] ^ u[2] ^ u[6])
                                + 11*(u[0] ^ u[2] ^ u[7])
                                + 17*(u[1] ^ u[3] ^ u[7]))
                     for u in product(range(2), repeat=8)})

    def h(xs, given=()):
        def entropy(ids):
            return -fsum(float(w)*log(w) for w in marginal(law, ids).values())
        return entropy(tuple(sorted(set(xs) | set(given)))) - entropy(given)

    def info(x, y, given):
        return h(x, given)-h(x, tuple(sorted(set(given) | set(y))))

    external = (4, 5, 6, 7)
    us = [(0, 2), (1, 3)]
    lhs = sum(h(us[i], (4+i,)) for i in range(2)) - h((0, 1, 2, 3), external)
    close(lhs, info(us[0], external, (4,)) +
          info(us[1], external + us[0], (5,)))
    rhs = 0
    for m in range(2):
        em = (4, 5, 6) + tuple(range(2*m))
        um = (2*m, 2*m+1)
        rhs += sum(h((um[i],), (4+i,)+((i,) if m else ())) for i in range(2))
        rhs -= h(um, em)
        rhs += info(um, (7,), em)
    close(lhs, rhs)
    # A4 with a nontrivial additional conditioning cell.
    for i in range(2):
        u = us[i]
        x = (4+i, 6)
        y = (5-i, 7)
        pu = marginal(law, u+x)
        px = marginal(law, x)
        pxy = marginal(law, x+y)
        real = marginal(law, u+x+y)
        proj = {z: pu[z[:4]]*pxy[z[2:]]/px[z[2:4]] for z in real}
        tv = sum(abs(real[z]-proj[z]) for z in real)
        check(0 < tv < 2 and sum(proj.values()) == 1)
        expectation = lambda z: 1-2*(z[0] ^ z[1])
        m1, m2 = defaultdict(Q), defaultdict(Q)
        for z, w in real.items():
            m1[z[2:4]] += w*expectation(z)/px[z[2:4]]
            m2[z[2:]] += w*expectation(z)/pxy[z[2:]]
        gap = sum(w*(m1[z[2:4]]-m2[z[2:]])**2 for z, w in real.items())
        var0 = sum(w*(expectation(z)-m1[z[2:4]])**2 for z, w in real.items())
        var1 = sum(w*(expectation(z)-m2[z[2:]])**2 for z, w in real.items())
        check(var0-var1 == gap and 0 < gap <= 2*tv, var0-var1, gap, tv)
    # T6. The reference makes 0 and 3 conditionally independent given 1,2.
    p = marginal(law, (0, 1, 2, 3))
    ref = normalize({u: Q((3+2*u[0]+u[1]*u[2])*(1+u[1]+u[2]+u[3]))
                     for u in p})
    check(info((0,), (3,), (1,)) <= kl(p, ref)+info((0,), (2,), (1,))+1e-12)
    print("A4, T5,T6  conditional variance, chain rule and a separating shell")


T = ((4, 1), (1, 3))
PERRON = (7+sqrt(5))/2
GAMMA = (7-sqrt(5))/(7+sqrt(5))


def mm(a, b):
    return tuple(tuple(sum(a[i][k]*b[k][j] for k in range(2))
                       for j in range(2)) for i in range(2))


def mpow(n, a=T):
    z = ((1, 0), (0, 1))
    for _ in range(n):
        z = mm(z, a)
    return z


def trace(a):
    return a[0][0]+a[1][1]


def thermal(t):
    return log(1+GAMMA**t)


def check_circles():
    count = 0
    for B in (8, 12, 16):
        a = mpow(B//2)
        zb = trace(mpow(B))
        for L in range(B//2+1, 2*B+1):
            k = mpow(L-B//2)
            zl = trace(mpow(L))
            zc = trace(mpow(2*L-B))
            second, first = Q(), Q()
            for i, j in product(range(2), repeat=2):
                r = Q(zb*k[i][j], zl*a[i][j])
                w = Q(a[i][j]**2, zb)
                second += w*r*r
                first += w*r
            check(first == 1 and second == Q(zb*zc, zl*zl))
            check(-1e-14 <= log(second) <= thermal(min(B, 2*L-B))+1e-13)
            count += 1
        u = B//4
        ku, k2, k3 = mpow(u), mpow(2*u), mpow(3*u)
        z2 = trace(mpow(2*B))
        short, long = {}, {}
        for x, y, z in product(range(2), repeat=3):
            short[x,y,z] = Q(k2[x][y]*ku[y][z]*ku[z][x], zb)
            long[x,y,z] = Q(k2[x][y]*k3[y][z]*k3[z][x], z2)
        h = fsum(ku[i][j]*k3[i][j]/zb *
                 log(ku[i][j]*PERRON**(2*u)/k3[i][j])
                 for i, j in product(range(2), repeat=2))
        close(kl(short, long), 2*h + thermal(2*B)-thermal(B))
        check(kl(marginal(short, (0, 1)), marginal(long, (0, 1)))
              <= kl(short, long)+1e-12)
    print("A6, fold  ", count, "exact half-arc identities, 3 augmented KL identities")


def path_weight(path):
    value = 1
    for i, j in zip(path, path[1:]):
        value *= T[i][j]
    return value


def check_drop():
    # Time in integer steps, exact positive transfer products and marginals.
    # Use distinct Perron components so endpoint factors cannot cancel by
    # translation symmetry in the two-state space.
    n_checks = 0
    for R in (8, 10, 14, 24):
        k = [mpow(l) for l in range(R+1)]
        Z = trace(k[R])
        pi = [Q(k[R][x][x], Z) for x in range(2)]

        def path(gaps):
            check(all(gap > 0 for gap in gaps) and sum(gaps) == R)
            law = {}
            for values in product(range(2), repeat=len(gaps)):
                value = Q(1, Z)
                for gap, x, y in zip(gaps, values, values[1:]+values[:1]):
                    value *= k[gap][x][y]
                law[values] = value
            check(sum(law.values()) == 1)
            return law

        def entropy(law):
            return -fsum(float(w)*log(w) for w in law.values())

        h = {}
        info = {}
        for l in range(1, R):
            pair = path((l, R-l))
            h[l] = fsum(float(p)*log(k[l][x][y]/PERRON**l/sqrt(pi[x]*pi[y]))
                        for (x, y), p in pair.items())
            info[l] = kl(pair, {(x, y): pi[x]*pi[y] for x, y in pair})
            check(thermal(R)-1e-12 <= h[l] <= thermal(l)+1e-12)
        c = {}
        for l in range(1, R):
            close(info[l], h[l]+h[R-l]-thermal(R))
            check(h[l]-h[R-l] <= thermal(2*l)-thermal(R)+1e-12)
            for b in range(1, R-l):
                triple = path((l, b, R-l-b))
                c[l, b] = (entropy(marginal(triple, (0,2))) +
                           entropy(marginal(triple, (1,2))) -
                           entropy(marginal(triple, (2,))) - entropy(triple))
                close(h[l]-h[l+b], c[l, b]+h[R-b]-thermal(R))
                if l > 1:
                    check(-1e-12 <= c[l, b] <= c[l-1, b]+1e-12)
                n_checks += 1
        u = R//2
        check(2*(h[u]-h[u+1]) <= thermal(R-2)-thermal(R)+1e-12)
        m = -log(GAMMA)*GAMMA**R/(1+GAMMA**R)
        g = lambda l: h[l]-h[R-l]+(2*l-R)*m
        for l in range(1, u):
            drop = info[l]-info[l+1]
            close(drop, c[l,1]-c[R-l-1,1])
            close(g(l)-g(l+1), drop+2*(h[R-l-1]-h[R-l]-m))
            check(g(l)-g(l+1) <= drop+thermal(R-2)-thermal(R)-2*m+1e-12)
        for width in (1, 2):
            for v in range(1, R-2*width):
                w = R-v-2*width
                four = path((width, v, width, w))
                mutual = (entropy(marginal(four, (0,1))) +
                          entropy(marginal(four, (2,3))) - entropy(four))
                close(mutual, h[v]+h[w]-2*h[R-width]+thermal(R))
    print("A36-A42   ", n_checks, "bridge identities, centre bound and two paths")


def check_repetitions():
    # Non-reflection-invariant one-arc targets. A_f need not be symmetric.
    tests = 0
    for length in (1, 2, 3):
        arcs = list(product(range(2), repeat=length+1))
        for new in range(4*length, 7*length+1):
            gap = mpow(new-length)
            mu = normalize({s: Q(path_weight(s)*gap[s[-1]][s[0]]) for s in arcs})
            nu = normalize({s: w*(3+s[0]+5*s[-1]+2*sum(s[1:-1]))
                            for s, w in mu.items()})
            check(nu != {s[::-1]: w for s, w in nu.items()})
            for p in (4, 6, 8):
                old = p*length
                for i in range(3):
                    # f = 4 log w, so e^(delta f) and e^f are rational.
                    w = {s: Q(3+i+2*s[0]+s[-1]+sum(s[1:-1]), 5) for s in arcs}
                    kernel = [[Q(), Q()], [Q(), Q()]]
                    for s in arcs:
                        kernel[s[0]][s[-1]] += path_weight(s)*w[s]**4
                    joint = trace(mpow(p//2, mm(kernel, list(zip(*kernel)))))
                    log_mgf = log(joint/trace(mpow(old)))
                    rhs = (4*p*kl(nu, mu)+1.5*p*thermal(2*length)+thermal(old)
                           - 4*p*length/new*thermal(new))
                    lhs = 4*p*fsum(float(nu[s])*log(w[s]) for s in arcs)-log_mgf
                    check(lhs <= rhs+3e-12)
                    tests += 1

    # Direct numerical I-projection on four arcs of two steps each.
    B, length = 8, 2
    circles = list(product(range(2), repeat=B))
    ref = normalize({s: path_weight(s+(s[0],)) for s in circles})
    directed = [(0, 1, 2), (4, 3, 2), (4, 5, 6), (0, 7, 6)]
    for L in (8, 9, 12):
        g = mpow(L-length)
        mu = normalize({s: Q(path_weight(s)*g[s[-1]][s[0]])
                        for s in product(range(2), repeat=length+1)})
        target = normalize({s: v*(2+3*s[0]+s[1]+5*s[2])
                            for s, v in mu.items()})
        law = dict(ref)
        for _ in range(1000):
            for idx in directed:
                observed = marginal(law, idx)
                ratio = {s: float(target[s])/observed[s] for s in target}
                for s in circles:
                    law[s] *= ratio[tuple(s[i] for i in idx)]
            err = max(abs(w-target[s]) for idx in directed
                      for s, w in marginal(law, idx).items())
            if err < 2e-14:
                break
        check(err < 1e-12 and kl(law, ref) <=
              16*kl(target, mu)+6*thermal(4)+thermal(B)-32/L*thermal(L)+1e-12)
    print("A26       ", tests, "dual tests and 3 path-space projections")


def check_scales():
    # Synthetic monotonically increasing, odd factors. Use integer division
    # in the definition of f(j). The large exponent is the paper's 320.
    d = [1]
    for j in range(1500):
        d.append(d[-1]*(27+2*(j//200)))
    P, a = 320, 17
    steps = []
    for j in range(1000, 1501):
        b = 3*j+7
        steps.append(bisect_right(d, d[j]//b**P)-1)
    check(steps[0] > 0)
    plateau = 0
    for j in range(2, len(steps)-1):
        check(steps[j+1] > steps[j-1] and steps[j] >= steps[j-1])
        rden = d[steps[j]]*(5 if steps[j] == steps[j-1] else 1)
        sden = d[steps[j+1]]*(5 if steps[j+1] == steps[j] else 1)
        check(sden >= 5*rden)
        plateau += (steps[j] == steps[j-1])
    check(plateau > 0)
    for m in (1000, 1100, 1200, 1300):
        # Here b is a synthetic linear proxy and L <= 41.
        total = sum(Q(3**(j-m-1)*(3*j+7)**a, d[steps[j-1000]])
                    for j in range(m+1, 1501))
        check(total <= Q(82*(3*m+7)**(P+a), d[m]))
    for t in (0.5, 1.0, 2.0, 5.0):
        entropy = thermal(t) - t*log(GAMMA)*GAMMA**t/(1+GAMMA**t)
        step = 1e-5
        p = lambda u: log(PERRON)+thermal(u)/u
        close((p(t+step)-p(t-step))/(2*step), -entropy/t**2, 1e-8)
        check(thermal(t) <= entropy <= 2*thermal(t/2)+1e-13)
    print("A17,A27    501 integer scales,", plateau, "plateaux and 4 derivatives")


def check_spectra():
    # A family of finite crossing spectra with multiplicities. Construct the
    # determinant independently via the Newton recursion and root products.
    tests = 0
    for h in (Q(-1, 3), Q(), Q(1, 3), 0.23+0.12j):
        roots = (Q(1), Q(2, 3)+h/2, Q(2, 3)-h/2, Q(1, 4), Q(1, 4))
        for step in (1, 2, 5):
            vals = tuple(r**step for r in roots)
            coeffs = [Q(1)]
            for n in range(1, 9):
                coeff = -sum(sum(y**k for y in vals)*coeffs[n-k]
                             for k in range(1, n+1))/n
                coeffs.append(coeff)
                direct = Q()
                for block in combinations(vals, n):
                    term = Q((-1)**n)
                    for y in block:
                        term *= y
                    direct += term
                if isinstance(h, Q):
                    check(coeff == direct)
                else:
                    close(coeff, direct)
                tests += 1
    # A46-A49. A low energy splitting of order 1/R leaves a nonzero
    # macroscopic term independent of the ordinary fixed-time branch.
    f = lambda x: log(1+exp(-x))
    anchor = 2*f(1)-f(2)
    check(f(1) < anchor < f(0))
    for R in (32, 64, 128, 256):
        S = lambda x: f(x)+f(x/R)
        for t in (1, 2, 4, 8):
            j = S(t)+S(2*R-t)-2*S(R)
            check(abs(j-(f(t)+f(0)-anchor)) <= 2*t/R)
    # A61-A66. Independent two-level systems have a binomial count and
    # analytic entropy per site. Verify the two-sided finite-size estimate.
    cases = 0
    for gap in (1, 2, 3):
        for n in (60, 120, 240, 480):
            for count in (1, 4, 12):
                p = count/n
                u = gap*p
                t = log((1-p)/p)/gap
                ent = -p*log(p)-(1-p)*log(1-p)
                actual = log(sum(comb(n, i) for i in range(count+1)))/n
                check(ent-log(n+1)/n-1e-13 <= actual <= ent+1e-13)
                close(ent, f(gap*t)+t*u)
                cases += 1
    print("A46-A66   ", tests, "Newton coefficients, 16 two-scale and",
          cases, "count checks")


def check_one_edge():
    # Z/4. The five parallel edges are jointly invariant under a common
    # left translation. The first three form the band, and 3 and 4 are
    # respectively the remote and the conditioning observations.
    wave = lambda d: (1, 0, -1, 0)[d % 4]
    law = normalize({x: Q((3+wave(x[0]-x[3]))*(2+wave(x[1]-x[4]))*
                           (3+2*wave(x[1]-x[0]))*(4+wave(x[2]-x[4]))*
                           (3+2*(-1)**((x[2]-x[3]) % 2)))
                     for x in product(range(4), repeat=5)})
    # Polynomial projection dimensions 1, 3, 4, 4, ... in the planar
    # rotation representation. Sum the full tail of A69 exactly.
    F = lambda i: Q(1, 2)+Q(1+2*wave(i), 12)+Q(i % 4 == 0, 4)
    check(F(0) == 1 and max(abs(F(i)) for i in range(4)) == 1)
    def entropy(ids):
        return -fsum(float(w)*log(w) for w in marginal(law, ids).values())
    expected = (entropy((0,1,2,4))+entropy((3,4))-entropy((4,))-
                entropy((0,1,2,3,4)))
    cmis, norm = 0.0, Q()
    gains = [Q() for z in range(4)]
    for i in range(3):
        for ahead in subsets([k for k in range(3) if k != i]):
            weight = Q(1, 3*comb(2, len(ahead)))
            b = ahead+(4,)
            small = marginal(law, b)
            small_y = marginal(law, b+(i,))
            big = marginal(law, b+(3,))
            big_y = marginal(law, b+(3,i))
            for key, mass in big.items():
                p = {y: big_y[key+(y,)]/mass for y in range(4)}
                r = {y: small_y[key[:-1]+(y,)]/small[key[:-1]] for y in range(4)}
                cmis += float(weight*mass)*kl(p, r)
                delta = [p[y]-r[y] for y in range(4)]
                norm += weight*mass*4*sum(t*t for t in delta)
                for z in range(4):
                    gains[z] += weight*mass*sum(F(y-z)*delta[y] for y in range(4))**2
    close(cmis, expected)
    check(len(set(gains)) == 1 and 0 < norm/256 <= gains[0] <= norm)
    # A75. Dequantization relative entropy covers the entire conditioning
    # loss, even for a partition that breaks the translation symmetry.
    for ext in ((4,), (4,3)):
        outer = ext+(0,1,2)
        joint = marginal(law, outer)
        bins = lambda x: tuple(t//2 for t in x)
        coarse = defaultdict(Q)
        for x, mass in joint.items():
            coarse[bins(x)] += mass
        reference = {x: coarse[bins(x)]/2**len(x) for x in joint}
        penalty = kl(joint, reference)
        loss = 0.
        improvement = Q()
        for i in range(3):
            pre = ext+tuple(range(i))
            small = marginal(law, pre)
            big = marginal(law, pre+(i,))
            cs, cb = defaultdict(Q), defaultdict(Q)
            for x, mass in small.items():
                cs[bins(x)] += mass
            for x, mass in big.items():
                cb[bins(x[:-1]), x[-1]] += mass
            for x, mass in small.items():
                p = {y: big[x+(y,)]/mass for y in range(4)}
                r = {y: cb[bins(x), y]/cs[bins(x)] for y in range(4)}
                loss += float(mass)*kl(p, r)
                improvement += mass*sum(F(y)*(p[y]-r[y]) for y in range(4))**2
        check(0 < loss <= penalty+1e-12 and 0 < improvement <= 2*loss+1e-12)
    print("A69-A75    12 masks, 4 exact gauge-shift gains and 2 binning bounds")


def audit_sources(path):
    files = {}
    for line in (HERE/"sources.sha256").read_text(encoding="utf-8").splitlines():
        sha, name = line.split()
        check(name not in files and len(sha) == 64 and int(sha, 16) >= 0)
        files[name] = sha
    check(len(files) == 67)
    if path is None:
        print("October    67 digests listed, pass --october PATH to verify")
        return
    source = Path(path)
    release = {}
    for line in (source/"SOURCES.sha256").read_text(encoding="utf-8").splitlines():
        sha, name = line.split(maxsplit=1)
        release[name] = sha
    for name, sha in files.items():
        check(sha256((source/name).read_bytes()).hexdigest() == sha == release[name], name)
    anchors = {
        "Independent/ConstructionRun": ["theorem constructionRun", "def fundedRun"],
        "Nonperturbative/Continuum": ["fundedRun hG hb", "Sequence.full", "PositionsUV"],
        "R2I/Campaign/Accepted": ["stoves : OPE.Therm.Poetry"],
        "OPE/Therm/Request": ["track :", "strain :", "structure Poetry"],
        "FullVolume/Cross": ["theorem again", "def family"],
        "FullVolume/Cohort": ["lemma staff", "rootTest"],
        "FullVolume/Discrete": ["structure FixedBounds", "∀ᶠ N in atTop, ∀ p"],
        "FullVolume/Literal": ["theorem genuine"],
        "Source/Construction": ["wilson : C.path.Selected"],
        "RG/History": ["structure Selected", "def Transfer", "monotoneL", "logCost",
                       "structure BlockControl", "t ∘ (S.op m p).ratio.embed"],
        "Lattice/Support": ["def covers", "coverNumber_realized"],
        "RG/Patch": ["frame_unique", "predictor_unique", "axial_exists"],
        "RG/Block": ["def connector", "def likelihood", "def noise", "def push"],
        "RG/Activities": ["reads_test", "def admissible", "inventory_ne", "KBound"],
        "Phase/Mixture": ["support : R.μ.IsOpenPosMeasure", "weak (p", "theorem barycenter"],
        "EveryPhase/Projection": ["lemma reaches", "lemma bHeat_pair"],
        "Hilbert/Kolmogorov": ["dense : Dense"],
        "MergeProof/South/Dine": ["lemma dine", "rootTest"],
        "MergeProof/South/FinalG": ["dine C", "realityC"],
        "Work/D01": ["columnLogs_le"],
        "Bid/Loan": ["def gainChart"],
    }
    for name, keys in anchors.items():
        rel = "YM/"+name+".lean"
        check(rel in files)
        content = (source/rel).read_text(encoding="utf-8")
        for key in keys:
            check(key in content, rel, key)
    print("October    67 SHA-256 matches and", sum(map(len, anchors.values())), "anchors")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--october", help="root containing YM and SOURCES.sha256")
    args = parser.parse_args()
    check_signed()
    check_geometry()
    check_conditioning()
    check_circles()
    check_drop()
    check_repetitions()
    check_scales()
    check_spectra()
    check_one_edge()
    audit_sources(args.october)
    print("physical-audit84 OK")
