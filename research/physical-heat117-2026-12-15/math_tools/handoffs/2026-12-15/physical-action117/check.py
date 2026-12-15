"""Offline checks for the neutral pressure and source-bit notes.

The Q8 transfer below is a finite control in 2+1 dimensions.  Its two
spatial loops have one vertex and a nontrivial magnetic commutator.
All weights and thermal traces are integers up to common factors.
"""

from fractions import Fraction as Fr
from itertools import product
from math import comb, exp, fsum, isclose, log, pi, sqrt, tanh
from random import Random


def check(condition, why="check failed"):
    if not condition:
        raise AssertionError(why)


def close(x, y, tol=2e-11):
    check(isclose(x, y, rel_tol=tol, abs_tol=tol), (x, y))


def tr(a):
    return sum(row[i] for i, row in enumerate(a))


def mm(a, b):
    bt = list(zip(*b))
    return [[sum(x*y for x, y in zip(row, col)) for col in bt]
            for row in a]


def pow2(a):
    return mm(a, a)


def eigenvalue(a):
    # Perron bounds for a strictly positive matrix, up to floating roundoff.
    v = [1.0] * len(a)
    for _ in range(3000):
        w = [fsum(x*y for x, y in zip(row, v)) for row in a]
        ratios = [y/x for x, y in zip(v, w)]
        lo, hi = min(ratios), max(ratios)
        if hi - lo < 2e-14*hi:
            return (hi+lo)/2
        v = [y/hi for y in w]
    raise AssertionError("positive power iteration")


# Encode +1,+i,+j,+k,-1,-i,-j,-k by 0,...,7.
def mul(a, b):
    x, y = a % 4, b % 4
    neg = int(x != 0 and y != 0 and (x == y or y != x % 3 + 1))
    return (a ^ b) ^ (neg << 2)


def inv(a):
    return a if a % 4 == 0 else a ^ 4


def prod(xs):
    out = 0
    for x in xs:
        out = mul(out, x)
    return out


def cost(a):
    return 0 if a == 0 else 2 if a == 4 else 1


def conj(g, x):
    return prod([g, x, inv(g)])


def classes():
    orbits, index = [], {}
    for u, v in product(range(8), repeat=2):
        if (u, v) in index:
            continue
        orb = sorted({(conj(g, u), conj(g, v)) for g in range(8)})
        for x in orb:
            index[x] = len(orbits)
        orbits.append(orb)
    perms = [[index[(o[0][0] ^ x, o[0][1] ^ y)] for o in orbits]
             for x, y in product([0, 4], repeat=2)]
    check(len(orbits) == 28 and len(index) == 64)
    return orbits, perms


ORB, PERM = classes()
I = range(len(ORB))
MAG = [cost(prod([u, v, inv(u), inv(v)])) for ((u, v), *_) in ORB]
PRICES = [[[MAG[i] + cost(mul(u, inv(a))) + cost(mul(v, inv(b)))
            for a, b in orb] for orb in ORB]
          for i, ((u, v), *_) in enumerate(ORB)]


def transfer(c, neutral=False, num=1, den=1):
    # A face of cost s gets exp(-beta*s) = (num / (c*den))**s.
    # Each step has three faces. Drop the constant (c*den)**(-6).
    wg = [(c*den)**(6-s) * num**s for s in range(7)]
    t = [[sum(wg[s] for s in PRICES[i][j]) for j in I] for i in I]
    r = [[sum(s*wg[s] for s in PRICES[i][j]) for j in I] for i in I]
    if neutral:
        # The omitted 1/4 per step cancels in every normalized quantity.
        t, r = [ [[sum(a[p[i]][j] for p in PERM) for j in I] for i in I]
                 for a in (t, r)]
    if den == 1:
        for i, j in product(I, repeat=2):
            check(len(ORB[i])*c**MAG[i]*t[i][j] ==
                  len(ORB[j])*c**MAG[j]*t[j][i], "similar to symmetric")
            check(all(t[p[i]][p[j]] == t[i][j] for p in PERM))
    return t, r


def powers(t):
    b = pow2(t)
    t4 = pow2(b)
    t6 = mm(b, t4)
    t8 = pow2(t4)
    return {2: b, 4: t4, 6: t6, 8: t8, 12: pow2(t6), 20: mm(t8, pow2(t6))}


def joint(h):
    z = tr(pow2(h))
    return {(i, j): h[i][j]*h[j][i]/z for i, j in product(I, repeat=2)}


def source(p, q):
    check(p.keys() == q.keys())
    close(fsum(p.values()), 1)
    close(fsum(q.values()), 1)
    m = {x: (p[x]+q[x])/2 for x in p if p[x]+q[x]}
    t = {x: (q[x]-p[x])/(q[x]+p[x]) for x in m}
    aff = fsum(sqrt(p[x]*q[x]) for x in m)
    h = fsum(m[x]*t[x]**2 for x in m)
    l4 = fsum(m[x]*max(t[x], 0)**4 for x in m)
    close(fsum(m[x]*t[x] for x in m), 0)
    check(1-aff-1e-13 <= h <= 2*(1-aff)+1e-13, "A8 affinity")
    check(l4+1e-15 >= (h/2)**4, "mean zero")
    return m, t, aff, h, l4


def perron_test(p, q, k1, k2, k3):
    m, t, alpha, h, l4 = source(p, q)
    close(alpha, k2/sqrt(k1*k3))
    gap = 1-sqrt(k3/k1)
    check((k1-k2)/(2*k1) <= gap+1e-12)
    check(gap**4 <= 2*k3*l4+1e-12, "A8 positive fourth moment")
    for eta in (0, 0.001, 0.015, 0.1, 0.25, 0.5, 0.8):
        check(gap <= eta+sqrt(2*k3*fsum(m[x] for x in m if t[x] > eta))+1e-12)
    x = k1**2/k2
    variance = x*(k1*k3/k2**2-1)
    d = k1/k2-1
    check(d*d*(1+d) <= variance+2e-11)
    check(k1-k2 <= 2*x*(2*x*l4)**0.25+1e-12)
    return h, l4


def cycle(c, neutral):
    t, r = transfer(c, neutral)
    pp = powers(t)
    lam = eigenvalue(t)
    z = {j: tr(pp[4*j]) for j in (1, 2, 3, 5)}
    k = {j: z[j]/lam**(4*j) for j in z}
    p, q = joint(pp[2]), joint(pp[6])
    h, l4 = perron_test(p, q, k[1], k[2], k[3])
    # One-step cost insertion, compared to a genuine variation of every face.
    e = {}
    for j in z:
        # T^(4j-1) = T T^2 T^(4j-4).
        before = mm(t, pp[2])
        if j > 1:
            before = mm(before, pp[4*(j-1)] if j <= 3 else pow2(pp[8]))
        e[j] = Fr(sum(r[i][b]*before[b][i] for i in I for b in I), z[j])
    ct = {j: 4*(e[j]-e[1]) for j in z}
    ds = [-2*ct[2], 3*ct[3]-4*ct[2], -ct[5]]
    den = 2**17
    lz = []
    for num in (den-1, den+1):
        shifted = powers(transfer(c, neutral, num, den)[0])
        lz.append({j: tr(shifted[4*j]) for j in z})
    dz = {j: log(lz[1][j]/lz[0][j])/log((den+1)/(den-1)) for j in z}
    for a, b in zip(ds, [2*dz[1]-dz[2], dz[1]+dz[3]-2*dz[2], dz[1]-dz[5]/5]):
        close(float(a), b, 2e-8)
    x = k[1]**2/k[2]
    for m in (2, 3, 5):
        y = k[1]/k[m]**(1/m)
        d_approx = y-y*y/x
        check(abs(d_approx-(k[1]-k[2])) <= x*log(x)/m+1e-10)
    return pp, p, q, x, h, l4


def labels(p):
    q = {(i, j, z): p[i, perm[j]]/4 for i in I for j in I
         for z, perm in enumerate(PERM)}
    marginal, un, pi = {}, {}, {}
    for i, j in product(I, repeat=2):
        y = i, j
        a = [q[i, j, z] for z in range(4)]
        marginal[y] = fsum(a)
        pi[y] = [x/marginal[y] for x in a]
        u = fsum(map(sqrt, pi[y]))**2/4
        check(0.25-1e-12 <= u <= 1+1e-12)
        un[y] = marginal[y]*u
    total = fsum(un.values())
    return q, marginal, pi, total, {y: un[y]/total for y in un}


def innovations(p, q):
    m, t, _, h, l4 = source(p, q)
    old = {x: 0.0 for x in m}
    hsum, lsum, upper = 0.0, 0.0, 0.0
    g = lambda y: max(y, 0.0)**4
    # Reveal the two orbit indices, then the two relative centre bits.
    keys = {x: tuple((x[i] >> j) & 1
                     for i, length in enumerate((5, 5, 2))
                     for j in range(length)) for x in m}
    for length in range(1, 13):
        a, b = {}, {}
        for x in m:
            y = keys[x][:length]
            a[y] = a.get(y, 0) + m[x]
            b[y] = b.get(y, 0) + m[x]*t[x]
        new = {x: b[keys[x][:length]]/a[keys[x][:length]] for x in m}
        for x in m:
            step = new[x]-old[x]
            err = g(new[x])-g(old[x])-4*max(old[x], 0)**3*step
            up = 6*step**2*max(0, new[x], old[x])**2
            check(-1e-13 <= err <= up+1e-13)
            hsum += m[x]*step**2
            lsum += m[x]*err
            upper += m[x]*up
        old = new
    close(h, hsum)
    close(l4, lsum)
    check(lsum <= upper+1e-13)
    prev = 1
    for b in (1, 2, 4, 8, 16):
        trial = fsum(m[x]*comb(b, j)*((1+t[x])/2)**j*((1-t[x])/2)**(b-j)
                     * g(2*j/b-1) for x in m for j in range(b//2+1, b+1))
        check(l4-1e-13 <= trial <= min(prev, l4+6/b)+1e-13)
        prev = trial


def compare(c):
    ordinary, neutral = cycle(c, False), cycle(c, True)
    pp, p, q, x, h, l4 = ordinary
    np, pn, qn, xn, hn, ln = neutral
    qa, pa, pia, ra, ga = labels(p)
    qb, pb, pib, rb, gb = labels(q)
    for steps, target, weight, reconstructed in ((4, pn, ra, ga), (12, qn, rb, gb)):
        # Neutral amplitudes from the simultaneous-sign orbits (a free lift).
        ratio = Fr(tr(np[steps]), 4**steps*tr(pp[steps]))
        check(Fr(1, 4) <= ratio <= 1)
        close(float(ratio), weight)
        close(fsum(abs(target[y]-reconstructed[y]) for y in target), 0)
        # One electric seam on the unobserved half.  The exact L² density
        # norm is Z/Q.  This law differs from the law with both halves projected.
        a, b = pp[steps//2], np[steps//2]
        raw = {(i, j): a[i][j]*b[j][i] for i, j in product(I, repeat=2)}
        mass = sum(raw.values())
        close(fsum((raw[y]/mass)**2/joint_value
                   for y, joint_value in (p if steps == 4 else q).items()),
              float(1/ratio))
    # A21a.  Observe the cost of one step in the first arc.  Insert
    # the projector only on the other arc and compare to the direct trace.
    t, r = transfer(c, False)
    t0, r0 = transfer(c, True)
    f = mm(r, t)
    expected = tr(mm(mm(r0, t0), np[2]))/tr(np[4])
    read = fsum(sqrt(p[i, j]*p[i, perm[j]])*f[i][j]/pp[2][i][j]
                for perm in PERM for i in I for j in I)/(4*ra)
    close(read, expected)
    wrong = fsum(pn[i, j]*f[i][j]/pp[2][i][j] for i in I for j in I)
    check(abs(expected-wrong) > 1e-8, "the unprojected arc requires one seam")
    aff = source(qa, qb)[2]
    base = source(pa, pb)[2]
    delta = fsum(sqrt(pa[y]*pb[y])*(1-fsum(sqrt(i*j)
                   for i, j in zip(pia[y], pib[y]))) for y in pa)
    close(1-aff, 1-base+delta)
    check(1-aff <= 3*(1-base+1-ra+1-rb)+1e-12)
    check(fsum(abs(pa[y]-ga[y]) for y in pa) > 1e-6, "forgetting centre")
    innovations(qa, qb)
    print(f"Q8  beta=log({c})   X={x:.7g}  X0={xn:.7g}   "
          f"H={h:.7g}  H0={hn:.7g}   L4={l4:.7g}  L4_0={ln:.7g}")


def cube_channels():
    # Six plaquettes in a single 3-cell.  Exactly the 32 even sign
    # configurations are closed, and each has 128 one-cochain lifts.
    edges = [(x, d) for x in range(8) for d in (1, 2, 4) if not x & d]
    loops = []
    for a, b in ((1, 2), (1, 4), (2, 4)):
        for x in (0, 7-a-b):
            loops.append(tuple(edges.index(e) for e in
                ((x, a), (x+a, b), (x+b, a), (x, b))))
    patterns = {}
    for z in range(1 << 12):
        word = tuple(sum((z >> j) & 1 for j in face) % 2 for face in loops)
        patterns[word] = patterns.get(word, 0)+1
    check(len(patterns) == 32 and all(sum(x) % 2 == 0 for x in patterns))
    check(set(patterns.values()) == {128})
    rng = Random(117)
    for _ in range(50):
        base = [rng.randrange(8) for _ in edges]
        face = [prod([base[a], base[b], inv(base[c]), inv(base[d])])
                for a, b, c, d in loops]
        for c in (2, 3, 8):
            def observable(f):
                pairs = []
                for bits in patterns:
                    prices = [cost(g ^ (4*z)) for g, z in zip(f, bits)]
                    pairs.append((c**(12-sum(prices)), sum(prices[:3])))
                return Fr(sum(w*x for w, x in pairs), sum(w for w, x in pairs))
            y = observable(face)
            changed = rng.choice(list(patterns))
            check(y == observable([g ^ (4*z) for g, z in zip(face, changed)]))


def simple_controls():
    for n in (16, 64, 256, 1024, 4096):
        # n equal roots plus one strictly smaller root.
        a, b, d = n+0.5, n+0.25, n+0.125
        p, q = {0: n/a, 1: 0.5/a}, {0: n/d, 1: 0.125/d}
        h, l4 = perron_test(p, q, a, b, d)
        check(.05 < n*h < .2 and .0001 < n**4*l4 < .01)
        # I + projection onto constants, grouped into diagonal and off diagonal.
        p = {0: (n+1)**2/(n*(n+3)), 1: (n-1)/(n*(n+3))}
        q = {0: (n+7)**2/(n*(n+63)), 1: 49*(n-1)/(n*(n+63))}
        h, l4 = perron_test(p, q, (n+3)/4, (n+15)/16, (n+63)/64)
        check(.01 < n*l4 < 30)
    # U(1)^3 fixed magnetic frequency, no spatial shift.
    v1, v3 = 1/tanh(pi/32), 1/tanh(3*pi/32)
    bound = (2*sqrt(v1*v3)/(v1+v3))**6
    check(bound < 0.45)
    print(f"magnetic Gaussian affinity upper={bound:.8f}")


def transpose(a):
    return list(zip(*a))


def norm2(a):
    return fsum(x*x for row in a for x in row)


def dist2(a, b):
    return fsum((x-y)**2 for row, col in zip(a, b) for x, y in zip(row, col))


def unit(a):
    v = sqrt(norm2(a))
    return [[x/v for x in row] for row in a]


def synthetic(b):
    return unit(mm(mm(b, transpose(b)), b))


def posterior_scores(b):
    def probability(a):
        return {(i, j): x*x for i, row in enumerate(a) for j, x in enumerate(row)}
    return source(probability(b), probability(synthetic(b)))[2:]


def information(p):
    a = list(map(fsum, p))
    b = list(map(fsum, transpose(p)))
    return fsum(x*log(x/(a[i]*b[j])) for i, row in enumerate(p)
                for j, x in enumerate(row))


def hierarchy():
    # Joint samples of two original variables and their two reports,
    # with a simultaneous centre flip.  They need not be Markov chains.
    rng = Random(4117)
    m = range(4)
    pair = list(product(m, repeat=2))
    for _ in range(48):
        seed = [[rng.randrange(1, 1001) for _ in pair] for _ in pair]
        a = [[seed[i][j]+seed[i ^ 5][j ^ 5] for j in range(16)]
             for i in range(16)]
        total = sum(map(sum, a))
        joint_law = [[x/total for x in row] for row in a]
        overall = information(joint_law)
        root = [[sqrt(x) for x in row] for row in joint_law]
        lifts, projections, losses = [], [], []
        for side in (0, 1):
            inds = [p[side] for p in pair]
            # Marginal on (X,Y) or (C,D).
            p = [[0.0]*4 for _ in m]
            for i, j in product(range(16), repeat=2):
                p[inds[i]][inds[j]] += joint_law[i][j]
            b = [[sqrt(x) for x in row] for row in p]
            d = information(p)
            lam = eigenvalue(mm(b, transpose(b)))
            check(-log(lam) <= d+1e-13)
            left = list(map(fsum, joint_law))
            right = list(map(fsum, transpose(joint_law)))
            a1 = [sqrt(x/fsum(p[inds[i]])) for i, x in enumerate(left)]
            a2 = [sqrt(x/fsum(transpose(p)[inds[i]])) for i, x in enumerate(right)]

            def embed(mat):
                return [[a1[i]*a2[j]*mat[inds[i]][inds[j]]
                         for j in range(16)] for i in range(16)]

            lift = embed(b)
            kl = fsum(joint_law[i][j]*log(joint_law[i][j]/lift[i][j]**2)
                      for i, j in product(range(16), repeat=2))
            close(kl, overall-d)
            check(dist2(lift, root) <= kl+1e-13)
            losses.append(kl)
            lifts.append(lift)
            close(dist2(synthetic(lift), embed(synthetic(b))), 0)
            for h1, h2 in zip(posterior_scores(lift), posterior_scores(b)):
                close(h1, h2)
            projected = unit([[0.5*(b[i][j]+b[i ^ 1][j]) for j in m] for i in m])
            high = unit([[0.5*(lift[i][j]+lift[i ^ 5][j]) for j in range(16)]
                         for i in range(16)])
            close(dist2(high, embed(projected)), 0)
            projections.append(high)
        check(dist2(*lifts) <= 2*sum(losses)+1e-13)
        check(dist2(*projections) <= 8*dist2(*lifts)+1e-13)
    # Spatial stretches in X2 and the four successive Q3 costs in units u.
    k = Fr(31, 3)*Fr(31, 7)*Fr(31, 31)
    check(k < 46)
    density = Fr(0)
    for s in (1, 4, 8, 32):
        density = 2*density+2*Fr(4, 3)**3/s
    check(density < 45)


def entropy(x):
    return 0 if x <= 0 or x >= 1 else -x*log(x)-(1-x)*log(1-x)


def bernoulli_mean(f, p, b):
    return fsum(comb(b, j)*p**j*(1-p)**(b-j)*f(j/b)
                for j in range(b+1))


def bounded_trials():
    # Exact enumeration of the matchings and the Bernoulli count, with
    # floating evaluation of the entropy and square roots.  2 by 3 also
    # checks which opposite columns of the three-cycle must be retained.
    rng = Random(7117)
    for _ in range(24):
        seed = [[rng.randint(1, 99) for _ in range(3)] for _ in range(2)]
        norm = sum(map(sum, seed))
        p = [[x/norm for x in row] for row in seed]
        h = information(p)
        root = [[sqrt(x) for x in row] for row in p]
        rho = mm(root, transpose(root))
        cube = mm(rho, root)
        moments = {2: tr(pow2(rho)), 3: norm2(cube)}
        for b in (2, 5, 16):
            first = bernoulli_mean(entropy, fsum(p[1]), b)
            second = fsum((x+y)*bernoulli_mean(entropy, y/(x+y), b)
                          for x, y in transpose(p))
            check(h-1e-12 <= first-second+1/b <= h+2/b+1e-12, "A31")
            rates = {}
            for k in (2, 3):
                mass = 0
                observed = [[0.0]*3 for _ in range(2)]
                exact = [[0.0]*3 for _ in range(2)]
                for aa in product(range(2), repeat=k):
                    for bb in product(range(3), repeat=k):
                        x, y = 1, 1
                        for i in range(k):
                            x *= p[aa[i]][bb[i]]
                            y *= p[aa[i]][bb[(i+1) % k]]
                        accept = bernoulli_mean(lambda z: 2*sqrt(z*(1-z)), x/(x+y), b)
                        value = (x+y)*accept/2
                        check(0 <= value <= sqrt(x*y)+1e-13)
                        mass += value
                        observed[aa[0]][bb[-1]] += value
                        exact[aa[0]][bb[-1]] += sqrt(x*y)
                rates[k] = mass
                check(moments[k]-4/sqrt(b) <= mass <= moments[k]+1e-13)
                close(fsum(map(fsum, exact)), moments[k])
                if k == 3:
                    for i, j in product(range(2), range(3)):
                        close(exact[i][j], cube[i][j]**2)
                    err = fsum(abs(observed[i][j]/mass-exact[i][j]/moments[3])
                               for i, j in product(range(2), range(3)))
                    check(err <= 8/(moments[3]*sqrt(b)))
            v = moments[3]/moments[2]**3-1/moments[2]
            upper = (rates[3]+4/sqrt(b))/rates[2]**3 - 1/(rates[2]+4/sqrt(b))
            check(v <= upper+1e-12)


def pressure_arithmetic():
    check(512*Fr(81, 943)*(1+Fr(1, 8192))+1+Fr(1, 128) < 45, "A6")
    check(16*(1+Fr(81, 943)) < 18, "A28")
    for den in (2, 4, 6, 8, 10, 12, 64):
        for i in range(1, 129):
            delta = Fr(i, 128)
            r, sigma = 1+delta, Fr(2, den)
            x = 4+2*delta
            check(den*((2+delta)*sigma) == x and Fr(4, den) == 2*sigma)
            check(2/r >= 1)
            for power in range(1, 6):
                g = lambda a: Fr(4, 1)/a
                g2, g4, gx = g(2)**power, g(4)**power, g(x)**power
                check((2+delta)*g4-2*gx >= delta*g4)
                check((1-1/r)*g2+g4/r-gx <= 2*delta*g2)
    rng = Random(117)
    for _ in range(5000):
        energies = [0.0]+[rng.random()**3*8 for _ in range(rng.randrange(1, 80))]
        a = fsum(exp(-x) for x in energies)
        b = fsum(exp(-2*x) for x in energies)
        x = a*a/b
        m = rng.randrange(2, 65)
        fm = log(a)-log(fsum(exp(-m*w) for w in energies))/m
        check(0 <= log(a)-fm <= log(x)/m+1e-14)
        check(abs(exp(fm)-exp(2*fm)/x-a+b) <= x*log(x)/m+1e-13)
        check(fsum(exp(-w)*(1-exp(-w/2))**2 for w in energies) <= a-b+1e-13)


if __name__ == "__main__":
    for a, b, c in product(range(8), repeat=3):
        check(mul(mul(a, b), c) == mul(a, mul(b, c)))
        check(mul(a, inv(a)) == 0)
    for c in (2, 3, 5):
        compare(c)
    cube_channels()
    simple_controls()
    pressure_arithmetic()
    hierarchy()
    bounded_trials()
    print("OK  3 finite Q8 controls, 150 lifts, 4480 stretches, "
          "5000 spectra, 48 common embeddings, 72 entropy/cycle trials")
