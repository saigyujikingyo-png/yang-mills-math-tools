"""Independent finite checks for CN1--34. Python 3, standard library. No writes."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
import math
from pathlib import Path
from random import Random
import re

RNG = Random(136)
S = (0, 1, 2, 3)


def norm2(v):
    return sum(u * u for u in v)


def stereographic(a):
    r = norm2(a)
    return ((1 - r)/(1 + r),) + tuple(2*x/(1 + r) for x in a)


def hats(x, step):
    assert norm2(x) == 1
    raw = [((j, s), max(0, s*x[j] - F(1, 4))) for j in S for s in (-1, 1)]
    total = sum(a for _, a in raw)
    assert total >= F(1, 4)
    out = {}
    for (j, s), w in raw:
        if not w:
            continue
        u = tuple(x[i] for i in S if i != j)
        pos = [z/step for z in u]
        grid = [z // 1 for z in pos]
        bary = [0, 0, 0]
        for z in product((0, 1), repeat=3):
            node = tuple(i+j0 for i, j0 in zip(grid, z))
            p = math.prod(1-abs(v-i) for v, i in zip(pos, node))
            if p > 0:
                assert norm2([step*(abs(i)+1) for i in node]) < 1-F(1, 64)
                out[j, s, node] = p*w/total
                for h in range(3):
                    bary[h] += p*node[h]*step
        assert tuple(bary) == u
    assert sum(out.values()) == 1 and 1 <= len(out) <= 64
    return out


def chart_check():
    # A dense group of points checks overlapping hats in the discrete adjoint.
    step = F(1, 256)
    pts = [stereographic(tuple(F(a, 1024) for a in vec))
           for vec in product((-2, -1, 0, 1), repeat=3)]
    pts += [stereographic(tuple(F(RNG.randint(-34, 34), 37) for _ in range(3)))
            for _ in range(180)]
    pts += [(s*F(1, 2), F(1, 2), F(1, 2), F(1, 2)) for s in (-1, 1)]
    a = [hats(x, step) for x in pts]
    bins = defaultdict(list)
    for i, row in enumerate(a):
        for z, p in row.items():
            bins[z].append((i, p))
    measure = [F(i+1, len(pts)*(len(pts)+1)//2) for i in range(len(pts))]
    K = [defaultdict(F) for _ in pts]
    for rows in bins.values():
        mu = sum(measure[i]*p for i, p in rows)
        for (i, p), (j, q) in product(rows, repeat=2):
            K[i][j] += p*q*measure[j]/mu
    moves = 0
    for i, row in enumerate(K):
        assert sum(row.values()) == 1
        for j, u in row.items():
            assert measure[i]*u == measure[j]*K[j][i]
            if i != j:
                moves += 1
    assert moves > 1000
    print("CN2 exact hats, occupied letters, off-diagonal moves", len(a), len(bins), moves)


def moment(l):
    if l % 2:
        return F()
    j = l//2
    return F(math.comb(l, j), 4**j*(j+1))


def pin_moments():
    # Match unnormalised exp(s*x) coefficients at the actual S^3 moments.
    def c(power, l):
        return moment(power+l)/math.factorial(l) if l >= 0 else F()
    for k in range(103):
        assert c(0, k-2)-c(2, k-2) == 3*c(1, k-1)
        assert c(0, k-4)-2*c(2, k-4)+c(4, k-4) == 5*(c(1, k-3)-c(3, k-3))
    # Noncommuting two-colour update. Use an exact power version of Holder.
    checks = 0
    for w in ((1, 3, 5, 7), (13, 7, 2, 5), (1, 1, 1, 1)):
        p = [F(t, sum(w)) for t in w]
        for u in (F(1, 8), F(3, 50)):
            def flip(g, b):
                return [(1-u)*v+u*g[i ^ b] for i, v in enumerate(g)]
            p1, p2 = flip(p, 1), flip(p, 2)
            p12 = flip(p1, 2)
            moments = [sum(t*(v/t)**128 for t, v in zip(p, q)) for q in (p1, p2)]
            for i in range(4):
                # q12 <= M1^(1/128)*M2^(127/128^2)*p^((127/128)^2)
                # Strengthen the test by checking both single steps before composing.
                assert p12[i]**128 <= moments[0]*p2[i]**127
                assert p2[i]**128 <= moments[1]*p[i]**127
                checks += 1
    assert F(127, 128)**19 > F(4, 5)
    assert F(127, 128)**19-F(3, 256) > F(2, 3)
    print("CN3--4 exact spherical coefficients, colour checks", 206, checks)


def gamma_prefix(x, j):
    u = x >> j
    body = format(u+1, "b")
    low = format(x % (1 << j), "0%db" % j) if j else ""
    return low + "0"*(len(body)-1)+body


def prefix_check():
    count = 0
    for j in range(17):
        values = list(range(240))+[RNG.randrange(1 << 50) for _ in range(132)]
        seq = "".join(gamma_prefix(i, j) for i in values)
        c = 0
        for i in values:
            low = int(seq[c:c+j], 2) if j else 0
            c += j
            h = seq.index("1", c)-c
            high = int(seq[c+h:c+2*h+1], 2)-1
            c += 2*h+1
            assert (high << j)+low == i
            count += 1
        assert c == len(seq)
    print("CN5--7 exact ordered rank prefixes", count)


def times(a, b):
    x, y, z, w = a
    r, s, t, u = b
    return (x*r-y*s-z*t-w*u, x*s+y*r+z*u-w*t,
            x*t-y*u+z*r+w*s, x*u+y*t-z*s+w*r)


def inv(a):
    return (a[0], -a[1], -a[2], -a[3])


def mult(*items):
    z = (1, 0, 0, 0)
    for x in items:
        z = times(z, x)
    return z


def geometry():
    # Axis 0 is time. Recover all six co-oriented staples by linearity in a
    # transported basis. Test that only one of them reads the changed slice.
    basis = tuple(tuple(int(i == j) for i in S) for j in S)
    q8 = basis + tuple(tuple(-x for x in v) for v in basis)
    stats = [0]*5
    for dims in ((5, 6, 4, 4), (6, 7, 5, 4), (7, 8, 4, 5)):
        vertices = list(product(*(range(d) for d in dims)))
        def shift(p, i):
            return tuple((a+int(i == j)) % d for j, (a, d) in enumerate(zip(p, dims)))
        edges = list(product(vertices, S))
        U = {e: RNG.choice(q8) for e in edges}
        faces = defaultdict(list)
        for p in vertices:
            for i in S:
                for j in range(i+1, 4):
                    plaq = (((p, i), 1), ((shift(p, i), j), 1),
                            ((shift(p, j), i), -1), ((p, j), -1))
                    for e, sign in plaq:
                        faces[e].append(plaq)
        assert all(len(faces[e]) == 6 for e in edges)
        w = dims[1]-2
        k = w//2
        B = dims[2]*dims[3]
        residual = [(p, d) for p, d in edges if p[0] == 0 and
                    ((d == 1 and p[1] == k) or (d in (2, 3) and 0 < p[1] < w))]
        assert len(residual) == (2*w-1)*B
        g = {p: basis[0] for p in vertices}
        for y, z in product(range(dims[2]), range(dims[3])):
            path = [(0, x, y, z) for x in range(w+1)]
            line = [U[p, 1] for p in path[:-1]]
            for i in range(k):
                g[path[i+1]] = times(g[path[i]], line[i])
            for i in reversed(range(k+1, w)):
                g[path[i]] = times(g[path[i+1]], inv(line[i]))
            assert mult(g[path[k]], line[k], inv(g[path[k+1]])) == mult(*line)
        def chart(e):
            p, i = e
            return mult(g[p], U[e], inv(g[shift(p, i)]))
        for p, i in residual:
            if i not in (2, 3) or p[1] >= w-1 or p[1] == k:
                continue
            p1, p2 = shift(p, 1), shift(p, i)
            loop = mult(U[p, 1], U[p1, i], inv(U[p2, 1]), inv(U[p, i]))
            assert norm2([a-b for a, b in zip(chart((p, i)), chart((p1, i)))]) == 2*(1-loop[0])
            stats[0] += 1
        new = U.copy()
        for e in residual:
            new[e] = RNG.choice(q8)
        colours = {}
        for p, i in residual:
            v = (shift(p, 0), i)
            around = {e for plaq in faces[v] for e, _ in plaq}-{v}
            assert len(around) == 18
            forbidden = {colours[e] for e in around if e in colours}
            colours[v] = next(h for h in range(19) if h not in forbidden)
            a = U[p, 0]
            b = inv(U[shift(p, i), 0])
            def coeff(config, plaq):
                result = []
                for z in basis:
                    # transported value is a V b
                    var = mult(inv(a), z, inv(b))
                    links = []
                    for e, orientation in plaq:
                        link = var if e == v else config[e]
                        links.append(link if orientation == 1 else inv(link))
                    result.append(mult(*links)[0])
                return tuple(result)
            left = tuple(coeff(U, P) for P in faces[v])
            right = tuple(coeff(new, P) for P in faces[v])
            hit = [any(e == (p, i) for e, _ in P) for P in faces[v]]
            assert sum(hit) == 1
            assert left[hit.index(True)] == U[p, i]
            assert right[hit.index(True)] == new[p, i]
            assert all(l == r for l, r, t in zip(left, right, hit) if not t)
            stats[1] += 1
            stats[2] += len(left)
            stats[3] += sum(e in colours for e in around)
        stats[4] = max(stats[4], 1+max(colours.values()))
    print("CN5 and CN18 tree faces, links, staples, adjacencies, max colours", *stats)


def matmul(a, b):
    bt = list(zip(*b))
    return [[sum(x*y for x, y in zip(row, col)) for col in bt] for row in a]


def tv(p, q):
    return sum(abs(t-u) for t, u in zip(p, q))/2


def divergence(p, q):
    return math.fsum(float(x)*math.log(float(x/y)) for x, y in zip(p, q) if x)


def transfer():
    # Exact rational probabilities. The common operator is (I+positive
    # symmetric random walk)/2. All spectral inequalities use that same S.
    stats = [0]*6
    worst = 0.
    for n in (3, 4, 5, 6):
        I = [[int(i == j) for j in range(n)] for i in range(n)]
        for sample in range(3):
            weights = [[0]*n for _ in range(n)]
            for i in range(n):
                for j in range(i):
                    weights[i][j] = weights[j][i] = RNG.randint(1, 11)
            d = 2*max(map(sum, weights))+sample*70
            T = [[F(w, d) for w in row] for row in weights]
            for i in range(n):
                T[i][i] = 1-sum(T[i])
            P = [I, T]
            for k in range(2, 21):
                P.append(matmul(T, P[-1]))
            K = [sum(mat[i][i] for i in range(n)) for mat in P]
            for k in (7, 10, 19, 20):
                pi = [P[k][x][x]/K[k] for x in range(n)]
                for r in (1, k//4, k//2):
                    # Also tests the rank-one multiplication observable on a zero-length arc.
                    s = k-2*r
                    j = 2*r
                    G = [math.sqrt(float(P[j][x][x])) for x in range(n)]
                    V = [[float(t)/G[x] for t in row] for x, row in enumerate(P[r])]
                    den = [P[k][x][x]/P[j][x][x] for x in range(n)]
                    assert sum(p/a for p, a in zip(pi, den)) == K[j]/K[k]
                    path = [(a, b) for a in range(n) for b in range(n) if P[s][a][b]]
                    law = [[P[r][x][a]*P[s][a][b]*P[r][b][x]/P[k][x][x]
                            for a, b in path] for x in range(n)]
                    assert all(sum(row) == 1 for row in law)
                    Gshort = [math.sqrt(float(P[r][x][x])) for x in range(n)]
                    q0 = [Gshort[a]*float(P[s][a][b])*Gshort[b] for a, b in path]
                    Z = math.fsum(q0)
                    assert Z <= float(K[r])+1e-12
                    q = [t/Z for t in q0]
                    ms = 0.
                    for x in range(n):
                        for l, (a, b) in enumerate(path):
                            px = V[x][a]*float(P[s][a][b])*V[x][b]/float(den[x])
                            worst = max(worst, abs(px-float(law[x][l])))
                            envelope = Z*float(P[r][x][x]/P[k][x][x])
                            assert px <= q[l]*envelope+1e-12
                            ms += float(pi[x])*px*px/q[l]
                            stats[1] += 1
                    assert ms <= float(K[r]**2/K[k])+1e-11
                    energy = 0.
                    for x, y in product(range(n), repeat=2):
                        d2 = math.fsum((a-b)**2 for a, b in zip(V[x], V[y]))
                        corr = float(P[j][x][y])/(G[x]*G[y])
                        worst = max(worst, abs(d2-2*(1-corr)))
                        assert float(tv(law[x], law[y])) <= 4*math.sqrt(d2)/float(den[x])+1e-13
                        energy += float(T[x][y]*P[k-1][x][y]/K[k])*d2/2
                        stats[2] += 1
                    assert energy <= 4*float((K[j-1]-K[j])/K[k])+1e-12
                    stats[0] += 1
                    # Compare posterior laws and information loss after quantisation.
                    enc = [[F(3, 4) if x % 2 == a else F(1, 4) for a in (0, 1)]
                           for x in range(n)]
                    avg = []
                    for a in (0, 1):
                        row = [pi[x]*enc[x][a] for x in range(n)]
                        avg.append([sum(row[x]*law[x][l] for x in range(n))/sum(row)
                                    for l in range(len(path))])
                    eps = sum(pi[x]*enc[x][a]*tv(law[x], avg[a])
                              for x, a in product(range(n), (0, 1)))
                    kl = math.fsum(float(pi[x]*enc[x][a])*divergence(law[x], avg[a])
                                   for x, a in product(range(n), (0, 1)))
                    if eps:
                        t = float(eps)
                        assert kl <= -t*math.log(t)-(1-t)*math.log1p(-t)+t*math.log(ms/t**2)+1e-12
                    else:
                        assert abs(kl) <= 1e-12
                    # Coarsen a terminal slice to a noninjective label. Compare
                    # the real early label with the posterior of a far translate.
                    posterior = [[sum(w for (a, _), w in zip(path, row) if a % 2 == i)
                                  for i in (0, 1)] for row in law]
                    left = right = 0
                    for x, y in product(range(n), repeat=2):
                        w = T[x][y]*P[k-1][x][y]/K[k]
                        left += w*(1-posterior[x][y % 2])
                        right += w*(int(x % 2 != y % 2)+(1-posterior[x][x % 2]))
                        for xx in range(n):
                            if posterior[x][y % 2] > F(3, 4):
                                if tv(posterior[x], posterior[xx]) < F(1, 4):
                                    assert posterior[xx][y % 2] > F(1, 2)
                                    stats[4] += 1
                            stats[5] += 1
                    assert left <= right
                    stats[3] += 1
    assert worst < 1e-12 and stats[4] > 0
    print("CN8--15 transfers, arc weights, pairs, KL tests, label hits/total",
          *stats, "max floating residual %.3g" % worst)


def vMF(beta, s, n=768):
    # Sphere S^3. Gauss-Chebyshev rule of the second kind. The radial variable
    # q is scaled before computing the mean and variance to avoid loss of precision.
    nodes = [(math.pi*j/(n+1)) for j in range(1, n+1)]
    qa = [(2*beta*math.sin(t/2)**2, math.sin(t)**2) for t in nodes]
    vals = [(q, w*math.exp(-s*q)) for q, w in qa]
    mass = math.fsum(w for q, w in vals)
    mean = math.fsum(w*q for q, w in vals)/mass
    var = math.fsum(w*(q-mean)**2 for q, w in vals)/mass
    return mean, var, math.log(2*mass/(n+1))+beta*s


def neighbour_test():
    ntest = wrong = imprecise = 0
    affinity_ratio = math.inf
    lower = math.inf
    maxerr = mgfmax = 0.
    for beta, t, angle in product((16, 32, 77, 128), (5.1, 5.75, 5.95), (0., .004, .018)):
        a = math.cos(angle)
        h = math.sin(angle)
        assert (t-a)**2+h*h <= 25
        Bt, var, logt = vMF(beta, t)
        At = 1-Bt/beta
        mu = var*t/(a*At)
        for theta, az in product((1.e-5, .001, .008, .03, .3, .9, 1.8, 2.9, math.pi),
                                 (-1., -.3, .6, 1.)):
            # y = (a,h,0,0), angle to x is theta. The direction with az=-1
            # moves x toward u for the smallest theta.
            x0 = a*math.cos(theta)-h*az*math.sin(theta)
            x1 = h*math.cos(theta)+a*az*math.sin(theta)
            x2 = math.sqrt(1-az**2)*math.sin(theta)
            dx = (x0-a, x1-h, x2)
            d2 = 4*math.sin(theta/2)**2
            v = (t+dx[0], dx[1], dx[2])
            r = math.sqrt(norm2(v))
            Br, vr, loga = vMF(beta, r)
            Ar = 1-Br/beta
            b = (Bt-Br)/(r-t) if abs(r-t) > 1e-9 else var
            q2 = norm2(dx[1:])
            phi0 = beta*(At-Ar*v[0]/r)
            if phi0 < -1e-10:
                wrong += 1
            phi = phi0-mu*Ar*h*dx[1]/r
            exact = (b*d2/(2*a)+(beta*Ar/r-b)*q2/(r+t+dx[0])
                     +(b/a-mu*Ar/r)*h*dx[1])
            maxerr = max(maxerr, abs(exact-phi))
            assert abs(phi-exact) <= 3.e-10
            if theta >= .001:
                lower = min(lower, phi/(d2+beta*q2))
                assert phi >= .004*(d2+beta*q2)
                # Hellinger test. Here the role of x and y is reversed in CN30.
                mid = math.sqrt(norm2((t+dx[0]/2, dx[1]/2, dx[2]/2)))
                gap = (logt+loga)/2-vMF(beta, mid)[2]
                ratio = -2*math.expm1(-gap)/min(1., beta*d2)
                affinity_ratio = min(affinity_ratio, ratio)
                assert ratio > .0004
            else:
                imprecise += 1
                assert phi > -1e-11
            for s in (-.17, .09):
                vec = (beta*v[0]-s*beta, beta*v[1]-s*mu*h, beta*v[2])
                norm = math.sqrt(norm2(vec))
                lmgf = s*(beta*At-phi)+vMF(beta, norm/beta)[2]-loga
                assert lmgf >= -1e-11
                mgfmax = max(mgfmax, lmgf/(s*s*(1+phi)))
                assert lmgf <= 4*s*s*(1+phi)
            ntest += 1
    assert wrong > 0 and imprecise > 0
    print("CN19--22 tilted poles, uncorrected reversals, cancellation probes",
          ntest, wrong, imprecise, "min ratio %.4g max residual %.3g MGF ratio %.3g" %
          (lower, maxerr, mgfmax))
    print("CN30 spherical affinity checks", ntest-imprecise, "minimum ratio %.5g" % affinity_ratio)


def overlap():
    # Exact binary test of the transfer of the good event and covering a
    # distortion ball. X is unbiased and V given X is a product binary channel.
    ntests = nontrivial = illegal = 0
    for m in range(3, 10):
        for pin in (F(1, 9), F(1, 7)):
            N = 1 << m
            def masses(j):
                return [math.comb(j, i)*pin**i*(1-pin)**(j-i) for i in range(j+1)]
            typical = masses(m)
            shifted = []
            for d in range(m+1):
                s = [F()]*(m+1)
                for i, a in enumerate(masses(m-d)):
                    for j, b in enumerate(masses(d)):
                        s[i+d-j] += a*b
                assert sum(s) == 1
                assert sum(p*(j-m*pin) for j, p in enumerate(s)) == d*(1-2*pin)
                shifted.append(s)
            for cut in range(m+1):
                # Retain cut coordinates, set the others to zero.
                D = 1 << cut
                r = m-cut
                dist = [F(math.comb(r, d), 1 << r) for d in range(r+1)]
                # Original Y is uniform. On the image Y the common density
                # is computed from unconditional V on every discarded bit.
                eta = sum(math.comb(r, d)*min(pin**d*(1-pin)**(r-d)/(1 << r),
                                              F(1, 1 << r)) for d in range(r+1))
                assert eta == F(D, N)
                for H in (F(1, 3), F(5, 6), F(4, 3), F(2)):
                    true_bad = sum(t for j, t in enumerate(typical) if j-m*pin > H)
                    out_good = sum(dist[d]*v for d in range(r+1)
                                   for j, v in enumerate(shifted[d]) if j-m*pin <= H)
                    missed = sum(dist[d]*v for d in range(r+1)
                                 for j, v in enumerate(shifted[d])
                                 if j-m*pin <= H and d*(1-2*pin) > 2*H)
                    radius = int(2*H/(1-2*pin))
                    small = sum(dist[:radius+1])
                    cover = F(D*sum(math.comb(m, j) for j in range(min(radius, m)+1)), N)
                    assert eta-true_bad <= out_good
                    assert eta-true_bad-missed <= out_good-missed <= small <= cover
                    nontrivial += int(small < 1 and out_good > 0 and missed > 0)
                    ntests += 1
            # If a decoder sees V, it can sample a new X | V with no bits.
            # Then original and resulting joint laws coincide, yet the
            # mismatches relative to the original X have positive mean.
            for v in (0, 1):
                for y in (0, 1):
                    p = sum(F(1, 2)*(pin if x != v else 1-pin)
                            *(pin if y != v else 1-pin) for x in (0, 1))
                    assert p == F(1, 2)*(pin if v != y else 1-pin)
                    illegal += 1
    assert nontrivial
    print("CN23--26 overlap/cover checks, nontrivial misses, V-visible controls",
          ntests, nontrivial, illegal)


def posterior_chain():
    # One small model with two noninteracting colours v=(v0,v1),(v2,v3)
    # conditionally on the other colour and all x. V and x have a strictly
    # positive weight. T is a private stochastic function of x.
    states = list(product((0, 1), repeat=4))
    checks = num = 0
    for a in (2, 3, 5):
        for b in (2, 7):
            for rep in (0, 1, 2):
                raw = {}
                def code(x):
                    return (x[0]+x[2]+rep*(x[1]+x[3])) % 3
                for x, v, tag in product(states, states, range(3)):
                    match = sum(t == u for t, u in zip(x, v))
                    near = sum(v[i] == v[j] for i in (0, 1) for j in (2, 3))
                    raw[x, v, tag] = (1+sum(x))*a**match*b**near*(4 if code(x)==tag else 1)
                total = sum(raw.values())
                def projections(indices):
                    def key(x, v, t):
                        return (t, tuple(v[i] for i in indices))
                    pxu, pu = defaultdict(int), defaultdict(int)
                    for (x, v, t), mass in raw.items():
                        k = key(x, v, t)
                        pu[k] += mass
                        pxu[x, k] += mass
                    loss = math.fsum(mass*math.log(pu[k]/mass) for (x, k), mass in pxu.items())/total
                    return key, pu, pxu, loss
                full = projections(tuple(range(4)))[-1]
                J = projections(())[-1]-full
                assert J >= 0
                chain = 0.
                for col in ((0, 1), (2, 3)):
                    others = tuple(i for i in range(4) if i not in col)
                    start = projections(others)[-1]
                    partial = 0.
                    for l, e in enumerate(col):
                        indices = others+col[:l]
                        key, pu, pxu, before = projections(indices)
                        after = projections(indices+(e,))[-1]
                        pxve = defaultdict(int)
                        for (x, v, tag), mass in raw.items():
                            if v[e]:
                                pxve[x, key(x, v, tag)] += mass
                        h = 0.
                        for k in pu:
                            q = {}
                            ww = [0, 0]
                            for x in states:
                                r = F(pxve[x, k], pxu[x, k])
                                if x[e] in q:
                                    assert r == q[x[e]]
                                q[x[e]] = r
                                ww[x[e]] += pxu[x, k]
                            H2 = 2-2*(math.sqrt(float(q[0]*q[1]))
                                      +math.sqrt(float((1-q[0])*(1-q[1]))))
                            h += float(F(2*ww[0]*ww[1], total*pu[k]))*H2
                            checks += 1
                        assert 0 < h <= 4*(before-after)+1e-13
                        partial += before-after
                    assert abs(partial-(start-full)) < 1e-13
                    chain += partial
                assert chain <= 2*J+1e-13
                num += 1
    print("CN27--29 posterior tables, exact conditional group checks", num, checks)


def extra_bits():
    count = 0
    maxgap = 0.
    # An adaptive transcript of two bits picks the output letter.
    for n, pin, mode in product((3, 4, 5), (F(1, 4), F(1, 7)), (0, 1)):
        N = 1 << n
        def letter(x, v):
            a = (v >> (x % n)) & 1
            b = (v >> ((1+x+a) % n)) & 1
            return 2*a+b
        def decode(t):
            return (t*(N//4)+mode*(t ^ 1)) % N
        true = {(x, v): pin**((x ^ v).bit_count())*(1-pin)**(n-(x ^ v).bit_count())/N
                for x, v in product(range(N), repeat=2)}
        px = defaultdict(F)
        joint = defaultdict(F)
        for (x, v), mass in true.items():
            t = letter(x, v)
            px[x, t] += mass
            joint[decode(t), v] += mass
        blind = defaultdict(F)
        for (x, v), mass in true.items():
            for t in range(4):
                blind[decode(t), v] += N*mass*px[x, t]
        leak = math.fsum(-float(p)*math.log(float(N*p)) for p in px.values() if p)
        eta = sum(min(p, joint[k]) for k, p in true.items())
        total = divergence([joint[k] for k in true], [blind[k] for k in true])
        assert total <= leak+1e-13
        for b in range(n):
            def hit(law, t=None):
                return sum(mass for (x, v), mass in law.items()
                           if ((x if t is None else decode(t)) ^ v).bit_count() <= b)
            u, v, w = hit(true), hit(joint), hit(blind)
            assert eta-(1-u) <= v <= sum(hit(true, t) for t in range(4))
            projected = divergence((v, 1-v), (w, 1-w))
            assert projected <= total+1e-13
            assert projected >= max(0., float(eta-(1-u)))*math.log(1/float(w))-math.log(2)-1e-13
            maxgap = max(maxgap, leak-projected)
            count += 1
    print("CN31--34 adaptive two-bit tests", count, "max KL loss %.5g" % maxgap)


def sources():
    source = Path(__file__).with_name("README.md")
    data = source.read_text()
    tags = [int(j) for j in re.findall(r"\\tag\{CN([0-9]+)\}", data)]
    assert tags == list(range(1, 35))
    links = set(re.findall(r"\]\(([^)]*\.md)\)", data))
    for f in links:
        assert (source.parent / f).is_file()
    print("CN references, local links", len(tags), len(links))


if __name__ == "__main__":
    sources()
    chart_check()
    pin_moments()
    prefix_check()
    geometry()
    transfer()
    neighbour_test()
    overlap()
    posterior_chain()
    extra_bits()
