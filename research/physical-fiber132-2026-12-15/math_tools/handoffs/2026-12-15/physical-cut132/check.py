"""Finite audits for QH1--22. Uses only the Python standard library."""

from collections import defaultdict
from fractions import Fraction as Fr
from itertools import combinations, product
from math import (cos, exp, expm1, fsum, hypot, log, pi, sin, sqrt, tan)
from random import Random

GAMMA = 2**(-0.25)
RANDOM = Random(132)


def close(x, y, tol=2e-10):
    assert abs(x-y) <= tol * (1 + abs(x) + abs(y)), (x, y)


def check_geometry(d):
    """Build all time-path squares, cofacial pairs, and the E x E clique."""
    sides = [4, 4, 4, 2*d+3]
    sites = list(product(*(range(n) for n in sides)))
    edges = {(z, a): i for i, (z, a) in enumerate(product(sites, range(4)))}

    def add(z, a):
        return z[:a]+((z[a]+1) % sides[a],)+z[a+1:]

    def edge(x, t, a):
        return edges[(x+(t % sides[3],), a)]

    faces = set()
    for z in sites:
        for i, j in combinations(range(4), 2):
            face = [edges[z, i], edges[z, j], edges[add(z, i), j], edges[add(z, j), i]]
            faces.update(combinations(sorted(face), 2))
    end = [i for (z, a), i in edges.items() if a < 3 and z[-1] in (d, sides[3]-d)]
    faces.update(combinations(sorted(end), 2))
    D = d - 1 + GAMMA
    w = [D] * len(edges)
    squares = defaultdict(float)
    diag = [0.] * len(edges)
    for side in (1, -1):
        for x in product(range(4), repeat=3):
            for axis in range(3):
                span = []
                for k in range(d+1):
                    i = edge(x, side*k, axis)
                    w[i] = GAMMA+k-1 if k else 0
                    span.append((i, 1. if k else GAMMA**2))
                for endpoint in (x, add(x, axis)):
                    items = span[:]
                    for k in range(d):
                        i = edge(endpoint, side*k-(side == -1), 3)
                        w[i] = GAMMA+k-.5 if k else GAMMA**2/(1+GAMMA)
                        items.append((i, .5 if k else 2*GAMMA**2/(1+GAMMA)**2))
                    for i, v in items:
                        diag[i] += v*v/4
                    for (i, v), (j, u) in combinations(sorted(items), 2):
                        squares[i, j] += v*u/2
    for (z, a), i in edges.items():
        assert diag[i] <= (.5 if a < 3 else .375)+1e-12
    for i, j in faces:
        close(squares.get((i, j), 0.), (w[i]-w[j])**2)
    for (i, j), a in squares.items():
        assert a <= (w[i]-w[j])**2 + 1e-12
    # At t=0 using a_0=1 would make the diagonal cost one.
    close(diag[edge((0, 0, 0), 0, 2)] / GAMMA**4, 1.)
    return len(faces | set(squares))


def dot(x, y):
    return fsum(a*b for a, b in zip(x, y))


def matvec(A, x):
    return [dot(r, x) for r in A]


def axpy(x, y, c=1.):
    return [a+c*b for a, b in zip(x, y)]


def eigensystem(A):
    """Small real symmetric matrices, cyclic Jacobi rotations."""
    n = len(A)
    B = [r[:] for r in A]
    V = [[float(i == j) for j in range(n)] for i in range(n)]
    for _ in range(60):
        if max(abs(B[i][j]) for i, j in combinations(range(n), 2)) < 5e-14:
            break
        for i, j in combinations(range(n), 2):
            z = B[i][j]
            if abs(z) < 1e-15:
                continue
            a, b = B[i][i], B[j][j]
            tau = (b-a)/(2*z)
            t = (1 if tau >= 0 else -1)/(abs(tau)+hypot(1., tau))
            c = 1/hypot(1., t)
            s = t*c
            for k in range(n):
                x, y = V[i][k], V[j][k]
                V[i][k], V[j][k] = c*x-s*y, s*x+c*y
                if k in (i, j):
                    continue
                x, y = B[i][k], B[j][k]
                B[k][i] = B[i][k] = c*x-s*y
                B[k][j] = B[j][k] = s*x+c*y
            B[i][i], B[j][j] = a-t*z, b+t*z
            B[i][j] = B[j][i] = 0.
    else:
        raise AssertionError("Jacobi convergence")
    out = sorted((B[i][i], V[i]) for i in range(n))
    for a, v in out:
        close(dot(v, v), 1.)
        assert max(map(abs, axpy(matvec(A, v), v, -a))) < 1e-10
    return out


def gap_formula(d, r):
    # Even Perron vector cos(k*w), with the endpoint equation imposed.
    lo, hi = 0., pi/(2*d)
    for _ in range(80):
        w = (lo + hi)/2
        if tan(d*w)*tan(w) < (1-r)*(1+r)/(1+r*r):
            lo = w
        else:
            hi = w
    return ((1-r)**2+4*r*sin((lo+hi)/4)**2)/(1+r*r)


def check_chain(layers, d, mids, ends, weight, special=None):
    """Compare the full heat bath and the rectangular M to E transfer."""
    n = len(layers)
    states = [tuple(2*((i >> j) & 1)-1 for j in range(n)) for i in range(2**n)]
    weights = [weight(x) for x in states]
    p = [v/fsum(weights) for v in weights]
    D = d-1+GAMMA
    cD = .5/D**2
    w = [min(D, GAMMA+abs(k)-1)/D if k else 0. for k in layers]

    def generator(v):
        mat = [[0.]*len(p) for _ in p]
        for i, t in enumerate(p):
            for j, speed in enumerate(v):
                k = i ^ (1 << j)
                mat[i][i] += speed*p[k]/(t+p[k])
                mat[i][k] = -speed*sqrt(t*p[k])/(t+p[k])
        return mat

    def projection(sites):
        idx = [sum(((i >> j) & 1) << k for k, j in enumerate(sites))
               for i in range(len(p))]
        marg = [0.]*(2**len(sites))
        for i, a in enumerate(idx):
            marg[a] += p[i]
        return [[sqrt(t/marg[a]) if a == b else 0. for a, t in zip(idx, p)]
                for b in range(len(marg))]

    PM, PE = projection(mids), projection(ends)
    Tcols = [matvec(PE, v) for v in PM]
    pairs = eigensystem([[dot(a, b) for a in Tcols] for b in Tcols])[::-1]
    L = generator([1.]*n)
    roots = eigensystem(L)
    close(roots[0][0], 0.)
    assert roots[1][0] > 0.
    close(pairs[0][0], 1.)
    if special is not None:
        r = special
        close(roots[1][0], gap_formula(d, r))
        close(pairs[1][0], 2*r**(2*d)/(1+r**(2*d)))
    for lo, hi in ((1., -1.), (1., 0.), (-.3, 1.8)):
        v = [lo+(hi-lo)*x for x in w]
        Lv, Lv2 = generator(v), generator([x*x for x in v])
        for _ in range(8):
            u = [RANDOM.uniform(-1., 1.) for _ in p]
            vu, Lu = matvec(Lv, u), matvec(L, u)
            rhs = dot(matvec(Lv2, u), Lu)+cD*(hi-lo)**2*dot(u, Lu)
            assert dot(vu, vu) <= rhs+1e-9

    right = []
    for number, (theta2, vec) in enumerate(pairs[1:], start=1):
        theta = sqrt(theta2)
        cutoff = (1-theta)/(theta*D**2)
        assert roots[number][0] <= cutoff + 1e-10
        f = matvec(zip(*PM), vec)
        g = [x/theta for x in matvec(zip(*PE), matvec(PE, f))]
        close(dot(f, g), theta)
        right.append((f, g))
        for coeff in ([1.]*number, [(-1.)**k/(k+1) for k in range(number)]):
            x = matvec(zip(*(pair[0] for pair in right)), coeff)
            y = matvec(zip(*(pair[1] for pair in right)), coeff)
            F = axpy(x, y)
            rho = dot(x, y)/dot(x, x)
            inv = fsum(dot(F, u)**2/z for z, u in roots[1:])
            assert inv/dot(F, F) >= D*D*rho/(1-rho)-1e-7
        mass = [(z, dot(f, u)**2) for z, u in roots[1:]]
        close(fsum(a for z, a in mass), 1.)
        for s in (.001, .1, .5, 1., 11.):
            q = fsum(a*z/(z+s) for z, a in mass)
            tail = fsum(a for z, a in mass if z > s)
            loss = fsum(a*(1-exp(-s*z)) for z, a in mass)
            err = 1-theta2
            assert q <= (1+cD/s)*err + 1e-10
            assert tail <= (1+sqrt(cD/s))**2 * err + 1e-10
            assert loss <= (2+cD*s)*err + 1e-10
        prev = f
        for k in range(1, d+1):
            shell = projection([i for i, j in enumerate(layers) if abs(j) == k])
            curr = matvec(zip(*shell), matvec(shell, f))
            close(dot(prev, curr), dot(curr, curr))
            prev = curr
        close(dot(prev, prev), theta2)
    return len(right)


def check_spectra():
    cases = 0
    for r in (.35, .81, .997):
        cases += check_chain([-2, -1, 0, 1, 2], 2, [2], [0, 4],
                             lambda x: product_of(1+r*a*b for a, b in zip(x, x[1:])), r)
    # A nonuniform six-site circle, then integrating out the outer site.
    def ring(x):
        return exp(sum((.9+.16*i)*x[i]*x[(i+1) % 6]+.23*sin(i)*x[i] for i in range(6)))
    cases += check_chain([-2, -1, 0, 1, 2, 3], 2, [2], [0, 4], ring)
    cases += check_chain([-2, -1, 0, 1, 2], 2, [2], [0, 4],
                         lambda x: ring(x+(-1,))+ring(x+(1,)))
    # Two spatial columns. Integrating the exterior induces a four-spin factor at E.
    for strength in (.35, 1.45, 2.05):
        def two_columns(x):
            interaction = sum((1+.03*i)*x[i]*x[i+2] for i in range(4))
            bias = sum(.14*x[i]*x[i+1]+.035*x[i] for i in range(0, 6, 2))
            return exp(strength*interaction+bias)*(1+.31*x[0]*x[1]*x[4]*x[5])
        cases += check_chain([-1, -1, 0, 0, 1, 1], 1, [2, 3], [0, 1, 4, 5],
                             two_columns)
    return cases


def product_of(seq):
    val = 1
    for x in seq:
        val *= x
    return val


def sharpness():
    ratios = []
    for d in (3, 8, 32, 128, 512, 2048):
        r = 1 - 1/d**3
        x = 2*d*log(r)
        theta = sqrt(2*exp(x)/(1+exp(x)))
        delta = -expm1(x)/((1+exp(x))*(1+theta))
        ratio = gap_formula(d, r)*theta*(d-1+GAMMA)**2/delta
        assert 0 < ratio < 1
        ratios.append(ratio)
    assert ratios[-1] > .9998
    return ratios


def put(x, i, u):
    return x[:i]+(u,)+x[i+1:]


def check_two_paths():
    """Enumerate both joint laws on identical supports, with rational weights."""
    signs = (-1, 1)
    states = list(product(signs, repeat=3))
    schedule = (2, 1, 0, 2, 1)
    copied = {max(t for t, j in enumerate(schedule) if j == i) for i in (0, 1)}

    def weight(e, x):
        a, b, c = x
        return (1+2*(a == e))*(1+(a == b))*(1+3*(b == c))*(1+(c == e))

    def heat(e, x, i):
        w = {s: weight(e, put(x, i, s)) for s in signs}
        return {s: Fr(w[s], sum(w.values())) for s in signs}

    leaves = 0
    rows = []
    divergence, observed = [], []
    for e in signs:
        prior = [Fr(weight(e, x), sum(weight(e, y) for y in states)) for x in states]
        terminal = defaultdict(Fr)
        for x0, p0 in zip(states, prior):
            # (first, second, P, Q, exp(ell), exp(ell-2*C_1), sum KL, P(first copies))
            paths = [(x0, (-1,)*3, Fr(1), Fr(1), Fr(1), Fr(1), 0., Fr(1))]
            for t, i in enumerate(schedule):
                updated = []
                for x, y, p, q, ratio, m, kl, bad in paths:
                    a, b = heat(e, x, i), heat(1, y, i)
                    if t in copied:
                        Z = sum(a[s]**2/b[s] for s in signs)
                        ent = sum(float(a[s])*log(a[s]/b[s]) for s in signs)
                        for s in signs:
                            r = a[s]/b[s]
                            updated.append((put(x, i, s), put(y, i, s), p*a[s], q*b[s],
                                            ratio*r, m*r/Z, kl+ent, bad*a[s]))
                    else:
                        for s, u in product(signs, repeat=2):
                            h = a[s]*b[u]
                            updated.append((put(x, i, s), put(y, i, u), p*h, q*h,
                                            ratio, m, kl, bad))
                paths = updated
            row = defaultdict(Fr)
            mgf = overlap_wrong = Fr(0)
            for x, y, p, q, ratio, m, kl, bad in paths:
                assert x[:2] == y[:2] and p == q*ratio
                mgf += p*m
                overlap_wrong += q*bad
                row[y] += q
                terminal[x] += p0*p
                observed.append(float(p0*p)*log(ratio)/2)
                divergence.append(float(p0*p)*kl/2)
            assert mgf == 1 and sum(row.values()) == 1 and overlap_wrong < 1
            rows.append(row)
            leaves += len(paths)
        assert all(terminal[x] == t for x, t in zip(states, prior))
    assert all(row == rows[0] for row in rows)
    close(fsum(observed), fsum(divergence))
    assert fsum(observed) > .01
    return leaves, fsum(observed)


def quaternion(a, b):
    w, x, y, z = a
    p, q, r, s = b
    return (w*p-x*q-y*r-z*s, w*q+x*p+y*s-z*r,
            w*r-x*s+y*p+z*q, w*s+x*r-y*q+z*p)


def inverse(x):
    return (x[0], -x[1], -x[2], -x[3])


def uniform_unit():
    x = [RANDOM.gauss(0, 1) for _ in range(4)]
    return tuple(v/hypot(*x) for v in x)


def six_staples(beta):
    x = uniform_unit()
    h = [0.]*4
    real = []
    for i in range(6):
        a = uniform_unit()
        b = quaternion(uniform_unit(), uniform_unit())
        c = quaternion(b, a)
        h = axpy(h, c if i % 2 else inverse(c), beta)
        real.append(quaternion(quaternion(a, inverse(x) if i % 2 else x), b)[0])
    close(dot(h, x), beta*fsum(real))
    return h


def log_normalizer(H):
    # Normalized S^3 moments, sum_{k>=0} (r/2)^{2k} / (k!(k+1)!).
    r2 = dot(H, H)
    term = total = 1.
    for k in range(1, 1000):
        term *= r2/(4*k*(k+1))
        total += term
        if term <= total*1e-17:
            return log(total)
    raise AssertionError("S^3 series did not converge")


def check_sphere():
    # Independent angular quadrature for the partition function and Hessian.
    n = 1024
    nodes = [pi*(i+.5)/n for i in range(n)]
    grid = [(cos(t), 2*sin(t)**2/n) for t in nodes]

    def moments(H):
        r = hypot(*H)
        w = [mass*exp(r*z) for z, mass in grid]
        Z = fsum(w)
        mean = fsum(v*z for v, (z, _) in zip(w, grid))/Z
        second = fsum(v*z*z for v, (z, _) in zip(w, grid))/Z
        close(log(Z), log_normalizer(H), 2e-12)
        radial = second-mean**2
        transverse = (1-second)/3
        assert -1e-13 <= min(radial, transverse)
        assert radial <= transverse+1e-12
        assert radial*r*r <= 1.5+1e-10
        assert transverse <= min(.25, 1/r if r else .25)+1e-12
        return log(Z), [(mean/r)*a if r else 0. for a in H]

    count = 0
    for beta in (0., .03, .51, 2., 5., 11.):
        for _ in range(5):
            F = six_staples(beta)
            for G in (six_staples(beta), axpy(F, uniform_unit(), .7), [-x for x in F]):
                diff = axpy(G, F, -1.)
                norm2 = dot(diff, diff)
                s = max(-1., min(1., -dot(diff, F)/norm2)) if norm2 else 0.
                rmin = hypot(*axpy(F, diff, s))
                cost = .5*norm2*min(.25, 1/rmin if rmin else .25)
                pf, m = moments(F)
                pg, _ = moments(G)
                minus_log_affinity = .5*(pf + pg) - log_normalizer(axpy(F, diff, .5))
                assert -1e-12 <= minus_log_affinity <= norm2/32 + 1e-12
                kl = pg-pf-dot(m, diff)
                assert -1e-11 <= kl <= cost+1e-10
                for xi in (.01, .25, .9, 1.):
                    tilted, _ = moments(axpy(F, diff, -xi))
                    c = (tilted-(1+xi)*pf+xi*pg)/(xi*(1+xi))
                    assert -1e-10 <= c <= cost+1e-9
                    count += 1
    return count


if __name__ == "__main__":
    print("QH4-6  checked grid pairs", sum(check_geometry(d) for d in (1, 2, 4, 7)))
    print("QH1,7-9,12  nonconstant singular directions", check_spectra())
    leaves, kl = check_two_paths()
    print("QH13-16  coupled histories", leaves, "mean log likelihood %.9f" % kl)
    print("QH14-17  S^3 tilted normalizers", check_sphere())
    print("QH22  gap divided by rank cutoff", *(f"{x:.8f}" for x in sharpness()))
