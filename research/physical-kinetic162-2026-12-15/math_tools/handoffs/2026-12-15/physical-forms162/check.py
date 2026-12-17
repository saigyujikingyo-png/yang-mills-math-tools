#!/usr/bin/env python3
"""Offline deterministic algebra checks for WF. Uses only Python 3 and NumPy."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, cos, factorial, pi, sin, sqrt
import random

import numpy as np

COUNT = Counter()
RNG = random.Random(162)
I3 = np.eye(3, dtype=np.int64)
I4 = np.eye(4, dtype=np.int64)
ZERO = np.zeros((3, 3), dtype=np.int64)
ORIGIN = (0, 0, 0, 0)
ONE = (1, 0, 0, 0)
BASIS = ((0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1))


def require(what, assertion, *witness):
    if not assertion:
        raise AssertionError((what, *witness))
    COUNT[what] += 1


def equal(what, lhs, rhs):
    require(what, lhs == rhs, lhs, rhs)


def mat_equal(what, lhs, rhs):
    require(what, np.array_equal(lhs, rhs), lhs, rhs)


def close(what, lhs, rhs, tol=4e-10):
    require(what, abs(lhs - rhs) <= tol * (1 + abs(lhs) + abs(rhs)), lhs, rhs)


def mul(p, q):
    # Explicit Python integers, including the high powers in the bracket test.
    a, b, c, d = map(int, p)
    e, f, g, h = map(int, q)
    return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
            a*g+c*e+d*f-b*h, a*h+d*e+b*g-c*f)


def conj(q):
    a, b, c, d = q
    return (a, -b, -c, -d)


def dot(a, b):
    return sum(int(x) * int(y) for x, y in zip(a, b))


def n2(a):
    return sum(int(t)**2 for t in np.asarray(a).ravel())


def ad_num(q):
    return np.array([mul(mul(q, a), conj(q))[1:] for a in BASIS], dtype=np.int64).T


def cross_right(b):
    x, y, z = b
    return np.array([[0, z, -y], [-z, 0, x], [y, -x, 0]], dtype=np.int64)


def unit5():
    p = [1, 2, 2, 4]
    RNG.shuffle(p)
    return tuple(v * RNG.choice((-1, 1)) for v in p)


def move(x, i, sign, L):
    return tuple((a + sign * (d == i)) % L for d, a in enumerate(x))


def path(x, steps, L):
    """A signed step ±(d+1) reads the positive edge or its inverse."""
    ans = []
    for s in steps:
        d = abs(s) - 1
        if s < 0:
            x = move(x, d, -1, L)
        ans.append(((x, d), 1 if s > 0 else -1))
        if s > 0:
            x = move(x, d, 1, L)
    return tuple(ans)


def endpoints(edge, L):
    x, d = edge
    return x, move(x, d, 1, L)


def edges_at(x, L):
    return {(x, i) for i in range(4)} | {(move(x, i, -1, L), i) for i in range(4)}


def edge_faces(edge, L):
    x, i = edge
    return {(y, min(i, j), max(i, j)) for j in range(4) if i != j
            for y in (x, move(x, j, -1, L))}


def face_path(face, L):
    x, i, j = face
    return path(x, (i+1, j+1, -i-1, -j-1), L)


def staples(e, L):
    return [path(e[0], (j, e[1]+1, -j), L)
            for i in range(4) if i != e[1] for j in (i+1, -i-1)]


def colour(e):
    x, i = e
    a = 0
    for j, c in enumerate(x):
        if c % 2:
            a ^= i ^ j
    u, v = a >> 1, a & 1
    return i ^ ((v << 1) | (u ^ v))


def geometry():
    for L in (6, 8, 14):
        for x in product((0, 1, L-1), repeat=4):
            for d in range(4):
                e = (x, d)
                u, v = endpoints(e, L)
                fsets = edge_faces(e, L)
                equal("faces", len(fsets), 6)
                for face in fsets:
                    equal("WF36 colours", {colour(g) for g, _ in face_path(face, L)},
                          set(range(4)))
                groups = staples(e, L)
                leaves = [g for group in groups for g, _ in group]
                equal("WF13 unique", len(set(leaves)), 18)
                outside = Counter(f for g in leaves for f in edge_faces(g, L) - fsets)
                equal("WF16 cofaces", Counter(outside.values()), Counter({1:42, 2:24}))
                mids = {group[1][0] for group in groups}
                equal("WF16 sides only", sum(outside[f] > 1 for g in mids
                                             for f in edge_faces(g, L)-fsets), 0)
                inner = (edges_at(u, L) | edges_at(v, L)) - {e}
                Z = [z for g in inner for z in endpoints(g, L) if z not in (u, v)]
                equal("WF9 distinct", len(set(Z)), 14)
                links = Counter(g for z in Z for g in edges_at(z, L) if g not in inner)
                equal("WF9 external", Counter(links.values()), Counter({1:86, 2:6}))
                equal("WF9 matching", max(sum(links[g] == 2 for g in edges_at(z, L))
                                           for z in Z), 1)


def products_at_slots(p, field):
    """Value and mixed derivatives of a quaternion path in right frames.
    All entries have omitted denominator 5**len(p). Paths use distinct edges.
    """
    data, first = [], []
    for e, sign in p:
        q = field[e]
        data.append(q if sign == 1 else conj(q))
        first.append([mul(a, q) if sign == 1 else conj(mul(a, q)) for a in BASIS])

    def evaluate(*replacements):
        v = data.copy()
        for i, a in replacements:
            v[i] = first[i][a]
        z = ONE
        for q in v:
            z = mul(z, q)
        return z

    result = evaluate()
    T, mixed = {}, {}
    for i, (e, _) in enumerate(p):
        T[e] = np.array([evaluate((i, a)) for a in range(3)], dtype=np.int64).T
        for j, (g, _) in enumerate(p[:i]):
            m = np.array([[evaluate((i, a), (j, b)) for b in range(3)]
                          for a in range(3)], dtype=np.int64)
            mixed[e, g], mixed[g, e] = m, m.swapaxes(0, 1)
    return result, T, mixed


def loop_jet(p, field):
    q, T, mixed = products_at_slots(p, field)
    b = {e: h[0] for e, h in T.items()}
    H = {(e, g): t[:, :, 0] for (e, g), t in mixed.items()}
    for e in T:
        H[e, e] = -q[0] * I3
    return q, b, H


def add_jet(b, H, jet, weight=1):
    _, b1, H1 = jet
    for e, h in b1.items():
        b[e] = b.get(e, 0) + weight * h
    for k, h in H1.items():
        H[k] = H.get(k, 0) + weight * h


def gauss(b, H, field, L):
    vertices = {v for e in b for v in endpoints(e, L)}
    A = {e: ad_num(field[e]) for e in b}
    D = {}
    for e in b:
        x, y = endpoints(e, L)
        D[e, x], D[e, y] = 25 * I3, -A[e]
        mat_equal("Ad", A[e].T @ A[e], 625 * I3)
    for x in vertices:
        total = sum(D.get((e, x), ZERO).T @ v for e, v in b.items())
        mat_equal("WF6 horizontal", total, np.zeros(3, dtype=np.int64))
        for e, value in b.items():
            col = sum(H.get((e, g), ZERO) @ D.get((g, x), ZERO) for g in b)
            i, j = endpoints(e, L)
            target = 25 * (x == i) * I3 + (x == j) * A[e]
            mat_equal("WF6 derivative", col, cross_right(value) @ target)
    B = sum(map(n2, b.values()))
    J = sum(n2(h) for (e, f), h in H.items() if e == f)
    T = R = 0
    for e in b:
        share = lambda f: bool(set(endpoints(e, L)) & set(endpoints(f, L)))
        t = sum(n2(H.get((e, f), ZERO)) for f in b if f != e and share(f))
        r = sum(n2(H.get((e, f), ZERO)) for f in b if not share(f))
        require("WF9 row", t <= 8*r, t, r)
        T += t
        R += r
    require("WF8 vertices", 7*T >= 7*B + 2*J)
    require("WF9 full", 56*(T+R+J) >= 63*B + 74*J)
    return B, T+R+J


def hessian_value(H, b):
    return sum(int(b[e][i]) * int(a[i, j]) * int(b[f][j])
               for (e, f), a in H.items() if e in b and f in b
               for i in range(3) for j in range(3))


def bracket(p, field, velocities):
    q, T, _ = products_at_slots(p, field)
    velocities = {g: velocities[g] for g in T}
    vels = [mul(T[g] @ velocities[g], conj(q)) for g, _ in p]
    equal("WF21 tangent", sum(abs(a[0]) for a in vels), 0)
    c = [sum(a[j] for a in vels) for j in range(1, 4)]
    j = [sum(2*mul(a, b)[i] for a, b in combinations(vels, 2)) for i in range(1, 4)]
    rhs = q[0]*dot(c, c) + dot(q[1:], j)
    H = loop_jet(p, field)[2]
    equal("WF21 Hessian", -hessian_value(H, velocities) * 5**(4*len(p)), rhs)
    return dot(q[1:], j) != 0


def jets():
    L = 6
    count = 0
    for _ in range(22):
        field = defaultdict(unit5)
        b, H = {}, {}
        axes = RNG.sample((1, 2, 3, 4), 4)
        i, j, k, d = [a*RNG.choice((-1, 1)) for a in axes]
        paths = [(i, j, -i, -j), (i, i, k, -i, -i, -k),
                 (j, d, k, -j, -d, -k), (i,)*L]
        for steps in paths:
            p = path(ORIGIN, steps, L)
            jet = loop_jet(p, field)
            add_jet(b, H, jet, RNG.choice((1, 3, -2))*5**(L-len(p)))
            v = {e: np.array([RNG.randrange(-6, 7) for _ in range(3)]) for e, _ in p}
            count += int(bracket(p, field, v))
        gauss(b, H, field, L)
    require("WF21 noncommuting", count >= 75)
    print("WF6–9,21  nonzero ordered bracket tests", count)


def negative_field():
    L, den = 6, 625
    e = (ORIGIN, 0)
    field = defaultdict(lambda: (5, 0, 0, 0))
    field[e] = (-3, 4, 0, 0)
    b, H = {}, {}
    for face in sorted(edge_faces(e, L)):
        jet = loop_jet(face_path(face, L), field)
        equal("WF40 face", F(jet[0][0], den), F(-3, 5))
        add_jet(b, H, jet)
    B0, J0 = gauss(b, H, field, L)
    B, J = F(B0, den**2), F(J0, den**2)
    support = {p for g in b for p in edge_faces(g, L)}
    V = -sum(F(hessian_value(loop_jet(face_path(p, L), field)[2], b), den**3)
             for p in support)
    equal("WF41 support", len(support), 72)
    equal("WF41 gradient", B, F(864, 25))
    equal("WF41 Hessian", J, F(5706, 25))
    equal("WF41 action", V, F(-19968, 125))
    equal("WF42", J + 2*B + 2*V, F(-2766, 125))
    print("WF41–42 exact   gradient, Hessian, action, signed sum",
          str(B), str(J), str(V), str(J + 2*B + 2*V))


def star_projections():
    # X/5, Y/125 are unit. M_g/3125 is the matrix B_g in WF13.
    for case in range(12):
        field = defaultdict(unit5)
        e = (ORIGIN, case % 4)
        X = np.array(field[e], dtype=np.int64)
        PX = 25*I4 - np.outer(X, X)
        for p in staples(e, 6):
            Y, T, mixed = products_at_slots(p, field)
            Y = np.array(Y, dtype=np.int64)
            u = dot(X, Y)
            den = 625
            dB = 3125
            M = {g: t.T @ PX for g, t in T.items()}
            for g, t in T.items():
                mat_equal("WF13 isometry", t @ t.T, 125**2*I4 - np.outer(Y, Y))
                equal("WF13 HS", n2(M[g]), (2*den**2 + u*u)*25)
                dx = 0
                for a in BASIS:
                    v = np.array(mul(a, X), dtype=np.int64)
                    dx += n2(t.T @ (np.outer(X, v) + np.outer(v, X)))
                own = 3*n2(Y @ PX)
                equal("WF15 root", dx, (5*den**2 - 2*u*u)*25)
                equal("WF15 same", own, 3*(den**2-u*u)*25)
                total = dx + own
                for h in T:
                    if h == g:
                        continue
                    mixed2 = n2(mixed[g, h] @ PX)
                    equal("WF15 other", mixed2, (7*den**2-u*u)*25)
                    total += mixed2
                    offdiag = -(mixed[g, h] @ X)
                    # Sum of the three-by-three Hessian against the two projected lifts.
                    equal("WF16 signed leaf", int(((M[g] @ M[h].T)*offdiag).sum()),
                          u*n2(M[g]))
                equal("WF15 sum", total, (22*den**2-7*u*u)*25)
                require("WF15 bound", total <= 11*n2(M[g]))
                cross = np.array([mul(a, X) for a in BASIS], dtype=np.int64).T
                # The center lift is P_X. In the left frame its matrix is cross.T/5.
                equal("WF16 mixed sign", int((-(cross.T @ t)*(cross.T @ M[g].T)).sum()),
                      -n2(M[g]))
                equal("WF13 denominators", F(n2(M[g]), dB*dB), 2 + F(u, den)**2)


def diagonal_constants():
    a = 6 * (F(3, 7)**2 + 2*F(2, 7)**2)
    equal("WF16 quadratic", a, F(102, 49))
    A, B, C = (3*a-1)/2, 5*a+48*F(2, 7)**2, (17*a+3)/2
    equal("WF16 polynomial", (A, B, C), (F(257, 98), F(702, 49), F(1881, 98)))
    equal("WF11 beta 3", A+B+C/3, F(1144, 49))
    t = F(4, 3) + F(1, 200)
    equal("WF11 beta 200", t*(A*t+B+C/200), F(423347221, 17640000))
    for beta in (F(1, 2), F(1), F(2), F(3), F(7), F(29), F(200), F(10000)):
        for i in range(161):
            for j in (F(0), F(3*i, 10), F(3*i, 20)):
                d = F(i, 5)+3/beta
                m = d-3/beta-j
                C0 = a*(j+13/beta+5)+m+F(192, 49)
                require("WF16 bound", C0 <= A*d+B+C/beta)
    print("WF11       diagonal asymptotic lower constant",
          f"{48/(float(B)+sqrt(float(B*B + 96*A))):.10f}")


def sphere_integrals():
    # Second-kind Chebyshev rule for sphere coordinates. All checks here are numerical.
    theta = pi*np.arange(1, 257)/257
    z, s2 = np.cos(theta), np.sin(theta)**2
    for beta in (0.25, 1., 4., 10., 50.):
        for r in (0., 0.01, 0.3, 1., 2.5, 6.):
            t = beta*r
            w = s2 * np.exp(t*(z-1))
            w /= w.sum()
            for u in (-15, -1, 0, 1, 2.5, 16):
                h = np.exp(u*z-abs(u))
                h /= sqrt(w @ (h*h))
                first = 3*r*(w @ (h*h*z)) + u*u/beta*(w @ (s2*h*h))
                squared = (u+t)**2/beta * (w @ (s2*h*h))
                close("WF12 by parts", first, squared)
            # Under the sphere law the radial binomial polynomials have smooth endpoints.
            for k in range(1, 10):
                p = k*z**(k-1)
                q = 0*z if k == 1 else k*(k-1)*z**(k-2)
                Lu = 3*z*p - s2*q - t*s2*p
                Bochner = (s2*q-z*p)**2 + 2*z*z*p*p + (2+t*z)*s2*p*p
                energy = w @ (s2*p*p)
                close("WF17 Bochner", w @ (Lu*Lu), w @ Bochner)
                require("WF17 sphere", w @ (Lu*Lu) + 1e-12 >= max(3, 2+t/2)*energy)
            for alpha in (F(1, 5), F(2, 5)):
                for j in range(-10, 11):
                    c = alpha - F(j, 100)
                    require("WF17 barrier", c*(1-c) >= F(9, 100))


def cutoff_arithmetic():
    # Exact arithmetic for the recurrence and the dyadic majorants in WF27–32.
    for beta in (1, 2, 3, 7, 11, 41, 109, 200, 735):
        B = 1+beta
        for m in (1, 2, 3, 11, 127, 1024, 99991):
            t = 128*B*m
            require("WF28 iteration", F(t*t, 2*beta*m)-9*m-25 >= 32*200*B*m)
            for N in (1024*B, 1024*B+32, 16384*B):
                p = m*N
                require("WF29 iterations", p//2-16-8*(p//32-1) >= t)
                require("WF31 Taylor", 48*3*beta*4 <= N)
                # 16 sqrt(Bm) <= 2**(p/64) with an integer bit-length comparison.
                require("WF32 square root", (256*B*m).bit_length() <= p//32)
                require("WF32 first exponent", -5*p//32 + p//64 + 9*B*m <= -p//8-1)
                require("WF32 second exponent", 4-p//4 <= -p//8-1)
    for n in (2, 4, 8, 12, 16):
        for m in range(1, 8):
            # Verify cancellation of all low-coordinate modes by inclusion–exclusion.
            for high in product((0, 1), repeat=m):
                terms = [(-1)**(len(indices)-1) for r in range(1, m+1)
                         for indices in combinations(range(m), r)
                         if all(high[i] for i in indices)]
                equal("WF25 inclusion", sum(terms), int(any(high)))
                if all(high):
                    require("WF31 degree", sum((n+1)*h for h in high) > m*n)
    # Exponentially different sizes, no direct exponentiation of the physical volume.
    for L in (6, 10**4, 2**36, 2**200):
        for X in (3, 1000, 10**24, 2**150):
            n_edges = 4*L**4
            threshold = (4*n_edges*L)**2*(1+X)
            N = 32*max(64, (threshold.bit_length()+7)//8)
            require("WF35 threshold", 2**(N//4) >= threshold)
            # B_* <= 6*sqrt(beta*n_E)+24, beta=1 and n_E=4 L^4 here.
            Bstar = 12*L**2+24
            threshold2 = 4*n_edges*Bstar*L**2*(1+X)
            N2 = 32*max(64, (threshold2.bit_length()+3)//4)
            require("WF35g threshold", 2**(N2//8) >= threshold2)


# Coefficients of polynomials in the scalar radial coordinate c, increasing degree.
def padd(x, y):
    z = [0]*max(len(x), len(y))
    for k, a in enumerate(x):
        z[k] += a
    for k, b in enumerate(y):
        z[k] += b
    return z


def pmul(*terms):
    x = [1]
    for y in terms:
        if isinstance(y, (int, F)):
            y = [y]
        z = [0]*(len(x)+len(y)-1)
        for i, a in enumerate(x):
            for j, b in enumerate(y):
                z[i+j] += a*b
        x = z
    return x


def pdiff(x):
    return [k*a for k, a in enumerate(x)][1:] or [0]


def haar_moment(n):
    if n % 2:
        return F(0)
    m = n//2
    return F(comb(2*m, m), (m+1)*4**m)


def radial_moments(beta, order, n, normalize=True):
    sums = [F(1)]
    for k in range(1, order+1):
        sums.append(sums[-1]+beta**k/factorial(k))
    c = [sums[order-k]*beta**k/factorial(k) for k in range(order+1)]
    h = [haar_moment(k) for k in range(order+n+1)]
    moments = [sum(c[j]*h[j+k] for j in range(order+1)) for k in range(n+1)]
    return [a/moments[0] for a in moments] if normalize else moments


def integrate(p, moments):
    if len(p) > len(moments):
        raise ValueError("insufficient moments")
    return sum(a*b for a, b in zip(p, moments))


def roots(A, G):
    L = np.linalg.cholesky(G)
    M = np.linalg.solve(L, A)
    M = np.linalg.solve(L, M.T).T
    return np.linalg.eigvalsh(0.5*(M+M.T))


def square_compression():
    """A single closed Wilson plaquette with four free links.

    This checks the form decomposition and Haar integration. A one-plaquette
    model does not have the 4D geometry needed in WF9,11 or 17a.
    """
    order, n = 128, 12
    c, s = [0, 1], [1, 0, -1]
    U = [[1], [0, 2]]
    for _ in range(2, n+1):
        U.append(padd(pmul(2, c, U[-1]), pmul(-1, U[-2])))
    for i in range(n+1):
        for j in range(n+1):
            equal("Haar harmonics", integrate(pmul(U[i], U[j]),
                                               [haar_moment(k) for k in range(2*n+1)]),
                  F(int(i == j)))
    max_exact_error = F(0)
    for beta in (F(1, 2), F(1), F(2), F(4)):
        taylor_bound = (6*beta/(order+1))**(order+1)
        require("WF33 Taylor", taylor_bound < F(1, 10**90))
        m = radial_moments(beta, order, 2*n+4)
        integ = lambda p: integrate(p, m)
        D, O, G, R, angle = [np.zeros((n, n)) for _ in range(5)]
        p = [pdiff(f) for f in U[1:]]
        q = [pdiff(v) for v in p]
        laplace = [padd(pmul(3, c, v), pmul(-1, s, padd(r, pmul(beta, v))))
                   for v, r in zip(p, q)]
        for i in range(n):
            for j in range(i+1):
                x = pmul(p[i], p[j])
                y = padd(pmul(p[i], q[j]), pmul(q[i], p[j]))
                z = pmul(q[i], q[j])
                gram = integ(pmul(4, s, x))
                action_diag = integ(pmul(4, c, s, x))
                action_off = 3*action_diag
                hessian = (integ(pmul(16, s, s, z)) - integ(pmul(16, c, s, y))
                           + integ(pmul(24, [1, 0, 1], x)))
                diag = (hessian+2*gram)/beta + action_diag
                lprod = integ(pmul(laplace[i], laplace[j]))
                W = 16*lprod/beta
                error = abs(diag+action_off-W)
                max_exact_error = max(error, max_exact_error)
                require("WF4–5 exact quadrature", error < F(1, 10**65))
                # The phase choice has two plus and two minus signs, hence zero divergence.
                # There are eight ordered opposite-sign mixed Hessian terms.
                mixed = (integ(pmul(s, s, z)) - integ(pmul(c, s, y))
                         + integ(pmul([2, 0, 1], x)))
                require("WF23 phase quadrature",
                        abs(diag - action_off/3 - 16*mixed/beta) < F(1, 10**65))
                strong = 64*integ(pmul(s, pdiff(laplace[i]), pdiff(laplace[j])))/(beta*beta)
                Ti = padd(pmul(4/beta, pdiff(laplace[i])), pmul(-3, c, p[i]))
                Tj = padd(pmul(4/beta, pdiff(laplace[j])), pmul(-3, c, p[j]))
                angle_denom = 4*integ(pmul(s, padd(pmul(Ti, Tj), pmul(9, c, c, x))))
                diag_square = 4*(lprod+3*mixed)/beta
                require("WF35b diagonal", abs(diag-diag_square) < F(1, 10**65))
                for arr, v in ((D, diag), (G, gram), (O, action_off), (R, strong),
                               (angle, angle_denom)):
                    arr[i, j] = arr[j, i] = float(v)
        previous, previous_g = None, None
        for dim in range(1, n+1):
            A, C, B = (a[:dim, :dim] for a in (D, O, G))
            lam, g = roots(A+C, B), roots(A+C, A)
            sigma = np.sqrt(roots(R[:dim, :dim], B))
            ell = np.sqrt(roots(R[:dim, :dim], angle[:dim, :dim]))
            delta = min(roots(A, B))
            require("WF35i angle", max(ell) <= sqrt(2)+1e-7)
            require("WF35i lower", np.all(ell+1e-7 >= sigma/np.sqrt((3+sigma)**2+9)))
            require("WF35i upper", np.all(ell <= sigma/delta+1e-7))
            require("WF35e strong", np.all(sigma+1e-7 >= lam))
            outside = R[:dim, :dim] - (A+C) @ np.linalg.solve(B, A+C)
            # H0 raises the polynomial degree by one. Only the last basis vector leaks.
            require("WF35e omitted", outside[-1, -1] > 1)
            if dim > 1:
                require("WF35e rank one", np.max(np.abs(outside[:-1])) < 3e-6)
            require("WF34–37 positive", min(lam) > 0 and min(g) > 0 and max(g) <= 4)
            require("WF34 comparison", np.all(g+1e-9 >= lam/(18+lam)))
            if dim >= 2:
                for lo, old in ((lam, previous), (g, previous_g)):
                    require("WF34 minmax", np.all(lo[:-1] <= old+1e-8))
                    require("WF34 interlace", np.all(lo[1:] >= old-1e-8))
            previous, previous_g = lam, g
        print(f"one Wilson square  beta={float(beta):g}"
              f"  N={n}  lambda1={lam[0]:.9f}  sigma1={sigma[0]:.9f}  g1={g[0]:.9f}")
        square_finite_weight(beta, p, q, laplace)
    print("WF4–5  maximum rational integration residual", f"{float(max_exact_error):.4e}")


def rational_spd(coeffs):
    # Eliminate one pivot at a time over Q. No input is changed.
    A = [row[:] for row in coeffs]
    for k in range(len(A)):
        require("WF35c exact pivot", A[k][k] > 0, A[k][k])
        for i in range(k+1, len(A)):
            w = A[i][k]/A[k][k]
            for j in range(k+1, len(A)):
                A[i][j] -= w*A[k][j]


def square_finite_weight(beta, p, q, laplace):
    # Infinite weight > degree-128 partial sum > degree-(12 beta - 1) partial sum.
    # Compare two finite *unnormalized* moments by rational positive definiteness.
    t = int(12*beta)
    eta = F(1, 2**t)
    low = radial_moments(beta, t-1, 16, False)
    high = radial_moments(beta, 128, 16, False)
    dim = 5
    s, c = [1, 0, -1], [0, 1]
    for mass in ([a-(1-eta)*b for a, b in zip(low, high)],
                 [b-a for a, b in zip(low, high)]):
        mats = [[[F(0) for _ in range(dim)] for _ in range(dim)] for _ in range(4)]
        for i in range(dim):
            for j in range(dim):
                gram = pmul(4, s, p[i], p[j])
                lap = pmul(laplace[i], laplace[j])
                strong = pmul(64/(beta*beta), s, pdiff(laplace[i]), pdiff(laplace[j]))
                mixed = padd(pmul(s, s, q[i], q[j]), pmul([2, 0, 1], p[i], p[j]))
                mixed = padd(mixed, pmul(-1, c, s,
                                         padd(pmul(p[i], q[j]), pmul(q[i], p[j]))))
                D = pmul(4/beta, padd(lap, pmul(3, mixed)))
                for M, value in zip(mats, (gram, pmul(16/beta, lap), strong, D)):
                    M[i][j] = integrate(value, mass)
        for A in mats:
            rational_spd(A)


def haar_positive_rule():
    # Independent angular and radial quadratures on the unit three-sphere.
    for d in (5, 6, 9, 14, 22):
        phi = 2*pi*np.arange(d+1)/(d+1)
        x, w = np.polynomial.legendre.leggauss(d//4+1)
        x, w = (1+x)/2, w/2
        harmonics = {(i,j): np.mean(np.cos(phi)**i * np.sin(phi)**j)
                     for i in range(d+1) for j in range(d+1-i)}
        radial = {(i,j): w @ (x**(i/2)*(1-x)**(j/2))
                  for i in range(d+1) for j in range(d+1-i)}
        for i in range(d+1):
            for j in range(d+1-i):
                for k in range(d+1-i-j):
                    for l in range(d+1-i-j-k):
                        indices = (i,j,k,l)
                        expected = F(0)
                        if not any(a % 2 for a in indices):
                            expected = F(1, factorial(sum(indices)//2+1))
                            for a in indices:
                                expected *= F(factorial(a), 4**(a//2)*factorial(a//2))
                        actual = harmonics[i,j]*harmonics[k,l]*radial[i+j,k+l]
                        close("WF35d sphere rule", actual, float(expected), 2e-14)


def label_trace():
    # A reversible weighted cycle on distinct sectors. Not used for the Wilson constants.
    for M in range(8, 52):
        masses = np.array([1+0.1*cos(2*pi*j/M) for j in range(M)])
        masses /= masses.sum()
        origins = np.eye(M)
        rates = np.array([(1+0.5*cos(2*pi*j/M))/(M*32**2) for j in range(M)])
        W = origins - np.roll(origins, 1, axis=0)
        A = W.T @ (rates[:, None]*W)
        # Normalize the scalar spectral total to C/L^2, using the indicated masses.
        A /= M
        H = A / np.sqrt(np.outer(masses, masses))
        ev = np.linalg.eigvalsh(H)
        E = H.diagonal()
        close("WF2 trace", ev[1:].sum(), E.sum())
        require("WF3 total", E.sum() <= 3/32**2)
        for j in range(1, M):
            require("WF3 rank", ev[j]*(M-j) <= E.sum()+1e-13)


def sector_windows():
    # A finite, linear curl-square symbol with a small positive scalar shift.
    # Only checks the momentum and window estimates, not Wilson dynamics.
    for L in (64, 96, 128):
        X = 17
        shifts = np.arange(1, X+1, dtype=float)/(X*X*L*L)
        for eta in (1/8, 1/12, 1/16):
            m = int(L*sqrt(eta)/(4*pi))
            require("WF39 cube", m >= 1)
            count = 0
            for p in product(range(-m, m+1), repeat=4):
                k = (2*pi/L)*np.array(p)
                h = np.exp(1j*k)-1
                C = np.zeros((6, 4), dtype=complex)
                for row, (a, b) in enumerate(combinations(range(4), 2)):
                    C[row, a], C[row, b] = -h[b], h[a]
                lam = np.linalg.eigvalsh(C.conj().T @ C)
                K = np.vdot(h, h).real
                close("WF38 transverse", np.max(np.abs(lam[1:]-K)), 0)
                require("WF38 phase", K <= k @ k + 1e-14)
                loss = (lam[-1]+shifts)/(4*(6+shifts))
                require("WF38 upper", np.all(loss <= (shifts+18*(k@k))/(2*(6+shifts))+1e-14))
                trace_lower = np.maximum(0., 1.-loss/eta).sum()
                if any(p):
                    count += trace_lower
                else:
                    require("WF39 zero", trace_lower >= X-1/(L*L*eta)-1e-14)
            require("WF39 nonzero", count >= X*L**4*eta**2/(2*(4*pi)**4))
    # A diagonal offset makes unfiltered power traces large even without slow roots.
    for L in (16, 32, 64):
        require("WF39 offset", 4*L**4*np.log(5) + 17*L*L*np.log(0.75) > 1e4)


def maxwell():
    for length in (16, 32, 128, 1024, 8192, 65536):
        z = 2*sin(pi/length)
        lam = 2*z*z
        g = lam/(6+z*z)
        require("Maxwell dispersion", abs(length**2*lam-8*pi*pi) <= 270/length**2)
        require("Maxwell relative", abs(length**2*g-8*pi*pi/6) <= 140/length**2)
        for ratio in (1, 4, 16, 512):
            length_x = length*ratio
            energy = 2*np.arcsinh(np.sin(pi/length_x))
            require("Maxwell transfer", abs(length*energy-2*pi/ratio)
                    <= 22/(length**2*ratio**3)+1e-13)
        for s in (1, 2, 3, 5, length//4, length//2):
            require("WF24 chord", 2*sin(pi*s/length)+1e-15 >= 4*s/length)


if __name__ == "__main__":
    geometry()
    jets()
    negative_field()
    star_projections()
    diagonal_constants()
    sphere_integrals()
    cutoff_arithmetic()
    square_compression()
    label_trace()
    haar_positive_rule()
    sector_windows()
    maxwell()
    print("WF deterministic comparisons", sum(COUNT.values()))
