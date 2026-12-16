"""Finite checks for U1-U96, independent of the F146 script. Standard library only."""
import cmath
from fractions import Fraction as Q
from itertools import product
from math import cos, exp, factorial, fsum, log, pi, sin, sqrt


checks = 0


def require(condition, label):
    global checks
    checks += 1
    if not condition:
        raise AssertionError(label)


def close(a, b, label, tol=2e-10):
    require(abs(a-b) <= tol*(1+abs(a)+abs(b)), label)


def transpose(a):
    return [list(r) for r in zip(*a)]


def eye(n):
    return [[Q(i == j) for j in range(n)] for i in range(n)]


def cols(a, indices):
    return [[r[j] for j in indices] for r in a]


def plus(a, *more):
    return [[sum(c) for c in zip(*r)] for r in zip(a, *more)]


def scale(c, a):
    return [[c*x for x in r] for r in a]


def sub(a, b):
    return plus(a, scale(-1, b))


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def prod(a, *more):
    for b in more:
        if len(a[0]) != len(b):
            raise ValueError("matrix dimensions")
        bt = transpose(b)
        a = [[dot(r, c) for c in bt] for r in a]
    return a


def trace(a):
    return sum(a[i][i] for i in range(len(a)))


def gram(a):
    return prod(transpose(a), a)


def hs(a, b):
    return sum(dot(u, v) for u, v in zip(a, b))


def inverse_det(a):
    n = len(a)
    aug = [r[:] + e for r, e in zip(a, eye(n))]
    d = Q(1)
    for i in range(n):
        piv = next(j for j in range(i, n) if aug[j][i])
        if piv != i:
            aug[i], aug[piv] = aug[piv], aug[i]
            d = -d
        t = aug[i][i]
        d *= t
        aug[i] = [x/t for x in aug[i]]
        for j in range(n):
            if j != i and aug[j][i]:
                t = aug[j][i]
                aug[j] = [x-t*y for x, y in zip(aug[j], aug[i])]
    return [r[n:] for r in aug], d


def inverse(a):
    return inverse_det(a)[0]


def det(a):
    return inverse_det(a)[1]


def cross(x, y):
    return (x[1]*y[2]-x[2]*y[1], x[2]*y[0]-x[0]*y[2],
            x[0]*y[1]-x[1]*y[0])


def quat(x, *more):
    for y in more:
        x = (x[0]*y[0]-dot(x[1:], y[1:]),) + tuple(
            x[0]*b + y[0]*a + c for a, b, c in
            zip(x[1:], y[1:], cross(x[1:], y[1:])))
    return x


def bar(x):
    return (x[0],) + tuple(-a for a in x[1:])


def ad(x, y):
    return quat(x, (Q(0),) + tuple(y), bar(x))[1:]


def addv(x, y, c=1):
    return tuple(a+c*b for a, b in zip(x, y))


def vector_matrix(columns):
    return transpose([list(v) for v in columns])


def square_field():
    # Oriented paths 0 -> 1 -> 3 and 0 -> 2 -> 3 on an open Wilson square.
    u = [(Q(3, 5), Q(4, 5), Q(0), Q(0)),
         (Q(5, 13), Q(0), Q(12, 13), Q(0)),
         (Q(8, 17), Q(0), Q(0), Q(15, 17)),
         (Q(7, 25), Q(24, 25), Q(0), Q(0))]
    edges = [(0, 1), (1, 3), (2, 3), (0, 2)]
    e = eye(12)

    def loop(parts):
        return quat(parts[0], parts[1], bar(parts[2]), bar(parts[3]))

    def curvature(parts):
        return addv(quat(parts[0], parts[1]), quat(parts[3], parts[2]), -1)

    def vary(a):
        i = a//3
        v = (Q(0),) + tuple(eye(3)[a % 3])
        return quat(v, u[i])

    du = [vary(a) for a in range(12)]
    gradient, bcols, hessian = [], [], []
    f = curvature(u)
    require(dot(f, f)/2 == 1-loop(u)[0], "original Wilson action")
    for a in range(12):
        parts = u[:]
        parts[a//3] = du[a]
        gradient.append(-loop(parts)[0])
        if a < 6:
            bcols.append(quat(parts[0], parts[1]))
        else:
            bcols.append(tuple(-x for x in quat(parts[3], parts[2])))
        row = []
        for b in range(12):
            if a//3 == b//3:
                row.append(loop(u)[0] if a == b else Q(0))
            else:
                v = parts[:]
                v[b//3] = du[b]
                row.append(-loop(v)[0])
        hessian.append(row)
    bmat = vector_matrix(bcols)
    require(prod(transpose(bmat), [[x] for x in f]) ==
            [[x] for x in gradient], "Wilson gradient via path difference")
    dcols, ward, bd = [], [], []
    for z in e:
        zs = [tuple(z[3*i:3*i+3]) for i in range(4)]
        d, h = [], []
        for i, (x, y) in enumerate(edges):
            y0 = ad(u[i], zs[y])
            d.extend(addv(zs[x], y0, -1))
            h.extend(cross(addv(zs[x], y0), gradient[3*i:3*i+3]))
        dcols.append(d)
        ward.append(h)
        bd.append(addv(quat((Q(0),)+zs[0], f), quat(f, (Q(0),)+zs[3]), -1))
    d = vector_matrix(dcols)
    k = prod(hessian, d)
    require(k == vector_matrix(ward), "U6 covariant Hessian on gauge generators")
    require(hs(k, k) > 0, "U6 HD must not be set to zero")
    require(all(dot(z, gradient) == 0 for z in dcols), "U6 exact gauge invariance")
    require(prod(bmat, d) == vector_matrix(bd), "F10 two endpoints of BD")
    print("Wilson square  S =", 1-loop(u)[0], " ||HD||_HS^2 =", hs(k, k))
    return d, hessian, bmat, u


def trace_identities(d, h, b):
    i = eye(12)
    dt, delta = transpose(d), gram(d)
    dd = prod(d, dt)
    k = prod(h, d)
    for m, bump in ((Q(5), Q(0)), (Q(11, 2), Q(3, 7))):
        w = [[x*bump*(j//3) for x in row] for j, row in enumerate(i)]
        kw = prod(w, d)
        q = inverse(plus(h, dd, w, scale(m, i)))
        p = inverse(plus(delta, scale(m, i)))
        n, z = prod(q, dd), prod(q, h)
        t, t0 = prod(dt, q, d), prod(delta, p)
        qd, dp = prod(q, d), prod(d, p)
        require(sub(dp, qd) == prod(q, plus(k, kw), p), "U20 first")
        require(sub(t0, t) == prod(dt, q, plus(k, kw), p), "U20 second")
        commutator = sub(prod(t, t0), prod(t0, t))
        require((hs(commutator, commutator) > 0) == bool(bump),
                "square commutes by symmetry until the diagonal bump is applied")
        require(trace(sub(t0, t)) == hs(plus(k, kw), prod(qd, p)), "U23-24 linear")
        require(trace(sub(prod(t0, t0), prod(t, t))) ==
                hs(plus(k, kw), prod(qd, plus(t0, t), p)), "U24 quadratic")
        require(m*(hs(dp, dp)-hs(qd, qd)) ==
                hs(plus(k, kw), scale(m, prod(q, plus(dp, qd), p))), "U25")
        lhs = 3*trace(z)-trace(prod(z, z))+m*trace(prod(q, z))
        nw = plus(n, prod(q, w))
        rhs = (2*len(i)-trace(nw)-trace(prod(nw, nw))
               -3*m*trace(prod(q, nw))-2*m*m*trace(prod(q, q)))
        require(lhs == rhs, "U26 expanded trace")
        require(sub(t0, prod(t0, t0)) == scale(m, prod(delta, p, p)), "U40 flat cancellation")
    # F64 is for the Gram operator, not the Hessian in U6.
    gg = plus(gram(b), dd)
    mass = Q(2, 7)
    rg = inverse(plus(gg, scale(mass, i)))
    rp = inverse(plus(delta, scale(mass, i)))
    target = prod(rg, d, rp, dt)
    leading = prod(d, rp, rp, dt)
    require(target == sub(leading, prod(rg, transpose(b), b, leading)), "F64")
    require(leading != target, "F64 nonflat correction")
    print("U20-26, U40, F64  noncommuting point and edge traces")


def section_identities(d, b):
    i = eye(12)
    p = cols(i, range(9))
    aster = prod(d, p)
    c = gram(aster)
    inv = inverse(c)
    delta = gram(d)
    jp = prod(p, inv, transpose(p))
    projector = prod(p, transpose(p))
    mass = Q(1, 9)
    remainder = prod(sub(i, projector), delta, jp)
    require(hs(remainder, remainder) > 0, "U53 omitted term would be false")
    require(prod(plus(delta, scale(mass, i)), jp) ==
            plus(projector, scale(mass, jp), remainder), "U53")
    require(prod(jp, delta, jp) == jp, "U54 compressed identity")
    x = prod(b, aster, inv)
    require(hs(x, x) == hs(prod(b, d, jp), prod(b, d, jp)), "U55")
    # Two retained columns and a nonzero omitted Gram term.
    proj = prod(aster, inv, transpose(aster))
    t = cols(i, [0, 1])
    top = prod(b, sub(i, proj), t)
    pa = prod(top, inverse(gram(top)), transpose(top))
    correction = prod(sub(eye(4), pa), x)
    stacked = [a+y for a, y in zip(top, prod(b, aster))]
    stacked += [[Q(0)]*2+y for y in c]
    factor = det(plus(eye(9), gram(correction)))
    require(det(gram(stacked)) == det(gram(top))*det(c)**2*factor,
            "U51 projected second-group Gram factor")
    require(factor > 1, "U51 strict positive nonflat correction")
    lifted = plus(gram(b), prod(d, transpose(d)), scale(mass, i))
    removed = cols(i, range(9, 12))
    require(det(prod(transpose(p), lifted, p)) ==
            det(lifted)*det(prod(transpose(removed), inverse(lifted), removed)), "U52 inverse minor")
    # The same rectangular inverse-difference formula as F94 with two orderings.
    h = aster
    v = plus(d, scale(Q(1, 7), i))
    def point_inverse(op):
        return prod(p, inverse(prod(transpose(h), op, p)), transpose(h))
    z0, zs = point_inverse(d), point_inverse(v)
    dif = sub(zs, z0)
    require(dif == scale(-1, prod(z0, sub(v, d), zs)), "F94 first order")
    require(dif == scale(-1, prod(zs, sub(v, d), z0)), "F94 reversed order")
    print("U51-55, F94  square Gram correction =", factor)


def sphere_fields(s, m, t):
    # On S^3 take S=1-t, X=g/(m+t), g=grad S. The Hessian is t I.
    q, a = 1/(m+t), 1-t*t
    div = 3*t*q + q*q*a
    divprime = 3*q-5*t*q*q-2*a*q**3
    weighted = div-s*a*q
    derivative = divprime+s*(2*t*q+a*q*q)
    radial = q*t+q*q*a
    radialprime = q-3*t*q*q-2*a*q**3
    tr2 = radial**2 + 2*(q*t)**2
    four_b = tr2+(2+s*t)*q*q*a
    # nabla_X X = radial X. Differentiate its scalar coefficient explicitly.
    weighted_acc = radial*weighted-radialprime*a*q
    return q, a, div, weighted, derivative, radial, four_b, weighted_acc


def sphere_checks():
    for m in (Q(5, 4), Q(7, 3)):
        for s in (Q(3), Q(10, 7), Q(25)):
            for j in range(-10, 11):
                t = Q(j, 10)
                q, a, div, w, wp, r, b4, wa = sphere_fields(s, m, t)
                require(a*q*wp == b4-wa, "U41 exact weighted pointwise Bochner identity")
                require(r+2*t*q == div, "U14 radial/tangential split")
    # Numerical Haar quadrature checks the integrated signs and the complex test.
    for s in (1, 7, 40, 120):
        m = 1.5
        n = 1024
        theta = [pi*(j+.5)/n for j in range(n)]
        ts = [cos(x) for x in theta]
        weights = [sin(x)**2*exp(-s*(1-cos(x))) for x in theta]
        z = fsum(weights)
        weights = [a/z for a in weights]
        def mean(seq):
            return sum(a*t for a, t in zip(weights, seq))
        tmean = mean(ts)
        v = [sphere_fields(s, m, t) for t in ts]
        close(mean(row[3] for row in v), 0, "weighted divergence has zero mean")
        close(mean(row[3]**2 for row in v), mean(row[6] for row in v), "U18")
        close(mean((3*t*q*q+2*a*q**3) for t, (q, a, *_) in zip(ts, v)),
              mean(s*a*q*q for q, a, *_ in v), "U15 mass term")
        action = [s*(tmean-t) for t in ts]
        noise = [-row[3]/2 for row in v]
        residue = [a-b for a, b in zip(action, noise)]
        close(mean(y*y for y in action)-mean(y*y for y in residue),
              mean(row[2]-row[6]/4 for row in v), "U19 residual sign")
        for t0, u0 in ((.8, 0), (-.4, .9), (1, 1)):
            probe = [cmath.exp(1j*(t0*n0+u0*r0)) for n0, r0 in zip(noise, residue)]
            lhs = 1j*mean(y*f for y, f in zip(noise, probe))
            rhs = []
            for f, (q, a, _, _, wp, radial, b4, _) in zip(probe, v):
                # F=e^{i(t0-u0)Z+i u0 W}.  X[t]=-q(1-t^2).
                acceleration = 1j*f*radial*q*a*((t0-u0)*wp/2+u0*s)
                rhs.append(-u0*s*q*a*f/2-(t0-u0)*(b4*f+acceleration)/4)
            close(lhs, mean(rhs), "U41 complex derivative on S^3", 5e-10)
        if s >= 7:
            for a in (0, .2, 1, 2, 4, 6):
                f = mean(cmath.exp(1j*a*s*(1-z0)) for z0 in ts)
                require(abs(f) <= 1/sqrt(1+.02*a*a)+1e-12, "U43 conditional Fourier sample")
    print("U14-19, U38-43  exact sphere identity and 1024-node Haar quadrature")


def f_walls_time_seam(u):
    # Exact telescoping on an open segment, with a nonconstant tent weight.
    for n in range(2, 35):
        a = [Q((13*j+5) % 19, 23) for j in range(n)]
        v = [Q((17*j+1) % 23-11, 41) for j in range(n)]
        b = [Q(j+2, n+1)**2*v[j]*v[j+1] for j in range(n-1)]
        lhs = sum((a[j+1]-a[j])*b[j] for j in range(n-1))
        interior = sum(a[j]*(b[j-1]-b[j]) for j in range(1, n-1))
        wall = a[-1]*b[-1]-a[0]*b[0]
        require(lhs == interior+wall, "F16 wall and interior signs")
        if n == 7:
            require(wall != 0, "F16 removing the true wall would fail")
        mass = dot(v, v)
        excess = max(Q(0), v[0]**2-mass/n)
        require(excess**2 <= 4*mass*sum((x-y)**2 for x, y in zip(v[1:], v)),
                "F16 discrete one-sided trace inequality")
    # F40 to the mR power.  A is self-adjoint but has a negative eigenvalue.
    a = [[Q(3), Q(4)], [Q(4), Q(1)]]
    for d in range(1, 6):
        for r in range(2*d, 8*d+1):
            m = 2*(r//(2*d))
            am = eye(2)
            for _ in range(m):
                am = prod(am, a)
            z = 1+Q(1, 2)**r
            t = m*d
            lhs = a[0][0]+a[1][1]*Q(1, 2)**(r-d)
            require(lhs**(m*r) <= trace(am)**r*z**(m*r-t), "F40 gap exponent")
            require((r-d)*m >= r*(m-1), "F40 Schatten remainder available")
    # F51 noncommuting endpoint factors: j(R)g_2(R)=H_1 j(0)g_2(0).
    for h1, h2, g1, g2 in product(u, repeat=4):
        j = quat(g1, bar(g2))
        jr = quat(h1, j, bar(h2))
        require(quat(jr, h2, g2) == quat(h1, g1), "F51 seam extension")
    require(quat(u[0], u[1]) != quat(u[1], u[0]), "F51 nonabelian case exercised")
    print("F16, F40, F51  wall, even powers with unused time steps, quaternion seam")


def gaussian_moment(exponents):
    ans = 1
    for k in exponents:
        if k % 2:
            return 0
        ans *= factorial(k)//(2**(k//2)*factorial(k//2))
    return ans


def poly_add(*ps):
    ans = {}
    for p in ps:
        for key, x in p.items():
            ans[key] = ans.get(key, Q(0))+x
    return {k: x for k, x in ans.items() if x}


def poly_mul(*ps):
    ans = {(0, 0): Q(1)}
    for p in ps:
        out = {}
        for (i, j), x in ans.items():
            for (k, l), y in p.items():
                key = (i+k, j+l)
                out[key] = out.get(key, Q(0))+x*y
        ans = out
    return ans


def ps(c, p):
    return {k: c*x for k, x in p.items()}


def average(p):
    return sum(a*gaussian_moment(k) for k, a in p.items())


def gaussian_cubic():
    # A fully symmetric two-component tensor. All integrals are polynomial moments.
    inds = list(range(2))
    e = eye(2)
    tensor = [Q(2, 7), Q(-3, 11), Q(5, 13), Q(7, 17)]
    def t(i, j, k):
        return tensor[i+j+k]
    slices = [[[t(i, j, k) for k in inds] for j in inds] for i in inds]
    a0 = [[hs(x, y) for x in slices] for y in slices]
    g = [{(1, 0): Q(1)}, {(0, 1): Q(1)}]
    def pair(v, w):
        return [poly_add(*(ps(t(i, j, k), poly_mul(v[j], w[k]))
                           for j, k in product(inds, repeat=2))) for i in inds]
    z = [poly_add(u, {(0, 0): -average(u)}) for u in pair(g, g)]
    for i, j in product(inds, repeat=2):
        require(average(poly_mul(z[i], z[j])) == 2*a0[i][j], "F58 centered covariance")
    p3z = sum(average(poly_mul(z[i], p)) for i, p in enumerate(pair(z, z)))
    tr3 = sum(8*t(i, j, k)*trace(prod(slices[i], slices[j], slices[k]))
              for i, j, k in product(inds, repeat=3))
    require(p3z == tr3 and p3z != 0, "F58 triangle contraction")
    gz = pair(g, z)
    for i, j in product(inds, repeat=2):
        require(2*average(poly_mul(gz[i], g[j])) == 4*a0[i][j], "F58 first chaos")
    derivative = 4*sum(average(poly_mul(y, y)) for y in gz)
    require(derivative <= 40*trace(gram(a0)), "F58 symmetrization upper bound")
    for x in z:
        require(average(poly_mul(x, x, x, x)) <= 15*average(poly_mul(x, x))**2,
                "F92 centered fourth moment")
    for eps in (Q(1, 5), Q(-2, 3)):
        trial = [poly_add(x, ps(-eps, y)) for x, y in zip(g, z)]
        for i in inds:
            expected = poly_add(pair(g, g)[i], ps(-2*eps, gz[i]),
                                ps(eps**2, pair(z, z)[i]))
            require(poly_add(pair(trial, trial)[i], ps(-1, expected)) == {},
                    "F59 trial after forward map")
        # F61 expansion about g, keeping the point g' distinct.
        delta = [Q(2, 11), Q(-3, 8)]
        v = [{(0, 0): x} for x in delta]
        end = [poly_add(p, q) for p, q in zip(trial, v)]
        for i in inds:
            diff = poly_add(pair(end, end)[i], ps(-1, pair(trial, trial)[i]))
            expected = poly_add(ps(2, pair(g, v)[i]), ps(-2*eps, pair(z, v)[i]),
                                pair(v, v)[i])
            require(poly_add(diff, ps(-1, expected)) == {}, "F61 exact quadratic")
    # Positive three-leg order, no common eigenbasis.
    a = gram([[Q(1), Q(2)], [Q(0), Q(1)]])
    b = gram([[Q(2), Q(0)], [Q(3), Q(-2)]])
    c = gram([[Q(1), Q(1)], [Q(0), Q(0)]])
    def form(a, b, c):
        return sum(t(i, j, k)*t(r, s, u)*a[i][r]*b[j][s]*c[k][u]
                   for i, j, k, r, s, u in product(inds, repeat=6))
    require(prod(a, b) != prod(b, a), "F76 noncommuting legs")
    require(form(plus(a, c), b, e)-form(a, b, e) == form(c, b, e) > 0,
            "F75-77 monotonicity for the same cubic at both ends")
    require(form(c, b, e)*(-1) < 0, "F76 changing the sign at one end loses positivity")
    print("F58-61, F75-77, F92  exact E P3(B(g)) =", p3z)



def orbit_regularization():
    # G19: the high-coordinate Jacobian cancels exactly, only the low Schur
    # determinant remains. The point exponential matrix is not block diagonal.
    n = [[Q(4), Q(1, 8)], [Q(0), Q(5)]]
    small = [[Q(1, 20), Q(2, 17)], [Q(1, 25), Q(9, 100)]]
    wp = plus(eye(4), [[Q((7*i+11*j) % 19-8, 400) for j in range(4)]
                       for i in range(4)])
    left = [x+y for x, y in zip(eye(2), prod(inverse(n), small))]
    left += cols(eye(4), range(4))[2:]
    t = prod(left, wp)
    h = cols(t[:2], (0, 1))
    jac = prod([x+y for x, y in zip(n, small)], cols(wp, (0, 1)))
    schur = sub(cols(t[2:], (2, 3)),
                prod(cols(t[2:], (0, 1)), inverse(h), cols(t[:2], (2, 3))))
    require(det(wp)*det(n)/det(jac) == det(schur), "U45 high Jacobian cancellation")
    require(det(schur) != 1, "U45 low dimension cannot be suppressed")
    # U49 model where a smooth cutoff has a genuine low transition.
    nl = [[Q(1, 100), Q(2, 100)], [Q(-1, 100), Q(3, 100)]]
    cutoff = [[Q(1), Q(0)], [Q(0), Q(2, 5)]]
    jac = inverse(plus(eye(2), prod(cutoff, nl)))
    require(0 < 1-jac[1][1] < Q(1, 30), "U49 transition on the low coordinate")
    # The two constrained low directions count with different multiplicities.
    tau = Q(1, 8)
    for p, ell in product(range(4), repeat=2):
        high_d, high_g = Q(3, 7), Q(19, 5)
        full_d, full_g = high_d*tau**(2*p), high_g*tau**(2*ell)
        require(high_g/high_d**2 == full_g/full_d**2*tau**(2*(2*p-ell)),
                "U50, U84 low-root signs")
    # U57: exact inverse identity, and the full second derivative of a trace.
    r = [[Q(4), Q(1)], [Q(1), Q(3)]]
    w = [[Q(-3), Q(2)], [Q(2), Q(1)]]
    require(prod(r, w) != prod(w, r), "U57 noncommuting interpolation")
    require(trace(prod(r, w, r, w)) <= trace(prod(r, r, w, w)),
            "U57 HS square versus Tr(R^2 E^2)")
    x, y = Q(2), Q(5)
    w00, w01, w11 = w[0][0], w[0][1], w[1][1]
    # h(t)=t^4. Expand Tr(A+tW)^4 by the six words with two W's.
    a = [[x, Q(0)], [Q(0), y]]
    direct = 2*sum(trace(prod(*(w if k else a for k in key)))
                   for key in product((0, 1), repeat=4) if sum(key) == 2)
    divided = (12*x*x*w00**2 + 12*y*y*w11**2
               + 8*(x**3-y**3)/(x-y)*w01**2)
    require(direct == divided, "U57 divided difference with symmetric off-diagonals")
    # F93: only the total operator can safely be compressed.
    for big in (Q(10), Q(10**6)):
        lo = [[big, Q(0)], [Q(0), Q(0)]]
        hi = sub(eye(2), lo)
        pl = [[Q(1), Q(0)], [Q(0), Q(0)]]
        w = plus(lo, hi)
        require(plus(prod(pl, w), prod(sub(eye(2), pl), hi)) == w,
                "F93 compression of the entire difference")
        require(hs(lo, lo) > 16*hs(w, w), "F93 low piece is not norm controlled")
    print("U45-57, F93  low Schur determinant =", det(schur))


def lifted_volumes():
    # U83.  X Y has an eigenvalue 1 in all three cases.  The unlifted
    # matrix loses rank there, so a proof via (I-U*XY)^-1 would fail.
    for k in (3, 23, 103):
        x = [[Q(k), Q(1)], [Q(0), Q(2)], [Q(0), Q(1, 7)]]
        y = [[Q(1, k), Q(0)], [Q(0), Q(1, 8)]]
        u = cols(eye(3), [0, 1])
        require(prod(transpose(u), x, y)[0][0] == 1,
                "U83 deliberately singular projected Schur complement")
        top = [l+r for l, r in zip(u, x)]
        mid = [l+r for l, r in zip(y, eye(2))]
        unlifted = top+mid
        vec = [[Q(k)], [Q(0)], [Q(-1)], [Q(0)]]
        require(not any(row[0] for row in prod(unlifted, vec)),
                "U83 unlifted zero vector")
        n = unlifted+[[Q(1, 4), Q(0), Q(0), Q(0)]]
        pinv = prod(inverse(gram(n)), transpose(n))
        require(prod(pinv, n) == eye(4), "U83 left inverse after adding a low row")
        yz = [r+[Q(0), Q(0)] for r in y]
        ell = prod(yz, pinv)
        require(prod(ell, n) == yz, "U83 recover Y z1 from output")
        mtop = [l+[Q(0)]*3 for l in transpose(u)]
        mlow = [[Q(0)]*3+r+[Q(0)] for r in eye(2)]
        ux = prod(transpose(u), x)
        mc = plus(mtop, prod(ux, ell))
        m = sub(mc, prod(ux, mlow)) + mlow
        target = [r+[Q(0), Q(0)] for r in eye(2)]+mid
        require(prod(m, n) == target, "U83 exact triangular product")
        volume = det(prod(m, transpose(m)))
        require(volume == det(prod(mc+mlow, transpose(mc+mlow))), "U83 row shear")
        require(volume*det(gram(n)) >= 1, "U83 two rectangular volumes")
        column = [[Q(i == j) if i < 2 or j >= 2 else -y[i-2][j]
                   for j in range(4)] for i in range(4)]
        ns = prod(n, column)
        require(det(gram(ns)) == det(gram(n)), "U83 column shear")
        require(cols(ns[:3], [0, 1]) == sub(u, prod(x, y)), "U83 U-XY")
        require(log(float(det(gram(n)))) <= float(hs(ns, ns)-4), "U83 logarithmic upper")
        require(-log(float(det(gram(n)))) <= float(hs(mc+mlow, mc+mlow)-4),
                "U83 logarithmic lower")
    print("U83-84  exact two-sided volume check including three singular pre-lifts")


def massive_resolvent():
    # A signed Laplacian with a nontrivial circuit, plus a perturbation.
    n, m = 7, Q(1, 4)
    lap = [[Q(0)]*n for _ in range(n)]
    twisted = [[Q(0)]*n for _ in range(n)]
    for i in range(n):
        j = (i+1) % n
        for mat in (lap, twisted):
            mat[i][i] += 1
            mat[j][j] += 1
            mat[i][j] = mat[j][i] = Q(1 if mat is twisted and j == 0 else -1)
    diff = [[Q(((i+2)*(j+2)) % 7-3, 8) if abs(i-j) <= 1 else Q(0)
             for j in range(n)] for i in range(n)]
    absdiff = [[abs(a) for a in r] for r in diff]
    weights = [max(Q(0), 2*sum(r)-m) for r in absdiff]
    v = [[(weights[i]+m)*x for x in r] for i, r in enumerate(eye(n))]
    q = inverse(plus(twisted, v, diff))
    r = inverse(sub(plus(lap, v), absdiff))
    for i in range(n):
        for j in range(n):
            require(abs(q[i][j]) <= r[i][j], "U65 entrywise domination")
        require(sum(abs(q[i][j])*(m+weights[j]) for j in range(n)) <= 2,
                "U65 compensated row")
        require(dot(q[i], q[i]) <= dot(r[i], r[i]), "U65 column square")
    # U71: matrix Chebyshev differentiation in a noncommuting direction.
    y = [[Q(1, 5), Q(2, 7)], [Q(2, 7), Q(-1, 3)]]
    e = [[Q(4, 7), Q(3, 11)], [Q(3, 11), Q(1, 8)]]
    require(prod(y, e) != prod(e, y), "U71 perturbation is not scalar")
    t, dt, u = [eye(2), y], [scale(0, eye(2)), e], [eye(2), scale(2, y)]
    for k in range(2, 24):
        t.append(sub(scale(2, prod(y, t[-1])), t[-2]))
        dt.append(sub(scale(2, plus(prod(e, t[-2]), prod(y, dt[-1]))), dt[-2]))
        u.append(sub(scale(2, prod(y, u[-1])), u[-2]))
        test = prod(u[k-1], e)
        for j in range(1, k):
            test = plus(test, scale(2, prod(u[k-1-j], e, t[j])))
        require(test == dt[k], "U71 Chebyshev derivative order")
    a, b = Q(1), Q(9)
    e = plus(scale((a+b)/2, eye(2)), scale((b-a)/2, y))
    # sqrt(b)=3, sqrt(a)=1. The expansion has alternating ratio -1/2.
    test = scale(Q(1, 3), plus(eye(2), *(scale(2*Q(-1, 2)**j, z)
                                    for j, z in enumerate(t[1:], 1))))
    for row in sub(test, inverse(e)):
        for v0 in row:
            require(abs(v0) <= Q(4, 3)*Q(1, 2)**len(t), "U71 truncated inverse")
    print("U65-71  massive signed circuit and noncommuting polynomial derivative")



def transfer_tilts():
    # U72 before iterating the remaining axes. K is diagonal in the
    # representation basis, the L_j are positive and fail to commute.
    root = [[Q(1), Q(0)], [Q(0), Q(2, 3)]]
    for n in range(2, 9):
        op, budget = eye(2), Q(1)
        slices = []
        for j in range(n):
            a = Q(7+2*j, 17+j)
            d = Q(13-j, 19+3*j)
            m = [[a+d, a-d], [a-d, a+d]]
            ratio = 1+Q(j+1, 8)
            t = [[ratio, Q(0)], [Q(0), Q(j, n)*ratio]]
            l = prod(root, m, root)
            slices.append(l)
            op = prod(op, t, l)
            budget *= ratio**n*trace(prod(*([l]*n)))
        require(prod(slices[0], slices[-1]) != prod(slices[-1], slices[0]),
                "U72 noncommuting magnetic weights")
        require(abs(trace(op))**n <= budget, "U72 exact Schatten comparison")
    # Z2 analogue of the full comparison, directly summing all link states
    # on 2 by 3. w_p(-1) is the reduced factor on a negative plaquette.
    def mask(i, j, axis):
        return 1 << (2*((i % 2)*3+(j % 3))+axis)
    faces = [mask(i, j, 0)^mask(i+1, j, 1)^mask(i, j+1, 0)^mask(i, j, 1)
             for i in range(2) for j in range(3)]
    counts = {}
    for x in range(1 << 12):
        key = tuple(bin(x & f).count("1") % 2 for f in faces)
        counts[key] = counts.get(key, 0)+1
    require(len(counts) == 32 and set(counts.values()) == {128},
            "U72 exact 2x3 Z2 orbit count")
    def normal(w):
        mass, top = Q(1), Q(1)
        for a in w:
            mass *= (1+a)/2
            top *= (1-a)/(1+a)
        zn = Q(0)
        for key, multiplicity in counts.items():
            val = Q(multiplicity, 1 << 12)
            for use, a in zip(key, w):
                if use:
                    val *= a
            zn += val
        require(zn/mass == 1+top, "U72 complete Z2 integral")
        return zn/mass
    reference = normal([Q(1, 13)]*6)
    for w in ([Q(1, 7), Q(1), Q(1, 8), Q(1, 6), Q(2, 5), Q(5, 9)],
              [Q(1, 13), Q(2, 13), Q(3, 13), Q(4, 13), Q(5, 13), Q(6, 13)]):
        require(normal(w) < reference, "U72 inhomogeneous full weight reduction")
    # Angular SU(2) character integrals for the normalized convolution.
    n = 2048
    angles = [pi*(j+.5)/n for j in range(n)]
    old = [0.]*6
    for s in (.25, .9, 2, 5, 20, 100):
        weights = [exp(-s*(1-cos(t))) for t in angles]
        den = fsum(a*sin(t)**2 for t, a in zip(angles, weights))
        coefficients = [fsum(a*cos(k*t) for t, a in zip(angles, weights))
                        for k in range(1, 7)]
        for k in range(1, 7):
            h = fsum(a*sin(k*t)*sin(t) for t, a in zip(angles, weights))/(k*den)
            close(h, coefficients[k-1]/coefficients[0], "U5 Bessel normalization")
            require(h+1e-13 >= old[k-1], "U5 monotone normalized representation")
            old[k-1] = h
    print("U5, U72  mixed transfer powers, all 4096 Z2 link assignments, SU(2) characters")


def move(x, axis, delta):
    x = list(x)
    x[axis] += delta
    return tuple(x)


def cube_faces(x, directions):
    return {(move(x, i, a), tuple(sorted(j for j in directions if j != i))): (i, 2*a-1)
            for i, a in product(directions, (0, 1))}


def rings():
    # Signed directions +/-1, +/-2, +/-3, with axis 0 through the centre.
    from collections import Counter
    from itertools import combinations
    root = (0,)*4
    central = {(move(root, j, d), (0, j)) for j in range(1, 4) for d in (-1, 0)}
    first, a2, b2, d2 = set(), Counter(), Counter(), Counter()
    for (j, k), (p, q) in product(combinations((1, 2, 3), 2),
                                  product((-1, 0), repeat=2)):
        origin = move(move(root, j, p), k, q)
        directions = (0, j, k)
        f = cube_faces(origin, directions)
        require(len(f.keys() & central) == 2, "U73 two central faces in each cube")
        for face, (axis, sign) in f.items():
            if face in central:
                continue
            require(face not in first, "U73 unique first-ring face")
            first.add(face)
            out = cube_faces(move(origin, axis, sign), directions)
            require(face in out, "U73 A or B cube anchored on first face")
            (a2 if axis == 0 else b2).update(out.keys()-{face})
    for i in range(1, 4):
        j, k = [z for z in range(1, 4) if z != i]
        for sign, p, q in product((-1, 1), (-1, 0), (-1, 0)):
            base = move(root, i, sign)
            x = move(move(base, j, p), k, q)
            f = cube_faces(x, (0, j, k))
            require(len(first & f.keys()) == 2, "U73 D cube shares two E faces")
            d2.update(f.keys()-first)
    require([len(z) for z in (central, first, a2, b2, d2)] == [6, 48, 84, 102, 72],
            "U73 five geometric counts")
    require(Counter(a2.values()) == {1: 72, 4: 12}, "U73 A multiplicities")
    require(Counter(b2.values()) == {1: 96, 4: 6}, "U73 B multiplicities")
    require(Counter(d2.values()) == {1: 48, 2: 24}, "U73 D multiplicities")
    total = central | first | set(a2) | set(b2) | set(d2)
    require(len(total) == 312, "U73 disjoint geometric groups")
    for length in (8, 9):
        image = {(tuple(t % length for t in x), d) for x, d in total}
        require(len(image) == 312, "U73 no periodic aliases")
    for i, sign in product(range(1, 4), (-1, 1)):
        x = move(root, i, sign)
        incident = {(move(x, j, d), (0, j)) for j in range(1, 4) for d in (-1, 0)}
        require(incident <= total, "U73 exact Haar liberation of parallel neighbour")
        require([len(incident & cat) for cat in (central, first, set(b2))] == [1, 4, 1],
                "U73 parallel neighbour decomposition")
    # Interval enclosure of the three coefficients in SECOND (32).
    sl = Q(382683432365, 10**12)
    cl = Q(923879532511, 10**12)
    sh, ch = sl+Q(1, 10**12), cl+Q(1, 10**12)
    require((2-4*sh*sh)**2 < 2 < (2-4*sl*sl)**2, "sin(pi/8) enclosure")
    require((4*cl*cl-2)**2 < 2 < (4*ch*ch-2)**2, "cos(pi/8) enclosure")
    dl, dh = 1-ch, 1-cl
    kl, kh = 4*sl/3-1/(6*cl), 4*sh/3-1/(6*ch)
    require(kl > Q(20, 192) and 3*sh < Q(3, 2), "SECOND positive denominators")
    hl = kl/(8*kl+1)
    hh = kh/(8*kh+1)
    fh = 5*kl/(192*kl-20)
    const = 6+64*dl+24*hl*sl*sl-96*fh*dh*dh
    r2 = 2*sh/3+sh*sh/(Q(3, 2)-3*sh)+hh*sh*sh/2+fh*(2*sh*sh-8*dl*sl)
    co_l = 2*sl/3-hh*sh*sh-fh*(4*sh*sh+16*dh*sh)
    require(2*sl*sl-8*dh*sh > 0, "SECOND r^2 sign")
    require(const > Q(11169, 1000), "SECOND constant")
    require(r2 < Q(681, 1000), "SECOND r^2 penalty")
    require(co_l > Q(1, 5), "SECOND opposite-pair coefficient")
    require(Q(11169, 1000)-Q(1, 10)-Q(681, 1000)*Q(1, 100) > 11,
            "U73 u0=1/10 allows chi=11")
    require(11*11 > 12*Q(22, 7)**2, "U76 chi exceeds four-volume threshold")
    print("U73-76  312 distinct faces, coefficients enclosed at",
          *(round(float(q), 8) for q in (const, r2, co_l)))


def adaptive_queries():
    # A small positive nearest-neighbour law. A transcript is selected
    # before fixing its unread colour, just as in U74.
    assignments = list(product((0, 1), repeat=8))
    def mass(x):
        z = 1
        for i in range(len(x)):
            z *= (3 if x[i] == x[i-1] else 1)*(i+1 if x[i] else 2)
        return z
    def transcript(x):
        indices = [0]
        indices.append(2 if x[0] else 5)
        indices.append(3 if x[indices[1]] else 7)
        if sum(x[i] for i in indices) % 2:
            indices.append(4)
        return tuple((i, x[i]) for i in indices)
    cells = {}
    predictive = {}
    for x in assignments:
        seen = transcript(x)
        used = {i for i, _ in seen}
        classes = [[i for i in range(c, 8, 2) if i not in used] for c in (0, 1)]
        rest = max(classes, key=len)
        outside = tuple(x[i] if i not in rest else -1 for i in range(8))
        key = (seen, tuple(rest), outside)
        cells.setdefault(key, {})[tuple(x[i] for i in rest)] = mass(x)
        predictive.setdefault(seen, []).append(x)
    for (_, rest, outside), table in cells.items():
        require(len(table) == 2**len(rest), "U68 transcript does not prune unread values")
        zero = (0,)*len(rest)
        for bits, p in table.items():
            expected = Q(table[zero])
            for j, bit in enumerate(bits):
                if bit:
                    one = tuple(int(i == j) for i in range(len(rest)))
                    expected *= Q(table[one], table[zero])
            require(expected == p, "U74 conditional product after adaptive selection")
    # A residual of a score on an unread coordinate is orthogonal to any report.
    for seen, group in predictive.items():
        unread = [i for i in range(8) if i not in {j for j, _ in seen}]
        for j in unread:
            def res(x):
                y = list(x)
                y[j] ^= 1
                return Q(mass(y)-mass(x), mass(x))
            require(sum(mass(x)*res(x) for x in group) == 0,
                    "U68 conditional expectation of an unread score")
    # U73-CF rescaling near a vanishing force. Test the compact family
    # including zero, for which the scaled density has a Haar limit.
    theta = [pi*(j+.5)/1024 for j in range(1024)]
    z = [1-cos(a) for a in theta]
    for b in (0., .01, .4, 1., 1.1, 2., 8., 70.):
        w = [sin(a)**2*exp(-b*t) for a, t in zip(theta, z)]
        scale_b = max(b, 1.)
        for t in (.05, .5, 2., 4., 10., 25.):
            cf = sum(p*cmath.exp(1j*t*scale_b*y) for p, y in zip(w, z))/fsum(w)
            require(abs(cf) <= (1+.01*t*t)**(-.5), "U74 scaled conditional Fourier sample")
    print("U68, U74  all", len(assignments), "configurations,", len(cells),
          "adaptively selected conditional product cells")



def exponents():
    # All entries are exponents of beta. Logarithms are separately absorbed
    # by the arbitrary delta of the relevant theorem.
    slopes = sorted({Q(i, 96) for i in range(257)} |
                    {Q(1, 4), Q(5, 16), Q(3, 8), Q(5, 12), Q(9, 8)})
    half = Q(1, 2)
    for r in slopes:
        j = max(Q(0), Q(1, 4)-r)
        kappa = max(-half, -2*r)
        err = max(Q(-1), -half-2*r)
        for cost in (j-1, 2*j-1, kappa-half, -1+j/2, -1+j, -1,
                     -1-j, kappa+half-1):
            require(cost <= err, "U16-26 absorbs each local remainder")
        val = max(-1-2*r, Q(-3, 2))
        force = max(-Q(3, 4)-2*r, Q(-5, 4))
        require(val-err == -half, "U28 common optimal difference quotient")
        require((val+err)/2 == force, "U2 absolute force exponent")
        require((force+4*r < 0) == (r < Q(5, 16)), "U3 strict endpoint")
        d0 = max(-1-2*r, -Q(9, 8)-max(r, Q(3, 8)))
        require(d0-err <= -half, "U35 step fits the enlarged interval")
        if r >= Q(3, 8):
            require(d0+err == -Q(17, 8)-r, "U4 simultaneous long-circle budget")
        if r <= Q(3, 8):
            require(force + r/2 <= -Q(3, 4), "U36 short deterministic sector")
        if r <= Q(5, 12):
            require(4*r-2 <= -Q(1, 3), "U83 later chart quadratic cost")
        if r <= Q(1, 4):
            require(6*r-2 <= -half, "U83 initial chart quadratic cost")
    require(1-Q(17, 8) == -Q(9, 8), "U36 bare measure Jacobian")
    require(Q(9, 8)-Q(5, 4) == -Q(1, 8), "U77, U82 grid discrepancy")
    require(Q(9, 8)-Q(5, 4)-1 == -Q(9, 8), "U77 summation over unit bins")
    print("U1-4, U34-37, U77-84  exact power comparisons at", len(slopes), "slopes")


def slope_cells():
    # U77, including two unequal representatives of the same slope jump.
    # f=|x|. The candidate G=max(f,d) lies within d on the whole real line.
    for n in (7, 10, 31):
        for d in (Q(1, 17), Q(1, 3), Q(3, 4)):
            pts = []
            for i in range(n):
                lo, hi = Q(2*i-n, n), Q(2*(i+1)-n, n)
                pts.append(max(lo, min(hi, Q(0))))
            slopes = [Q(-1 if x < 0 else 1) for x in pts]
            candidate = [Q(-1 if x < -d else 1 if x >= d else 0) for x in pts]
            # For z between the actual slopes, phi_z is bounded by d.
            for x, v, q in zip(pts, slopes, candidate):
                for t in (Q(0), Q(1, 2), Q(1)):
                    z = v+t*(q-v)
                    require(abs(x)-z*x <= d, "U77 sublevel inclusion at all corners")
            actual = sum((v-q)**2 for v, q in zip(slopes, candidate))
            require(actual <= 2+n*d, "U77 grid count with unavoidable endpoints")
            for j in range(-8, 9):
                z = Q(j, 8)
                g = [abs(v-z) if abs(x)-z*x <= 2*d else 0
                     for v, x in zip(slopes, pts)]
                require(sum(g) <= 8+2*n*d, "U77 level-set count including point atoms")
            if n == 10 and d == Q(1, 17):
                require(actual > n*d, "U77 Lebesgue integral alone misses a jump")
    # U80 real spectral powers (strictly positive discrete energies).
    for r in (2, 3, 17, 48):
        energies = [0., .02, .1, .4]
        z = fsum(exp(-r*t) for t in energies)
        fr = log(z)
        fp = -fsum(t*exp(-r*t) for t in energies)/z
        earlier = log(fsum(exp(-r*t/2) for t in energies))
        require(0 <= fr-r*fp <= 2*earlier-fr+1e-12,
                "U80 derivative in reciprocal length")
    # U82 exact pairing for positive and negative shifts.  A moving box is
    # evaluated at both endpoints before changing its index.
    grid = {1: Q(0)}
    for j in range(1, 245):
        grid[j+1] = grid[j]+Q(1, j)
    for j0, stop, h in ((75, 81, 12), (80, 160, 7), (103, 184, 10)):
        for shift in (h, -2*h):
            def price(j, i):
                return (grid[i]**2+1)/(100*j)
            def weight(j):
                return grid[j]/(grid[j+shift+h]-grid[j+shift])
            direct, paired = Q(0), Q(0)
            for j in range(j0, stop+1):
                direct += weight(j)*(price(j, j+shift+h)-price(j, j+shift))
                if j+h <= stop:
                    point = j+shift+h
                    paired += ((weight(j)-weight(j+h))*price(j, point)
                               +weight(j+h)*(price(j, point)-price(j+h, point)))
                else:
                    paired += weight(j)*price(j, j+shift+h)
                if j-h < j0:
                    paired -= weight(j)*price(j, j+shift)
            require(direct == paired, "U82 exact displacement and edge terms")
    print("U77-82  jumps, reciprocal lengths, both signed sums with shorter end segments")


def spectral_spike():
    from math import ceil, log1p
    peak = []
    for beta in (12, 18, 24, 32):
        a = beta**(-1.25)
        w = beta**(-.25)
        block = ceil(beta**1.125)
        length = block*ceil(exp(beta)/block)
        tiny = 1/length**2
        # Evaluate the spike by its displacement from the centre, avoiding
        # subtractive cancellation when x and xc are very close.
        displacement = 1/(length*block*a)
        for z in (0., tiny, displacement, 2*displacement, w/2, w, 1.):
            u = sqrt(z*z+tiny*tiny)
            v = sqrt(z*z+tiny*tiny+w*w)
            up = z/u
            upp = tiny**2/u**3
            vpp = (tiny*tiny+w*w)/v**3
            for r in (length//block*block, 2*length, 5*length):
                tilt = exp(-r*block*a*u)
                prob = tilt/(1+tilt)
                correction = log1p(tilt)/(r*block)
                require(0 <= correction <= log(2)/(r*block), "U85 trace price")
                residual = a*(u-v)+correction
                derivative = a*(up-z/v-prob*up)
                curvature = a*((1-prob)*upp-vpp) + r*block*a*a*prob*(1-prob)*up*up
                require(abs(residual) <= beta**(-1.5)+correction+1e-13,
                        "U85 pressure amplitude")
                require(abs(derivative) <= 2*a, "U85 slope amplitude")
                require(curvature >= -1/beta-1e-12, "U85 common lower curvature")
                deriv_reciprocal = (log1p(tilt)+r*block*a*u*prob)/block
                require(0 <= deriv_reciprocal <= log(2)/block+1e-12,
                        "U85 derivative in reciprocal length")
                if z == displacement and r == length:
                    peak.append(4*sqrt(length)*a*prob*up)
                    require(4*prob*up > 1, "U85 peak survives at the prescribed point")
    require(all(v > 4*u for u, v in zip(peak, peak[1:])),
            "U85 square-root weighted gradient grows")
    for b, n in ((Q(1, 5), 7), (Q(2, 3), 3)):
        u = scale(Q(1, 2), [[1+b, 1-b], [1-b, 1+b]])
        require(all(x > 0 for row in u for x in row), "U85 strictly positive transfer")
        require(trace(prod(*([u]*n))) == 1+b**n, "U85 exact two-level trace")
    print("U85  positive-transfer weighted spikes", [round(a, 4) for a in peak])


def physical_controls():
    for y in (1, 8, 32):
        for ratio in (1, 4, 16, 64, 512):
            x = y*ratio
            p = (2*pi/x, 0, 0)
            for polar in ((0, 1, 0), (0, 0, 1)):
                require(dot(p, polar) == 0, "longitudinal momentum, transverse polarization")
            close(y*sqrt(dot(p, p)), 2*pi/ratio, "Maxwell dimensionless energy")
    require(Q(3*2, 90) == Q(1, 15), "Maxwell three-colour thermal coefficient")
    print("Maxwell  separate constant-aspect and fixed-width energy checks")


def main():
    d, h, b, u = square_field()
    trace_identities(d, h, b)
    section_identities(d, b)
    sphere_checks()
    f_walls_time_seam(u)
    gaussian_cubic()
    orbit_regularization()
    lifted_volumes()
    massive_resolvent()
    transfer_tilts()
    rings()
    adaptive_queries()
    exponents()
    slope_cells()
    spectral_spike()
    physical_controls()
    entropy_examples()
    cell_tilts()
    spectral_differences()
    print("PASS", checks, "deterministic assertions")



def entropy_examples():
    from math import log1p
    v0 = Q(9, 2)
    for var in (v0, Q(11, 2), Q(37, 8)):
        for error2 in (Q(1, 100), Q(3), Q(1, 2)):
            gain = 1-error2/var
            variance_report = gain**2*var+gain*error2
            variance_error = (1-gain)**2*var+gain*error2
            require(variance_error == error2, "U89-91 exact conditional squared error")
            require(variance_report == gain*var, "U91 channel output variance")
            close(log(float(variance_report/(gain*error2)))/2,
                  log(float(var/error2))/2, "U91 Gaussian rate constant")
    # Mixture over cyclic shifts, with an arbitrary perturbation.
    g0 = [Q(4, 10), Q(3, 10), Q(2, 10), Q(1, 10)]
    for b in range(7):
        mix = Q(b, 6)
        g = [(1-mix)*g0[i]+mix*g0[i-1] for i in range(4)]
        for delta in (Q(1, 100), Q(1, 40)):
            f = g[:]
            f[0] += delta
            f[3] -= delta
            for gamma in (.1, .25, .5, 1.):
                exact = sum(float(x)**(1+gamma) for x in f)
                upper = sum(float(x)**(1+gamma) for x in g0)+2*float(delta)**gamma
                require(exact < upper, "U88 Renyi estimate for translated mixtures")
                require(-sum(x*log(x) for x in f) >= -log(exact)/gamma-1e-13,
                        "U88 Shannon lower bound")
    # The log product has no linear term. A single centered Bernoulli variable
    # checks the sign with two independent copies.
    for p in (Q(1, 7), Q(1, 2), Q(2, 3)):
        for t in (.1, .2, .3, .5):
            mplus = p*exp(t)+1-p
            mminus = p*exp(-t)+1-p
            require(log(mplus*mminus) >= log1p(t*t*p*(1-p)),
                    "U93 independent-copy variance lower bound")
    for power in (Q(11, 10), Q(5, 4), Q(7, 5)):
        require(power-1 > 0 and power-Q(3, 2)+Q(1, 100) < 0,
                "U95 nonempty unshifted regime")
    print("U87-95  mixture entropy, Gaussian test channels, local noise budgets")


def cell_tilts():
    from collections import Counter
    from itertools import combinations

    def step(x, i, r=1):
        return tuple(a if j != i else (a+r) % lengths[j] for j, a in enumerate(x))

    lengths = (2, 3, 4, 5)
    points = list(product(*(range(n) for n in lengths)))
    weights = {x: 1+sum((i+1)*v for i, v in enumerate(x)) % 13 for x in points}
    sharing = {}
    for x in points:
        faces = set()
        for i, j in combinations(range(4), 2):
            k, ell = [q for q in range(4) if q not in (i, j)]
            for a, b in product(range(2), repeat=2):
                y = step(step(x, k, a), ell, b)
                f = (y, i, j)
                faces.add(f)
                sharing.setdefault(f, []).append(x)
        require(len(faces) == 24, "U92 24 distinct faces in a four-dimensional cell")
    require(len(sharing) == 6*len(points), "U92 only six effective faces per site")
    for (y, i, j), support in sharing.items():
        require(len(support) == len(set(support)) == 4, "U92 four neighbouring cells")
        for axis in range(4):
            layers = Counter(x[axis] for x in support)
            if axis in (i, j):
                require(layers == {y[axis]: 4}, "U92 one electric layer")
            else:
                require(layers == {y[axis]: 2, (y[axis]-1) % lengths[axis]: 2},
                        "U92 two matched magnetic half-layers")
                # Moving all cells to one adjacent layer recovers the
                # corresponding homogeneous-slab magnetic coefficient.
                halves = 0
                for h in layers:
                    same = [x for x in support if x[axis] == h]
                    halves += 2*sum(weights[x] for x in same)
                require(halves == 2*sum(weights[x] for x in support),
                        "U92 exact interpolation of face weights")
    # A full 3D torus Z2 check of the iterated transfer inequality.
    # Enumerate image syndromes, each with the same number of link preimages.
    lengths = (2, 2, 2)
    points = list(product(*(range(n) for n in lengths)))
    indices = {x: i for i, x in enumerate(points)}
    edges = {(x, i): 0 for x in points for i in range(3)}
    incident = [0]*len(points)
    p = 0
    for x in points:
        for i, j in combinations(range(3), 2):
            face_mask = 1 << p
            for e in ((x, i), (x, j), (step(x, i), j), (step(x, j), i)):
                edges[e] ^= face_mask
            ortho = 3-i-j
            incident[indices[x]] |= face_mask
            incident[indices[step(x, ortho, -1)]] |= face_mask
            p += 1
    syndromes = {0}
    for e in edges.values():
        syndromes |= {z ^ e for z in syndromes}
    require(len(syndromes) == 2**14, "U92 independent Z2 face syndromes")
    require(all(bin(x).count("1") == 6 for x in incident), "U92 six faces in each 3D cube")
    costs = Counter(tuple(bin(z & x).count("1") for x in incident) for z in syndromes)
    def ztilt(values):
        # A negative plaquette costs two, shared equally by two cubes.
        # Use a common denominator 12^48 to avoid round-off.
        z = 0
        for key, count in costs.items():
            term = count
            for pw, a in zip(key, values):
                term *= a**pw*12**(6-pw)
            z += term
        return z
    for values in ([12, 9, 8, 7, 5, 6, 4, 3], [6, 6, 8, 8, 11, 11, 4, 4]):
        rhs = 1
        for a in values:
            rhs *= ztilt([a]*8)
        require(ztilt(values)**8 < rhs, "U92 iterated 3D inequality with mixed coefficients")
    print("U92  720 four-dimensional faces and", len(syndromes), "Z2 syndromes")


def spectral_differences():
    from math import comb
    for n in (19, 26, 37):
        lam = (Q(1), Q(4, 5), Q(1, 3))
        phase = (1, -1, 1)
        a = [[-lam[1]**(n-1), Q(1, 3), Q(1, 5)],
             [Q(1, 3), Q(1), Q(-1, 4)], [Q(1, 5), Q(-1, 4), Q(0)]]
        require(sum(a[i][i]*l**(n-1) for i, l in enumerate(lam)) == 0,
                "U96 centred self-adjoint insertion")
        z = sum(l**n for l in lam)
        def corr(r, transverse, diff=0):
            return sum(a[i][j]**2*(phase[i]*phase[j])**transverse
                       *lam[j]**(r-1)*lam[i]**(n-r-diff-1)*(lam[j]-lam[i])**diff
                       for i, j in product(range(len(a)), repeat=2))/z
        on_axis = [corr(r, 0) for r in range(1, n//2+1)]
        require(all(x >= y >= 0 for x, y in zip(on_axis, on_axis[1:])),
                "U96 non-increasing positive on-axis correlation")
        for r in range(4, n//2+1):
            require(abs(corr(r, 1)) <= corr(r, 0), "U96 transverse Schwarz")
            # A nonnegative contact contribution may be dropped in the lower bound.
            line = 2*sum((r-j)*corr(j, 0) for j in range(1, r))/r
            require(line >= (r-1)*corr(r, 0), "U96 line lower bound")
            for k in range(min(4, (r-4)//2)+1):
                y = sum((-1)**(k-j)*comb(k, j)*corr(r+j, 1) for j in range(k+1))
                require(y == corr(r, 1, k), "U96 difference polynomial, both spectral orders")
                q = r//2
                d = min(r-q, n-r-k-q)
                bound = 1 if k == 0 else Q(k, k+d)**k*Q(d, k+d)**d
                require(abs(y) <= 2*bound*corr(q, 0), "U96 shifted-weight comparison")
    print("U96  exact longitudinal and transversely translated differences through order four")


if __name__ == "__main__":
    main()

