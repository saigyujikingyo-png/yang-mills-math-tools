"""Offline tests for the rooted volume, SU(2) fast Hessian, and energy.
Only Python 3 standard library. All data are defined below.
"""
from fractions import Fraction as F
from itertools import combinations, product
from math import (asinh, cos, exp, expm1, fsum, pi, sin, sqrt)


def check(test, name):
    if not test:
        raise ArithmeticError(name)


def eye(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def adj(a):
    return [[z.conjugate() for z in r] for r in zip(*a)]


def mm(a, b):
    cols = list(zip(*b))
    return [[sum(x*y for x, y in zip(row, col)) for col in cols] for row in a]


def lin(*terms):
    return [[sum(c*a[i][j] for c, a in terms) for j in range(len(terms[0][1][0]))]
            for i in range(len(terms[0][1]))]


def gram(a):
    return mm(adj(a), a)


def trace(a):
    return sum(row[j] for j, row in enumerate(a))


def diff(a, b):
    return max(abs(x-y) for u, v in zip(a, b) for x, y in zip(u, v))


def inverse_det(a):
    n = len(a)
    rows = [list(row)+unit for row, unit in zip(a, eye(n))]
    determinant = 1
    for j in range(n):
        p = max(range(j, n), key=lambda k: abs(rows[k][j]))
        if p != j:
            rows[p], rows[j] = rows[j], rows[p]
            determinant *= -1
        pivot = rows[j][j]
        check(abs(pivot) > 1e-14, "pivot")
        determinant *= pivot
        rows[j] = [u/pivot for u in rows[j]]
        for i in range(n):
            if i == j:
                continue
            r = rows[i][j]
            rows[i] = [v-r*w for v, w in zip(rows[i], rows[j])]
    return [row[n:] for row in rows], determinant


def diagonal(blocks):
    return [[z for j, block in enumerate(blocks)
             for z in (block[k] if i == j else [0]*len(block[0]))]
            for i, a in enumerate(blocks) for k in range(len(a))]


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def scale(c, v):
    return tuple(c*x for x in v)


def cross(a, b):
    x, y, z = a
    t, u, v = b
    return y*v-z*u, z*t-x*v, x*u-y*t


def qmul(a, b):
    u, v = a[1:], b[1:]
    return ((a[0]*b[0]-dot(u, v),)
            +tuple(a[0]*v[i]+b[0]*u[i]+w for i, w in enumerate(cross(u, v))))


def sinc(t):
    return sin(t)/t if t else 1.


def qexp(v):
    r = sqrt(dot(v, v))
    return (cos(r),)+scale(sinc(r), v)


def ad(v):
    return adj([scale(2, cross(v, w)) for w in eye(3)])


def rotation(v):
    p = qexp(v)
    pinv = qexp(scale(-1, v))
    return adj([qmul(qmul(p, (0,)+tuple(w)), pinv)[1:] for w in eye(3)])


def jac(v):
    r = sqrt(dot(v, v))
    if not r:
        return eye(3)
    axis = scale(1/r, v)
    return lin((sinc(2*r), eye(3)),
               (1-sinc(2*r), [[x*y for y in axis] for x in axis]),
               (sin(r)**2/(2*r), ad(axis)))


def rooted_volume():
    # A four-edge cycle. Compare the two determinants in (C1) and
    # the chart (C3) to a derivative of the exact quaternion product.
    n = 4
    u = (.13, -.04, .10)
    vertices = eye(n)
    helmert = [scale(1/sqrt(i*(i+1)), [1]*i+[-i]+[0]*(n-1-i))
               for i in range(1, n)]
    U = adj([[q*t for q in column for t in color]
             for column in helmert for color in eye(3)])
    pinned = adj([[q*t for q in column for t in color]
                  for column in vertices[1:] for color in eye(3)])
    A = []
    for i in range(n):
        R = rotation(u)
        for b in range(3):
            A.append([int(i == j)*int(b == c)-int((i+1) % n == j)*R[b][c]
                      for j in range(n) for c in range(3)])
    J = [list(scale(1/sqrt(n), row)) for row in jac(u)]*n

    def volume(columns):
        return abs(inverse_det([a+b for a, b in zip(mm(A, columns), J)])[1])

    err1 = abs(volume(pinned)/volume(U)*n**1.5-1)
    phi = ((.09, -.07, .04), (-.13, .05, .05), (.04, -.1, -.03), (0., .12, -.06))
    check(max(abs(sum(row)) for row in zip(*phi)) < 1e-14, "zero mean")
    L = diagonal([jac(scale(-1, x)) for x in phi])
    jperp = abs(inverse_det(mm(adj(U), mm(L, U)))[1])
    rows = []
    eps = 1e-5
    for direction in adj(U):
        def image(t):
            q = [qexp(tuple(a+t*b for a, b in zip(x, direction[3*k:3*k+3])))
                 for k, x in enumerate(phi)]
            minus_o = (q[0][0],)+scale(-1, q[0][1:])
            return [qmul(a, minus_o) for a in q[1:]]
        column = []
        for x, a, b in zip(phi[1:], image(eps), image(-eps)):
            d = tuple((i-j)/(2*eps) for i, j in zip(a, b))
            column.extend(qmul(qmul(qexp(scale(-1, x)), d), qexp(phi[0]))[1:])
        rows.append(column)
    err2 = abs(abs(inverse_det(rows)[1])/(n**1.5*jperp)-1)
    check(err1 < 2e-13 and err2 < 2e-9, "two root factors")
    print("root Gram column and Haar coordinate errors", err1, err2)


def phases(p):
    return tuple(complex(cos(x), sin(x)) for x in p)


def transverse(p):
    z = phases(p)
    d = [1-u for u in z]
    ell = sum(abs(x)**2 for x in d)
    tangents = []
    for v in eye(3):
        col = [x-y*dot([q.conjugate() for q in d], v)/ell for x, y in zip(v, d)]
        for t in tangents:
            coeff = dot([q.conjugate() for q in t], col)
            col = [x-coeff*y for x, y in zip(col, t)]
        norm = sqrt(sum(abs(x)**2 for x in col))
        if norm > 1e-9:
            tangents.append(scale(1/norm, col))
    check(len(tangents) == 2, "transverse rank")
    E = [[tangents[k][i]*int(j == color) for k in range(2) for color in range(3)]
         for i in range(3) for j in range(3)]
    A = [[d[i]*int(j == color) for color in range(3)]
         for i in range(3) for j in range(3)]
    check(diff(mm(adj(A), E), [[0]*6 for _ in range(3)]) < 1e-12,
          "transverse divergence")
    check(diff(gram(E), eye(6)) < 1e-12, "orthogonal transverse basis")
    return E, ell, z


def frozen(gauge, E, z):
    jacobian = mm(diagonal([jac(v) for v in gauge]), E)
    d = [lin((1, eye(3)), (-t, rotation(v))) for v, t in zip(gauge, z)]
    A = [line for block in d for line in block]
    overlaps = mm(adj(A), jacobian)
    g = lin((1, gram(jacobian)),
            (-1, mm(adj(overlaps), mm(inverse_det(gram(A))[0], overlaps))))
    # The following curl gives the Hessian only in the flat case.
    blocks = [jacobian[3*i:3*i+3] for i in range(3)]
    curl = [row for i, j in combinations(range(3), 2)
            for row in lin((1, mm(d[j], blocks[i])), (-1, mm(d[i], blocks[j])))]
    return g, gram(curl)


def metric_coefficient(a, E, z, ell):
    B = mm(diagonal([ad(v) for v in a]), E)
    C = lin(*[((1+t.conjugate())/2, B[3*i:3*i+3]) for i, t in enumerate(z)])
    return lin((1/12, gram(B)), (1/ell, gram(C)))


def metric_and_spectrum():
    a = ((1, 0, 0), (0, 2, 0), (1, 0, 1))
    err_metric = err_trace = err_spectrum = 0.
    for p in ((0., pi, 0.), (pi/2, 2*pi/5, pi/3), (-pi/2, 0., pi),
              (pi/2, -2*pi/5, 0.), (pi, pi, pi), (0., 0., 2*pi/7)):
        E, ell, z = transverse(p)
        M = metric_coefficient(a, E, z, ell)
        def second(t):
            g1 = frozen([scale(t, v) for v in a], E, z)[0]
            g2 = frozen([scale(-t, v) for v in a], E, z)[0]
            return lin((1/t**2, eye(6)), (-.5/t**2, g1), (-.5/t**2, g2))
        richardson = lin((4/3, second(.0005)), (-1/3, second(.001)))
        err_metric = max(err_metric, diff(richardson, M))
        mixed = [sum(sin(t)*v[i] for v, t in zip(a, p)) for i in range(3)]
        predicted = 8*(sum(dot(v, v)*((1-4*sin(t/2)**2/ell)/12+cos(t/2)**2/ell)
                           for v, t in zip(a, p))-dot(mixed, mixed)/ell**2)
        err_trace = max(err_trace, abs(trace(M)-predicted))
        for j in range(3):
            q = [(0, 0, 0)]*3
            t = .053
            q[j] = (t, 0., 0.)
            g, h = frozen(q, E, z)
            y = mm(inverse_det(g)[0], h)
            ev = [ell+2*cos(p[j])-2*cos(p[j]+s*t) for s in (-2, 0, 2)]
            power = eye(6)
            for k in range(1, 7):
                power = mm(power, y)
                target = 2*sum(v**k for v in ev)
                err_spectrum = max(err_spectrum, abs(trace(power)/target-1))
    check(err_metric < 2e-8 and err_trace < 5e-13, "Schur second coefficient")
    check(err_spectrum < 2e-12, "all six covariant power sums")
    print("metric, trace and covariant spectrum errors",
          err_metric, err_trace, err_spectrum)


# Exact quaternion polynomials modulo t^3=u^3=0. t is the constant
# background, u the edge perturbation. The map exp is computed through
# total degree four, with the two incoming edges inverted before multiplying.
def poly_mul(p, q):
    out = {}
    for (i, j), a in p.items():
        for (k, l), b in q.items():
            if i+k > 2 or j+l > 2:
                continue
            idx = (i+k, j+l)
            z = out.get(idx, (0,)*4)
            out[idx] = tuple(x+y for x, y in zip(z, qmul(a, b)))
    return out


def poly_exp(a, w):
    h = {(1, 0): (0,)+tuple(a), (0, 1): (0,)+tuple(w)}
    term = {(0, 0): (1, 0, 0, 0)}
    out = term.copy()
    for r in range(1, 5):
        term = {k: scale(F(1, r), v) for k, v in poly_mul(term, h).items()}
        out.update(term)
    return out


def local_coefficients(ai, aj):
    a = (ai, aj, ai, aj)
    cache = {}

    def price(w):
        q = {(0, 0): (1, 0, 0, 0)}
        for i in range(4):
            v = tuple(w[3*i:3*i+3])
            if (i, v) not in cache:
                sign = 1 if i < 2 else -1
                cache[i, v] = poly_exp(scale(sign, a[i]), scale(sign, v))
            q = poly_mul(q, cache[i, v])
        return [-2*q[k, 2][0] for k in range(3)]

    basis = eye(12)
    K = [[[F(0)]*12 for _ in range(12)] for _ in range(3)]
    for i, w in enumerate(basis):
        for k, val in enumerate(price(w)):
            K[k][i][i] = val
    for i, j in combinations(range(12), 2):
        test = [x+y for x, y in zip(basis[i], basis[j])]
        for k, val in enumerate(price(test)):
            K[k][i][j] = K[k][j][i] = (val-K[k][i][i]-K[k][j][j])/2
    for i, j in product(range(12), repeat=2):
        sign = (1 if i < 6 else -1)*(1 if j < 6 else -1)
        check(K[0][i][j] == sign*int(i % 3 == j % 3), "unit plaquette Hessian")
    return K



def exact_modes(a, forms):
    """Every Fourier mode of the 4^3 torus, using only integers or Fractions.
    The 9-by-9 complex matrix A+iB is represented by [A -B; B A].
    P is ell times the orthogonal projector to E_p.
    """
    cosq, sinq = (1, 0, -1, 0), (0, 1, 0, -1)
    n = 18
    denominator = 48
    kforms = {}
    for pair, matrices in forms.items():
        for matrix in matrices:
            for row in matrix:
                check(all((v*denominator).denominator == 1 for v in row),
                      "integer-scaled magnetic matrices")
        kforms[pair] = [[[int(v*denominator) for v in row] for row in matrix]
                        for matrix in matrices]

    def put(M, i, j, real, imag):
        M[i][j] += real
        M[i+9][j+9] += real
        M[i+9][j] += imag
        M[i][j+9] -= imag

    tally = 0
    sums = {}
    for p in product(range(4), repeat=3):
        if not any(p):
            continue
        c = [cosq[t] for t in p]
        s = [sinq[t] for t in p]
        ell = 2*sum(1-v for v in c)
        P = [[0]*n for _ in range(n)]
        for i, j in product(range(3), repeat=2):
            # d_i = 1-c_i - i s_i.
            re = ell*int(i == j)-(1-c[i])*(1-c[j])-s[i]*s[j]
            im = s[i]*(1-c[j])-(1-c[i])*s[j]
            for b in range(3):
                put(P, 3*i+b, 3*j+b, re, im)
        check(mm(P, P) == [[ell*v for v in row] for row in P] and trace(P) == 12*ell,
              "integer transverse projector")
        K = [[[0]*n for _ in range(n)] for _ in range(3)]
        for (i, j), matrices in kforms.items():
            loc = [(3*edge+b, shift) for edge, shift in
                   ((i, 0), (j, p[i]), (i, p[j]), (j, 0)) for b in range(3)]
            for b, (ii, bi) in enumerate(loc):
                for t, (jj, tj) in enumerate(loc):
                    phase = (tj-bi) % 4
                    for k, matrix in enumerate(matrices):
                        put(K[k], ii, jj, matrix[b][t]*cosq[phase],
                            matrix[b][t]*sinq[phase])
        check(K[0] == [[denominator*v for v in row] for row in P],
              "full unprojected magnetic zeroth")
        w = tuple(sum(si*v[i] for si, v in zip(s, a)) for i in range(3))
        A1 = [[0]*n for _ in range(n)]
        for i in range(3):
            for b, row in enumerate(ad(w)):
                for t, v in enumerate(row):
                    put(A1, 3*i+b, 3*i+t, 0, -2*v)
        PK1 = mm(P, K[1])
        check(mm(PK1, P) == [[denominator*ell*v for v in row] for row in mm(P, A1)],
              "first magnetic operator, C23")
        tr_h1_sq = F(trace(mm(PK1, PK1)), 2*(denominator*ell)**2)
        check(tr_h1_sq == 64*dot(w, w), "magnetic squared trace")
        tr_h2 = F(trace(mm(P, K[2])), 2*denominator*ell)
        tr_m = 8*(sum(dot(v, v)*(F(ell-2+2*ci, 12*ell)+F(1+ci, 2*ell))
                      for ci, v in zip(c, a))-F(dot(w, w), ell**2))
        rhs = 16*sum(ci*dot(v, v) for ci, v in zip(c, a))
        check(tr_h2+ell*tr_m == rhs, "electric and magnetic cancellation, C24")
        tally += 1
        sums[ell] = sums.get(ell, F(0)) + ell*tr_m/2
    check(tally == 63 and sum(sums.values()) > 0, "exact shell count")
    print("exact C23 and C24 modes", tally, "electric coefficients by ell",
          {ell: str(sums[ell]) for ell in sorted(sums)})


def wilson_fast():
    a = ((1, 0, 0), (0, 2, 0), (1, 0, 1))
    local = {(i, j): local_coefficients(a[i], a[j]) for i, j in combinations(range(3), 2)}
    exact_modes(a, local)
    local = {pair: [[[float(v) for v in row] for row in matrix] for matrix in matrices]
             for pair, matrices in local.items()}
    dims = (4, 5, 4)
    e_el = e_mag = e_ref = linear = 0.
    for q in product(*(range(n) for n in dims)):
        if not any(q):
            continue
        p = tuple(2*pi*j/n for j, n in zip(q, dims))
        E, ell, z = transverse(p)
        H = [[[0]*6 for _ in range(6)] for _ in range(3)]
        for (i, j), matrices in local.items():
            B = [scale(phase, row) for edge, phase in ((i, 1), (j, z[i]), (i, z[j]), (j, 1))
                 for row in E[3*edge:3*edge+3]]
            for k, mat in enumerate(matrices):
                H[k] = lin((1, H[k]), (1, mm(adj(B), mm(mat, B))))
        check(diff(H[0], lin((ell, eye(6)))) < 2e-12, "magnetic zeroth")
        M = metric_coefficient(a, E, z, ell)
        w1 = 1/sqrt(ell*(ell+4))
        w2 = -(ell+2)*w1**3
        e_el += .5*ell*w1*trace(M)
        e_mag += .5*(w1*trace(H[2])+.5*w2*trace(mm(H[1], H[1])))
        e_ref += 8*sum(dot(v, v)*(cos(t)*w1+2*sin(t)**2*w2) for v, t in zip(a, p))
        linear += .5*w1*trace(H[1])
        w = 2*asinh(sqrt(ell)/2)
        check(abs(ell*w1-(1-2/(exp(w)+1))) < 3e-15, "electric Mehler compression")
    err = abs(e_el+e_mag-e_ref)
    check(err < 1e-10 and abs(linear) < 1e-10, "noncommuting full frequency")
    check(e_el.real > 1, "omitting electric shift must be detectable")
    print("noncommuting 4x5x4 electric magnetic total, residual",
          e_el.real, e_mag.real, e_ref, err)


def radial_cycle():
    # For SU(2) a length-n cycle has an exact radial transfer. The two
    # sine factors here already contain the square roots of both endpoint
    # densities. Compare to the radialized free three-dimensional kernel.
    n = 4
    shifts = []
    for beta in (1024, 4096, 16384):
        result = []
        for subdivisions in (320, 640):
            tau = beta**(-.5)
            step = 12*tau/subdivisions
            coeff = [0.]*(int(9/tau)+1)
            for k in range(subdivisions):
                x = step*(k+.5)
                weight = (2/pi)*step*sin(x)*exp(-2*beta*sin(x/2)**2)
                for j in range(1, len(coeff)):
                    coeff[j] += weight*sin(j*x)
            q = (beta*n)**(-1/3)
            a = n*q
            b = n*(q+tau/sqrt(n))
            radial = (n**1.5/(2*pi**2*a*b)
                      * fsum((coeff[j]/(j*coeff[1]))**n*sin(j*a)*sin(j*b)
                             for j in range(1, len(coeff))))
            r = a/sqrt(n)
            s = b/sqrt(n)
            free = ((beta/(2*pi))**1.5*exp(-beta*(r-s)**2/2)
                    * (-expm1(-2*beta*r*s))/(2*beta*r*s))
            result.append(beta*(radial/free-1))
        check(abs(result[0]-result[1]) < 5e-8, "radial quadrature")
        check(abs(result[1]) < 10, "cycle normalization scale")
        shifts.append(result[1])
    print("radial cycle beta*(k/h-1)", [round(x, 7) for x in shifts])


def exponents():
    delta = F(1, 100)
    bound = 13*delta-F(1, 3)*(F(1, 2)-2*delta)
    check(bound == F(-3, 100), "C10 exponent")
    check(9*delta-F(1, 3)*(1-3*delta) < 0, "C19 exponent")
    check(5*delta-F(33, 100)+3*delta*F(17, 100) < 0, "window fits")
    print("C10 relative exponent", bound)


if __name__ == "__main__":
    rooted_volume()
    metric_and_spectrum()
    wilson_fast()
    radial_cycle()
    exponents()
