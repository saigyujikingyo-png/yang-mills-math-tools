"""Offline root-chart and Wilson electric checks. Only writes stdout."""
from fractions import Fraction
from itertools import product
from math import (acos, cos, exp, fsum, hypot, log, log1p, pi, prod, sin,
                  sqrt)


def require(condition, description):
    if not condition:
        raise ArithmeticError(description)


def bareiss(matrix):
    """Exact determinant for a positive definite integer matrix."""
    m = [list(row) for row in matrix]
    n = len(m)
    divisor = 1
    for k in range(n-1):
        pivot = m[k][k]
        require(pivot > 0, "principal pivot")
        for i in range(k+1, n):
            for j in range(k+1, n):
                m[i][j], rem = divmod(pivot*m[i][j]-m[i][k]*m[k][j], divisor)
                require(rem == 0, "exact Bareiss step")
        divisor = pivot
    return m[-1][-1]


def root_torus():
    sites = list(product(range(4), repeat=3))
    n = len(sites)
    index = {x: j for j, x in enumerate(sites)}
    lap = [[0]*n for _ in sites]
    for x in sites:
        for axis in range(3):
            z = list(x)
            z[axis] = (z[axis]+1) % 4
            i, j = index[x], index[tuple(z)]
            lap[i][i] += 1
            lap[j][j] += 1
            lap[i][j] -= 1
            lap[j][i] -= 1
    minor = bareiss([row[1:] for row in lap[1:]])
    ell = {p: sum((0, 2, 4, 2)[j] for j in p) for p in sites[1:]}
    require(prod(ell.values()) == n*minor, "root determinant scale")
    resistance = []
    for x in sites:
        resistance.append(sum(Fraction((0, 2, 4, 2)[dot(p, x) % 4], n*lambda_p)
                              for p, lambda_p in ell.items()))
    # The resistance vector r_x solves Delta r=2(1/n-delta_o).
    for i, row in enumerate(lap):
        require(dot(row, resistance) == Fraction(2, n)-2*(i == 0),
                "root resistance")
    for d, n in product((3, 8, 14, 248), (64, 140, 7919)):
        m = 3*n
        r, s0 = (2*n+1)*d, (n-1)*d
        require(m*d == r+s0 and m-n+1 == r//d, "volume powers")
    print("4^3 root minor", minor, "max resistance", max(resistance))


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def scale(c, v):
    return tuple(c*x for x in v)


def add(*vectors):
    return tuple(sum(t) for t in zip(*vectors))


def cross(u, v):
    a, b, c = u
    x, y, z = v
    return b*z-c*y, c*x-a*z, a*y-b*x


def sinc(t):
    return 1 if t == 0 else sin(t)/t


def qexp(v):
    r = sqrt(dot(v, v))
    return (cos(r),) + scale(sinc(r), v)


def qmul(a, b):
    u, v = a[1:], b[1:]
    return (a[0]*b[0]-dot(u, v),) + add(scale(b[0], u), scale(a[0], v), cross(u, v))


def rotation(u, v):
    return qmul(qmul(qexp(u), (0,)+tuple(v)), qexp(scale(-1, u)))[1:]


def exp_derivative(u, v):
    """Right translated differential of the exponential in su(2)."""
    r = sqrt(dot(u, u))
    if not r:
        return v
    axis = scale(1/r, u)
    return add(scale(sinc(2*r), v),
               scale((1-sinc(2*r))*dot(axis, v), axis),
               scale(sin(r)**2/r, cross(axis, v)))


def midpoint():
    u = (.05, -.03, .07)
    delta = (.3, -.43, .17)
    x = (.2, .4, .1)
    z = (-.15, .02, .27)

    def energy(t):
        a = qexp(add(u, scale(-t/2, delta)))
        b = qmul(qmul(qexp(scale(t, x)), qexp(add(u, scale(t/2, delta)))),
                 qexp(scale(-t, z)))
        return sum((p-q)**2 for p, q in zip(a, b))/2

    linear = add(exp_derivative(u, delta), x, scale(-1, rotation(u, z)))
    q = dot(linear, linear)/2
    errors = []
    for j in range(1, 8):
        t = 2**(-j)
        require(abs(energy(t)-energy(-t)) < 5e-16, "midpoint reversal")
        errors.append(abs(energy(t)-q*t*t))
    ratios = [x/y for x, y in zip(errors, errors[1:])]
    require(max(abs(v-16) for v in ratios[-3:]) < .02, "quartic onset")
    u = (.0005, 0, 0)
    w = exp_derivative(u, (0, 1, 0))
    require(abs((1-dot(w, w))/dot(u, u)-1/3) < 5e-8, "metric curvature")
    print("halving ratios for the last three midpoint errors",
          [round(v, 7) for v in ratios[-3:]])


def determinant(matrix):
    rows = [list(row) for row in matrix]
    n = len(rows)
    det = 1.
    for j in range(n):
        k = max(range(j, n), key=lambda k: abs(rows[k][j]))
        if k != j:
            det *= -1
            rows[k], rows[j] = rows[j], rows[k]
        pivot = rows[j][j]
        det *= pivot
        for i in range(j+1, n):
            r = rows[i][j]/pivot
            for k in range(j+1, n):
                rows[i][k] -= r*rows[j][k]
    return det


def cycle_jacobian(n, t):
    """SU(2) cycle, each edge logarithm t*i. Root is vertex 0."""
    u = (t, 0, 0)
    basis = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
    gauge = []
    for vertex in range(1, n):
        for b in basis:
            col = []
            for i in range(n):
                col.extend(add(scale(int(i == vertex), b),
                               scale(-int((i+1) % n == vertex), rotation(u, b))))
            gauge.append(col)
    normal = [scale(1/sqrt(n), exp_derivative(u, b))*n for b in basis]
    jac = abs(determinant(gauge+normal))
    gram = determinant([[dot(a, b) for b in gauge] for a in gauge])
    require(abs(gram/n**3-1) < 2e-13, "rooted cycle gauge Gram")
    require(abs(jac/n**1.5-sinc(n*t)**2) < 2e-13, "rooted cycle Jacobian")
    return jac


def radial_step(beta, theta, n, subdivisions):
    """Midpoint radial quadrature with a finite sine expansion."""
    root_beta = sqrt(beta)
    cap = 12/root_beta
    dx = cap/subdivisions
    coeff = [0.]*(int(9*root_beta)+1)
    for k in range(subdivisions):
        x = dx*(k+.5)
        w = (2/pi)*dx*sin(x)*exp(-2*beta*sin(x/2)**2)
        for j in range(1, len(coeff)):
            coeff[j] += w*sin(j*x)
    z = coeff[1]
    value = fsum(j*(coeff[j]/(j*z))**n*sin(j*theta)/sin(theta)
                 for j in range(1, len(coeff)))
    return z, value


def electric_cycle():
    n = 4
    jg = 1/(2*pi**2)
    for t in (0, .004, -.05, .1, -.23):
        cycle_jacobian(n, t)
    readings = []
    for beta in (256, 1024, 4096, 16384):
        tau = beta**(-.5)
        radius = sqrt(tau)
        edge_y = radius/(2*sqrt(n))
        delta = tau*sqrt(log(beta))
        edge_yp = hypot(edge_y, delta/sqrt(n))
        q0 = qexp((n*edge_y, 0, 0))
        q1 = qexp((n*edge_y, sqrt(n)*delta, 0))
        theta = acos(dot(q0, q1))
        z, value = radial_step(beta, theta, n, 384)
        z2, value2 = radial_step(beta, theta, n, 768)
        require(abs(z/z2-1) < 1e-12 and abs(value/value2-1) < 3e-11,
                "cycle quadrature stability")
        norm = z/(jg*(2*pi/beta)**1.5)
        require(abs(beta*(norm-1)+3/8) < .001, "Haar normalization")
        jac = sqrt(cycle_jacobian(n, edge_y)*cycle_jacobian(n, edge_yp))
        k = jg*jac*value
        h = (beta/(2*pi))**1.5*exp(-beta*delta**2/2)
        readings.append((k/h-1)/radius**2)
    require(all(0 < x < y for x, y in zip(readings, readings[1:])),
            "cycle intermediate tail gain")
    print("SU(2) four-edge cycle (k/h-1)/R_*^2",
          [round(v, 8) for v in readings])


def two_widths():
    sign_change = False
    for r, b in product((3, 387, 2048), (1e-5, 1e-7)):
        a = 3*r*b
        for t2 in (0., 1., r, 2*r, 6*r, 1/b):
            # Ratios to h_tau in position space. t2 = |delta|^2/tau^2.
            lower = log1p(-a)-r*log1p(-b)+t2*(1-(1-b)**-2)/2
            upper = log1p(a)-r*log1p(b)+t2*(1-(1+b)**-2)/2
            require(lower <= 0 <= upper, "normalized pointwise bracket")
            # Ratios to h_hat in Fourier space. t2 = |p|^2*tau^2.
            multiplier = ((1+a)*exp(-t2*(2*b+b*b)/2)
                          -(1-a)*exp(t2*(2*b-b*b)/2))
            require(multiplier <= 2*a+5e-15, "relative form order")
            sign_change |= multiplier < 0
    require(sign_change, "positive kernel need not have positive Fourier transform")
    delta = Fraction(1, 100)
    exponent = 4*delta-Fraction(1, 2)
    require(exponent + Fraction(1, 3) + delta == Fraction(-7, 60),
            "a/kappa exponent")
    require(3*delta-Fraction(1, 24) == Fraction(-7, 600),
            "single Gaussian width exponent")
    print("two orders checked, Fourier sign change", sign_change,
          "a/kappa exponent", exponent+Fraction(1, 3)+delta)


def alternating_pair():
    # f(y)=exp(-|y-c|^2/(2a^2)), h_s(y'-y). The normalized pair
    # (midpoint, difference) has independent covariances a^2/2, rho.
    # B(y)delta = y_1 delta_2 - y_2 delta_1.
    for a, s, center2 in product((1, 3, 9), (1, 2, 5), (0, 7)):
        rho = Fraction(2*a*a*s*s, 2*a*a+s*s)
        lhs = rho*(center2+a*a)
        rhs = s*s*(center2+a*a-rho/2)
        require(rhs-lhs == (s*s-rho)*center2 >= 0,
                "Fourier matrix order, alternating example")
    # The lost factor in an estimate that replaces B(y)delta
    # by |B(y)| |delta| can grow with the transverse dimension.
    r = 387
    rho = Fraction(2, 3)
    loss = (r*rho+(r+2)*rho*rho/2)/rho
    require(loss > r, "trace loss in scalar comparison")
    print("alternating Gaussian pair, crude scalar loss", loss)


if __name__ == "__main__":
    root_torus()
    midpoint()
    electric_cycle()
    two_widths()
    alternating_pair()
