"""Deterministic finite checks for the conditional gauge-volume estimates.

Uses only Python's standard library.  No files are read or written.
"""
from fractions import Fraction
from itertools import product
from math import cos, fsum, log1p, pi, prod, sin, sqrt, tan
from random import Random


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def close(left, right, label, tolerance=1.0e-10):
    error = abs(left - right)
    if error > tolerance * max(1.0, abs(left), abs(right)):
        raise ArithmeticError((label, left, right, error))


def plus(a, b):
    return tuple(x + y for x, y in zip(a, b))


def minus(a, b):
    return tuple(x - y for x, y in zip(a, b))


def scale(c, a):
    return tuple(c * x for x in a)


def dot(a, b):
    return fsum(x * y for x, y in zip(a, b))


def cross(a, b):
    x, y, z = a
    r, s, t = b
    return (y * t - z * s, z * r - x * t, x * s - y * r)


def rotate(a, z):
    r = sqrt(dot(a, a))
    if r == 0.0:
        return z
    az = cross(a, z)
    return plus(z, plus(scale(sin(r) / r, az),
                        scale((1.0 - cos(r)) / r**2, cross(a, az))))


def inverse_even_part(a, z):
    r = sqrt(dot(a, a))
    if r == 0.0:
        return scale(0.0, z)
    normal = minus(z, scale(dot(z, a) / r**2, a))
    return scale(0.5 * r / tan(0.5 * r) - 1.0, normal)


def inverse_j(a, z):
    return plus(minus(z, scale(0.5, cross(a, z))), inverse_even_part(a, z))


def random_vector(rng):
    return tuple(rng.uniform(-1.0, 1.0) for _ in range(3))


def local_rotation_check():
    # Real su(2) coordinates scaled so that ad(a)z = a cross z.
    rng = Random(3237001)
    worst = 0.0
    for _ in range(120):
        y, b, u, v = (random_vector(rng) for _ in range(4))
        v_b = rotate(b, v)
        base = minus(u, v_b)
        direct = minus(inverse_j(y, minus(u, rotate(y, v_b))), base)
        formula = plus(scale(-0.5, cross(y, plus(u, v_b))),
                       inverse_even_part(y, base))
        worst = max(worst, *map(abs, minus(direct, formula)))
    require(worst < 1.e-13, "inverse-J formula")
    print("local SU(2) inverse-J error", format(worst, ".3g"))


def field_dot(a, b):
    return fsum(dot(x, y) for x, y in zip(a, b))


def twist(values, table):
    return [(s * values[i][0], s * values[i][1], values[i][2])
            for i, s in table]


def twisted_operator_check():
    # Ad(diag(i,-i)) acts by (-1,-1,+1) at the first seam.
    m = 8
    sites = list(product(range(m), repeat=4))
    indices = {p: i for i, p in enumerate(sites)}

    def table(j, step):
        pairs = []
        for p in sites:
            q = list(p)
            q[j] += step
            s = -1 if j == 0 and q[j] not in range(m) else 1
            q[j] %= m
            pairs.append((indices[tuple(q)], s))
        return pairs

    forward = [table(j, 1) for j in range(2)]
    backward = [table(j, -1) for j in range(2)]
    zero = [(0.0, 0.0, 0.0)] * len(sites)

    def adjoint_difference(values, j):
        return list(map(minus, values, twist(values, backward[j])))

    def divergence(edges):
        return list(map(plus, adjoint_difference(edges[0], 0),
                        adjoint_difference(edges[1], 1)))

    def operator(edges, phi):
        out = []
        for j in range(2):
            total = map(plus, phi, twist(phi, forward[j]))
            out.append(list(map(cross, edges[j], total)))
        return divergence(out)

    potential = []
    low_a, low_b = [], []
    for t, u, v, w in sites:
        a, b = pi * t / m, 2.0 * pi * u / m
        potential.append(scale((-1)**(v+w) * cos(b),
                               (cos(a), sin(3*a), sin(2*a))))
        low_a.append((sin(a), cos(a+b), sin(b)))
        low_b.append((cos(a-b), sin(a), cos(2*a)))
    high = (adjoint_difference(potential, 1),
            list(map(minus, twist(potential, backward[0]), potential)))
    transverse = divergence(high)
    require(field_dot(transverse, transverse) < 1.e-22, "twisted curl")
    rng = Random(3237002)
    test = [random_vector(rng) for _ in sites]
    witness = [random_vector(rng) for _ in sites]
    op_test = operator(high, test)
    op_witness = operator(high, witness)
    err = abs(field_dot(witness, op_test) - field_dot(op_witness, test))
    require(err < 1.e-10, "twisted self-adjointness")

    # Without transversality the exact skew part is 2 ad(div y).
    bad = (potential, zero)
    defect = (field_dot(witness, operator(bad, test))
              - field_dot(operator(bad, witness), test))
    predicted = 2.0 * field_dot(witness, map(cross, divergence(bad), test))
    close(defect, predicted, "skew defect")
    require(abs(defect) > 1.e-3, "nontransverse test degenerate")

    kappa_max_low = 2.0 * sqrt(sin(pi/(2*m))**2 + sin(pi/m)**2)
    kappa_min_high = sqrt(8.0)
    require(kappa_max_low < 0.9 and kappa_min_high > 2.7,
            "phase separation")
    low_image = operator(high, low_a)
    require(field_dot(low_image, low_image) > 1.0, "zero coupling")
    low_block = abs(field_dot(low_b, low_image))
    require(low_block < 1.e-10, "low-low block")
    print("twisted curl skew error / low-low / unrestricted skew",
          *(format(x, ".6g") for x in (err, low_block, defect)))


def schatten_check():
    m = 4
    points = list(product(range(m), repeat=4))
    n = len(points)
    k2 = {q: 4.0 * fsum(sin(pi*j/m)**2 for j in q) for q in points}
    green_hat = {q: 1.0/t if t else 0.0 for q, t in k2.items()}
    green, transformed = {}, {}
    rng = Random(3237003)
    weight = {x: rng.uniform(-1.0, 1.0)**2 for x in points}
    for p in points:
        phases = [2.0*pi*dot(x, p)/m for x in points]
        green[p] = fsum(green_hat[x] * cos(angle)
                        for x, angle in zip(points, phases)) / n
        transformed[p] = sum(weight[x] * complex(cos(angle), sin(angle))
                             for x, angle in zip(points, phases)) / n

    def displace(x, p):
        return tuple((u + v) % m for u, v in zip(x, p))

    physical = fsum(
        green[p]**2 * fsum(weight[x]*weight[displace(x, p)] for x in points)
        for p in points)
    covariance = {
        p: fsum(green_hat[x]*green_hat[displace(x, p)] for x in points)
        for p in points}
    frequency = fsum(covariance[p]*abs(transformed[p])**2 for p in points)
    upper = covariance[(0,)*4] * fsum(t*t for t in weight.values()) / n
    close(physical, frequency, "physical vs spectral S4")
    require(0.0 < physical < upper, "S4 bound")
    close(max(covariance.values()), covariance[(0,)*4], "convolution CS")
    print("S4 physical / Fourier / upper",
          *(format(x, ".9g") for x in (physical, frequency, upper)))


def reproduction_check():
    # Constant evaluation for all polynomials of degree at most four.
    def moment(k):
        return 0 if k % 2 else prod(range(1, k, 2))

    coefficients = [Fraction(15, 8), Fraction(-10, 8), Fraction(1, 8)]
    for k in range(5):
        value = sum(c * moment(k + 2*j) for j, c in enumerate(coefficients))
        require(value == int(k == 0), "Gaussian evaluation kernel")
    print("degree <= 4 Gaussian evaluation kernel exact")


def chain_check():
    # A finite polynomial model testing the two choices of speed.
    # Frequencies 1 < 2 < 3 < 5, with low frequency 1 fixed.
    tau = 0.14
    weights = (2.1, 1.6, 0.83, 0.61)
    slopes = (0.7, -0.8, 0.9, 0.5)
    z = (0.72, 0.65, -0.83, 0.89)
    basis = [tuple(float(i == j) for i in range(4)) for j in range(4)]

    def velocity(point, alpha):
        x, a, b, _ = point
        return 0.0, alpha*x*x, x*a, a*b

    def second(d, e, alpha):
        return (0.0, 2.0*alpha*d[0]*e[0],
                d[0]*e[1]+d[1]*e[0], d[1]*e[2]+d[2]*e[1])

    def physical(point):
        return tuple(tau*w*t for w, t in zip(weights, point))

    def argument(point, alpha):
        return physical(plus(point, scale(tau, velocity(point, alpha))))

    def residual(point, alpha):
        u, raw = argument(point, alpha), physical(point)
        return fsum(log1p(s*r)-s*r + 0.5*(s*t)**2
                    for r, t, s in zip(u, raw, slopes))

    def cross_hessian(point, d, e, alpha):
        u = argument(point, alpha)

        def first(direction):
            w = second(direction, point, alpha)
            return physical(plus(direction, scale(tau, w)))

        du, eu = first(d), first(e)
        du2 = physical(scale(tau, second(d, e, alpha)))
        old_d, old_e = physical(d), physical(e)
        total = 0.0
        for i, s in enumerate(slopes):
            v = 1.0 + s*u[i]
            total += s**2 * (old_d[i]*old_e[i] - du[i]*eu[i]/v**2)
            total += s*(1.0/v - 1.0)*du2[i]
        return total

    h = 0.002
    worst = 0.0
    for alpha in (0, 1):
        x, a, b, c = z
        cubic = a*x*x+b*x*a+c*a*b
        error = cubic-dot(z, velocity(z, alpha))
        close(error, (1-alpha)*a*x*x, "omitted low-low input")
        for d, e in product(basis, repeat=2):
            def finite(step):
                return fsum(s*t*residual(plus(z, scale(step, plus(scale(s, d),
                                                                   scale(t, e)))),
                                          alpha)
                            for s, t in product((-1.0, 1.0), repeat=2))/(4*step**2)

            observed = (4*finite(h/2)-finite(h))/3
            expected = cross_hessian(z, d, e, alpha)
            worst = max(worst, abs(observed - expected))
    require(worst < 2.e-10, "conditional Hessian")
    print("conditional full Hessian finite difference", format(worst, ".4g"))


def constant_cubic_check():
    # The matrix-valued odd summands have nonzero entries at a given p.
    m = 7
    axes = ((0.21, 0.33, 0.91), (0.6, -0.3, 0.0),
            (-0.12, 0.25, 0.41), (0.15, 0.12, -0.7))
    test = (0.9, 0.3, -0.21)
    first, second = [], []
    grid = [2*pi*j/m for j in range(-m//2+1, m//2+1)]
    require(len(grid) == m and 0 in grid, "symmetric odd grid")
    for p in product(grid, repeat=4):
        symbol = tuple(4*sin(q/2)**2 for q in p)
        k2 = sum(symbol)
        if not k2:
            continue
        color = tuple(fsum(sin(q)*y[j] for q, y in zip(p, axes))/k2
                      for j in range(3))
        even = tuple(fsum(t*cross(y, cross(y, test))[j]
                          for t, y in zip(symbol, axes))/(12*k2)
                     for j in range(3))
        first.append(cross(color, even)[0])
        second.append(cross(color, cross(color, cross(color, test)))[0])
    for values in (first, second):
        require(max(map(abs, values)) > 1.e-3, "constant cubic cancellation vacuous")
        require(abs(fsum(values)) < 1.e-12, "constant cubic parity")
    print("constant first*second and first^3 sums", fsum(first), fsum(second))


if __name__ == "__main__":
    local_rotation_check()
    twisted_operator_check()
    schatten_check()
    reproduction_check()
    chain_check()
    constant_cubic_check()
