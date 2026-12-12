"""Finite checks for the Wilson calculations in bulk-soft59.

Run with python3 -B check.py.  Only the standard library is required.
These tests do not replace the estimates uniform in scale.
"""
from cmath import exp as cexp
from fractions import Fraction as Fr
from itertools import combinations, product
from math import cos, exp, fsum, pi, prod, sin, sqrt
from random import Random

rng = Random(5901212)


def check_heat_and_soft_score():
    # S^3 with probability Haar and heat generator Delta/2.
    maximum = 0.0
    for t in (0.04, 0.17, 0.4, 0.9, 1.5):
        for fraction in (0.02, 0.18, 0.68, 1.0, 1.6):
            x = fraction*sqrt(t)
            spectral = fsum(l*exp(-(l*l-1)*t/2)*sin(l*x)/sin(x)
                            for l in range(1, 180))
            periodic = (sqrt(2*pi)*exp(t/2)/(2*t**1.5*sin(x))
                        * fsum((x+2*pi*h)*exp(-(x+2*pi*h)**2/(2*t))
                               for h in range(-8, 9)))
            maximum = max(maximum, abs(periodic/spectral-1))

    # A one-circle posterior with a nonconstant prior.  The observable
    # has no explicit dependence on the moving angle: y appears in k only.
    for beta in (0.6, 4.0, 11.0):
        for y in (0.7, 1.3, 3.1):
            n, alpha = 240, 3.4
            rows = []
            for hidden in (-1, 1):
                for j in range(n):
                    x = 2*pi*j/n
                    u = x+0.46*hidden
                    weight = exp(beta*cos(u)+alpha*cos(x-y))
                    rows.append((weight, hidden, alpha*sin(x-y), -beta*sin(u)))

            def covariance(index):
                norm = fsum(row[0] for row in rows)
                mean = fsum(row[0]*row[1] for row in rows)/norm
                return fsum(row[0]*(row[1]-mean)*row[index] for row in rows)/norm

            maximum = max(maximum, abs(covariance(2)-covariance(3)))
    assert maximum < 1.e-11
    return maximum


def check_hidden_bit():
    # SU(2) K=3 independent four-cycles conditional on one common sign.
    # The time derivative of the true posterior norm squared equals
    # minus the sum of all 12 edge gradient energies.
    n, k = 23, 3
    nodes = [(2*cos(pi*j/n), 2*sin(pi*j/n)**2/n) for j in range(1, n)]
    maximum = 0.0
    for t in (0.04, 0.14, 0.26):
        d = 0.30*exp(-6*t)
        integral, derivative, gradient = [], [], []
        for row in product(nodes, repeat=k):
            chars = [v for v, _ in row]
            haar = prod(w for _, w in row)
            sectors = [prod(1+s*d*x for x in chars) for s in (1, -1)]
            slopes = [a*sum(-6*s*d*x/(1+s*d*x) for x in chars)
                      for a, s in zip(sectors, (1, -1))]
            density = sum(sectors)/2
            numerator = (sectors[0]-sectors[1])/2
            mean = numerator/density
            norm_slope = (mean*(slopes[0]-slopes[1])-mean**2*sum(slopes)/2)
            squared = (4*(1-mean**2)**2*d*d
                       * sum((4-x*x)/(1-(d*x)**2)**2 for x in chars))
            integral.append(haar*density)
            derivative.append(haar*norm_slope)
            gradient.append(haar*density*squared)
        maximum = max(maximum, abs(fsum(integral)-1), abs(fsum(derivative)+fsum(gradient)))
        assert fsum(gradient) > 0
    assert maximum < 1.e-11
    return maximum


def check_fourier_hodge():
    # An n-periodic comparison, including the zero-mode correction.
    n, maximum = 6, 0.0
    faces = list(combinations(range(4), 2))
    diagonals = [0.0]*len(faces)
    for k in product(range(n), repeat=4):
        if not any(k):
            continue
        a = [cexp(2j*pi*x/n)-1 for x in k]
        lap = sum(abs(v)**2 for v in a)
        v = [complex(rng.random(), rng.random()) for _ in a]
        phi = sum(b.conjugate()*c for b, c in zip(a, v))/lap
        residual = [c-b*phi for b, c in zip(a, v)]
        transverse = [0j]*4
        for index, (i, j) in enumerate(faces):
            curl = a[i]*v[j]-a[j]*v[i]
            transverse[i] -= a[j].conjugate()*curl/lap
            transverse[j] += a[i].conjugate()*curl/lap
            diagonals[index] += (abs(a[i])**2+abs(a[j])**2)/lap
        maximum = max(maximum, max(abs(x-y) for x, y in zip(transverse, residual)))
    for v in diagonals:
        maximum = max(maximum, abs(v/n**4-(1-1/n**4)/2))
    assert maximum < 1.e-12
    return maximum


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def multiply(a, b):
    r, x, y, z = a
    s, i, j, k = b
    return (r*s-x*i-y*j-z*k, r*i+s*x+y*k-z*j,
            r*j+s*y+z*i-x*k, r*k+s*z+x*j-y*i)


def inverse(q):
    return (q[0], -q[1], -q[2], -q[3])


def path(items):
    out = (1.0, 0.0, 0.0, 0.0)
    for q in items:
        out = multiply(out, q)
    return out


def rotate(q, v):
    return path([q, (0.0,)+v, inverse(q)])[1:]


def exponential(time, v):
    length = sqrt(dot(v, v))
    if length == 0:
        return (1.0, 0.0, 0.0, 0.0)
    return (cos(time*length),)+tuple(sin(time*length)*x/length for x in v)


def random_vector():
    return tuple(rng.uniform(-1, 1) for _ in range(3))


def step(x, axis):
    return tuple(u+(j == axis) for j, u in enumerate(x))


def tree(root, target):
    point = root
    for axis in range(4):
        for _ in range(target[axis]-root[axis]):
            yield point, axis
            point = step(point, axis)
    assert point == target


def check_nested_frames():
    # Independent raw edge data.  Local and global trees overlap.
    large, small, f = (0,)*4, (1,)*4, (2,)*4
    i, j = 0, 1
    edges = [(f, i), (step(f, i), j), (step(f, j), i), (f, j)]
    all_edges = [(x, axis) for x in product(range(4), repeat=4)
                 for axis in range(4) if x[axis] < 3]
    raw = {e: random_vector() for e in all_edges}
    scalar = {e: rng.uniform(-1, 1) for e in all_edges}
    h = [rng.uniform(-1, 1) for _ in edges]
    signs = [1, 1, -1, -1]
    t, a = (0., 1., 0.), (0., 0., 1.)

    def axial(q, root, v):
        return path(q[e] for e in tree(root, v))

    def change(q, e):
        v, axis = e
        return path([axial(q, large, v), q[e], inverse(axial(q, large, step(v, axis)))])

    def coefficient(q):
        prefix = []
        result = 0.0
        for edge, s, weight in zip(edges, signs, h):
            x = change(q, edge)
            if s == -1:
                prefix.append(inverse(x))
            result += s*weight*(dot(t, a)-dot(rotate(path(prefix), t), a))
            if s == 1:
                prefix.append(x)
        return result

    def force_identity(q):
        # Check the exact B row by computing the raw variation of one face.
        links = [change(q, edge) for edge in edges]
        p = path(x if s == 1 else inverse(x) for x, s in zip(links, signs))
        fvec = p[1:]
        prefix = []
        correction = 0.0
        for x, s, weight in zip(links, signs, h):
            if s == -1:
                prefix.append(inverse(x))
            correction += s*weight*(dot(t, fvec)-dot(rotate(path(prefix), t), fvec))
            if s == 1:
                prefix.append(x)

        def action(time):
            perturbed = [multiply(exponential(time*weight, t), x)
                         for weight, x in zip(h, links)]
            return 1-path(x if s == 1 else inverse(x)
                          for x, s in zip(perturbed, signs))[0]

        dt = 2.e-5
        derivative = (action(dt)-action(-dt))/(2*dt)
        return abs(derivative+correction-dot(signs, h)*dot(t, fvec))

    maximum, values = 0.0, []
    for eps in (0.0, 0.0001, 0.0002, 0.03, 0.4):
        q = {e: exponential(eps, raw[e]) for e in all_edges}
        maximum = max(maximum, force_identity(q))
        velocities = {}
        for e in all_edges:
            v, axis = e
            if min(v) < 1:
                continue
            left = axial(q, large, v)
            local = axial(q, small, v)
            frame = path([inverse(local), axial(q, small, f), inverse(axial(q, large, f))])
            v1 = rotate(multiply(left, frame), a)
            bar_v = path(change(q, edge) for edge in tree(small, v))
            bar_f = path(change(q, edge) for edge in tree(small, f))
            v2 = rotate(multiply(inverse(bar_v), bar_f), a)
            maximum = max(maximum, max(abs(x-y) for x, y in zip(v1, v2)))
            velocities[e] = tuple(scalar[e]*x for x in rotate(frame, a))

        def variation(time):
            return {e: multiply(exponential(time, velocities[e]), x) if e in velocities
                    else x for e, x in q.items()}

        dt = 1.e-5
        values.append((coefficient(variation(dt))-coefficient(variation(-dt)))/(2*dt))
    assert maximum < 2.e-9
    assert abs(values[0]) < 2.e-9
    assert abs(values[1]) > 1.e-6 and abs(values[2]/values[1]-2) < 0.01
    return maximum, values[0], values[2]/values[1]


def check_conditional_ibp():
    # Haar S^3 split into radius angle and an independent uniform imaginary
    # direction.  The imaginary coordinate on S^2 has moments 1/3 and 1/5.
    errors = []
    for beta in (0.2, 1.2, 7.7):
        for h in (0.6, 1.3):
            # Y = h times the first left generator, S=1-x0, F=x1+x0/3.
            n = 180
            for which in (2, 3):
                terms = []
                for i in range(1, n):
                    angle = pi*i/n
                    x, a = cos(angle), sin(angle)**2/3
                    rho = 2*sin(angle)**2/n*exp(-beta*(1-x))
                    if which == 2:
                        lhs = beta*(a+x*x/9)
                        rhs = (2*h-h*h)*x+beta*((1-h)**2*a+x*x/9)
                    else:
                        lhs = beta*(x*a+x**3/27)
                        rhs = beta*((1-2*h/3)*x*a+x**3/27)+2*h*(x*x-a)/3
                    terms.append(rho*(lhs-rhs))
                errors.append(abs(fsum(terms)))
    assert max(errors) < 1.e-12
    return max(errors)


def check_powers():
    # Certify the algebraic exponents of beta at each dyadic bootstrap step.
    base, half = Fr(1, 4), Fr(1, 2)
    gamma = base
    for iteration in range(14):
        alpha = (1+2*gamma)/5
        w, sigma, theta = (alpha-1)/2, alpha-half, (3*alpha-1)/2
        assert gamma < alpha < Fr(1, 3)
        assert 2*alpha+w == gamma
        assert 3*alpha <= 2*gamma+half
        assert w+sigma <= -half and theta < 0
        assert 2*w <= -2*alpha and sigma+alpha-half <= -alpha
        assert max(alpha-1, w-half, -Fr(3, 4)) <= -2*alpha
        assert alpha+w-gamma <= -alpha
        assert 2*(alpha-gamma)-half <= -alpha
        depth = -(alpha//(2*theta))
        assert depth*theta+alpha/2 <= 0
        gamma = alpha
    assert Fr(4, 3)-4*gamma < Fr(1, 100000)
    return float(gamma)


if __name__ == "__main__":
    print("S^3 heat and shifted posterior residual", check_heat_and_soft_score())
    print("Common sign, true posterior energy identity", check_hidden_bit())
    print("Periodic Hodge and diagonal residual", check_fourier_hodge())
    print("Two frames, flat variation, small-scale ratio", check_nested_frames())
    print("Conditional square and cubic residual", check_conditional_ibp())
    print("Fourteen scale steps, limiting test exponent", check_powers())
