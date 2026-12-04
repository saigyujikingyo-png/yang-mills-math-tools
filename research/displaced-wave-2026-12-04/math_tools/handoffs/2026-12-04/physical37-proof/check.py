"""Recompute the one-sided witnesses. Uses only Python's standard library."""

from fractions import Fraction as Fr
from math import cos, exp, expm1, floor, hypot, log1p, pi, sin, sqrt, tan


def add(*terms):
    out = {}
    for scale, vector in terms:
        for index, value in vector.items():
            out[index] = out.get(index, 0) + scale * value
    return {i: value for i, value in out.items() if value}


def shift(vector, distance):
    return {index + distance: value for index, value in vector.items()}


def reflect(vector):
    return {-index: value for index, value in vector.items()}


def apply(poly, vector, stride=1):
    return add(*((a, shift(vector, i * stride)) for i, a in poly.items()))


def check_polynomials():
    one = {0: Fr(1)}
    first = {0: 1, 1: -1}
    laplace = {-1: Fr(-1, 2), 0: Fr(1), 1: Fr(-1, 2)}
    for k in range(2, 76):
        average = {j: Fr(1, k) for j in range(k)}
        prim = {j: Fr(k - 1 - j, k) for j in range(k - 1)}
        deficit = add((1, one), (-1, average))
        assert apply(first, prim) == deficit
        prim2 = add((-2, shift(apply(prim, prim), 1)))
        assert apply(laplace, prim2) == apply(deficit, deficit)
        assert sum(prim.values()) == Fr(k - 1, 2)
        assert sum(x*x for x in prim.values()) == Fr((k-1)*(2*k-1), 6*k)


def root_triangle(a, b, c):
    """Check sqrt(a) <= sqrt(b) + sqrt(c) using rational arithmetic."""
    return a <= b + c or (a-b-c)**2 <= 4*b*c


def ising_checks():
    # Periodic, zero field, transfer eigenvalues 1 and 1/2. The common
    # positive covariance denominator 2**period+1 cancels from every ratio.
    period = 512
    cov = tuple(2**(period-d) + 2**d for d in range(period))

    def gram(v, w):
        return sum(a*b*cov[(i-j) % period]
                   for i, a in v.items() for j, b in w.items())

    def norm2(source):
        return sum(gram(part, part) for part in source)

    def overlap2(source, row):
        return sum(gram(part, row)**2 for part in source)

    def act(op, source, stride=1):
        return tuple(apply(op, part, stride) for part in source)

    h = 4
    g = {5: 1, 7: -1}
    assert shift(reflect(g), 12) == add((-1, g))
    rg = reflect(g)
    even = add((1, g), (1, rg))
    odd = add((1, g), (-1, rg))
    cost = gram(g, g)
    for k in (4, 9, 25, 36):
        for j in range(1, 2*k):
            assert gram(g, shift(g, h*j)) < 0
        average = {j: Fr(1,k) for j in range(k)}
        prim = {j: Fr(k-1-j,k) for j in range(k-1)}
        sk = sum(t*t for t in prim.values())
        ag, qg = apply(average, g, h), apply(prim, g, h)
        assert gram(ag, ag) <= Fr(cost, k)
        assert gram(qg, qg) <= sk*cost
        direct = add(*((1, shift(qg, i)) for i in range(h)))
        plus = shift(qg, h//2)
        minus = add((-2, shift(apply(prim, qg, h), h)))
        assert min(direct) > 0 and min(plus) > 0 and min(minus) > 0

        # A complex mother has two independent real coefficient lists.
        for source in ((even, add((Fr(1,4), odd))),
                       (odd, add((Fr(1,4), even)))):
            mother = norm2(source)
            vplus = tuple(add((Fr(1,2), part), (Fr(1,2), reflect(part)))
                          for part in source)
            vminus = tuple(add((Fr(1,2), part), (Fr(-1,2), reflect(part)))
                           for part in source)
            delta = act({0:1, -1:-1}, source)
            nplus = act({h//2:1, -h//2:-1}, vplus)
            nminus = act({0:1, h:Fr(-1,2), -h:Fr(-1,2)}, vminus)
            for target in (nplus, nminus):
                assert all(reflect(part) == add((-1, part)) for part in target)
                assert all(gram(part, {0:1}) == 0 for part in target)
            assert norm2(nplus) + norm2(nminus) <= h*h*norm2(delta)
            rows = ((source, delta, direct, Fr(1,k), h*h*sk),
                    (vplus, nplus, plus, Fr(1,k), sk),
                    (vminus, nminus, minus, Fr(9,k), (k-1)**2*sk))
            for wave, target, row, error_sq, factor in rows:
                rho2 = Fr(overlap2(wave,g), mother*cost)
                attained = Fr(overlap2(target,row), mother*gram(row,row))
                assert root_triangle(rho2, error_sq, factor*attained)
                assert attained <= Fr(norm2(target), mother)
                if k == 36 and rho2 > error_sq:
                    assert attained > 0
    return 3*2*4


def early_time():
    # Physical unit u consists of four quarter steps. The positive loss
    # measure includes every atom and its actual coefficient.
    support = ((Fr(1,2), 3), (Fr(3,4), 5), (Fr(7,8), 2))

    def read(t):
        return sum(weight*x**t for x, weight in support)

    t0, unit = 3, 4
    b0 = read(t0) - read(t0+unit)
    b1 = read(t0+unit) - read(t0+2*unit)
    for n in range(1, 22):
        t = t0 + n*unit
        for gap in (1,2,3,4,5,9):
            floor_value = min(Fr(1), Fr(gap,unit))*b0*(b1/b0)**n
            assert read(t)-read(t+gap) >= floor_value > 0


def radial(q, mass, s, physical_offset=None):
    # e**(-m*t)/(t*(1+t)) is the radial Schwinger function in three
    # Euclidean dimensions with exponentially distributed excess mass.
    # Its threshold is continuous. Use the analytic log ratios to keep
    # positive signals accurate at very large physical time.
    radius = 1.25
    angle = 2*pi/q
    t = radius/tan(angle)
    j = floor(s*sqrt(t)/radius)
    S = radius*cos(j*angle)*cos((j+1)*angle)/sin(angle)
    b = S*tan(j*angle)
    assert abs(S*tan((j+1)*angle)-b-radius) < 1e-10
    if physical_offset is None:
        height = S
        t1 = radius*cos((j+1)*angle)/sin(angle)
        gap = radius*sin((j+0.5)*angle)/cos(angle/2)
    else:
        height = t-physical_offset
        t1 = sqrt(height**2+b*b)
        t2 = sqrt(height**2+(b+radius)**2)
        gap = radius*(2*b+radius)/(t1+t2)
    tprobe = 2*height-t
    weight = (exp(-mass*(t1-height))
              *sqrt((t/t1)*(tprobe/t1)*((t+1)/(t1+1))*((tprobe+1)/(t1+1))))
    lost = -expm1(-mass*gap - log1p(gap/t1) - log1p(gap/(1+t1)))
    return t*(weight*lost/radius)**2


def controls():
    for mass in (0, 0.5, 1.5):
        for scale in (0.75, 1.25):
            want = scale**2*mass**2*exp(-scale**2*mass)
            for offset in (None, 0.375, 2.25):
                got = radial(2**22, mass, scale, offset)
                if want:
                    assert abs(got/want-1) < 0.012, (want,got)
                else:
                    assert got < 1e-9, got
    # The same positive offset is used in both physical probes. Retain
    # their off-diagonal Gram and the sign of their response difference.
    q = 2**25
    angle, radius, offset = 2*pi/q, 1.25, 0.375
    t = radius/tan(angle)
    tprobe = t-2*offset
    for mass in (0.4, 1.3):
        for scale in (0.25, 0.65, 1.5):
            centers = []
            responses = []
            for s in (scale, 2*scale):
                j = floor(s*sqrt(t)/radius)
                centers.append(radius*sin(j*angle)*cos((j+1)*angle)/sin(angle))
                responses.append(sqrt(radial(q, mass, s, offset)))
            dx = centers[1]-centers[0]
            distance = dx*dx/(hypot(tprobe, dx)+tprobe)
            cost = -2*expm1(-mass*distance - log1p(distance/tprobe)
                            - log1p(distance/(1+tprobe)))
            attained = (responses[1]-responses[0])**2/cost
            a = mass*scale**2
            predicted = mass*a*(2*exp(-2*a)-exp(-a/2))**2/(-2*expm1(-a/2))
            assert abs(attained-predicted) < 0.005*mass, (attained, predicted)
        a = mass*1e-12
        fraction = a*(2*exp(-2*a)-exp(-a/2))**2/(-2*expm1(-a/2))
        assert abs(fraction-1) < 1e-10
    # The two positive-side boxes give a strict floor > 1/32.
    assert Fr(65,24) > Fr(8,3)
    assert (Fr(22,7)**3) < 8**2
    assert (1-Fr(3,8)) - Fr(3,8) == Fr(1,4)
    k = 4096
    sk = Fr((k-1)*(2*k-1), 6*k)
    assert Fr(1,2)*(Fr(1,32)-Fr(1,64))**2/sk > Fr(3,33554432)


if __name__ == "__main__":
    check_polynomials()
    rows = ising_checks()
    early_time()
    controls()
    print(f"PASS: 74 polynomial orders, {rows} exact periodic witness rows, "
          "126 early-time inequalities, 18 single-probe and 6 two-probe "
          "continuous-threshold radial checks.")
