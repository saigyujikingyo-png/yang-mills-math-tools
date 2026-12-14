"""Exact offline checks for the slope audit.  Python >= 3.9.  No file I/O."""
from fractions import Fraction as F
from itertools import permutations, product
from math import factorial, isqrt, prod

if not __debug__:
    raise SystemExit("Run with assertions enabled")


def dilations():
    """The slow Haar dimensions and the beta factor both count every time step."""
    trials = 0
    for D, S, T in ((3, 1, 7), (3, 8, 3), (8, 12, 5), (14, 27, 6)):
        slow, z, A = 3*D, 2*D*(S-1), D*(S-1)
        total = (slow + z + A)*T
        assert total == 3*D*S*T
        for q in (F(4, 5), F(11, 10), F(1)):
            # B/B0=q^6.  Square the measure equality to avoid half exponents.
            ratio, c = q**6, q**-3
            assert c**(2*total)*ratio**total == 1
            assert c**(2*(z+A)*T)*ratio**total == ratio**(slow*T)
            assert ratio*c**2 == 1 and ratio*c**4 == 1/ratio
            n, beta0 = 2, F(64)
            ds = F(1, 4*n)*q**-2
            dw = c*q**2
            assert beta0*ratio*S*ds**3 == F(S, n**3)
            assert dw == 1/q
            assert dw**2/(q**-2) == 1       # slow kinetic
            assert dw**4*(q**-2) == 1/ratio  # slow potential
            # w'=q w, delta'=q^2 delta, a=q^6
            assert q**(2*slow*T)/(q**2)**(slow*T) == 1
            assert q**4*q**2 == ratio
            trials += 1
    print("D7, both slow changes of variables and missing slow determinant", trials)


# SU(2) is represented by unit quaternions.  These are exact integer Taylor
# coefficients of the vector part of products of group exponentials.
ZERO = (0, 0, 0)


def add(a, b):
    return a[0]+b[0], a[1]+b[1], a[2]+b[2]


def times(k, a):
    return k*a[0], k*a[1], k*a[2]


def cross(a, b):
    u, v, w = a
    x, y, z = b
    return v*z-w*y, w*x-u*z, u*y-v*x


def dot(a, b):
    return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]


def torus_cubic(slow, fast):
    """One transported mixed row and one direct face, with a colour seam."""
    sites = tuple(product(range(2), repeat=4))
    # A time shift by two rotates the colour axes cyclically. Spatial z_i
    # is independent of x_i, so the spatial divergence vanishes identically.
    def edge(site, i):
        x, y, z, j = site
        turn, t = divmod(j, 2)
        v = (x, y, z)
        if i < 3:
            constant = (2+i+t, 1-i+2*t, -2+i*t)
            variable = add(times(1-2*(v[(i+1)%3] % 2), (i+2, t-2, 1+t)),
                           times(1-2*(v[(i+2)%3] % 2), (1-i, 3+i*t, 4)))
        else:
            constant = ZERO
            variable = add(times(1-2*(x % 2), (3, 1+t, 1)),
                           times(1-2*(y % 2), (1+t, -2, 3)))
            # Supply a third Fourier mode to let three fast factors sum to zero
            # momentum. The individual temporal coordinate still has mean zero.
            variable = add(variable, times(1-2*((x+y) % 2), (2, 5-t, 1)))
        a = add(times(slow, constant), times(fast, variable))
        turn %= 3
        return a[turn:]+a[:turn]

    steps = {}
    def step(site, d):
        key = site, d
        if key in steps:
            return steps[key]
        i = abs(d)-1
        endpoint = list(site)
        endpoint[i] += 1 if d > 0 else -1
        endpoint = tuple(endpoint)
        a = edge(site, i) if d > 0 else times(-1, edge(endpoint, i))
        steps[key] = endpoint, a
        return endpoint, a

    def slot(site, path, i, j):
        # The walk transports the skew part of the face by Ad.
        base = ZERO
        for d in path:
            site, a = step(site, d)
            base = add(base, a)
        linear = quadratic = ZERO
        for d in (i, j, -i, -j):
            site, a = step(site, d)
            quadratic = add(quadratic, cross(linear, a))
            linear = add(linear, a)
        return linear, add(quadratic, times(2, cross(base, linear)))

    out = {}
    for axes in permutations((1, 2, 3, 4)):
        for signs in product((-1, 1), repeat=4):
            channel = tuple(a*s for a, s in zip(axes, signs))
            i, j, l, t = channel
            cubic = 0
            for site in sites:
                a, b = slot(site, (), i, t)
                c, d = slot(site, (j,), l, j)
                e, f = slot(site, (t, -i), i, l)
                linear = add(a, add(times(2, c), times(-3, e)))
                quadratic = add(b, add(times(2, d), times(-3, f)))
                # q(P)^2 and the squared linear row both have cubic 2<L,Q>.
                cubic += 2*(dot(a, b) + dot(linear, quadratic))
            out[channel] = cubic
    return out


def cubic_test():
    x, v = torus_cubic(1, 0), torus_cubic(0, 1)
    plus, minus = torus_cubic(1, 1), torus_cubic(1, -1)
    assert len(x) == 384
    for s in x:
        reflected = tuple(-i if abs(i) <= 3 else i for i in s)
        assert x[s] == -x[reflected]  # killed by the channel sum
        assert plus[s]-minus[s] == 2*v[s]  # no x^2 V even before the sum
    nonzero = sum(a != 0 for a in x.values())
    assert nonzero > 0 and sum(x.values()) == 0
    assert any(plus[s]+minus[s] != 2*x[s] for s in x)
    assert any(v.values())
    # -1/3, -1/2 for the coordinates, 4/3 for B ST.
    degrees = [F(4, 3)-F(3-i, 3)-F(i, 2) for i in range(4)]
    assert degrees == [F(1, 3), F(1, 6), 0, F(-1, 6)]
    print("SU(2) signed channels", len(x), "nonzero unsigned x^3 witnesses", nonzero)


def interpolation():
    weights = [
        [1, 0, 0, 0],
        [F(-11, 6), 3, F(-3, 2), F(1, 3)],
        [2, -5, 4, -1],
        [-1, 3, -3, 1],
    ]
    for j, row in enumerate(weights):
        for power in range(4):
            val = sum(a*x**power for x, a in enumerate(row))
            assert val == (factorial(j) if power == j else 0)
    kappa = []
    for d in (1, 2, 3):
        eta = F(1, 10)-F(d, 32)
        assert eta == (F(11, 160), F(3, 80), F(1, 160))[d-1]
        assert F(1, 6)-F(d, 24) == F(4-d, 24) > eta
        # Raw score centering and the response disk in D9.
        R = 1-F(1, 3)/2
        assert R == F(5, 6) < 1-F(1, 32)
        price = F(11, 10)-F(1, 3) + R*d
        assert price + F(1, 3) > d+F(1, 3)+eta
        assert min(20-5*d, 5-F(d, 3)) > d+F(1, 3)+eta
        assert 5-d-F(d+1, 3) > eta
        kappa.append((-1)**(d+1)*prod(F(1, 3)+i for i in range(d)))
    assert kappa == [F(1, 3), -F(4, 9), F(28, 27)]
    assert 1-F(1, 8)*F(1, 2) == F(15, 16)
    for J in (1, 8, 27, 105):
        assert F(15, 16)*sum(F(1, 16)**i for i in range(J)) == 1-F(1, 16)**J
    print("D2, D8-D9, finite differences and geometric recurrence", *kappa)


def mulpoly(a, b):
    out = [F(0)]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i+j] += x*y
    return out


def newton(moments):
    # Coefficients of exp(-sum T_j w^j / j), moments indexed from one.
    out = [F(1)]
    for n in range(1, len(moments)+1):
        out.append(-sum(out[n-j]*moments[j-1] for j in range(1, n+1))/n)
    return out


def roots():
    # True infinite tail c, cq, cq^2, ... .  No numerical quadrature.
    count = 0
    for raw in ([7], [15, 15, 14], [19, 18, 18, 18, 17], [26]*8):
        for q in (F(1, 3), F(3, 4)):
            c = 1/(sum(raw) + 1/(1-q))
            front = [x*c for x in raw]
            nu = len(front)
            assert min(front) > c and sum(front)+c/(1-q) == 1
            trunc = 14
            small = [sum(x**j for x in front) for j in range(1, trunc+1)]
            moments = [y+c**j/(1-q**j) for j, y in enumerate(small, start=1)]
            # D_tail(w)=(1-cw)D_tail(qw) determines its coefficients.
            tail = [F(1)]
            for n in range(1, trunc+1):
                tail.append(-c*q**(n-1)*tail[-1]/(1-q**n))
            head = [F(1)]
            for x in front:
                head = mulpoly(head, [1, -x])
            coefficients = newton(moments)
            assert mulpoly(head, tail)[:trunc+1] == coefficients
            assert all(abs(t)*factorial(n) <= 1 for n, t in enumerate(coefficients))
            # Formal power series division D'/D at zero.
            residues = []
            for j in range(trunc):
                residues.append((j+1)*coefficients[j+1] -
                                sum(coefficients[j-r]*residues[r] for r in range(j)))
            assert residues == [-m for m in moments]
            assert newton(small[:nu]) == head
            assert (-1)**nu * head[-1] == prod(front)
            for j in range(1, nu+1):
                enclosed = sum(x**j for x in front)  # multiplicities included
                assert moments[j-1]+residues[j-1]+enclosed == small[j-1]
                count += 1
    print("D10-D13, infinite geometric tail and origin residues", count)


def barriers():
    count = 0
    for m in range(1, 12):
        for n in range(1, 9):
            t = F(m, n)
            u, v = (1-t*t)/(1+t*t), 2*t/(1+t*t)
            assert u*u+v*v == 1 and v > 0
            for rad in (F(0), F(1, 4), F(2, 3), F(1)):
                x, y = rad*u, rad*v
                h = x*x-y*y+2*y
                if rad == 1:
                    assert h >= 1
                if rad <= F(1, 4):
                    assert 0 <= h <= F(9, 16)
                # Direct rational imaginary part of 2 z / (1-z^2).
                a, b = 1-x*x+y*y, -2*x*y
                imag = (2*y*a-2*x*b)/(a*a+b*b)
                assert imag == 2*y*(1+rad*rad)/(a*a+b*b) >= 0
                if rad == 1:
                    assert imag == 1/y >= 1
                # Roots of X^2-(z^2+delta^2) obey the half-disc bound
                # with epsilon=1+delta. Square to stay in the rationals.
                for delta in (F(1, 2), F(1, 256), F(1, 2**128)):
                    re, im = x*x-y*y+delta*delta, 2*x*y
                    upper = re+2*((1+delta)*imag)**2
                    assert upper >= 0 and upper**2 >= re**2+im**2
                    count += 1
    print("D11, rational half-disc barrier and algebraic roots", count)


def second_derivative_obstruction():
    for q in (9, 10, 11, 13, 15):
        H, k0 = 2**(3*q), 2**q
        alpha, delta = F(1, 2**(q*q)), F(1, 2**(2**q))
        assert k0**3 == H
        assert 3*alpha < F(1, 4)
        assert q*q+2**q < isqrt(H)  # 2 alpha delta > exp(-sqrt(H)).
        assert 2*alpha*delta > F(1, 2**isqrt(H))
        curvature = 2*alpha/(delta*(1-4*alpha*alpha*delta*delta))
        assert curvature/k0 > H**q
    print("avoided crossings, second derivative after division by k0 exceeds H^q", q)


def response():
    # Monomial L(z)=z^m, time held fixed under the s derivative.
    for m in range(1, 10):
        powers = [F(1)]
        for d in range(1, 4):
            powers.append(powers[-1]*(-F(m, 3)-(d-1))/d)
            operator = prod(-F(m, 3)-i for i in range(d))
            assert operator == factorial(d)*powers[d]
            assert F(4*d, 3)-F(4*d+1, 3) == -F(1, 3)
        assert 3*powers[1] == -m
    assert F(8, 9)**9 < F(3, 4)**2  # q_* at the least dimension (3)
    E1, E15, E2 = F(1), F(2, 3), F(1, 2)
    assert E1-2*E15+E2 == F(1, 6)
    for q in (F(1, 9), F(1, 2), F(3, 4)):
        assert 2*q*(E1-E15)-(E1-E2) == (4*q-3)/6
    print("D14, fixed ratio sign, real-time interpolation and hot signs")


if __name__ == "__main__":
    dilations()
    cubic_test()
    interpolation()
    roots()
    barriers()
    second_derivative_obstruction()
    response()
    print("PASS")
