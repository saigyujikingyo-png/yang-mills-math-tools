"""Independent finite checks for T1--T14 and the R/S handoff. No writes."""

from fractions import Fraction as F
from math import gcd, lcm
from itertools import product


def divisors(n):
    return [d for d in range(1, n + 1) if n % d == 0]


def mobius(n):
    if n == 1:
        return 1
    return -sum(mobius(d) for d in divisors(n) if d < n)


def ramanujan(d, m):
    return sum(j * mobius(d // j) for j in divisors(gcd(d, m)))


def check_upstream():
    count = 0
    # R21 after substituting s=q/E. Keep arbitrary rational E above the cone.
    for p, q, h in product(range(1, 8), range(8), range(3)):
        energy = F(p + q + h)
        s = q / energy
        mass_sq = energy**2 - p**2 - q**2
        rhs = (energy - s*q)**2 - p**2 * (1 - s*s)
        assert energy**2 * rhs == mass_sq * (p*p + mass_sq)
        count += 1
    # A(u,2u)=A(2u,u) with a freely chosen common value and b at each end.
    for u, b1, b2 in product(map(F, range(1, 9)), repeat=3):
        d1, d2 = 11 - u**2 * b2, 11 - (2*u)**2 * b1
        assert u**3*b1 - (2*u)**3*b2/32 == u*(d1 - d2)/4
        count += 1
    # S12 and S15. For higher-dimensional integration use the exponential
    # antiderivative P(v)-P'(v)=v^2+v, with the common 4*pi suppressed.
    assert 1 / (F(1, 2)*F(3, 2)) / 8 == F(1, 6)
    for v in map(F, range(20)):
        assert v*v + 3*v + 3 - (2*v + 3) == v*v + v
    for k in range(1, 65):
        ds = divisors(k)
        s = {a: sum(F(1, d**4) for d in divisors(a)) for a in ds}
        mean = F()
        for m in range(k):
            lhs = sum(F(ramanujan(d, m), d**4)*s[k//d] for d in ds)
            rhs = sum(F(1, r**3) for r in divisors(gcd(k, m)))
            assert lhs == rhs
            mean += rhs / k
            count += 1
        assert mean == s[k]
    for q, r in product(range(1, 37), repeat=2):
        period = lcm(q, r)
        density = F(sum(m % r == 0 for m in range(0, period, q)), period//q)
        assert density / r**3 == F(gcd(q, r), r**4)
        count += 1
    return count


def check_swap():
    count = 0
    for b in range(1, 23):
        for a in range(-b, b + 1):
            if gcd(a, b) != 1:
                continue
            r = pow(a, -1, b) if b > 1 else 0
            s = (1 - a*r) // b
            assert b*s + a*r == 1
            for u in (F(-7, 3), F(1, 5), F(11, 6)):
                t, x, y, z = F(2), F(5), F(13), F(17)
                alpha, beta, gamma = F(7, 11), F(a, b), F(-3, 8)
                time = (t, alpha*x + beta*u, beta*y, gamma*z)
                column = (0, u, y, 0)
                space = tuple(b*p - a*q for p, q in zip(time, column))
                heat = tuple(r*p + s*q for p, q in zip(time, column))
                assert space == (b*t, b*alpha*x, 0, b*gamma*z)
                assert heat == (r*t, r*alpha*x + u/b, y/b, r*gamma*z)
                count += 1
    return count


def arc(c, radius, xi):
    return c + radius*(xi*xi - 1)/(1 + xi*xi), 2*radius*xi/(1 + xi*xi)


def check_geodesics():
    count = 0
    args = (F(1, 7), F(3, 4), F(1), F(5, 3), F(7))
    for c, radius, xi, eta in product((F(-3), F(2, 7)), args, args, args):
        u, y = arc(c, radius, xi)
        v, z = arc(c, radius, eta)
        assert (y*y + z*z + (v-u)**2)/(2*y*z) == (xi/eta + eta/xi)/2
        for p, k in product((-3, 0, 2), (-4, 0, 5)):
            q = (k - p*u)/y
            assert q == ((k-p*(c+radius))*xi + (k-p*(c-radius))/xi)/(2*radius)
            count += 1
        # Complex xi=x+i*b. Compute real/imaginary parts by exact division.
        for b in (-eta, F(0), eta):
            x = xi
            a, h = 1+x*x-b*b, 2*x*b
            den = a*a+h*h
            re_y = 2*radius*(x*a + b*h)/den
            im_u = 2*radius*h/den
            for sign in (-1, 1):
                actual = re_y - sign * im_u
                expected = 2*radius*x/(x*x+(b+sign)**2)
                assert actual == expected > 0
                count += 1
    return count


def check_tensor():
    count = 0
    # E^2=|P|^2+M^2 with fixed M gives T=-PP^t/E.
    for px, py, h, t in product(range(-3, 4), range(-3, 4), range(1, 4),
                                (F(0), F(-4), F(2, 3), F(1), F(9, 4))):
        if px == py == 0:
            continue
        energy = F(abs(px)+abs(py)+h)
        norm2 = px*px + py*py
        nx, ny = (1-t*t)/(1+t*t), 2*t/(1+t*t)
        assert nx*nx + ny*ny == 1
        proj = px*nx + py*ny
        for sign in (-1, 1):
            lhs = (-px*proj/energy + sign*px)**2 + (-py*proj/energy + sign*py)**2
            rhs = (energy-sign*proj)**2
            assert lhs == rhs * norm2 / energy**2 <= rhs
            # A finite rank-one change H=I+a*n^t preserves the first
            # column normal to n. Test both signs and all rational samples.
            ax, ay = sign*F(2, 5), F(h, 8)
            scale = 1 + ax*nx + ay*ny
            shear = -ny*ax + nx*ay
            assert scale > 0
            assert shear**2 + (scale-1)**2 == ax*ax + ay*ay
            dot = (ax*px + ay*py)/scale
            x2, y2 = px - nx*dot, py - ny*dot
            assert x2*nx + y2*ny == proj - dot
            assert x2 + nx*(ax*x2 + ay*y2) == px
            assert y2 + ny*(ax*x2 + ay*y2) == py
            count += 1
    # A scalar radial derivative can pass K53 while its shear violates T2.
    energy, power, radial, shear = F(5), F(4), F(-4), F(2)
    assert -energy <= radial <= energy - 2*power
    assert (radial + power)**2 + shear**2 > (energy - power)**2
    return count


def check_ray():
    count = 0
    for a, b in product(range(-9, 10), repeat=2):
        if gcd(a, b) != 1:
            continue
        r = pow(a, -1, abs(b)) if abs(b) > 1 else (a if b == 0 else 0)
        s = (1-a*r)//b if b else 0
        assert a*r + b*s == 1 and a*(-b) + b*a == 0
        for x, y in ((F(3), F(7)), (F(5, 2), F(9, 4))):
            length2 = x*x*b*b + y*y*a*a
            normal2 = (x*y)**2/length2
            dot = -b*r*x*x + a*s*y*y
            assert (x*r)**2 + (y*s)**2 - dot*dot/length2 == normal2
            assert 1/normal2 == (a/x)**2 + (b/y)**2
            count += 1
    return count


def check_growth():
    count = 0
    # T14 and the optimal coefficient of T13. Parametrize the two
    # hyperbolas by t>1, u>1 to avoid floating-point square roots.
    values = (F(8, 7), F(3, 2), F(2), F(4), F(17, 2))
    for p, t, u in product((F(1), F(3, 7), F(9)), values, values):
        root = p*(t + 1/t)/2
        mass = p*(t - 1/t)/2
        assert root**2 == p*p + mass*mass
        A = root**2
        optimal = p + mass*(mass+root)/p
        coeff = (root-mass)/(A*mass)
        assert coeff == 2*(p*optimal-A) / (A*((optimal-p)**2+mass**2))
        assert coeff == (p*p/(A*A))/(mass/root*(1+mass/root))
        # Exact global upper bound for the coefficient after the q limit.
        for v in (F(-2), F(0), p, optimal, 2*optimal):
            gap = A*coeff*((v-p)**2+mass**2)-2*(p*v-A)
            assert gap == A*coeff*(v-optimal)**2 >= 0
            count += 1
        q, energy = root*(u-1/u)/2, root*(u+1/u)/2
        L = energy-q
        assert L*(energy+q) == A
        a, b = (1-t*t)/(1+t*t), 2*t/(1+t*t)
        dq = -a*q - p*b
        de = L+dq
        assert 2*energy*de - 2*q*dq == 2*L*(energy-a*q-p*b) > 0
        assert -a - de/energy == (p*b - (1+a)*L)/energy
        count += 1
    # A positive plateau above p^2 violates the new restriction.
    g1, g2 = (1+F(3, 5))**2, (1+F(4, 5))**2
    assert 1/g2 < 1/g1
    return count


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to retain exact checks")
    for test in (check_upstream, check_swap, check_geodesics, check_tensor,
                 check_ray, check_growth):
        print(test.__name__, test(), "exact cases passed")
