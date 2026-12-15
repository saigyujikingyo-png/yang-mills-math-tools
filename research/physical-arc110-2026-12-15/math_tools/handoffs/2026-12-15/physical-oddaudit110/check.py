"""Exact finite tests of the modulus-six argument and its endpoint constants."""

from fractions import Fraction as F
from itertools import product, permutations
from math import ceil, floor, prod


def determinant(rows):
    order = len(rows)
    result = 0
    for p in permutations(range(order)):
        inversions = sum(x > y for i, x in enumerate(p) for y in p[i + 1:])
        result += (-1) ** inversions * prod(row[j] for row, j in zip(rows, p))
    return result


def joint_change():
    """Actual time axis changes along the first of the three spatial axes."""
    count = 0
    for p, x, y, z, b, c in product((2, 3, 6), (1, 2, 4), (1, 2),
                                    (1, 2), (0, 1), (0, 1)):
        a = (F(1, p), F(x, p), F(b*y, p), F(c*z, p))
        old = [a, (0, x, 0, 0), (0, 0, y, 0), (0, 0, 0, z)]
        change = [(1, 0, 0, 0), (p, -1, -b, -c),
                  (0, 0, 1, 0), (0, 0, 0, 1)]
        new = [tuple(sum(u*v for u, v in zip(coefs, col))
                     for col in zip(*old)) for coefs in change]
        assert new == [a, (1, 0, 0, 0), (0, 0, y, 0), (0, 0, 0, z)]
        assert determinant(change) == -1
        assert determinant(old) == -determinant(new) == F(x*y*z, p)
        count += 1
    # Twice (1 - cos(pi*k/3)).
    coefficient = (0, 1, 3, 4, 3, 1)
    for r, s, t in product(range(6), repeat=3):
        h1, h2, h3 = (coefficient[v] for v in (r, s, t))
        if r or s or t:
            assert h1+h2+h3 >= 1
        for u, h in ((s, h2), (t, h3)):
            hj = coefficient[(r+u) % 6]
            assert h <= 2*h1+2*hj and hj <= 2*h1+2*h
        # Every half or third shift is supported on the modulus-six set.
        assert (h1 == 0) == (r % 2 == r % 3 == 0)
        count += 1
    return count


def mesh_and_volume():
    # Exact mesh using 3^12 / 2^19. Only small factors occur in each step.
    steps = (3, F(1, 2), F(1, 2))*7 + (3, F(1, 2))*5
    dilation = prod(steps)
    assert dilation == F(3**12, 2**19)
    assert 1 < dilation < F(51, 50)
    mesh = [F(1)]
    while mesh[-1]*dilation < 2:
        mesh.append(mesh[-1]*dilation)
    mesh.append(F(2))
    assert all(1 < b/a <= dilation for a, b in zip(mesh, mesh[1:]))
    count = 0
    for y, z, a in product((1, 2), (1, 2), mesh):
        for t, x in [(F(1, 6), F(1)), (F(1), F(1, 6))]:
            space = (x, y, z)
            v = t*prod(space)
            for axis in space:
                t *= axis/a
            assert t*a**3 == v == F(y*z, 6)
            # Compare on the target cube, then multiply energies by a.
            for q, w in product((F(1, 4), F(1), F(9)), (F(1, 5), F(1, 7))):
                energy = w*q/t
                assert energy*a == a**4*q*w/v
                count += 1
    return len(mesh), count


def windows():
    count = 0
    for p in (2, 6):
        for k in range(1, 10):
            eps, eta = F(k, 100), F(1, 200)
            assert (1-2*eps)*(1-eps-eps**2) > 1-3*eps
            for t, q in ((F(1, p), F(1)), (F(1), (1-eps)/p)):
                assert 0 < eta/(t*q) < (1-2*eps)/(p*t*q) < 1
                count += 1
    for j in (31, 76, 129, 384, 1001):
        for k in range(1, 101):
            kappa = F(k, 100)
            r = kappa*j
            m = ceil(j-r/4)
            assert 0 <= r+4*(m-j) < 4
            assert F(5, 6)*(1-3*kappa/8)-F(1, 2) >= F(1, 48)
            for l in range(floor(r/8)+1):
                n = m-l
                log_b = n*kappa
                log_q = r+4*(n-j)
                assert log_q >= -4*l >= -r/2
                assert log_q+5*log_b/6 >= r/48
                assert n >= F(5*j, 8)
                assert n-kappa*n/5 >= F(j, 2)
                # The lower bound on D for all points of one closed cell.
                for u in (0, F(1, 2), 1):
                    assert r+2*log_q+8 >= r-8*(m-(n+u))
                count += 1
    return count


def measures():
    count = 0
    for r in range(8, 251):
        length = F(r, 8)
        area = F(0)
        for h in range(floor(length)+1):
            small = sum(r-8*l for l in range(floor(length)+1-h,
                                             floor(length)+1))
            assert small >= 4*h*(h-1)
            lo, hi = F(h), min(F(h+1), length)
            area += (hi-lo)*(r-4*(lo+hi))
            count += 1
        assert area == F(r**2, 16)
    for p in range(1, 9):
        assert F(1, 8*(p+1))*F(4, 3)**(p+1) == F(4, 3)**p/(6*(p+1))
    assert F(4, 3)**2/16 == F(1, 9)
    for q in range(5, 100):
        for p in range(q, (6*q-1)//5+1):
            ratio = F(p, q)
            assert 8-F(20, 3)*ratio == 8*(1-F(5, 6)*ratio) > 0
            count += 1
    # Cheap endpoints can be arbitrarily far apart in the scalar model.
    previous, r = F(0), 16
    for _ in range(5):
        price = F(r*r, 9)
        assert price == F(1, 2)*F(4*r, 3)*F(r, 6)
        assert (price+previous)/r**2 >= F(1, 9)
        assert previous <= r
        previous += price+F(2*r, 3)
        t = r**3
        assert previous/t < F(1, r)
        assert r+1 < t < F(5*r**4, 6)
        assert 0 < (r+1)/F(5*r, 6)-F(6, 5) == F(6, 5*r)
        r **= 4
        count += 1
    return count


def local_pressure():
    count = 0
    for base in [F(1), F(1, 2), F(1, 6), F(1, 37)]:
        for n in range(16):
            z = base
            for k in range(n+1):
                v = 2**k
                width = base/(8*v)
                assert width*v == base/8
                assert base/2 < z-width < z <= base
                z -= width
                count += 1
            assert z > 3*base/4
    for n, k in product(range(1, 140), range(1, 13)):
        j = F(n, 6)+F(2*k, 5)
        r = -k+F(7*n, 12)+j/2
        assert r == n-2*j == F(2*n, 3)-F(4*k, 5)
        assert r-4*j == -F(12*k, 5)
        assert j-r/4 == F(3*k, 5)
        count += 1
    for n in range(1, 500):
        xi = F(n, 2000)
        ratio = 1/(1-2*xi)
        assert 2/ratio >= 1 and 0 <= ratio-1 <= 4*xi
        count += 1
    return count


def future_endpoint():
    count = 0
    # Ratios of log_2 quantities to N. Integer rounding of n costs < 4.
    for i in range(1, 100):
        eps = F(i, 10000)
        kappa = 1-eps
        sigma = eps/2
        n = 4/(4-kappa*(F(3, 2)-2*eps))
        b = kappa*n
        log_h = b*(-F(1, 2)+eps)
        log_q = 4*(n-1)+log_h
        assert 1 < n < F(8, 5)
        assert log_q == b*(1-eps)
        assert b*(1-2*eps) < b*(1-3*eps/2) < log_q
        assert F(1, 12)-sigma/8 > F(1, 25)
        assert 1-sigma < 1-sigma/2 < 1-sigma/4 < 1
        for point in range(41):
            t = 1+(n-1)*F(point, 40)
            threshold = 4*(t-1)+log_h
            assert -F(5, 6)*kappa*t < threshold < kappa*t*(1-sigma)
            count += 1
        for j in range(1, 31):
            xi = F(j, 100)
            eta = xi/10
            delta = xi/10
            k = F(8, 5)-eta
            length = F(12, 5)-xi-k
            assert k-(2+delta)*length > 0 > -k+2*length
            count += 1
    assert F(4, 1)/(4-F(3, 2))/2 == F(4, 5)
    return count


def plateau_and_pressure():
    count = 0
    # The count in the change of variables has the endpoint included.
    # For frequencies k log 2 the exact layer integral telescopes.
    exponents = [-2, -1, 0, 0, 1, 3, 3, 4, 9]
    for multiplier in (1, 16, 256):
        a = 4*multiplier
        cut = max(exponents)
        terms = [sum(k <= j for k in exponents) *
                 (F(1, 2)**(a*j)-F(1, 2)**(a*(j+1))) for j in range(cut)]
        integrated = sum(terms) + len(exponents)*F(1, 2)**(a*cut)
        assert integrated == sum(F(1, 2)**(a*max(0, k)) for k in exponents)
        assert F(a-1, multiplier) >= 3
        count += 1
    assert F(24, 25)*F(5, 6) == F(4, 5)
    for k in range(1, 101):
        xi = F(k, 1000)
        eps = xi/100
        kappa = 1-xi/10
        kappa1 = 1-xi/20
        sigma = xi/50
        assert kappa < kappa1*(1-sigma) < kappa1
        for step in range(121):
            n = 1 + (F(3, 5)-xi)*F(step, 120)
            b = kappa*n
            log_h = 4*(n-1)+b*(-F(1, 2)+eps)
            assert 4*(n-1)/b < F(3, 2)-3*eps
            assert log_h < b*(1-eps)
            assert log_h-4*(n-1) >= -F(5, 6)*kappa1
            assert b-4*(n-1) <= kappa
            assert 1-eps+(-2+3*eps)/2 == eps/2
            assert 4-F(3, 2)*n == F(5, 2)*n-4*(n-1)
            count += 1
    for step in range(241):
        v = F(step, 100)
        rates = [5*v/2, 4-3*v/2, F(24, 5)-2*v]
        which = 0 if v <= 1 else 1 if v <= F(8, 5) else 2
        assert rates[which] == min(rates)
        if 1 <= v < F(6, 5):
            assert 4*(v-1)-F(4, 5) < 0
        count += 1
    return count


if __name__ == "__main__":
    print("joint_change", joint_change())
    print("mesh_and_volume", mesh_and_volume())
    print("windows", windows())
    print("measures", measures())
    print("local_pressure", local_pressure())
    print("future_endpoint", future_endpoint())
    print("plateau_and_pressure", plateau_and_pressure())
    print("all exact checks passed")
