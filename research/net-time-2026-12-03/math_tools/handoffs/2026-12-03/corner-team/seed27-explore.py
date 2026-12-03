"""Round 27, exact checks of the x-line bounds. Standard library, no writes."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, factorial


def step(p, i, shape):
    q = list(p)
    q[i] = (q[i] + 1) % shape[i]
    return tuple(q)


def plaquette(p, i, j, shape):
    return ((p, i), (p, j), (step(p, i, shape), j), (step(p, j, shape), i))


def theta(p):
    t, x, y, z = p
    return -y, x, -t, z


def geometry():
    faces = overlays = reflected = 0
    for shape in ((4, 4, 4, 4), (6, 8, 4, 6), (8, 6, 6, 4)):
        private = {((t, x, 0, 0), 2+(t+x) % 2)
                   for t, x in product(range(2), range(shape[1]))}
        touched = Counter()
        neighbours = {}
        for p in product(*(range(n) for n in shape)):
            for i, j in combinations(range(4), 2):
                links = plaquette(p, i, j, shape)
                assert len(private.intersection(links)) <= 1
                faces += 1
                if (i, j) == (2, 3) and p[0] == 0:
                    touched.update(links)
                if 2 not in (i, j) and p[2] == 0 and j == 3:
                    edges = {link for link in links if link[1] == 3}
                    for e in edges:
                        neighbours.setdefault(e, set()).update(edges)
        assert set(touched.values()) == {2}
        assert all(len(b) == 5 for b in neighbours.values())
        overlays += len(touched)
    for d in range(16):
        for extra in (0, 1):
            n = d+1+extra
            for j, x in product(range(n), (-7, 0, 5)):
                w = {(j, x, y, z) for y, z in product(range(2), repeat=2)}
                v = {(t, a, y-n, z) for t, a, y, z in w}
                assert min(t+y for t, _, y, _ in w) >= 0
                assert max(t+y for t, _, y, _ in v) <= 0
                assert {theta(p) for p in w} == {
                    (t, x, -j, z) for t, z in product((-1, 0), range(2))}
                assert all(theta(theta(p)) == p for p in v | w)
                reflected += 1
    return faces, overlays, reflected


def add(a, b):
    return [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)
            for i in range(max(len(a), len(b)))]


def mul(a, b):
    out = [0]*(len(a)+len(b)-1)
    for i, u in enumerate(a):
        for j, v in enumerate(b):
            out[i+j] += u*v
    return out


def scale(c, a):
    return [c*x for x in a]


def norm2(a):
    return sum(x*x for x in a)


def norm1(a):
    return sum(abs(x) for x in a)


def val(a, x):
    v = 0
    for c in reversed(a):
        v = x*v+c
    return v


def derivative(a):
    return [i*x for i, x in enumerate(a) if i] or [0]


def multiplier():
    t0, t1 = [1], [0, 1]
    for _ in range(2, 13):
        t0, t1 = t1, add(mul([0, 2], t1), scale(-1, t0))
    assert len(t1) == 13 and val(t1, 1) == val(t1, -1) == 1
    assert norm1(t1) <= 3**12
    n = 0
    for b in (2, 3, 7):
        for h in range(5*b+1):
            poly = [1]
            for i in range(6):
                first = add(derivative(poly), scale(h, poly))
                second = add(derivative(first), scale(h, first))
                new = add(add(poly, mul([-1, 0, 1], second)), mul([0, 3], first))
                lim = 1+2*(2*i+5*b)**2+3*(2*i+5*b)
                assert len(new) <= 2*i+3 and norm1(new) <= lim*norm1(poly)
                poly = new
                n += 1
    return n


def poisson_and_circle():
    # The toy thermal pairs have both forward and reverse transition weights.
    tested = 0
    for s in (Q(1, 7), Q(1, 2), Q(3, 4), Q(11, 12)):
        gamma = 1-s
        N = 1/s-s
        rho = gamma/(N-gamma)
        assert rho == s
        J = gamma*rho/2
        K = N+40*100
        kappa = J/K
        baseline = (1-s)/(1+s)
        for i in range(-12, 13):
            c = Q(i, 12)
            u, sin2 = 2-2*c, 1-c*c
            c0 = (1-s*s)/(1+s*s-2*s*c)
            assert u*c0 <= N
            assert c0-baseline == 2*s*(1-s)*(1+c)/((1+s)*(1+s*s-2*s*c))
            assert u*(c0-baseline) >= J*sin2
            for contact in (baseline, Q(0), -baseline):
                v0 = c0-contact
                for y in (Q(1, 5), Q(1, 3)):
                    L = 16

                    def thermal(n):
                        return v0*(y**n+y**(L-n))/(1+y**L)

                    assert thermal(0) == v0 and thermal(1) <= c0
                    assert thermal(-1)-thermal(1) <= 10*100
                    assert u*thermal(-1) <= K
                    for n in (1, 2, 3, 7, 14, 15):
                        cn = thermal(n)
                        assert 0 <= cn <= c0
                        for r in (Q(0), Q(1, 3), Q(7, 4), kappa*sin2):
                            assert cn >= (n+1)*r**n*v0 - n*r**(n+1)*thermal(-1)
                        assert u*cn >= J*kappa**n*sin2**(n+1)
                        tested += 1
        # Raising the contact above the pi-baseline breaks virtual positivity.
        assert baseline-2*baseline < 0
    return tested


def convolution():
    count = 0
    for d in range(25):
        m = d//2
        for r in (d+2, d+3):
            diff = [(-1)**(j//2)*comb(r, j//2) if j % 2 == 0 else 0
                    for j in range(2*r+1)]
            inv = [comb(r+j//2-1, j//2) if j % 2 == 0 else 0
                   for j in range(d+1)]
            assert norm1(inv) == comb(r+m, m)
            assert mul(diff, inv)[:d+1] == [1]+[0]*d
            assert 4**r*norm1(inv)**2 <= 9**(r+m) <= 729*27**d
            for seed in range(6):
                a = [((j+3)*(j+seed+2)) % 17-8 for j in range(d+1)]
                b = mul(diff, a)
                assert mul(inv, b)[:d+1] == a
                assert norm2(a) <= norm1(inv)**2*norm2(b)
                # Fourier coefficients of (4 sin^2 theta)^r.
                gram = sum(x*y*(-1)**(abs(i-j)//2)*comb(2*r, r+abs(i-j)//2)
                           for i, x in enumerate(a) for j, y in enumerate(a)
                           if (i-j) % 2 == 0)
                assert gram == norm2(b)
                count += 1
    for length in range(2, 50):
        assert norm2(mul([1]*length, [1, 0, -1])) == 4
    return count


def band_test():
    tests = 0
    for lo, hi in ((Q(0), Q(1, 4)), (Q(1, 3), Q(7, 9)), (Q(3, 4), Q(1))):
        mid, width = (lo+hi)/2, hi-lo
        p0, p = [2], [-mid, 1]
        for d in range(1, 11):
            assert p[-1] == 1 and norm2(p) >= 1
            for j in range(37):
                x = Q(j, 36)
                assert abs(val(p, x)) <= 1
                assert abs(val(p, lo+x*width)) <= 2*(width/4)**d
                tests += 1
            p0, p = p, add(mul([-mid, 1], p), scale(-(width/4)**2, p0))
    return tests


def free_field():
    # s+s^-1-2 = u_x+u_y+u_z. Additional two momenta range over [0,8].
    count = 0
    for ux in (Q(0), Q(1, 2), Q(4, 3), Q(9, 4), Q(4)):
        nodes = [Q(1, j) for j in range(2, 15) if ux <= Q(1, j)+j-2 <= ux+8]
        assert len(nodes) >= 2
        for x, y in combinations(nodes, 2):
            a, b = 1/(1/x-x), 1/(1/y-y)
            assert a*(a*x*x)-(a*x)**2 == 0
            assert (a+b)*(a*x*x+b*y*y)-(a*x+b*y)**2 == a*b*(x-y)**2 > 0
            count += 1
    for m in range(2, 70):
        x = Q(m-1, m)
        assert 0 < 1/x+x-2 < 1 and 1-x == Q(1, m)
    return count


def floorlog10(q):
    assert q > 0
    # Avoid converting a large integer to a decimal string.
    k = (q.numerator.bit_length()-q.denominator.bit_length())*30103//100000
    while q < Q(10)**k:
        k -= 1
    while q >= Q(10)**(k+1):
        k += 1
    return k


def uniform_budget():
    # The all-beta compact-interval expression contains exp(4*beta0).
    # No such integer needs to be produced to check the large-beta branch.
    A = 3*factorial(24)*80**12*3**72
    for k in range(2, 13):
        assert 40**(2*k)*3**(k*k)*6*factorial(2*k)*4**k <= A*A
    # T_12(1-z) and the two linearizations at the identity.
    a, c = [1], [1, -1]
    for _ in range(2, 13):
        a, c = c, add(mul([2, -2], c), scale(-1, a))
    assert c[:2] == [1, -144] and norm1(c) <= 6**12
    assert 1+Q(144, 44) == Q(47, 11)
    assert Q(7, 2)*6**12+1 <= 4*6**12
    assert max(64, 384//2, 1536//4) <= 40**2
    assert Q(7, 2)**2*Q(319, 4) <= (32-Q(1, 6))**2
    assert 2*Q(1, 6)-Q(1, 6) == Q(1, 6)
    assert 15+10*5*Q(5, 2) == 140
    J = Q(1, 72*(1024*36-1))
    kappa = J/(1024+40*140**2)
    b = J*kappa**2/6**6
    R = b/(4*1089)
    beta0 = 6*A+8*6**12*A/b
    assert 0 < R < b < 1
    assert A/beta0 < Q(1, 6)
    assert 4*6**12*A/beta0 <= b/2 and (b/2)**2 <= b/4
    assert (32+Q(1, 2))**2 < 1089
    assert Q(47, 22)*(32+Q(1, 2)) < 70
    for d in range(150):
        m, r = d//2, d+1
        assert 4**r*comb(r+m, m)**2 <= 9*27**d
        assert Q(1, 9*27**d)-Q(1, 36**r) >= Q(1, 12*27**d)
        assert (b/4)**(d+1)/1089**d == b*R**d/4
        assert Q(4, 49)*b*R**d/4/(12*27**d) == b/588*(R/27)**d
    # C(B) = beta*(1-B^2)-3B = (2+3/beta)*Y-Y^2/beta-3.
    for beta, i in product((2, 3, 8, 17), range(-30, 31)):
        v = Q(i, 30)
        y = beta*(1-v)
        casimir = beta*(1-v*v)-3*v
        assert casimir+3 == (2+Q(3, beta))*y-y*y/beta
        assert abs(casimir) <= 3+2*y
    width = 4*(R/27)**2
    loss = 7*(b/588*(R/27)**3)**4/(22*4900**4)
    return tuple(floorlog10(q) for q in (beta0, width, loss))


def budgets(b, wrapped):
    assert b in (2, 3)
    gamma, N = Q(1, 36), Q(319, 4)
    M = 7*3**(4*b)  # upper bound, exp(1)<3
    if wrapped:
        gamma = (Q(1, 6)-Q(3, 44))**2
        assert gamma > Q(1, 15246)
        N = 12*Q(47, 11)**2+(2*222**12)**2*sum(
            Q(16**j*(factorial(48)//factorial(48-j))**2, factorial(j)*2**(j-2))
            for j in range(2, 49))
        M = 3**(4*b)*(3+Q(3**12, 44))
        for i in range(6):
            M *= 1+2*(2*i+5*b)**2+3*(2*i+5*b)
    rho = gamma/(N-gamma)
    assert 0 < rho < 1
    if not wrapped:
        assert rho == Q(1, 2870)
    J = gamma*rho/2
    K = N+40*b*b*M*M
    kappa = J/K
    d = 3
    L = J*kappa**(d+2)/(4**(d+3)*comb(d+3+d//2, d//2)**2)
    H = J*kappa**(d+1)/(4**(d+3)*comb(d+2+d//2, d//2)**2)
    assert L >= J*kappa**2/729*(kappa/27)**d
    assert H >= L/kappa
    width = 4*(kappa/27)**2
    loss = 7*L**4/(22*N**4)
    capture = 7*H**4/(22*(d+1)**3*N**4)
    assert 0 < loss < capture < 1 and 0 < width < 1
    return tuple(floorlog10(q) for q in (width, loss, capture))


if __name__ == "__main__":
    print("faces, shared derivatives, reflected plaquettes", geometry())
    print("sphere multipliers", multiplier())
    print("thermal and Poisson checks", poisson_and_circle())
    print("inverse convolutions", convolution())
    print("monic band checks", band_test())
    print("free-field two-shell tests", free_field())
    print("large-beta decimal orders (beta0, width, loss d=3)", uniform_budget())
    for beta, twist in product((2, 3), (False, True)):
        print("beta, T12, lower decimal powers (width, loss d=3, capture d=3)",
              beta, twist, budgets(beta, twist))
