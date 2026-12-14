"""Exact finite audits of E1+ and of the binomial transfer. No I/O."""
from fractions import Fraction as F
from math import comb, prod


def multiply(a, b):
    result = [0] * (len(a) + len(b) - 1)
    for i, p in enumerate(a):
        for j, q in enumerate(b):
            result[i + j] += p * q
    return result


def evaluate(poly, x):
    result = 0
    for coefficient in reversed(poly):
        result = result * x + coefficient
    return result


def mass(poly):
    return sum(map(abs, poly))


def moments(poly, first, last):
    left = sum(evaluate(poly, x) for x in first)
    right = sum(evaluate(poly, x) for x in last)
    by_time = sum(c * (sum(x**j for x in first) - sum(x**j for x in last))
                  for j, c in enumerate(poly) if c)
    assert left - right == by_time
    return by_time


def dyadic(k):
    return F(2) ** k


def test_original_windows():
    # The two lower bounds on the suppression at volume T.
    for j in (6, 8, 11):
        m = 2**j
        w = m**8
        for T in (m**3, 2*m**3, F(m**4, 16), F(m**4, 8)):
            for u in range(j):
                r = dyadic(u)
                for h in range(3):
                    t = T/(r**3 * 2**h)
                    side = [2*r] * h + [r] * (2-h)
                    for s, space in [(r, [t] + side), (t/2, [2*r] + side)]:
                        volume = prod(space)
                        assert s * volume == T and min([s] + space) >= F(1, 4)
                        assert w * s / volume >= w * min(1/F(T), F(T, m**6)) / 64
                        assert w * s / volume >= (F(m**5, 128) if T <= 2*m**3 else F(m**4, 8))
        assert m**3 <= F(m**5 + 2*m**4 + 2*j, m**2) <= 2*m**3
    # (K_* L/M^5)^3 = h L^5/M^17
    exponents = tuple(3*z for z in (F(1, 3), 1+F(2, 3), -5-F(2, 3)))
    assert exponents == (1, 5, -17)
    assert (F(8, 17), F(8*5, 17)) == (F(8, 17), F(40, 17))
    # Distinct lists, repeated roots and a common zero in the endpoint tail.
    alpha, cold, edge = F(129, 128), F(63, 64), F(7, 8)
    roots = [F(3, 4), F(1, 2), F(1, 2)]
    V = [F(1)]
    for z in roots:
        q = [-z/(alpha-z), 1/(alpha-z)]
        V = multiply(V, multiply(q, q))
    N, D = 48, 4
    factor = [alpha/(alpha-edge), -1/(alpha-edge)]
    U = [0]*N + V
    for _ in range(2*D):
        U = multiply(U, factor)
    src = [alpha, cold, F(1), F(1, 4)] + roots
    dst = [F(1), edge, F(1, 2), F(2, 3), F(1, 5)]
    assert all(evaluate(U, z) == 0 for z in roots)
    for z in src:
        if z >= cold:
            assert evaluate(U, z) <= z**N*((alpha-cold)/(alpha-edge))**(2*D)
        if z < F(1, 3):
            assert evaluate(U, z) <= mass(U) * z**N
    assert all(evaluate(U, y) >= y**N * evaluate(V, y) for y in dst if y <= edge)
    moments(U, src, dst)


def test_short_time_geometry():
    A = F(8)
    for w in (dyadic(80), dyadic(192), dyadic(320)):
        inv_fourth = dyadic(-(w.numerator.bit_length()-1)//4)
        assert inv_fourth**4*w == 1
        r = F(2)
        while (q := w*r**4) >= dyadic(44):
            t0 = A*inv_fourth*r**3
            rp = r
            while (rp/2)**4 >= 2*t0:
                rp /= 2
            assert 2*t0 <= rp**4 < 32*t0 and rp <= r/2
            qp = w*rp**4
            assert qp**4 >= (2*A)**4*q**3 and qp**4 < (32*A)**4*q**3
            for t_vol in (t0, 3*t0/2, 2*t0):
                s = r
                while s > rp:
                    assert s**12/(w*t_vol**4) <= A**-4
                    for j in range(3):
                        t = 2**j*t_vol/s**3
                        assert t <= s/4 and t/2 >= A*inv_fourth/2
                        side = [s/2]*j + [s]*(2-j)
                        assert t*s*prod(side) == t_vol == (s/2)*(2*t)*prod(side)
                        for h, x in ((t, s), (s/2, 2*t)):
                            assert h*x*s*s >= t_vol
                            assert h*s**2/x**3 <= (s**4/t_vol)**3
                            assert s**-4 <= x**-4
                            assert x/4 < min(x, 1)
                            for v, left, ref in ((x, x/4, x),
                                                 (side[0], s/4, s),
                                                 (side[1], s/4, s)):
                                ratio = (v-left)/(1-left)
                                assert max(ratio, 1/ratio) <= 8/ref
                    s /= 2
            r = rp
    assert 2*F(7, 8)**8 < 1
    assert F(1, 6) < F(1, 4)
    # A positive lower bound for the tangent factor at v=1/2.
    assert 1 - F(3, 2)/(1 + F(1, 2) + F(1, 8)) == F(1, 13)


def binomial_poly(n, k):
    g = [0]*(2*n+1)
    for j in range(1, k+1):
        for i in range(j+1):
            g[2*n-j+i] += comb(2*n, j)*comb(j, i)*(-1)**i
    return g


def test_binomial():
    for n in (2, 5, 12, 20):
        for k in sorted({1, (n+1)//2, n}):
            g = binomial_poly(n, k)
            P = multiply(g, g)
            assert mass(P) <= 3**(4*n)
            assert all(1 <= F(j, 2*n) <= 2 for j, c in enumerate(P) if c)
            first = [F(i, 8) for i in range(1, 10)] + [F(1)]*3
            last = [F(15, 16), F(1), F(9, 8), F(2, 5)]
            for y in first + last:
                exact = sum(comb(2*n, j)*(1-y)**j*y**(2*n-j) for j in range(1, k+1))
                assert evaluate(g, y) == exact and evaluate(P, y) == exact**2
                if y <= 1:
                    assert 0 <= exact <= min(1, 2**(2*n)*y**n)
                assert abs(exact) <= 2*n*abs(1-y)*(1+2*abs(1-y))**(2*n-1)
            moments(P, first, last)
            # Adding j=0 allows arbitrarily many zero exponents to leak.
            assert evaluate(g, 1) == 0
            for h in (1, 3, 2**20):
                assert h*(evaluate(g, 1)+1)**2 == h
    # A close pair of cutoffs. Exact binomial tails and a rational lower
    # bound on exp(-N delta^2) via (1-x/m)^m.
    n = 1024
    p, q = F(1, 32), F(1, 8)
    k = int(n*(p+q))
    rate = n*(q-p)**2
    assert rate == 9
    lower = (1-rate/32)**32
    for prob, upper in ((p, True), (q, False)):
        a, d = prob.numerator, prob.denominator
        num = sum(comb(2*n, j)*a**j*(d-a)**(2*n-j) for j in range(k+1))
        cdf = F(num, d**(2*n))
        tail = 1-cdf if upper else cdf
        assert 0 <= tail <= lower
        if upper:
            assert (cdf-(1-prob)**(2*n))**2 > F(1, 2)
    # Rational exponents with q=(q')^(4/3). The gain q'^(-1/6)
    # dominates the shorter-time expense q'^(-1/4).
    for j in (4, 8, 16):
        u = dyadic(-j)
        assert u**3 - u**4 >= u**3/2
        assert (u**3 - u**4)**2 > u**9


def test_final_filter():
    a, b, alpha = F(15, 16), F(65, 64), F(33, 32)
    roots = [F(1, 2), F(1, 2), F(5, 8)]
    k = 8
    R = [-(a+b)/(b-a), 2/(b-a)]
    assert evaluate(R, alpha) > 1
    t0, t1 = [F(1)], R
    for j in range(2, k+1):
        nxt = multiply([2*x for x in R], t1)
        for i, c in enumerate(t0):
            nxt[i] -= c
        t0, t1 = t1, nxt
        assert mass(t1) <= (2*mass(R)+1)**j
    base = [c/evaluate(t1, alpha) for c in t1]
    for z in roots:
        base = multiply(base, [-z/(alpha-z), 1/(alpha-z)])
    Q = multiply(base, base)
    P = [F(0)]*(16*k) + [c/alpha**(16*k) for c in Q]
    assert mass(P) <= mass(Q) and evaluate(P, alpha) == 1
    assert all(16 <= F(j, k) <= 19 for j, c in enumerate(P) if c)
    assert all(evaluate(P, r) == 0 for r in roots)
    near = [a + (b-a)*F(j, 32) for j in range(33)]
    tail = [F(1, 4), F(1, 5), F(1, 8)]
    assert sum(evaluate(P, y) for y in near) < F(1, 4)
    assert (sum(evaluate(P, y) for y in tail)
            <= mass(Q)*max(tail)**(15*k)*sum(y**k for y in tail) < F(1, 4))
    assert moments(P, [alpha, F(3, 4)], near + roots + tail) > F(1, 2)
    # h*b/tau = k = L*sqrt(tau/b), tau/b=(h/L)^(2/3).
    a_h, a_l = F(2, 3), -F(2, 3)
    assert (1-a_h, -a_l) == (a_h/2, 1+a_l/2)
    assert (1-a_h, 1-a_l) == (F(1, 3), F(5, 3))


def test_large_boxes():
    # The volume variable in (A20) is r^4 times the local thermal time.
    # Confirm growth of the time support, adjacent cutoffs and (A29).
    for j in (4, 8, 16, 32):
        m = 2**j
        spacing = F(1, m**8)
        for i in range(1, j):
            r = 2**i
            u = 2*r
            time = 16*r**4
            assert (time/spacing).denominator == 1
            assert F(time, 2*u**4) == F(1, 2)
            assert F(time, 2*u**6) == F(1, 8*r**2)
            assert F(16*(u**4-r**4), u**4) <= 16
            cost = sum(F(m**3, 4**t) for t in range(i+1, j+1))
            assert cost <= F(m**3, 3*r**2)
            assert 16*r**4 <= time + spacing*(2*m+4*cost) <= 17*r**4
    # Form the common localizing polynomial at rational y, and verify
    # that no upper estimate outside the working interval can be used.
    m, width = 8, F(1, 4096)  # width in the y-variable
    z = 1/(8*width*m**2)
    affine = [1-z, z]
    t0, t1 = [F(1)], affine
    for j in range(2, m+1):
        nxt = multiply([2*c for c in affine], t1)
        for i, x in enumerate(t0):
            nxt[i] -= x
        t0, t1 = t1, nxt
    H = [-c for c in t1]
    H[0] += 1
    H2 = multiply(H, H)
    assert evaluate(H2, 1) == 0 and evaluate(H2, 0) > 4
    for j in range(-8, 8*m*m+1):
        v = F(j, 8)
        y = 1-width*v
        assert 0 <= evaluate(H2, y) <= 4*min(v*v, 1)
        if F(1, 2) <= v <= 2:
            assert evaluate(H2, y) > F(1, 400)
    groups = {4: [F(3, 4), F(3, 4), F(1, 2)], 8: [F(7, 8), F(15, 16)]}
    V = {}
    for u, group in groups.items():
        V[u] = [F(1)]
        for root in group:
            c = 1/(1-root)**2
            q = [1-c, 2*c, -c]
            V[u] = multiply(V[u], multiply(q, q))
        for root in group:
            assert evaluate(V[u], root) == 0
    # Compress the leading powers for a finite, rational algebra test.
    # The physical support (with the true powers) is checked above.
    core = {8: H2}
    for r in (4, 2):
        core[r] = multiply(core[2*r], V[2*r])
    for r in (2, 4):
        u = 2*r
        lead = r**2
        P = [0]*lead + core[r]
        next_P = [0]*u**2 + core[u]
        endpoint = groups[u] + [F(1), F(1, 8)] + [1-width*j for j in (-1, 1, 2)]
        start = [F(1), 1-width, F(1, 4)]
        moments(P, start, endpoint)
        for y in endpoint:
            val = evaluate(P, y)
            assert val >= 0
            if y in groups[u]:
                assert val == 0
            elif y >= 1-2*width:
                assert val <= y**(lead-u**2)*evaluate(next_P, y)
            else:
                assert val <= mass(P)*y**lead
        # V[u] may be larger than one outside the controlled part.
        assert evaluate(V[u], F(1, 8)) > 1
        for y in (1-width, 1-2*width):
            assert evaluate(core[r], y) >= F(1, 2)*evaluate(H2, y)
    # Balancing h L^2 = M^11, k = M^3, tau/b = M^6/L^2.
    m_h, m_l = F(1, 11), F(2, 11)
    k_h, k_l = 3*m_h, 3*m_l
    assert (1-8*m_h, 2-8*m_l) == (k_h, k_l)
    assert (6*m_h/2, 1+(6*m_l-2)/2) == (k_h, k_l)
    assert (k_h, k_l+1) == (F(3, 11), F(17, 11))
    assert 3 - 2*2 == -1 and 9 + 2*(2-10) == -7
    assert 11 - 2*6 == -1


def test_scalar():
    # (55) needs the sharper binomial success probability, not merely 1/2.
    assert 1 + 4 + 8 + F(4**3, 6) + F(4**4, 24) > 32
    assert (1-F(1, 32)-F(1, 64))**2 > F(9, 10)
    assert F(10, 9)*F(4, 5) == F(8, 9) < 1
    # Test (57) with repeated positive-exponent and zero roots.
    for b in (F(1, 16), F(1, 4), F(1)):
        nu = [-3*b/4]*5 + [-b/3, b/8, b, 2*b, 5*b, F(1)] + [0]*32
        R = 1 + sum(max(-x, 0) for x in nu)/b
        neg = sum((x/b)**2 for x in nu if x < 0)
        pos = sum((x/b)**2 for x in nu if 0 <= x <= b)
        above = sum(1 for x in nu if b < x <= 1)
        assert neg <= 3*(R-1)/4
        assert pos+above <= sum(min(1, x/b) for x in nu if 0 < x <= 1)
    # The extra zero factor can exceed one away from y=1.
    a, alpha = F(7, 8), F(33, 32)
    assert ((a-1)/(alpha-1))**2 == 16
    assert evaluate([1, -2, 1], 1) == 0


if __name__ == "__main__":
    test_original_windows()
    test_short_time_geometry()
    test_binomial()
    test_final_filter()
    test_large_boxes()
    test_scalar()
    print("PASS  SCALAR (55), (57) and zero factor")
    print("PASS  E1+ two-table tails, short boxes, binomial transfer, fixed-time separation")
    print("PASS  nested filters, endpoint truncation, powers (8/17,40/17), (1/3,5/3), (3/11,17/11)")
