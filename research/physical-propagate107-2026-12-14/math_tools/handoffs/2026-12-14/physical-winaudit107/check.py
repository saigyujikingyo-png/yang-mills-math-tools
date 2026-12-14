"""Exact finite checks for the layer window and logarithmic cost.
Python standard library only. No writes, no network.
"""
from fractions import Fraction as Q
from itertools import product
from math import comb, factorial, prod


def fee_branches():
    # Logarithms in base 16. The per-site inequality also holds after sup.
    cases = 0
    for beta, p in product((Q(1, 4), Q(1, 2)),
                           (Q(1, 64), Q(1, 8), Q(1, 5), Q(249, 1000), Q(1, 4))):
        if p / (1 - p) > beta:
            continue
        for r, shift, z in product(range(-9, 10), range(6),
                                    (0, Q(1, 7), 1, Q(7, 4), 4, 10)):
            # r=n-i, shift=n-m, log16(q/Q)=shift.
            b = max(0, z - p * abs(r - z))
            left = z - beta * abs(r - shift)
            right_pos = (b + p * shift) / (1 + p)
            right_neg = (b - p * shift) / (1 - p)
            assert left <= max(right_pos, right_neg)
            logq = 7 + shift
            assert right_pos - logq == (b - logq - p * (logq - shift)) / (1 + p)
            assert right_neg - logq == (b - logq + p * (logq - shift)) / (1 - p)
            cases += 1
    # Spike at i=n, m=n and q=U_n. Omitting the second branch fails.
    p = Q(1, 8)
    for z in (1, 16, 1024, 2**32):
        b = (1 - p) * z
        assert b - z == -p*z < 0
        assert b/(1+p) < z == b/(1-p)
    # With the slower old discount, a spike one step in the future fails.
    p = Q(23, 100)
    z = Q(32)
    b = (1-p)*z - p
    assert z - Q(1, 4) > b/(1-p)
    assert z - Q(1, 2) <= b/(1-p)
    assert Q(1)/(1-Q(4, 16)) == Q(4, 3)
    print("fee branches", cases, "two reverse checks passed")


def transport():
    cases = 0
    for x0, y0, z0, factor, jump, tau in product(
            (Q(1, 2), Q(1)), (1, 2), (1, 2), (Q(1, 2), Q(1)),
            (0, 1, 4, 19), (Q(1, 32), Q(1, 64))):
        target = (x0, y0, z0)
        edges = [factor*x for x in target]
        w = Q(35, 3)
        bound = w/prod(edges)
        for j in range(3):
            x, xp = edges[j], (2**jump)*target[j]
            area = prod(edges)/x
            assert x >= Q(1, 4) and xp >= x
            r = (xp - tau)/(x - tau)
            assert r*x/xp <= 1 + 8*tau
            # Worst endpoint permitted by the simplified two-way R2.
            w = r*(w + tau**(-3)*area)
            edges[j] = xp
            bound = (1 + 8*tau)*bound + 5*tau**(-3)
            assert w/prod(edges) <= bound
        # Units at layer n and the normalized m-layer inequality.
        W = w*(2**jump)
        assert W/(16**jump*prod(target)) == w/prod(edges)
        cases += 1
    print("three direct stretches", cases)


def seams():
    cases = 0
    for x, y, z, t in product((Q(1, 2), Q(1)), (1, 2), (1, 2),
                               (Q(1, 256), Q(1, 128))):
        original = (x, Q(y), Q(z))
        edges = list(original)
        for j in range(3):
            length = edges[j]
            others = prod(edges)/length
            T = (2**j)*t
            assert T*length*others == t*prod(original)
            assert (length/2)*(2*T)*others == t*prod(original)
            assert 2*T <= length
            edges[j] /= 2
            cases += 1
        assert 8*t*prod(edges) == t*prod(original)
        assert 8*t*2 == 16*t
    for T in (Q(16), Q(1001, 3), Q(2**100)):
        for j in range(3):
            U = T/(2**j)
            area = 2**j
            assert U*area == T == (U/2)*2*area
            assert U/2 - Q(1, 2) >= Q(3, 2)
            r = (U - Q(1, 2))/(1 - Q(1, 2))
            assert r == 2*U - 1 <= 2*T
            cases += 1
    for by, bz in product((0, 1), repeat=2):
        old = (Q(1, 2), 1, Q(by, 2), Q(bz, 2))
        pure = tuple(2*v - u for v, u in zip(old, (0, 2, by, bz)))
        assert pure == (1, 0, 0, 0)
        # first and second columns in the (old closure, old X) basis
        assert 2*0 - 1*(-1) == 1
    for first, other in product((0, 1), repeat=2):
        assert other - 2*first <= (first ^ other) - first <= other
    print("short and long seam volumes", cases, "joint parities passed")


def polynomial_checks():
    # The hot-box continuation polynomial is regular at zero and one.
    coeffs = [0]*9
    for j in range(6):
        for i, a in enumerate((0, 1, -2, 1)):
            coeffs[i+j] += (6-j)*a
    assert coeffs == [0, 6, -7, 0, 0, 0, 0, 0, 1]
    negative = 0
    cases = 0
    for n in range(8, 19):
        lo, hi = n//4, n//2
        terms = [0]*(n+1)
        gamma = Q(1, 256)
        upper = Q(0)
        for k in range(lo, hi+1):
            upper += comb(n, k)*gamma**k*(1+gamma)**(n-k)
            assert comb(n, k)*(n-k) == comb(n-1, k)*n
            for j in range(k, n+1):
                terms[j] += comb(n, k)*comb(n-k, j-k)*(-1)**(j-k)
        square = [0]*(2*n+1)
        for i, u in enumerate(terms):
            for j, v in enumerate(terms):
                square[i+j] += u*v
        assert sum(square) == sum(i*v for i, v in enumerate(square)) == 0
        assert sum(abs(v)*gamma**i for i, v in enumerate(square)) <= upper**2
        assert not any(square[:2*lo])
        for y in (Q(1, 8), Q(1, 2), Q(1), Q(65, 64)):
            f = sum(v*y**i for i, v in enumerate(terms))
            assert sum(v*y**i for i, v in enumerate(square)) == f**2
            if y <= 1:
                assert 0 <= f <= 1
            elif f < 0:
                negative += 1
            cases += 1
    assert negative > 0
    for n in (1, 2**10, 2**60):
        w = Q(1, n)
        assert n**2*w**2 == 1 and n**2*w == n
    print("squared polynomials", cases, "negative unsquared", negative)


def pressure_and_constants():
    zeta = sum(Q(1, x*x) for x in (4, 8, 32))
    assert zeta == Q(81, 1024)
    assert (1-zeta)/zeta == Q(943, 81) > 11
    delta = Q(1, 64)
    assert 4/(1+2*delta) > 1
    assert 128*delta*2 == 4
    assert 4*delta*(1 - Q(4, 8)**2 - Q(4, 32)**2) == Q(47, 1024)
    assert 32**4//1024 == 1024
    assert 3*Q(1, 2)**2 == Q(3, 4)
    for h in (Q(1), Q(5, 3), Q(1024)):
        M = 2**17*h**3
        assert M/65536 == 2*h**3
        assert M**3 == 2**51*h**9
    assert 2*Q(9, 10)**3 == Q(729, 500)
    assert Q(729, 500)**2 > 2
    # Bound e via an explicit tail starting at 1/5!.
    exp_top = sum(Q(1, factorial(k)) for k in range(5)) + Q(1, factorial(5))/(1-Q(1, 6))
    assert 2 < exp_top < Q(11, 4) < Q(5, 3)**2 < 4
    assert 1 + Q(3, 4) + Q(3, 4)**2/2 > 2  # 1/2 < log(2) < 3/4
    eps, delta, eta, rho = Q(1, 100), Q(1, 2048), Q(1, 2**16384), Q(19, 20)
    assert (1+eps)/eps == 101
    assert (1-2*eps)*(1-eps-eps**2) - (1-3*eps) == eps**2 + 2*eps**3
    assert (1-eps)**3 > 1-3*eps
    assert 0 < 2*eta/(1-eps) < (1-2*eps)/(1-eps) < 1
    assert 0 < 2*eta < 1-2*eps < 1
    assert 3*exp_top <= 16
    assert 3*exp_top*eta/delta <= Q(1, 2**(16384-15))
    assert eta - delta*(16384-15)/2 < -2
    assert 408*exp_top < 2**11
    for s in range(1, 50):
        assert s*2**s*comb(102*s-1, s-1) <= (408*exp_top)**s
    assert (1-3*eps)/2 - 11*delta > rho/2
    assert 2*rho**3 == Q(6859, 4000) > Q(5, 3)
    print("pressure and launch", 2*rho**3, "extrapolation margin", (1-3*eps-rho)/2 - 11*delta)


def moving_endpoint():
    count = 0
    # Exact powers on r=a^80, including the reverse weight tau*Q.
    for a, L in product((2, 3, 11, 103), (1, 7, 2**20)):
        r = a**80
        tau = Q(1, a**16)
        Delta = Q(1, a**5)
        energy = r*L
        assert tau**5*r == Delta**16*r == 1
        assert tau*energy == L*a**64
        assert tau**(-3)*L*a**16 == L*a**64
        assert energy*Delta**2 == L*a**70 > L*a**64
        assert 16*tau <= 1
        # If tau were r^(-1/8), the reverse cost would use the entire power.
        assert Q(1, a**10)*energy == energy*Delta**2
        count += 1
    # Synthetic rational values of log U_i, used to test the stopping index.
    for D, spike in product((8, 16, 64), (1, 3, 11)):
        sigma = Q(1, 2*D)
        n, k = 400, 64
        logs = {n-44: Q(spike, 10), n-16: Q(1, 4), n+20: Q(1, 8)}
        L = [1 + max([Q(0)] + [u-sigma*abs(i-m) for i, u in logs.items()])
             for m in range(n+1)]
        assert all(abs(u-v) <= sigma for u, v in zip(L, L[1:]))
        # q=16^k. Since log(16)>2, the first inequality ensures q>=R_n.
        assert D*(L[n]-1) <= 2*k
        r = [Q(16)**(m-n+k)/L[m] for m in range(n+1)]
        assert all(8 <= v/u <= 32 for u, v in zip(r, r[1:]))
        threshold = 16**5
        m = next(m for m in range(n+1) if r[m] >= threshold)
        assert m >= 1 and threshold <= r[m] < 32*threshold
        assert n-m <= k
        assert L[m] <= L[n]+sigma*k <= 1+Q(4*k, D)
        assert Q(D, 4)*(L[m]-1) <= k
        count += 1
    print("endpoint and stopping cases", count, "power gap", Q(7, 8)-Q(4, 5))


def two_volumes():
    # Larger and smaller rectangles have identical four-volume after rescaling.
    for s, a, y, z in ((1, 2, 8, 16), (2, 16, 4, 8)):
        q = 64//a
        assert q % 4 == 0 and q*a == 64
        assert sorted((a, 64, y, z)) == sorted((2*s, 8, 16, 64))
        assert sorted((2*a, 32, y, z)) == sorted((16*s, 4, 8, 32))
        # Coordinates u=t+x and v=x-t.
        for first, second, k, twist in (
                ((a, a), (0, 64), q//2, 0),
                ((2*a, 0), (0, 32), q//4, Q(-2, q))):
            e = (sum(first), first[1]-first[0])
            f = (sum(second), second[1]-second[0])
            assert tuple(v-k*w for v, w in zip(f, e)) == (0, 64)
            assert e == (2*a, 64*twist)
            assert (e[0]*f[1]-e[1]*f[0]) == 2*a*64
        assert prod((a, 64, y, z)) == 16*s*4*8*32
    # The t=8 spectator exchange is an equality, not a scaling inequality.
    assert sorted((16, 64, 2*8, 8)) == sorted((2*8, 8, 16, 64))
    assert 4*2 + 32 == 5*8 and 5*8 - 32 == 4*2
    spectra = 0
    for roots in product((Q(2, 3), Q(5, 6), Q(1), Q(4, 3)), repeat=3):
        g = {t: sum(z**t for z in roots) for t in (1, 2, 8, 16, 32)}
        assert g[8]**5 <= g[2]**4*g[32]
        # Clear all 31st roots. These quotients use the original trace.
        X = g[1]**2/g[2]
        X16 = g[16]**2/g[32]
        h31 = g[1]**32/g[32]
        assert X16**31 <= h31 <= X**31
        spectra += 1
    for j in range(65):
        x = Q(j, 64)
        assert (1-x)**5 >= max(Q(0), 1-5*x/4)**4
        assert (1-x)**2 >= 1-2*x
    cases = 0
    # Test all signs and the two different time scales in (T3).
    for H, gamma, d16, d2, gain1, gain2 in product(
            (-3, 1, 4), (Q(-3, 5), Q(0), Q(8, 7)),
            (Q(0), Q(1, 2)), (Q(0), Q(1, 7)),
            (Q(0), Q(3, 8)), (Q(0), Q(2, 9))):
        z1 = H + 16*gamma - d16 + gain1
        z2 = H + 32*gamma + gain2
        gamma_next = z2 + d2 - z1
        H_next = z1 - gamma_next
        assert gamma_next-16*gamma == d16+d2+gain2-gain1
        assert H_next-H == -2*d16-d2+2*gain1-gain2
        cases += 1
    print("two volumes, positive spectra and slope signs", spectra, cases)


def overlap_chain():
    spaces = ((8, 16, 64), (8, 16, 32), (8, 8, 32), (4, 8, 32))
    counts = 0
    for step_index in range(65):
        s = 1+Q(step_index, 64)
        for j, x in enumerate((64, 16, 8)):
            T = (2**(j+1))*s
            remaining = list(spaces[j])
            remaining.remove(x)
            assert sorted(remaining+[x//2]) == list(spaces[j+1])
            assert T*x*prod(remaining) == 16*s*4*8*32
            assert T*x == 2*T*Q(x, 2)
            assert 2*T*prod(spaces[j+1]) == T*prod(spaces[j])
            counts += 1
        if s in (1, 2):
            assert 64/(2*s) in (16, 32)
            assert 16/(4*s) in (2, 4)
            if s == 1:
                assert sorted((4*s, *spaces[1])) == sorted((16*s, *spaces[3]))
            else:
                assert sorted((2*s, *spaces[0])) == [4, 8, 16, 64]
                assert sorted((16*s, *spaces[3])) == [4, 8, 32, 32]
    # Loss of the form (1-delta)(1-k delta) should not produce extra costs.
    for j, k in product(range(17), range(1, 12)):
        d = Q(j, 32)
        assert (1-d)*(1-k*d) >= 1-(1+k)*d
        assert 1-(1-d)**2 <= 2*d
    print("overlap chain volumes", counts, "two endpoint orders passed")


def prefixes():
    # Six left log traces at 1,2,4,8,16,32, two right logs at 1,2.
    for j in range(8):
        z = [int(j == i) for i in range(8)]
        curves = [2*z[i] - 3*z[i+1] + z[i+2] for i in range(4)]
        y0, y1 = 2*z[0]-z[1], 2*z[6]-z[7]
        d1, d2 = z[6]-z[4], z[7]-z[5]
        assert 2*d1-d2 == y1-y0+sum(curves)
    cs = Q(69, 208)
    cl = Q(1647, 4784)
    a = [Q(1, 4), Q(3, 8), Q(7, 16), Q(15, 32)]
    assert Q(25909, 10000) < Q(2591, 1000)
    assert Q(25909, 10000)/(1-Q(32, 1500)) <= 1/cl-Q(1, 10)
    for c, beta, theta in ((cl, Q(1868, 2093), Q(2093, 3736)),
                           (Q(1000, 2591), Q(3313747, 3536715), Q(3536715, 6627494))):
        denom = 14*c+cs
        rho = Q(105, 16)/denom
        assert rho/(1+rho) == theta
        assert 1/(2*theta) == beta
        # 4 curvature coefficients, two positive remainders, a signed change.
        for pos in range(7):
            u = [int(i == pos) for i in range(7)]
            A = sum(u[:4])
            j = sum(w*v for w, v in zip(a, u[:4]))
            js = j-a[-1]*u[3]
            du = (14*(j-u[4]) + js-u[5])/denom
            residual = (14*u[4]+u[5]+Q(45, 16)*u[0]+Q(15, 16)*u[1])/denom
            assert rho*A-du == residual >= 0
            dv = theta*u[6]+(1-theta)*du
            assert theta*(u[6]+A)-dv == (1-theta)*residual
        print("rectangle prefix threshold", beta, "signed coefficient", theta)


def reference_times():
    for k in range(2, 25):
        tau = Q(1, 2**k)
        r = (32-tau)/(16-tau)
        rr = ((4-tau)/(2-tau))*((8-tau)/(4-tau))
        assert rr == (8-tau)/(2-tau)
        assert 0 < 16-32/r == 16*tau/(32-tau) <= tau
        assert 0 < 32-64/r == 32*tau/(32-tau) <= 2*tau
        assert 0 < 2-8/rr == 6*tau/(8-tau) <= tau
        assert 1 <= 32/r <= 32 and 1 <= 64/r <= 32 and 1 <= 8/rr <= 32
        # Dynamic left endpoint for the bounded b branch.
        amplitude = tau**(-4)-1
        assert tau*amplitude <= tau**(-3)
        assert (1+amplitude)**3 == (tau**(-3))**4
    for h, slope, C in product((1, 3, 91), (Q(1, 2), Q(3, 2)), (2, 5, 21)):
        f16 = h*slope**16
        f32 = h*slope**32
        assert (f16/2)**2/(C*f32) == Q(h, 4*C)
    # (log 4 - 1/4) > (log 16)/3 by log(2) > 1/2.
    assert Q(2, 3)*Q(1, 2) > Q(1, 4)
    print("two reference dilations, dynamic endpoints and rank ratios passed")


if __name__ == "__main__":
    fee_branches()
    transport()
    seams()
    polynomial_checks()
    pressure_and_constants()
    moving_endpoint()
    two_volumes()
    overlap_chain()
    prefixes()
    reference_times()
    print("all exact checks passed")
