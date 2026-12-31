"""Finite identities in Transfer and Classes. Run with python3 -IB.

These examples do not test an infinite limit or any Wilson hypothesis.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, lcm, prod
from random import Random

counts = Counter()
rng = Random(486)


def pressure():
    # Equality case for the inverse-square pressure comparison with a mixed term.
    for p, a, b in product([1, 3], [F(0), F(1, 9)], [F(0), F(1, 7)]):
        def Q(y):
            return p + a/y**2

        def A(x, y):
            return p + a/x**2 + a/y**2 + b/(x*y)**2

        def q(x):
            return x*(Q(x)-p)

        def B(x, y):  # B_y(x)
            return x*y*(A(x, y)-Q(y))

        delta = A(F(1), F(1))-p
        grid = [F(1), F(3, 2), F(5, 2), F(4), F(17, 3), F(79)]
        for x, y, z in product(grid, repeat=3):
            assert x*B(x, y) == z*B(z, y) <= delta*y
            assert x*q(x) == z*q(z) <= delta
            assert x*q(y)+B(x, y) == y*q(x)+B(y, x) == x*y*(A(x, y)-p)
            assert x*y*(Q(y)-Q(x)) == x*q(y)-y*q(x)
            assert B(x, 2*x) >= F(3, 2)*x*q(x)
            counts["pressure"] += 1


def bases():
    # (time, axis 1, axis 2, residual), in physical lengths.
    t, x, y = F(23, 5), F(149, 7), F(307, 11)

    def add(*vectors):
        return tuple(map(sum, zip(*vectors)))

    def mul(n, vector):
        return tuple(n*v for v in vector)

    for k in range(29, 730):
        length = F(k, 7)
        n = int(length/2)
        z = length/n
        seam = (x, z)
        horizontal = (0, length)
        assert n >= 2 and 2 <= z <= 4
        assert add(mul(n, seam), mul(-1, horizontal)) == (n*x, 0)
        assert z*n*x == length*x
        counts["initial_swap"] += 1
    # Any joint shift at a prime-power modulus has one full-order coordinate.
    for Q in [2, 4, 8, 16, 32, 3, 9, 27, 5, 25, 7, 11]:
        for a, b in product(range(Q), repeat=2):
            if not (a or b):
                continue
            A, B = F(a, Q), F(b, Q)
            d = lcm(A.denominator, B.denominator)
            if A.denominator != d:
                A, B = B, A
                r, s = y, x
            else:
                r, s = x, y
            assert A.denominator == d and d >= 2
            p = A.numerator
            j = pow(p, -1, d)
            m = (1-j*p)//d
            for u, v in [(0, 0), (-5, 3), (Q+1, -Q-2)]:
                gamma = F(u*a+v*b, Q)
                W, C = (t, r*A, s*B, gamma), (0, r, 0, 0)
                H, E = (0, 0, s, 0), (0, 0, 0, 1)
                assert (d*gamma).denominator == (d*B).denominator == 1
                U = add(mul(m, C), mul(j, W))
                V = add(mul(d, W), mul(-p, C), mul(-d*B, H), mul(-d*gamma, E))
                assert m*d+j*p == 1
                assert V == (d*t, 0, 0, 0)
                assert U == (j*t, r/d, j*s*B, j*gamma)
                assert (r/d)*(d*t)*s == x*y*t
                counts["joint_swap"] += 1
    assert lcm(F(2, 6).denominator, F(3, 6).denominator) == 6
    assert max(F(2, 6).denominator, F(3, 6).denominator) == 3
    counts["composite_obstruction"] += 1
    # Exact two-dimensional Fourier inversion in the quotient by 1+...+X^(p-1)
    # evaluated at X = z^(Q/p) for a primitive Q-th root z.
    for prime, exponent in [(2, 1), (2, 2), (2, 3), (3, 2), (5, 1)]:
        Q = prime**exponent
        step = Q//prime
        for _ in range(50):
            k, ell, n, u, v = (rng.randrange(-17, 20) for _ in range(5))
            for a, b in [(k+u*n, ell+v*n), (rng.randrange(Q), rng.randrange(Q))]:
                coeff = Counter((i*(k+u*n-a)+j*(ell+v*n-b)) % Q
                                for i, j in product(range(Q), repeat=2))
                coeff[0] -= Q*Q*int((k+u*n-a) % Q == (ell+v*n-b) % Q == 0)
                assert all(coeff[r] == coeff[r % step] for r in range(Q))
                counts["fourier"] += 1


def elementary(xs, k):
    return sum((prod(g) for g in combinations(xs, k)), F(0))


def evaluate(poly, z):
    return sum(a*z**k for k, a in enumerate(poly))


def interpolate(nodes, values):
    answer = [F(0)]*len(nodes)
    for i, x in enumerate(nodes):
        others = nodes[:i]+nodes[i+1:]
        factor = values[i]/prod(x-y for y in others)
        for k in range(len(nodes)):
            answer[k] += factor*elementary(others, len(nodes)-1-k)*(-1)**(len(nodes)-1-k)
    return answer


def moment_checks():
    for K in range(1, 6):
        for _ in range(36):
            xs = [F(3, 2)] + [F(rng.randrange(0, 14), 10) for _ in range(K+2)]
            # Newton, including repeated and zero nodes and a varying number of terms.
            coeff = [F(1)]
            powers = [sum(x**j for x in xs) for j in range(K+2)]
            for j in range(1, K+2):
                coeff.append(sum((-1)**(i-1)*powers[i]*coeff[j-i]
                                 for i in range(1, j+1))/j)
                assert coeff[j] == elementary(xs, j)
            top = xs[0]
            assert sum((-1)**j*coeff[j]*top**(K-j) for j in range(K+1)) == \
                (-1)**K*elementary(xs[1:], K)
            assert top*elementary(xs[1:], K) <= coeff[K+1]
            counts["newton"] += 1
            # The extension grid in (19), scaled so X=1.
            step = F(1, 16*K)
            S = F(1000+rng.randrange(1001), 1000)
            ell = -((F(3, 4)-S)//step)
            start = S-ell*step
            assert F(1, 2) <= start <= start+(2*K-1)*step <= 1
            nodes = sorted(set(F(rng.randrange(13), 12) for _ in range(2*K)))
            polynomial = interpolate(nodes, [x**ell for x in nodes])
            assert sum(map(abs, polynomial)) <= sum(2**i*comb(ell, i) for i in range(2*K))
            assert all(evaluate(polynomial, z) == z**ell for z in nodes)
            counts["extension"] += 1
            # Inverse powers in (20) exactly undo multiplicity weights.
            zs = [F(rng.randrange(6, 14), 10) for _ in range(2*K+1)]
            zs[-1] = zs[0]
            distinct = sorted(set(zs))
            N = 36
            for j in [0, 2, 4]:
                P = interpolate(distinct, [z**((j-N)//2) for z in distinct])
                assert sum(z**N*evaluate(P, z)**2 for z in zs) == sum(z**j for z in zs)
                counts["inverse_interpolation"] += 1
            assert sum((z-1)**2 for z in zs) == sum(z*z-1 for z in zs)-2*sum(z-1 for z in zs)
            counts["positive_difference"] += 1


def polynomial_checks():
    for n in range(1, 18):
        for r in [F(101, 100), F(11, 10), F(6, 5), F(2)]:
            # r=e^Delta. The normalized endpoint square in Classes, section 5.
            def cheb(z):
                a, b = F(1), z
                for _ in range(1, n):
                    a, b = b, 2*z*b-a
                return b

            den = cheb(2*r-1)
            assert den >= 1
            for j in range(25):
                z = F(j, 24)/r
                val = (cheb(2*r*z-1)/den)**2
                assert 0 <= val <= F(1, den*den)
                counts["endpoint"] += 1
    # Two-term sign test, the limiting zero-error case of (36).
    for a, b in product(range(-6, 11), range(16)):
        if a + F(1, 4)*b < 0 or not (a or b):
            continue
        for r in [F(1), F(3, 2), F(2), F(4)]:
            assert F(3, 5)*(abs(a)+b) <= r*a+r*r*b <= 16*(abs(a)+b)
            counts["area_test"] += 1
    for u, v in product(range(11), repeat=2):
        # Nonnegative affine interpolation on [1/4,16] for the normalized (45).
        def aff(r):
            return (u*(16-r)+v*(r-F(1, 4)))/F(63, 4)
        for r in [F(1), F(4, 3), F(3), F(4)]:
            assert F(u+v, 21) <= aff(r) <= u+v
            counts["affine"] += 1



def general_modulus():
    x, y, t = F(41, 5), F(52, 7), F(3, 4)
    for Q in range(2, 26):
        for a, b in product(range(Q), repeat=2):
            if not (a or b):
                continue
            A, B = F(a, Q), F(b, Q)
            if not A:
                A, B = B, A
            p, d = A.numerator, A.denominator
            inv = pow(p, -1, d)
            m = (1-p*inv)//d
            assert m*d + p*inv == 1
            gamma = F(3*a-7*b, Q)
            C, W = (0, x, 0, 0), (t, x*A, y*B, gamma)
            U = tuple(m*u+inv*w for u, w in zip(C, W))
            V = tuple(d*w-p*u for u, w in zip(C, W))
            assert U == (inv*t, x/d, inv*y*B, inv*gamma)
            assert V == (d*t, 0, d*y*B, d*gamma)
            assert U[1]*V[0]*y == t*x*y
            # Subtracting the time seam from the new column is not a
            # spatial integral basis change. Record these rational shifts.
            assert U[2] == F(inv, d)*V[2] and U[3] == F(inv, d)*V[3]
            counts["general_swap"] += 1
            if (d*B).denominator > 1:
                counts["retained_spatial_seam"] += 1
        for r, s in product(range(Q), repeat=2):
            R, S = (r, s) if (r or s) else (Q, 0)
            assert R % Q == r and S % Q == s
            assert R % (2*Q) or S % (2*Q)
            counts["nonzero_lift"] += 1


def peak_bounds():
    for j in range(701):
        b, p = F(1), F(j, 700)
        half = max(4*p, 4*b-3*p)
        assert half-p >= F(12, 7)*b
        assert half-2*p >= F(8, 7)*b
        if j == 400:
            assert half-p == F(12, 7)*b and half-2*p == F(8, 7)*b
        counts["half_time"] += 1
        for s in [F(1, 2), F(3, 4), F(1), F(9, 4)]:
            t = s + F((j % 37)+1, 1000)
            delta = 1/(s*s)
            assert (t*(p+1/t**2)-s*(p+delta))/(t-s) == p-s*delta/t
            assert s*(p+delta)-s*(p-delta) == 2*s*delta
            counts["mass_slope"] += 1
    for _ in range(90):
        xs = [F(rng.randrange(2, 20), 10000) for _ in range(6)] + [
            1 + F(rng.randrange(-5, 6), 10000) for _ in range(3)]
        ps = [sum(x**j for x in xs) for j in [1, 2, 3]]
        diff = ps[0]-2*ps[1]+ps[2]
        assert diff == sum(x*(1-x)**2 for x in xs)
        assert sum(x for x in xs if x < F(1, 2)) <= 4*diff
        assert all((1-x)**2 <= 2*diff for x in xs if x >= F(1, 2))
        counts["three_moments"] += 1

def exact_examples():
    # Fixed residual length, three symmetric variables only. No Wilson claims.
    for j, p in product(range(1, 6), [F(1), F(5, 4)]):
        levels = [p]*j+[F(2, 3), F(1, 2), F(0), F(0)]
        for x, y, t in product([F(1), F(7, 5), F(17, 2), F(49)], repeat=3):
            def weights(s, a, b):
                return [s*(p*a*b-q*a*b) for q in levels]

            vals = weights(t, x, y)
            assert vals == weights(x, y, t) == weights(y, t, x)
            assert vals[:j] == [0]*j and vals[j]/(t*x*y) == p-F(2, 3)
            counts["exact_branch"] += 1


if __name__ == "__main__":
    pressure()
    bases()
    moment_checks()
    polynomial_checks()
    general_modulus()
    peak_bounds()
    exact_examples()
    for label, number in counts.items():
        print(label, number)
    print("total", sum(counts.values()))
