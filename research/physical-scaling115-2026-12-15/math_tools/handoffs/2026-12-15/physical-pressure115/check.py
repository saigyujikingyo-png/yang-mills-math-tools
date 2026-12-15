"""Offline finite arithmetic audit for the pressure estimates in round 115."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product
from math import comb, factorial
from pathlib import Path
import re


N = F(441, 8)


def documentation():
    here = Path(__file__).resolve().parent
    body = (here / "README.md").read_text(encoding="utf-8")
    labels = re.findall(r"\\tag\{P(\d+)\}", body)
    assert list(map(int, labels)) == list(range(1, 41))
    links = re.findall(r"\]\(([^)]*\.md)(?:#[^)]*)?\)", body)
    for link in links:
        assert (here / link).is_file(), link
    return len(labels), len(links)


def cutoff_and_pressure():
    cases = 0
    for x, r, m, k in product(
        [F(4, 3), F(3, 2), F(5), F(29, 4)],
        [F(9, 8), F(2), F(9), F(125)],
        [1, 4, 65],
        [1, 2, 17],
    ):
        R = (r*x-1)/(x-1)
        assert r <= R <= x*r/(x-1)
        assert (m*m)**2 / F(m**4) == 1
        # A quadratic power remainder would survive the last R^2 factor.
        assert R**2 / (r*x)**2 >= 1/x**2
        assert R**2 / (r*x)**3 <= 1/(r*x*(x-1)**2)
        # P6 absorbs the additive cost k only at the inner end of the window.
        M = 3*k*R
        for w in [M, M+1, 4*M]:
            assert w/R-k >= (1/R-k/M)*w
        cases += 1
    # At one shape a centered sample can have all its second mass outside
    # every fixed multiple of the largest positive root.
    for k in (8, 32, 128, 512):
        h = k**4
        a = F(1, k**2)
        b = (k-a)/(h-k**2-1)
        assert 0 < b < a
        assert a+(h-k**2-1)*b-F(k**2, k) == 0 and h*a*a == 1
        assert a*a+(h-k**2-1)*b*b < F(2, k*k)
        assert F(k*k, k*k) == 1 and F(1, k) > (k-1)*a
    return cases


def kernel_moments():
    def integral(lo, hi, j):
        return (hi**(j+1)-lo**(j+1))/(j+1)

    for j in range(31):
        a, b, c = F(1, 8), F(1), F(8)
        mass = (8*integral(a, b, j+1)-integral(a, b, j)
                + 8*integral(b, c, j)-integral(b, c, j+1))
        assert mass*(j+1)*(j+2) == 8**(j+2)-9+8*a**(j+2)
        if j == 0:
            assert mass == N/2
    cases = 0
    for r, A, B, h in product(
        [F(2)**i for i in range(-6, 9)],
        [-7, 0, 1], [0, 1, 3], [1, 99],
    ):
        def z(u):
            return h+A*u**3+B*u**6

        raw = z(2*r)-9*z(r)+8*z(r/2)
        assert raw == B*N*r**6
        assert z(2*r)-z(r) == 8*(z(r)-z(r/2))+raw
        cases += 1
    # For x=-d log(2), K2(x)*log(2)^2 is rational when 8 divides d.
    def scaled_kernel(d):
        assert d % 8 == 0
        return (F(2)**(-8*d)-9*F(2)**(-d)+8*F(2)**(-d//8))/(N*d*d)

    for d, dp in [(64, 64), (128, 64), (64, 128), (256, 64)]:
        assert 0 < scaled_kernel(d)-scaled_kernel(8*d)
        assert (scaled_kernel(d)-scaled_kernel(8*d)
                <= scaled_kernel(dp//8)-scaled_kernel(64*dp))
    return 31, cases, 4


def moving_boxes():
    paths = steps = 0
    # qS^2/U is the potentially large exponential cost. These examples check
    # its algebraic scaling, independently of any asymptotic layer assumption.
    k = 2
    c = F(1, 8)
    for power in (18, 21, 24):
        Q, L = F(2)**power, F(2)**(4*power+24)
        q = Q/L
        first = -power-3
        assert q*L*F(2)**first == F(1, 8)
        for j in range(first, 1):
            v = F(8)**j
            m = F(2)**((2*(power-3)+3*j)//4)
            S = m*L
            assert c*c*Q**2*v/16 < m**4 <= c*c*Q**2*v
            for shift in range(-k-2, k+3):
                R = L*F(2)**(j+shift)
                U, V, W = R**3/S**2, S, S
                cost = q*S**2/U
                assert cost <= c**2*Q**3*F(8)**(-shift)
                assert S >= R
                while V > R or W > R:
                    if V < W:
                        V, W = W, V
                    assert U*V*W == R**3 and U <= W <= V <= 2*W
                    assert q*V**2/U <= cost
                    # The other seam has time V/2 and spatial length 2U.
                    if 2*U < V/2:
                        ratio = (V-U)/U
                        assert V/(2*ratio) >= U/2
                    U, V = 2*U, V/2
                    steps += 1
                assert U == V == W == R
                paths += 1
        # Holding m^2=Q fixed at the first octave instead costs 512 Q^6.
        assert q*Q**2*L**4/(L*F(2)**first)**3 == 512*Q**6
    return paths, steps


def cancellation():
    taken = spread = 0
    for r in [F(21, 20), F(2), F(4), F(13), F(51), F(317)]:
        k = 1
        while 8**k < 2*r:
            k += 1
        for beta, beta_p, size, g in product(
            [0, F(2, 3), 3], [1, 4, 7], [1, 3, 7],
            [1/r, F(1), (1/r+r)/2, r],
        ):
            xi = -size*2*r*(beta+beta_p+1)
            xi_p = beta_p-g*(beta-xi)
            assert (beta-xi)/r <= beta_p-xi_p <= r*(beta-xi)
            assert -xi/(2*r) <= -xi_p <= -2*r*xi
            assert xi_p/8**k >= xi and 8**(k+1)*xi_p <= 8*xi
            assert xi*xi <= 4*r*r*xi_p**2
            taken += 1
        for start, stop in product(range(-50, -1), range(-6, 4)):
            if stop <= start:
                continue
            group = Counter()
            for j in range(start, stop):
                group[j-k] += 1
                group[j+k+1] -= 1
            for j in range(start-k, start+k+1):
                group[j] -= 1
            for j in range(stop-k, stop+k+1):
                group[j] += 1
            assert all(x == 0 for x in group.values())
            spread += 1
    return taken, spread


def secants_and_moments():
    count = third = 0
    values = sorted(set(F(i, j) for i in range(1, 9) for j in (1, 2, 5)))
    for tau, t, tp in combinations(values, 3):
        r, d = (tp-tau)/(t-tau), tau**-3
        q, v, vp = (r-1)/(r+1), t**-3, tp**-3
        # c=1 is the symmetric heat-law example in section 7. Other c
        # test the real ordered inequalities alone, not holomorphy.
        for c in (1, 4, 16):
            for sign in (1, -c):
                X, Y = d-sign*v, d-sign*vp
                assert X/r <= Y <= r*X
                assert abs(X-Y) <= q*(X+Y)
            assert c*(v-vp)**2 <= q*q*(4*d*d+c*(v+vp)**2)
            assert 9*c*(t-tau)**2/t**8 <= d*d+c*v*v
            assert c*(v*v-r*r*vp*vp) <= 2*(r-1)*d*v
            count += 1
    x = F(9, 5)
    new = 2*x**-6*(9*(1-1/x)**2-1)
    old = x**-5*(-2+6*(1-1/x))
    assert new == F(14, 9)*x**-6 and new/old == F(35, 27)
    # Fix c_-=32 and c_+/c_-=(T/4)^4. These realize the endpoint
    # square roots v(2)=1 and v(T)=1/(2T) in the explicit P2 bound.
    for T in map(F, range(4, 101)):
        r, a, b = T-1, F(1), 1/(2*T)
        lhs = ((a-b)**2*(r+1)**2/(r-1)**2-(a+b)**2)/4
        assert lhs == r*(a-r*b)*(a-b/r)/(r-1)**2
        assert r*b < a/2 and lhs >= 32/(128*T)
    for sample in combinations_with_replacement(range(-5, 6), 6):
        if sum(sample) or sample[-1] == 0:
            continue
        B, d = -sample[0], sample[-1]
        V, m3 = [F(sum(x**k for x in sample), len(sample)) for k in (2, 3)]
        assert V <= B*d
        assert -B*V+V**2/B <= m3 <= d*V-V**2/d
        for sign, edge in [(1, d), (-1, B)]:
            prob = F(sum(sign*x > 0 for x in sample), len(sample))
            assert prob >= V/(edge*(B+d))
        third += 1
    assert F(4, 5)*1+F(1, 5)*(-4) == 0
    assert F(4, 5)*1+F(1, 5)*16 == 4
    return count, third


def sector():
    # Algebra for the cubic majorant, including equality at y=tan(pi/4)=1.
    trials = 0
    for i, j in product(range(66), range(1, 19)):
        y = F(i, j)
        assert ((1+y*y)**3 + 4*(1-3*y*y)
                == (y*y-1)**2*(y*y+5))
        # With u=sqrt(2)*y, the real integral becomes sqrt(2) times
        # the integral of 2 y^2/(4 y^4+1). Differentiate its primitive
        # log(A/B)/8 + (atan(2y-1)+atan(2y+1))/4.
        A, B = 2*y*y-2*y+1, 2*y*y+2*y+1
        derivative = ((4*y-2)/A-(4*y+2)/B)/8
        derivative += (1/A+1/B)/4
        assert derivative == 2*y*y/(4*y**4+1)
        trials += 1
    # Endpoint jump of the arctangent sum is pi. Constants from P27.
    assert 4*2**2*F(1, 4) == 4
    assert 16/(1-F(3, 8)) == F(128, 5)
    for j in range(64):
        # Sign from the lower-half-plane Cauchy transform.
        assert 1j*(1j)**j/(1j)**(j+1) == 1
    return trials


def unequal_spectators():
    paths = steps = 0
    for e in (5, 8, 11, 14):
        L = F(2)**e
        sides = [F(8), F(27, 2), L/2, 3*L/4, L, 4*L, L*L/4, L*L/2]
        for Y, Z, s in product(sides, sides, (F(1, 4), F(1), F(5))):
            root_h = 3*L**3
            V, W, U = sorted((Y, Z, s*root_h/(Y*Z)))
            if V < 8:
                continue
            V0 = V
            budget2 = F(0)
            shortest = []
            while U > 4*V:
                shortest.append(V)
                assert (V*W)**3 <= (s*root_h)**2
                X, left = 4*U/V, 2*U/V
                ratio = (U-left)/(X-left)
                assert ratio == V/2-1 and V/ratio >= 2
                assert (X*W)**2 == 16*s*s*root_h**2/V**4
                budget2 += V**-4
                assert U*V*W == (U/2)*(2*V)*W
                V, W, U = sorted((2*V, W, U/2))
                steps += 1
            assert U <= 4*V and V*W*U == s*root_h
            assert all(y >= 2*x for x, y in zip(shortest, shortest[2:]))
            assert budget2 <= F(32, 15)/V0**4
            paths += 1
    return paths, steps


def adjacent_layers():
    # log 2 = 2 atanh(1/3). The omitted positive terms have ratio < 1/9.
    log_lower = sum(2*F(1, 3)**(2*k+1)/(2*k+1) for k in range(6))
    log_upper = log_lower+F(9, 8)*2*F(1, 3)**13/13
    assert F(693, 1000) < log_lower < log_upper < F(694, 1000)
    # Machin's identity and alternating terms, using exact rational tangents.
    tangent = F(1, 5)
    for _ in range(2):
        tangent = 2*tangent/(1-tangent*tangent)
    assert (tangent-F(1, 239))/(1+tangent/239) == 1
    pi_lower = 16*(F(1, 5)-F(1, 5)**3/3)-F(4, 239)
    assert pi_lower > F(314, 100)
    x = F(314, 100)**2/(2*F(694, 1000))
    assert sum(x**j/factorial(j) for j in range(32)) > 1152
    mean_numerator = (5*(8-1)-F(7, 4)*(16-1))/8
    assert mean_numerator == F(35, 32)
    assert 4*mean_numerator/F(693, 1000)*(1+F(3, 1151)) < F(19, 3)
    # The two geometric tail factors in P38.
    assert 4*F(21, 2)*F(1, 8)/(1-F(1, 8)) == 6
    assert F(3, 2)*F(1, 2)/(1-F(1, 2)) == F(3, 2)
    cases = 0
    for j, v, t in product(
        range(-13, 14), [F(a, 16) for a in range(16, 33)],
        [F(1, 5), F(1), F(7, 3)],
    ):
        c = F(2)**j
        u = c*v
        slope = (2-v)+(v-1)/8
        assert slope == (15-7*v)/8
        assert 0 < u**-3 <= slope/c**3
        # Substitute r=sqrt(2)*u, and remove the common factor 1/(pi*t^2).
        lhs = 4*8*c**6*v**5*(slope/c**3)/(t**4+4*u**4)
        rhs = 8*c**3*v**5*slope/(u**4+t**4/4)
        assert lhs == rhs
        cases += 1
    return cases


def extremal_law():
    # Section 7. All coefficients and subdivisions are integer operations.
    n, X = 129, 150**4//3
    j = n+1
    assert j % 2 == 0 and 4*X < (j+1)*(3*j)*(3*j+1)*(3*j+2)
    fact = factorial(3*n-1)
    a = [0] + [
        (4+(-4)**k)*X**k*factorial(n-k)*(fact//factorial(3*k-1))
        for k in range(1, n+1)
    ]
    # Check the conversion against the monomial coefficients.
    for k in range(1, n+1):
        assert (a[k]*comb(n, k)*factorial(k)*factorial(3*k-1)
                == factorial(n)*fact*(4+(-4)**k)*X**k)
    b = [sum(comb(i, k)*a[k] for k in range(i+1)) for i in range(n+1)]

    def subdivide(values, depth):
        if min(values) >= 0:
            return 1, depth
        assert depth < 32 and min(values[0], values[-1]) >= 0
        old = values
        left, right = [], []
        for k in range(n+1):
            left.append(values[0] << (n-k))
            right.append(values[-1] << (n-k))
            values = [x+y for x, y in zip(values, values[1:])]
        assert left[-1] == right[-1]
        right.reverse()
        # Evaluate the old polynomial at 1/4, 3/4 and both new ones at
        # their midpoints, retaining the factor 2^n on the new halves.
        for new, num in ((left, 1), (right, 3)):
            assert sum(comb(n, k)*new[k] for k in range(n+1)) == sum(
                comb(n, k)*old[k]*num**k*(4-num)**(n-k) for k in range(n+1)
            )
        nl, dl = subdivide(left, depth+1)
        nr, dr = subdivide(right, depth+1)
        return nl+nr, max(dl, dr)

    result = subdivide(b, 0)
    assert result == (17, 14)
    # Bounding the Gaussian tails for all R >= 150. Use 3 < pi < 4.
    assert sum(F(9**k, factorial(k)) for k in range(35)) > 8000
    assert 2-F(15, 6*5) >= F(3, 2)
    assert 2-F(28, 24*25) >= F(3, 2)
    assert F(3, 2*25) == F(3, 50)
    assert F(32, 3) < F(33, 10)**2 and 4*150 < 25**2
    assert F(33, 10)+F(4*25, 8000) < F(34, 10)
    moments = F(1, 3)+F(8, 9)+F(80, 81)
    assert moments**2*F(4, 3)/4 < 4
    assert 1-F(2, 150)-(8+F(5, 300))*F(10, 8000) > F(95, 100)
    assert 4*F(95, 100) > F(34, 10)
    return result


def run():
    for check in (
        documentation, cutoff_and_pressure, kernel_moments, moving_boxes,
        cancellation, secants_and_moments, sector, unequal_spectators,
        adjacent_layers, extremal_law,
    ):
        print(check.__name__, check())
    print("All finite checks passed.")


if __name__ == "__main__":
    run()
