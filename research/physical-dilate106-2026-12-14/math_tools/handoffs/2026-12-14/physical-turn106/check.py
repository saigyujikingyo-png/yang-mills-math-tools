"""Read-only arithmetic checks for the physical-turn106 note. No input."""
from fractions import Fraction as F
from math import cos, exp, fsum, gcd, pi, sqrt
from cmath import exp as cexp


def check_periods():
    count = 0
    for p in range(1, 8):
        for q in range(2, 28):
            if gcd(p, q) != 1:
                continue
            a = pow(p, -1, q)
            b = (1 - a * p) // q
            assert a * p + b * q == 1
            Q, x = (q + 1) // 2, F(23, 17)
            tau = F(Q, q)
            T = p * x / Q
            U = x / q
            for s in (F(-1, 32), F(0), F(1, 49), F(1, 16)):
                t, h = T * (tau + s), -T * s
                V = 2 * p * x * (1 + s / tau)
                phi = 1 / (2 * p * q * (1 + s / tau)) - F(a, q)
                assert a * (t + h) + b * x == U
                assert a * (h - t) + b * x == phi * V
                assert -q * (t + h) + p * x == 0
                assert -q * (h - t) + p * x == V
                assert U * V / 2 == x * t
                # Rational complex-imaginary part of the two phase terms / (2 pi).
                for v in (F(-1, 400), F(1, 1000)):
                    den = (1 + s / tau) ** 2 + (v / tau) ** 2
                    imag_phi = -(v / tau) / (2 * p * q * den)
                    m = 371
                    for ell in (F(-2, 3), F(2 * p * p * m), F(173, 13)):
                        lhs = F(p * m, Q) * v + ell * imag_phi
                        rhs = v * (F(p * m, Q) - ell / (2 * p * Q * den))
                        assert lhs == rhs
                        count += 1
            assert F(-1, 2 * p * q) / tau == F(-1, 2 * p * Q)
    # Equation (7), including an arbitrary signed transverse shear.
    for V in (F(7, 2), F(9, 11)):
        for den in (1, 2, 5, 9):
            beta = F(7, den)
            for delta in (F(-1, 123), F(0), F(2, 35)):
                U = V * (den + delta)
                old_time, old_shift, old_y = V / 2, -V / 2, -beta
                assert old_time + old_shift == 0
                assert (old_shift - old_time, old_y) == (-V, -beta)
                assert (U / V - delta) * beta == 7
    return count


def check_sectors():
    cases = 0
    worst = 0.0
    # A Cartesian product of two independent cyclic character computations.
    # The finite geometric sums are checked before the analytic angular variation.
    for p in (1, 2, 3, 5):
        for q in range(2, 16):
            if gcd(p, q) != 1:
                continue
            a = pow(p, -1, q)
            for d in (1, 2, 5, 7):
                J = d * q
                for r, eta_num in ((0, 0), (1, d - 1), (J - 1, d // 2)):
                    eta = F(eta_num, d)
                    beta = -eta
                    theta = [(eta + k) / q for k in range(q)]
                    assert all((q * z + beta).denominator == 1 for z in theta)
                    assert all((J * z).denominator == 1 for z in theta)
                    for rho in range(J):
                        ell = 17 + eta * rho
                        assert (d * ell).denominator == 1
                        assert (ell + rho * beta).denominator == 1
                        coef = a * rho - r
                        assert (coef % q == 0) == ((rho - p * r) % q == 0)
                        # Check the exact residual exponent modulo integers.
                        residue = coef * eta / q
                        assert all(coef * z == residue + F(coef * k, q)
                                   for k, z in enumerate(theta))
                        phase_sum = sum(cexp(2j * pi * float(coef * z % 1))
                                        for z in theta) / q
                        target = (cexp(2j * pi * float(residue % 1))
                                  if (rho - p * r) % q == 0 else 0j)
                        worst = max(worst, abs(phase_sum - target))
                        cases += 1
    assert worst < 1e-13
    assert F(3, 5) + 1 * F(-3, 5) == 0 and F(3, 5).denominator != 1
    return cases, worst


def check_means():
    # Exact finite Gibbs samples. tau_q = Q/q, b_j are integer multiples of
    # log(2) times lcm(q); positivity and monotonicity can be checked rationally.
    Q = 5
    qs = list(range(Q, 2 * Q + 1))
    scale = 2520
    assert all(scale % q == 0 for q in qs)
    bands = (1, 2**1700, 2**3200, 2**4450, 2**5600)
    prob, mu = [], []
    for q in qs:
        raw = [F(c, 2 ** (i * scale * Q // q)) for i, c in enumerate(bands)]
        z = sum(raw)
        row = [w / z for w in raw]
        prob.append(row)
        mu.append(sum(i * w for i, w in enumerate(row)))
    assert all(a <= b for a, b in zip(mu, mu[1:]))
    jumps = [mu[i + 1] - mu[i - 1] for i in range(1, len(mu) - 1)]
    assert sum(jumps) <= 2 * (mu[-1] - mu[0])
    # Each exact atom on the wrong side of the neighboring mean satisfies
    # Markov's exponential tail estimate, checked against the adjacent Gibbs law.
    for i in range(1, len(qs) - 1):
        for direction in (-1, 1):
            other = i + direction
            dt = scale * Q // qs[i] - scale * Q // qs[other]
            ratios = [F(2) ** (dt * k) for k in range(len(bands))]
            mgf = sum(a * b for a, b in zip(prob[i], ratios))
            for k in range(len(bands)):
                assert prob[other][k] * mgf == prob[i][k] * ratios[k]
                tail = sum(prob[i][l] for l in range(len(bands))
                           if (l - k) * direction >= 0)
                assert tail * ratios[k] <= mgf
    return len(jumps)


def check_gaussian():
    # Midpoint quadrature on [-9,9] after scaling w=s*sqrt(K).
    # Trials include a genuinely negative term in (11).
    worst = 0.0
    n = 16000
    for K, db, dw in ((1, 0, 0), (4, 2, -5), (9, -2, 11),
                      (25, 10, 5 * pi), (16, -1.5, -2)):
        step = 18 / n
        def integrand(w):
            return exp(-w * w - db * w / sqrt(K)) * cos(dw * w / sqrt(K))
        numerical = step / sqrt(pi) * fsum(integrand((i + 0.5) * step - 9)
                                           for i in range(n))
        formula = exp((db * db - dw * dw) / (4 * K)) * cos(db * dw / (2 * K))
        worst = max(worst, abs(numerical - formula))
        if K == 25:
            assert numerical < -0.2
    assert worst < 1e-12
    return worst


def check_scales():
    # With A=0, E=Q^4 and H=Q^3 up to fixed factors,
    # threshold M=H^2/N, m=Q M and K=M^2/H (suppress kappa).
    count = 0
    for Q in (8, 32, 128, 512, 2048):
        E, H = Q**4, Q**3
        for J in (1, 2, 4, 8):
            N = Q // J
            M = F(H**2, N)
            m = Q * M
            K = M**2 / H
            assert m**2 == J**2 * E**3
            assert H**2 / K == F(N**2, H) <= F(1, Q)
            assert M / K * F(H, N) == 1
            assert K / H >= Q**4
            assert F(Q * H**2, m) == N
            count += 1
    return count


def check_narrow_band():
    cases = 0
    # Extremal phase signs for the moving edges of the narrow band.
    c = F(1, 64)
    for tau in (F(1, 2), F(5, 8), F(1)):
        for e in range(2, 45):
            frac = F(1, 2**e)
            for du in (-1, 0, 1):
                for dv in (-1, 0, 1):
                    u, v = du * c * frac, dv * c * frac
                    den = (1 + u / tau)**2 + (v / tau)**2
                    for sign in (-1, 1):
                        edge = 1 + sign * frac
                        slope = 1 - edge / den
                        assert -sign * slope >= frac / 2
                        cases += 1
    # Exact squares in frequency units with fixed factors suppressed.
    for j in (4, 6, 10):
        E = 2 ** (4 * j)
        for q_exp in range(2, j + 1, 2):
            Q = 2**q_exp
            H = E // Q
            for J in (1, 2):
                N = Q // J
                for k in (2, 3, 4):
                    m = E**k
                    M = m // Q
                    root = 2 ** (2 * j * (k + 1) - q_exp)
                    assert root**2 == M * H
                    f = max(F(H**2, N), F(root))
                    assert Q * f == max(J * E**2 // Q**2, root * Q)
                    f *= 256
                    gamma, kappa = 64, F(1, 128)
                    r, height = c * f / M, gamma * H / f
                    assert height <= r
                    assert kappa * f**2 / H * r**2 >= kappa * c**2 * 256**4 * H
                    cases += 1
    return cases


if __name__ == "__main__":
    periods = check_periods()
    sectors, fourier = check_sectors()
    jumps = check_means()
    gaussian = check_gaussian()
    scales = check_scales()
    narrow = check_narrow_band()
    print(f"period_phase_cases={periods} sector_cases={sectors} interior_means={jumps}")
    print(f"scales={scales} narrow={narrow} fourier_abs_error={fourier:.3g} gaussian_abs_error={gaussian:.3g}")
    print("PASS")
