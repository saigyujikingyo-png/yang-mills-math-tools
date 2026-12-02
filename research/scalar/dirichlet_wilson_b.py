"""Exact arithmetic checks for prime-time Wilson overlaps and the cubic E projection."""

from fractions import Fraction
from math import gcd, isqrt


def prime(number):
    if number < 2:
        return False
    if number % 2 == 0:
        return number == 2
    return all(number % divisor for divisor in range(3, isqrt(number) + 1, 2))


def prime_window(level, modulus, totient):
    n = 2**level
    log_ceiling = (2 * modulus - 1).bit_length()
    root_ceiling = 1 + isqrt(n - 1)
    width = totient * (level + 2 * log_ceiling + 32) * root_ceiling
    admissible = (level >= 16 and 10 * width <= n
                  and n >= (23 * totient * log_ceiling)**2)
    return n + 8 * width, n + 10 * width, admissible


def first_prime_in_class(lower, upper, residue, modulus):
    first = lower + 1 + (residue - lower - 1) % modulus
    return next(k for k in range(first, upper, modulus) if prime(k))


def check_prime_windows():
    # The universal proof covers all sufficiently large levels. Trial division
    # checks actual prime representatives and every cross-window endpoint here.
    assert Fraction(49, 48) * (Fraction(3, 2) + Fraction(1, 256)) < Fraction(8, 5)
    for modulus, residue in ((3, 2), (4, 1), (8, 3), (15, 7)):
        assert gcd(residue, modulus) == 1
        totient = sum(gcd(k, modulus) == 1 for k in range(1, modulus + 1))
        start = next(j for j in range(16, 50) if prime_window(j, modulus, totient)[2])
        windows = [prime_window(j, modulus, totient) for j in range(start, start + 12)]
        representatives = []
        for j, (lower, upper, admissible) in enumerate(windows, start=start):
            assert admissible and 2**j < lower < upper <= 2**(j + 1)
            k = first_prime_in_class(lower, upper, residue, modulus)
            assert lower < k < upper and k % modulus == residue
            representatives.append(k)
        for (lower, upper, _), (next_lower, next_upper, _) in zip(windows, windows[1:]):
            assert upper < next_lower and next_upper <= 2 * lower
        print(f"q={modulus} a={residue} levels={start}..{start+11} "
              f"first primes={representatives[:3]}")


def check_wilson_projection():
    # Existing strong-box bounds for each of the three unnormalised weights
    # (total, low A1 and low E), divided by the free-source norm squared.
    error = Fraction(1, 100_000)
    low_e = Fraction(1, 3) - error
    high = (1 + error) - (Fraction(2, 3) - error) - low_e
    inverse_weight = (low_e + high) / low_e
    assert high == 3 * error
    assert inverse_weight == Fraction(100_006, 99_997)
    assert inverse_weight < Fraction(1_000_091, 1_000_000)

    # With V >= 125, sqrt(24/V) < 1/2. Use the unrounded low-cluster,
    # source-norm and transfer estimates of the same Wilson proof.
    delta = Fraction(3, 125 * 10**12)
    relative_leakage = Fraction(3, 10**12) * (Fraction(4000, 125) + 30)
    assert Fraction(24, 125) < Fraction(1, 2)**2
    low_multiplier = (1 - 1000 * delta) * (1 - delta * (1 + 1000 * delta))**2
    assert low_multiplier > Fraction(1, 2)
    high_over_low = 2000 * delta * (relative_leakage / (1 - relative_leakage))**2
    assert high_over_low < Fraction(2, 10**30)

    # Both functions are convex in alpha, so rational endpoints suffice.
    endpoints = (Fraction(1, 2), Fraction(1))
    overlap_row = max(alpha * inverse_weight + 1 / (Fraction(3, 2) * alpha) - 2
                      for alpha in endpoints)
    curvature_row = max(2 * alpha * inverse_weight + 1 / (32 * alpha**2) - 3
                        for alpha in endpoints)
    assert overlap_row < -Fraction(1, 7) and curvature_row < -Fraction(19, 20)
    print(f"strong-box E R,kappa <= {inverse_weight}; signed row bounds "
          f"{overlap_row} {curvature_row}")
    print("strong-box E unrounded excess <=", high_over_low, "< 2/10^30")


def check_spectral_examples():
    weight = Fraction(1, 4**12)

    def c(s):
        return weight * Fraction(1, 2)**s + (1 - weight) * Fraction(1, 8)**s

    def overlap(s):
        return c(2 * s) / c(s)**2

    def curvature(s):
        return overlap(2 * s) / overlap(s)

    # A gapped, two-atom positive spectrum. Multiplication by c(0) is one.
    assert all(overlap(s) < overlap(s + 1) for s in range(60))
    assert all(curvature(s) == c(s)**2 * c(4 * s) / c(2 * s)**3 for s in range(1, 25))
    skipped = overlap(13) / overlap(10)
    assert prime(5) and prime(13) and 5 % 4 == 13 % 4 == 1 and 13 > 2 * 5
    assert 184 < skipped < 185
    assert 54_645 < curvature(5) < 54_646 and 1 < curvature(13) < 2
    assert overlap(13) > curvature(5) * overlap(5)
    # Check the correct nested recurrence on a small prime chain.
    chain = (13, 17, 29, 53, 97)
    assert all(prime(k) and k % 4 == 1 for k in chain)
    for k, following in zip(chain, chain[1:]):
        assert k < following <= 2 * k
        assert overlap(following) <= curvature(k) * overlap(k)
    print("two-atom integer lower endpoints",
          skipped // 1, curvature(5) // 1, curvature(13) // 1)

    # Arithmetic quadrature relative to the left-end correlator, N=2^30.
    # Uses sqrt(2)<3/2, log(2)<1, pi>3 in Schoenfeld's explicit expression.
    quadrature_error = Fraction(3, 2) * 31**2 / (12 * 2**15)
    assert quadrature_error == Fraction(961, 262_144) < Fraction(1, 256)
    print("Schoenfeld quadrature coefficient <", quadrature_error)


if __name__ == "__main__":
    check_prime_windows()
    check_wilson_projection()
    check_spectral_examples()
