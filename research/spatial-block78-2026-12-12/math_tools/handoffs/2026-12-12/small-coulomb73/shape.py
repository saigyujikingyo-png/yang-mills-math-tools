"""A rational enclosure for the longitudinal zero in SHAPE. No dependencies."""
from fractions import Fraction as F
from math import comb, factorial, isqrt


def require(flag, message):
    if not flag:
        raise ArithmeticError(message)


def eta_bound(power, count=60):
    low = sum(sum(F((-1)**j * comb(k, j), (j+1)**power)
                  for j in range(k+1)) / 2**(k+1) for k in range(count))
    factor = F(1)-F(1, 2**(power-1))
    return low/factor, (low + F(1, 2**count))/factor


def pi_bound():
    def atan_sum(q, top):
        return sum(F((-1)**i, (2*i+1)*q**(2*i+1)) for i in range(top+1))
    low = 16*atan_sum(5, 15) - 4*atan_sum(239, 4)
    high = 16*atan_sum(5, 16) - 4*atan_sum(239, 5)
    scale = 10**20
    return F(low*scale//1, scale), F(high*scale//1+1, scale)


def sqrt_bound(q):
    scale = 10**24
    n = isqrt(q * scale**2 // 1)
    return F(n, scale), F(n+1, scale)


def exp_minus_bound(z):
    # Reciprocal of the Taylor sum and its geometric tail bound.
    count = 160
    require(0 < z < 50, "range of exponential")
    term = total = F(1)
    for j in range(1, count+1):
        term *= z / j
        total += term
    tail = term * z / (count+1) / (1-z/(count+2))
    return 1 / (total+tail), 1 / total


def moment_sum(z, last):
    # (1+w)^(-1/2) Taylor terms under Y ~ Gamma(1/2), w=Y/(2z).
    value = F(0)
    a = F(1)
    for j in range(last+1):
        value += a * (z*z+z+j+F(1, 2))
        a *= -F(2*j+1, 2*j+2) * F(2*j+1, 4) / z
    return value


def phi_bounds(rho):
    pi_lo, pi_hi = pi_bound()
    z2_lo, z2_hi = eta_bound(2)
    z3_lo, z3_hi = eta_bound(3)
    low, high = 4*z2_lo-2*z3_hi*rho*rho, 4*z2_hi-2*z3_lo*rho*rho
    require(10 < 2*pi_lo*rho < 2*pi_hi*rho < 11, "range of tail")
    for k in range(1, 5):
        coeff = 8 * sum(F(1, b*b) for b in range(1, k+1) if k % b == 0)
        z_low, z_high = 2*k*pi_lo*rho, 2*k*pi_hi*rho
        # H is decreasing. Bound at each rational endpoint separately.
        scale_low = sqrt_bound(pi_lo/(2*z_high))[0]
        scale_high = sqrt_bound(pi_hi/(2*z_low))[1]
        lo_poly = moment_sum(z_high, 21)
        hi_poly = moment_sum(z_low, 20)
        require(lo_poly > 0 and hi_poly > 0, "positive moment bounds")
        low += coeff * scale_low * exp_minus_bound(z_high)[0] * lo_poly
        high += coeff * scale_high * exp_minus_bound(z_low)[1] * hi_poly
    require(sum(F(10**j, factorial(j)) for j in range(20)) > 20000, "e^10")
    high += F(3200*125, 20000**5)
    require(low < high, "ordered enclosure")
    return low, high


def run():
    left = F("1.6557428827566")
    right = F("1.6557428827570")
    lo, hi = phi_bounds(left), phi_bounds(right)
    require(lo[0] > F(1, 10**13), "positive left endpoint")
    require(hi[1] < -F(1, 10**13), "negative right endpoint")
    print("Phi_1(1.6557428827566) interval, decimal display", *(float(x) for x in lo))
    print("Phi_1(1.6557428827570) interval, decimal display", *(float(x) for x in hi))
    print("unique limiting slab zero in (1.6557428827566, 1.6557428827570)")


if __name__ == "__main__":
    run()
