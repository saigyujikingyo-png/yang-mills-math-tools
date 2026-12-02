"""Deterministic finite-volume checks of the Cartan-background Wilson Hessian."""

from itertools import combinations_with_replacement, product
from math import asinh, cos, erfc, exp, pi, sin, sinh, sqrt

import numpy as np
from mpmath import iv
from scipy.integrate import quad


def energy(p):
    """One real transverse oscillator has zero point energy energy(p)/2."""
    return 2*np.arcsinh(np.sqrt(np.sum(np.sin(p/2)**2, axis=-1)))


def valley(length, angle):
    n = np.moveaxis(np.indices((length,)*3), 0, -1)
    p = (2*pi/length)*n
    shifted = energy(p+np.asarray(angle)/length)
    return 2*np.sum(shifted-energy(p)), 2*shifted[0, 0, 0]


def axial_determinant(length, twist):
    """Integrate the time variable after exactly multiplying the axial modes."""
    total = 0.
    for j, k in product(range(length), repeat=2):
        spatial = sin(pi*j/length)**2 + sin(pi*k/length)**2

        def log_ratio(time_momentum):
            frequency = 2*asinh(sqrt(spatial+sin(time_momentum/2)**2))
            return np.log1p((1-cos(twist))/(2*sinh(length*frequency/2)**2))

        value, _ = quad(log_ratio, 0., pi, epsabs=2e-12, epsrel=2e-12)
        total += value
    return 2*total/pi


def continuum_coefficient(cutoff=4):
    total = -3*pi
    for n in product(range(-cutoff, cutoff+1), repeat=3):
        r2 = sum(i*i for i in n)
        if r2:
            r = sqrt(r2)
            total += pi*erfc(sqrt(pi)*r)/r + exp(-pi*r2)/r2
    omitted = (52*exp(-pi*(cutoff+1)**2)
               / (1-exp(-pi*(2*cutoff+3)))/(3*pi*pi))
    return total/(3*pi*pi), omitted


def hard_coefficient(length):
    """Interval for length/2 times the second axial derivative of the hard energy."""
    half = length//2
    values = [4*iv.sin(iv.pi*k/length)**2 for k in range(half+1)]
    squares = [v*v for v in values]
    multiplicity = [1 if k == 0 or 2*k == length else 2 for k in range(half+1)]
    result = iv.mpf(0)
    for i, j, k in combinations_with_replacement(range(half+1), 3):
        if k == 0:
            continue
        s = values[i]+values[j]+values[k]
        s2 = squares[i]+squares[j]+squares[k]
        product_s = s*(s+4)
        laplacian = ((6-s)*product_s-(s+2)*(4*s-s2))/(product_s*iv.sqrt(product_s))
        permutations = 1 if i == k else (3 if i == j or j == k else 6)
        result += permutations*multiplicity[i]*multiplicity[j]*multiplicity[k]*laplacian
    return result/(3*length)


def main():
    iv.dps = 25
    constant = 2*iv.ln(iv.sqrt(3)+2)/(iv.pi*iv.sqrt(3))
    bound = 5/(iv.pi**2*constant**6)+12/iv.pi**4
    shell = (40*iv.pi**2/6+14*iv.pi**4/90)/3
    exp_pi = iv.exp(-iv.pi)
    gamma_upper = -1/iv.pi+2/(3*iv.pi**2)*(((1+exp_pi)/(1-exp_pi))**3-1)
    assert bound < 40 and shell < 27 and gamma_upper < iv.mpf("-.297")
    assert gamma_upper+bound*shell/75**2 < iv.mpf("-.1")
    print("absolute error constants B, S, Ewald upper", bound, shell, gamma_upper)

    gamma, tail = continuum_coefficient()
    print(f"continuum gamma = {gamma:.12f}, analytic omitted sum < {tail:.2g}")
    assert abs(gamma+.30104661) < 1e-8
    gamma_two = hard_coefficient(2)
    assert gamma_two > 0
    print("L=2 hard gamma", gamma_two)
    def interval_frequency(s):
        return 2*iv.ln((iv.sqrt(s)+iv.sqrt(s+4))/2)
    terms = [interval_frequency(2+4*(j+k))-interval_frequency(4*(i+j+k))
             for i, j, k in product(range(2), repeat=3)]
    hard_two_pi = 4*(sum(terms)-interval_frequency(2))
    assert hard_two_pi < -1
    print("L=2, twist pi, interval L*hard", hard_two_pi)
    largest_upper = -1.
    for length in range(3, 75):
        coefficient = hard_coefficient(length)
        assert coefficient < iv.mpf("-.1"), (length, coefficient)
        largest_upper = max(largest_upper, float(coefficient.b))
        if length in (3, 4, 8, 16, 32, 64, 74):
            print(f"L={length} hard gamma {coefficient}")
    print("All 72 interval tests passed, largest upper endpoint", largest_upper)
    for length in (2, 4, 8, 16):
        full, soft = valley(length, (pi, 0., 0.))
        check = axial_determinant(length, pi)
        assert abs(full-check) < 3e-11
        print(f"L={length:2}  twist (pi,0,0): L*V={length*full:.9f}, "
              f"L*soft={length*soft:.9f}, L*hard={length*(full-soft):.9f}")


if __name__ == "__main__":
    main()
