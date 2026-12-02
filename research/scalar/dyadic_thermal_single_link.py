"""Exact 12-slice spectral multiplier and SU(2) one-link moment bounds for V_h G_1."""

from fractions import Fraction as F
from functools import cache
import json

if __package__:
    from .energy_range_affine import gain_time_coefficients, multiply
    from .energy_range_loop_bound import bessel_upper, round_up
else:
    from energy_range_affine import gain_time_coefficients, multiply
    from energy_range_loop_bound import bessel_upper, round_up


SIMPLE = F(1728, 3125)
MULTIPLIER = F('0.5474962521')


def gain_kernel(x):
    return 16*x**2*(1-x)**3*(1-x**5)/(1+x**12)


def log_derivative(x):
    return 2/x-3/(1-x)-5*x**4/(1-x**5)-12*x**11/(1+x**12)


def check_spectral_multiplier():
    weights = gain_time_coefficients(1)
    polynomial = [0]*13
    for k, coefficient in enumerate(weights):
        polynomial[k] += coefficient
        polynomial[12-k] += coefficient
    factorized = multiply(multiply([0, 0, 16], [1, -3, 3, -1]), [1, 0, 0, 0, 0, -1])
    assert polynomial == factorized + [0]*(13-len(factorized))
    assert 16*F(2, 5)**2*F(3, 5)**3 == SIMPLE
    low, high = F('0.3941602171671'), F('0.3941602171672')
    assert log_derivative(low) > 0 > log_derivative(high)
    envelope = 16*high**2*(1-low)**3*(1-low**5)/(1+low**12)
    assert F('0.5474962520970') < gain_kernel(low) <= envelope < MULTIPLIER < SIMPLE


def check_thermal_pairing():
    # Direct trace on four states, including a degeneracy and nonzero diagonals.
    eigenvalues = (F(1), F(1), F(2, 3), F(1, 5))
    field = ((2, -1, 3, 0), (-1, -4, 1, 2), (3, 1, 0, -1), (0, 2, -1, 3))
    z = sum(t**12 for t in eigenvalues)
    moments = [sum(t**(12-k)*s**k*field[i][j]**2 for i, t in enumerate(eigenvalues)
                   for j, s in enumerate(eigenvalues))/z for k in range(6)]
    atoms = []
    for i, t in enumerate(eigenvalues):
        for j in range(i, len(eigenvalues)):
            s = eigenvalues[j]
            mass = (t**12 if i == j else t**12+s**12)*field[i][j]**2/z
            atoms.append((s/t, mass))
    for k, w in enumerate(moments):
        assert sum(m*(x**k+x**(12-k))/(1+x**12) for x, m in atoms) == w
    variance = moments[1]-2*moments[2]+moments[3]
    assert variance == sum(m*x*(1-x)**2*(1+x**8)/(1+x**12) for x, m in atoms)
    raw = 16*(moments[2]-3*moments[3]+3*moments[4]-moments[5])
    assert sum(m*gain_kernel(x) for x, m in atoms) == raw <= MULTIPLIER*moments[0]


@cache
def link_moments(r):
    """Enclose A=I2/I1 and B=1-3A/r at a fixed rational conditional field strength."""
    if not r:
        return F(0), F(0), F(1, 4), F(1, 4)
    assert r > 0
    low, high = F(0), r/50
    for nu in range(23, 0, -1):
        low, high = r/(2*(nu+1)+r*high), r/(2*(nu+1)+r*low)
    high = min(F(1), high)
    assert low <= high == bessel_upper(r)
    return low, high, 1-3*high/r, 1-3*low/r


def shifted_budget(beta, shift):
    """Enclose E[(F-shift)^2] on each allowed conditional angle and field strength."""
    grid = sorted({F(0), F(4), F(5), F(6)}
                  | {4+F(1, 2**k) for k in range(1, 17)}
                  | {6-F(1, 2**k) for k in range(1, 17)})
    assert len(grid)-1 == 35 and shift >= 0
    upper = F(0)
    for low, high in zip(grid, grid[1:]):
        a_low, _, b_low, _ = link_moments(beta*low)
        _, a_high, _, b_high = link_moments(beta*high)
        min_cosine = (low*low-24)/(2*low) if low > 4 else F(-1)
        for u in (min_cosine, F(1)):
            scale = (4*u*u-1)/3
            b = b_high if scale >= 0 else b_low
            a = a_low if u >= 0 else a_high
            bound = (1-u*u)/3 + scale*b - 2*shift*u*a + shift**2
            upper = max(upper, bound)
    return upper


def main():
    check_spectral_multiplier()
    check_thermal_pairing()
    rows = []
    cases = ((F(31, 400), None), (F(1, 8), None), (F('2.299188'), F(5, 216)),
             (F('2.510363'), F(7, 325)))
    for beta, shift in cases:
        _, a_high, _, b_high = link_moments(6*beta)
        row = {'beta': str(beta), 'one_link_W0_upper': round_up(b_high, 12),
               'simple_multiplier_upper': round_up(SIMPLE*b_high),
               'refined_multiplier_upper': round_up(MULTIPLIER*b_high),
               'two_link_W1_upper_on_gain': round_up(F(27, 16)*a_high**2)}
        if shift is not None:
            budget = shifted_budget(beta, shift)
            assert budget < b_high
            row.update(shift=str(shift), shifted_W0_upper=round_up(budget, 12),
                       shifted_gain_upper=round_up(MULTIPLIER*budget))
        rows.append(row)
    print(json.dumps({'certified_multiplier': str(MULTIPLIER), 'couplings': rows}, indent=2))


if __name__ == '__main__':
    main()
