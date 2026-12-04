"""Check the optimal single-bond coefficients and the polarized two-time bound."""

from fractions import Fraction as Q
from itertools import product
from math import comb


def chebyshev_u(degree, x):
    previous, current = 0, 1
    for _ in range(degree):
        previous, current = current, 2*x*current-previous
    return current


def first_root(half):
    """Bracket 1-cos(pi/H) by the sign of U_(H-1)(1-a) at its first root."""
    exact = {2: Q(1), 3: Q(1, 2)}
    if half in exact:
        return exact[half], exact[half]
    # a1 < pi^2/(2H^2) < 5/H^2, and a2 >= 8/H^2.
    low, high = Q(0), Q(5, half*half)
    assert chebyshev_u(half-1, 1-high) < 0
    for _ in range(48):
        mid = (low+high)/2
        if chebyshev_u(half-1, 1-mid) > 0:
            low = mid
        else:
            high = mid
    return low, high


def shells():
    cases = 0
    for half in range(2, 34):
        low, high = first_root(half)
        reciprocal_sum = Q(half*half-1, 3)
        # Independently expand U_(H-1)(1+u) at u=0 and check its derivative.
        assert Q(2*comb(half+1, 3), half) == reciprocal_sum
        assert reciprocal_sum*high/(1-high/2) <= 2
        rates = {Q(i, 24) for i in range(1, 24)}
        rates.update((Q(1, 10000), 1-Q(1, half**3)))
        for s in rates:
            u = (1-s)**2/(2*s)
            polynomial = chebyshev_u(half-1, 1+u)
            assert polynomial == sum(comb(half+j, 2*j+1)*(2*u)**j for j in range(half))
            fraction = half/polynomial
            at_zero = (1-s**(2*half))*(1+s)/(1-s)
            at_pi = (1-s**(2*half))*(1-s)/(1+s)
            assert fraction == 4*half*s**half/(at_zero-at_pi)
            # Both tests become harder when the inferred first root is smaller.
            assert u/(u+low) <= 1-fraction <= reciprocal_sum*low*u/(u+low)
            cases += 1
    return cases


def multiply(left, right):
    columns = list(zip(*right))
    return [[sum(a*b for a, b in zip(row, col)) for col in columns] for row in left]


def trace_product(left, right):
    return sum(x*right[j][i] for i, row in enumerate(left) for j, x in enumerate(row))


def two_time(side):
    """An ordinary periodic isotropic Ising torus of four time slices and L columns."""
    half = side//2
    states = list(product((-1, 1), repeat=4))
    nstates = len(states)
    half_weights = [2**sum(a==b for a, b in zip(st, st[1:]+st[:1])) for st in states]
    transfer = [[half_weights[i]*half_weights[j]*4**sum(a==b for a, b in zip(st, other))
                 for j, other in enumerate(states)] for i, st in enumerate(states)]
    powers = [[[int(i==j) for j in range(nstates)] for i in range(nstates)]]
    for _ in range(side):
        powers.append(multiply(powers[-1], transfer))
    partition = sum(powers[side][i][i] for i in range(nstates))

    def source(x, y, t):
        return x[t]+y[t]+x[t]*y[t]

    def insertion(times):
        result = []
        for i, x in enumerate(states):
            row = []
            for j, y in enumerate(states):
                value = transfer[i][j]
                for t in times:
                    value *= source(x, y, t)
                row.append(value)
            result.append(row)
        return result

    at_source = insertion((0,))
    mean = Q(trace_product(at_source, powers[side-1]), partition)
    before_source = [multiply(at_source, powers[r]) for r in range(side-1)]
    cosines = {4: (1, 0, -1, 0), 6: (1, Q(1, 2), -Q(1, 2), -1, -Q(1, 2), Q(1, 2))}
    rows = {}
    for n in (0, 2):
        other = insertion((n,))
        # At r=0 both factors occupy one transfer kernel.
        contact = trace_product(insertion((0, n)), powers[side-1])
        raw = [contact]+[trace_product(before_source[r-1], multiply(other, powers[side-r-1]))
                         for r in range(1, side)]
        cr = [Q(a, partition)-mean*mean for a in raw]
        def moment(j):
            return sum(c*cosines[side][j*r % side] for r, c in enumerate(cr))
        rows[n] = (moment(0)-moment(half), moment(1)-moment(half), side*cr[half])
        assert moment(half) > 0

    first = first_root(half)[0]
    low = 1/(1-first/2)
    high = low*first*Q(half*half-1, 3)
    d, x, y = rows[2]
    d_minus, x_minus, y_minus = [a-b for a, b in zip(rows[0], rows[2])]
    d_plus, x_plus, y_plus = [a+b for a, b in zip(rows[0], rows[2])]
    for norm, diff, opposite in ((d_plus, x_plus, y_plus), (d_minus, x_minus, y_minus)):
        assert opposite >= 0 and diff >= 0
        assert opposite+low*diff <= norm <= opposite+high*diff
    low_error = (d_minus-y_minus-low*x_minus)/2
    high_error = (y_minus+high*x_minus-d_minus)/2
    assert low_error >= 0 and high_error >= 0
    assert low_error+high_error == (high-low)*x_minus/2
    assert y+low*x-low_error <= d <= y+high*x+high_error
    if half == 2:
        assert d == y+2*x and low_error == high_error == 0
    else:
        assert low_error > 0 and high_error > 0


if __name__ == "__main__":
    samples = shells()
    for length in (4, 6):
        two_time(length)
    print(f"{samples} rationally enclosed Chebyshev shells and 2 exact two-time finite tori checked.")
