"""GA finite controls only. No samples or physical-limit certification."""
import math
from fractions import Fraction as Q
from itertools import product


def check_traces():
    count = 0
    for gap, multiplicity, u, frac in product(
        (0, 1e-6, .1, 1., 50., 200.),
        (1, 7, 10**6, 10**75),
        (.1, .5, .99),
        (.1, .7),
    ):
        xs = [(gap, multiplicity), (gap + 1., 5), (gap + 5., 200)]
        def F(a):
            return math.log1p(math.fsum(m * math.exp(-a * x) for x, m in xs))
        f = F(1.)
        energy = math.fsum(m*x*math.exp(-x-f) for x, m in xs)
        entropy = f + energy
        delta = (1.-u)*frac
        log_upper = -math.log(delta) + F(u) - u*f - (1.-u-delta)*gap
        assert math.log(entropy) <= log_upper + 1e-12
        assert abs((F(u) - u*f) - ((F(u) + u*57.) - u*(f+57.))) < 1e-12
        count += 1
    return count


def check_windows():
    count = 0
    for p, d in product((Q(101, 100), Q(7, 6), Q(3, 2)), (1, 2, 7, 30)):
        b = p**d
        coeff = sum(b**4*(p-1)/p**(3*i) for i in range(1, d+1))
        assert coeff == (b**4-b) * (p-1)/(p**3-1)
        assert coeff < (b**4-b)/3
        # Constant S on the new portion and arbitrary nonnegative old history.
        f0 = Q(3, 5)
        for ratio in (Q(1), (1+p)/2, p, 2*p):
            old = ratio**3*f0 if ratio < p else 0
            new = ratio**3 * (max(Q(1), ratio/p)**(-4)-ratio**(-4))/(p-1)
            upper = p**3*f0 + (p**4-1)/((p-1)*ratio)
            assert 0 <= old + new <= upper
            count += 1
    assert Q(2**4-2, 3) == Q(14, 3)
    return count


if __name__ == "__main__":
    print(f"GA: {check_traces()} heat controls, {check_windows()} window controls")
