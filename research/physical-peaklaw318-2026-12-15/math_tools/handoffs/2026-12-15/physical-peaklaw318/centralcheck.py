"""Z3 and the bandlimited central-window tests. No external inputs."""
from fractions import Fraction as Q
from math import comb, factorial, exp, sin
from itertools import product


def frequencies():
    count = 0
    # The cosine inequality used after the positive convolution in Z3.
    for j in range(-40, 41):
        c = Q(j, 40)
        prev, cur = Q(1), c
        for n in range(1, 33):
            assert 0 <= 1-cur <= n*n*(1-c)
            prev, cur = cur, 2*c*cur-prev
            count += 1
    # Six convolutions of the uniform law on [-1,1] and two derivatives.
    for r in range(3):
        for degree in range(8):
            moment = Q(0)
            for k in range(6):
                l, u = -6+2*k, -4+2*k
                for j in range(k+1):
                    a = -6+2*j
                    for b in range(6-r):
                        c = Q((-1)**j * comb(6, j) * comb(5-r, b)
                              * (-a)**(5-r-b), 64*factorial(5-r))
                        power = degree + b + 1
                        moment += c * Q(u**power-l**power, power)
            poly = [Q(int(i == 0)) for i in range(8)]
            for _ in range(6):
                poly = [sum(poly[d-i]/factorial(i+1) for i in range(0, d+1, 2))
                        for d in range(8)]
            expected = Q(0) if degree < r else (-1)**r * factorial(degree) * poly[degree-r]
            assert moment == expected
            count += 1
    return count


def real_tests():
    count = 0
    # Floating point consistency checks, not a proof of Z4 or convergence.
    for xi, j in product((0, 0.5, 1, 2), range(-2000, 2001)):
        y = j/100
        kernel = (sin(y/8)/(y/8))**6 if y else 1
        target = exp(-xi*y) if abs(y) <= 1 else 0
        assert (1-xi*y-20*y*y)*kernel <= target <= (1-xi*y+20*y*y)*kernel
        count += 1
    return count


if __name__ == "__main__":
    assert __debug__
    for run in (frequencies, real_tests):
        print(run.__name__, run(), "passed")
