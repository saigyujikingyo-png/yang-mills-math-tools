"""Finite checks for Tilt344. Python standard library only. No I/O except stdout."""

from fractions import Fraction
from math import exp, fsum, isqrt, log, pi, sqrt


def exact_tests():
    # Newton coefficients for all 1,2,3,4-point multiplicities below.
    ntests = 0
    for size in (1, 2, 3, 4):
        for base in range(1, 19):
            unnorm = [base**j for j in range(size)]
            prob = [Fraction(i, sum(unnorm)) for i in unnorm]
            moments = [sum(p**j for p in prob) for j in range(11)]
            coeff = [Fraction(1)]
            for k in range(1, 11):
                coeff.append(sum((-1)**(j-1)*moments[j]*coeff[k-j]
                                 for j in range(1, k+1))/k)
                assert (coeff[-1] > 0 if k <= size else coeff[-1] == 0)
                ntests += 1
            assert coeff[size] == Fraction(base**(size*(size-1)//2),
                                           sum(unnorm)**size)
            assert moments[3] >= moments[2]**2
    left, right = Fraction(3, 5), Fraction(7, 10)
    power = [(right**j-left**j) / (j*(right-left)) for j in (1, 2, 3)]
    assert power[0] == 1 and power[2] >= power[1]**2
    assert 1-3*power[1]+2*power[2] == -Fraction(31, 300)
    print("Newton exact", ntests, "continuous mixture",
          1-3*power[1]+2*power[2])


def coefficients(limit):
    # a[k] in product (1+z^(2j+1))^2. Durfee rectangles give theta/Pochhammer.
    # Euler recurrence by the same identity at (z^(3/2), -z^(-1/2)).
    nmax = limit // 2
    p = [1]
    shifts = []
    for j in range(1, isqrt(2*nmax)+2):
        shifts.extend(((j*(3*j-1)//2, 1 if j % 2 else -1),
                       (j*(3*j+1)//2, 1 if j % 2 else -1)))
    for k in range(1, nmax+1):
        v = 0
        for shift, sign in shifts:
            if shift > k:
                break
            v += sign*p[k-shift]
        p.append(v)
    result = []
    for k in range(limit+1):
        result.append((p[k//2] if k % 2 == 0 else 0)
                      + 2*sum(p[(k-w*w)//2]
                              for w in range(1 if k % 2 else 2, isqrt(k)+1, 2)))
    direct = [1] + [0]*512
    for odd in range(1, 513, 2):
        for _ in range(2):
            for k in range(512, odd-1, -1):
                direct[k] += direct[k-odd]
    assert result[:513] == direct
    print("integer coefficients", len(result), "direct checks", len(direct))
    return [log(v) for v in result]


GAMMA = pi/12
SLOPE = 1/8-GAMMA
TARGET = [1.0, 3/7, 73/343]


def sample(log_a, time, order, x, z=0.0, y=0.0):
    """Return V(z)/U_t for T2 and the T3 expression divided by U_t."""
    t = order*time
    delta = 1-x
    v = SLOPE-GAMMA/x**2
    w = t*v + z*sqrt(t)
    h = 0.6*t**(1/6)
    log_u = t*(SLOPE*x+GAMMA/x) + log(1 + 2**(-order) + 4**(-order))
    inc = pi/t
    tail = []
    window = []
    for label in range(3):
        mu0 = GAMMA/t + t*SLOPE - label*order*log(2)/x
        # Prove the omitted tail negligible for this finite scalar comparison.
        log_tail_bound = (mu0 + 2*t/pi - inc*len(log_a)/2 - delta*w
                          - log_u + log(delta*sqrt(t)))
        assert log_tail_bound < -36, (t, log_tail_bound)
        assert mu0 - len(log_a)*inc < w-h
        start = max(0, int((mu0-w + y/delta)/inc)-1)
        tail.append(fsum(exp(log_a[k] + (mu0-k*inc) - delta*w - log_u)
                         for k in range(start, len(log_a)) if mu0-k*inc <= w-y/delta))
        lo = max(0, int((mu0-w-h)/inc)-1)
        hi = min(len(log_a), int((mu0-w+h)/inc)+3)
        window.append(fsum(exp(log_a[k] + x*(mu0-k*inc) - log_u)
                           for k in range(lo, hi) if abs(mu0-k*inc-w) <= h))
    return [fsum(tail)*delta*sqrt(t), fsum(window)*sqrt(t)/(2*h)]


def thermal_checks():
    # The leading pressure X cancels out of the ratios in this test.
    log_a = coefficients(135000)
    print("T method V1/g  b_hat/b  P2  P3  1-3P2+2P3  exp*tail1/tail0")
    for time in (48, 96, 192):
        x = 1-0.8*time**(-0.2)
        b = 2*GAMMA/x**3
        powers = [sample(log_a, time, order, x) for order in (1, 2, 3)]
        up = sample(log_a, time, 1, x, z=1)
        down = sample(log_a, time, 1, x, z=-1)
        low = sample(log_a, time, 1, x, y=1)
        for mode in (0, 1):
            v1 = powers[0][mode]
            b_est = -1/log(up[mode]*down[mode]/v1**2)
            scale = sqrt(2*pi*b_est)
            # sample divides out U, so restore the exact U_j / U_1^j.
            p2, p3 = [TARGET[j-1] * scale*powers[j-1][mode]/(scale*v1)**j
                      for j in (2, 3)]
            res = 1-3*p2+2*p3
            ratio = [v1*sqrt(2*pi*b), b_est/b, p2, p3, res]
            if mode == 0:
                ratio.append(exp(1)*low[mode]/v1)
            print(time, ("tail", "window")[mode],
                  " ".join(f"{v:.7f}" for v in ratio))
            if time == 192:
                assert abs(ratio[0]-1) < 0.14 and abs(ratio[1]-1) < 0.3
                assert abs(p2-TARGET[1]) < 0.07 and abs(p3-TARGET[2]) < 0.07
                assert res > 0
                if mode == 0:
                    assert abs(ratio[-1]-1) < 0.25


if __name__ == "__main__":
    exact_tests()
    thermal_checks()
