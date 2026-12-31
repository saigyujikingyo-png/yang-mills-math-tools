"""Exact finite checks of the two binomial filters in Filter.md."""
from fractions import Fraction as F
from math import comb, factorial, lcm


HIGH = F(1023, 1024)
LIMIT = F(578, 579)
LOW = F(1, 4)
TOP = F(3, 4)


def clip(p):
    return min(F(1), max(F(0), 2 * p - F(1, 2)))


def smooth(p):
    r = clip(p)
    return r**2 * (3 - 2*r)


def threshold(u):
    return lambda p: F(p >= u)


def constants():
    upper_e2 = sum(F(2**j, factorial(j)) for j in range(7))
    upper_e2 += F(2**7, factorial(7)) / (1 - F(2, 8))
    assert upper_e2 < 8 and 1 + 2*upper_e2 < 17 < 2**5
    v = F(1, 2**12)
    assert upper_e2 / 2**16 <= v and (2*(1+v))**4*v <= F(1, 2)**4
    assert 5*F(1, 16) - 2 < -1
    for z in (F(16, 17), F(17, 16)):
        gap = (z-1)**2 / (2*max(1, z))
        assert gap >= F(1, 578) and 1 / (1+gap) <= LIMIT < HIGH
    for z in (F(8, 7), F(4, 3)):
        assert z*(2-z) >= 1/z
    assert F(13, 16) < HIGH and F(13, 3)*F(1, 7) == F(13, 21)


def shift():
    tests = 0
    for n in range(1, 257):
        m = n//16
        for j in range((3*n+3)//4):
            assert j+m < F(13*n, 16) < n*HIGH
            # The worst odds of failure/success are 1/7. Clear denominators.
            assert comb(n, j)*3**m <= comb(n, j+m)*13**m
            tests += 1
    return tests


def law(n, p):
    a, b = p.numerator, p.denominator
    return [comb(n, j)*a**j*(b-a)**(n-j) for j in range(n+1)], b**n


def expectation(values, weights, total):
    return sum(v*w for v, w in zip(values, weights)) / total


def probabilities():
    tests = 0
    grid = {F(j, 32) for j in range(33)} | {LIMIT, HIGH, F(4095, 4096)}
    for n in (*range(1, 35), 47, 48, 49, 63, 64, 65, 113, 256, 1025):
        linear = [clip(F(j, n)) for j in range(n+1)]
        cubic = [smooth(F(j, n)) for j in range(n+1)]
        for p in sorted(grid):
            w, total = law(n, p)
            assert sum(w) == total
            high_loss = sum(w[:(1023*n+1023)//1024])
            low_loss = sum(w[:(3*n+3)//4])
            if p <= LIMIT:
                assert high_loss >= (1-LIMIT/HIGH)*total
            if p >= F(7, 8):
                assert low_loss <= F(13, 21)**(n//16)*high_loss
            error = expectation(linear, w, total) - clip(p)
            assert n*error**2 <= 4*p*(1-p)
            error = expectation(cubic, w, total) - smooth(p)
            assert n*abs(error) <= 12*p*(1-p)
            tests += 1
    return tests


def value(coeff, z):
    out = 0
    for a in reversed(coeff):
        out = out*z + a
    return out


def polynomial(R, n, values):
    # Bernstein sum in powers of p via finite differences. Then use
    # B(z)^j = z^j (R-z)^((R-1)j) / (R-1)^((R-1)j).
    scale = lcm(*(v.denominator for v in values))
    diff = [int(v*scale) for v in values]
    num = [0]*(R*n+1)
    denom = scale*(R-1)**((R-1)*n)
    for j in range(n+1):
        degree = (R-1)*j
        a = comb(n, j)*diff[0]*(R-1)**((R-1)*(n-j))
        for k in range(degree+1):
            num[j+k] += a*(-1)**k*comb(degree, k)*R**(degree-k)
        diff = [y-x for x, y in zip(diff, diff[1:])]
    return num, denom


def signed_trace(R, n, num, denom):
    # z=exp(-d lambda/L), M=L/d, exp(y_k lambda)=z^(k-M).
    M = 8*R*n
    copies = 10**320
    rows = ((F(1), 1, copies), (F(1), -1, 3), (F(1, 2), 1, 1),
            (F(3, 4), -1, 4), (F(8, 7), 1, 2), (F(R+1), -1, 2))
    h = copies + F(7, 11)
    assert M-len(num)+1 >= 7*M//8
    mass = [(z, sign, mult*z**(-M)) for z, sign, mult in rows]
    D1 = sum(w for z, sign, w in mass)
    combo = sum(q*(sum(sign*w*z**k for z, sign, w in mass)-h)
                for k, q in enumerate(num) if q) / denom
    filtered = sum(w*(1-sign*value(num, z)/denom) for z, sign, w in mass)
    assert D1-h == filtered+combo


def filters():
    tests = traces = 0
    for R in (2, 3, 5, 7):
        for n in (1, 2, 4, 5, 8, 11, 16, 17, 31, 32):
            for f in (threshold(LOW), threshold(TOP), threshold(HIGH), clip, smooth):
                values = [f(F(j, n)) for j in range(n+1)]
                num, denom = polynomial(R, n, values)
                assert sum(num) == denom and not any(num[:(n+3)//4])
                norm = [abs(q) for q in num]
                assert sum(norm) <= denom*17**n
                assert value(norm, F(1, 2**16))*2**n <= denom
                for z in (F(0), F(1, 2), F(7, 8), F(1), F(8, 7), F(4, 3),
                          F(R), F(R+1)):
                    p = z*((R-z)/(R-1))**(R-1)
                    out = value(num, z)/denom
                    assert out == expectation(values, *law(n, p))
                    if z <= R:
                        assert 0 <= p <= 1 and 0 <= out <= 1
                    tests += 1
                if n in (1, 5, 16, 17):
                    signed_trace(R, n, num, denom)
                    traces += 1
    return tests, traces


if __name__ == "__main__":
    constants()
    moves = shift()
    laws = probabilities()
    points, traces = filters()
    print(f"OK constants, {moves} shifts, {laws} binomial laws, "
          f"{points} polynomial evaluations, {traces} signed traces")
