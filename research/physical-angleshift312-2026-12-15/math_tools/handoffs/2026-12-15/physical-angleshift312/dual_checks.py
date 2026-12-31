"""Independent arithmetic for (11)–(15). No third-party modules."""
from cmath import exp as cexp
from fractions import Fraction as F
from math import exp, fsum, pi, sqrt


def imaginary_parts():
    tests = 0
    for T in (30, 60, 90):
        K = 2**(12*T)
        q = T
        for lam, gamma in ((12, 12), (10, 10), (10, 5), (8, 7), (12, 3)):
            r = F(1, T**6*2**((12-lam)*T))
            B = F(2**(gamma*T), T**6)
            R = T**4*K*r
            M = T**4*K/B
            assert B <= K*r and 1 < r*B
            assert M/R == 1/(r*B)
            assert K*r/M == F(2**((lam+gamma-12)*T), T**16)
            for sign in (-1, 1):
                k = K*sign
                for sa in (-1, 0, 1):
                    a = 2*k + sa*R
                    for direction in (-1, 1):
                        for mult in (2*M, 7*K):
                            ell = a - direction * mult
                            for v in (-F(T, B), F(T, B)):
                                for x in (-T*r, -r, r, T*r):
                                    for y in (F(0), direction*r/2, direction*r):
                                        def imag_z(x):
                                            den = (1+x)**2 + y**2
                                            return (y*(1+x) - x*y) / den
                                        d0 = (1+x)**2+y**2
                                        d1 = (1+x+v)**2+y**2
                                        direct = (a*imag_z(x)-ell*imag_z(x+v))/(2*q)
                                        cleared = y*((a-ell)*d0+a*(d1-d0))/(2*q*d0*d1)
                                        assert direct == cleared and direct >= 0
                                        if abs(y) == r:
                                            assert direct > M*r/(4*q)
                                        tests += 1
    return tests


def discrete_plancherel():
    # z([-10r,10r]) lies in (-1/2,1/2). Parseval of the zero extension on
    # this unit interval tests the continuous change-of-variable factor.
    tests = 0
    worst = 0.0
    for k, q, r in ((57, 13, 0.012), (2041, 19, 0.026), (-526, 17, 0.017)):
        grid = []
        expected = []
        incorrect = []
        N = 1300
        dx = 20*r/N
        for i in range(N):
            x = dx*(i+0.5)-10*r
            g = exp(-x*x/(2*r*r))/(sqrt(2*pi)*r)
            Q = (1.1*cexp((1.3+8j)*x)+0.4j*cexp((-0.2-19j)*x)
                 +0.09*cexp((0.1+55j)*x))
            w = dx*sqrt(g)*Q*cexp(-2j*pi*k*x/q)
            grid.append((w, x/(1+x)))
            expected.append(dx*g*abs(Q)**2*(1+x)**2)
            incorrect.append(dx*g*abs(Q)**2)
        mass = fsum(abs(sum(w*cexp(2j*pi*n*z) for w,z in grid))**2
                    for n in range(-260,261))
        error = abs(mass-fsum(expected))
        assert error < 1e-11 and abs(mass-fsum(incorrect)) > 1e-5
        tests += 1
        worst = max(worst, error)
    return tests, worst


def run():
    print("dual rational phase checks", imaginary_parts())
    tests, err = discrete_plancherel()
    print("dual Parseval tests", tests, "max absolute error", err)


if __name__ == '__main__':
    run()
