"""Rational zero-momentum edge and independent spatial Fourier checks for the trace."""
from fractions import Fraction as F
from math import exp, factorial, pi

import numpy as np
from scipy.integrate import quad
from scipy.linalg import eigvalsh
from scipy.special import kv

from scalar.trace_short_time_gram import strictly_positive


def moment(b):
    return F(1,b**5)-F(2,(b+1)**5)+F(1,(b+2)**5)


def pencil(r, q):
    return [[q*moment(1+i+j)-moment(2+i+j) for i in range(r)] for j in range(r)]


def kernel(b, p):
    return exp(-b*p)*(1+b*p+(b*p)**2/3)/b**5


def main():
    assert strictly_positive(pencil(3,F(385,1000)))
    assert not strictly_positive(pencil(4,F(523,1000)))
    for p in (0., .2, 1.2, 2.4):
        for b in (1., 2., 3.):
            shell = quad(lambda y: exp(-b*y)*(y*y-p*p)**2, p, np.inf)[0]/24
            if p:
                integral = quad(lambda x: x/(p*(b*b+x*x)**4), 0., np.inf,
                                weight="sin", wvar=p, epsabs=1e-13)[0]
            else:
                integral = quad(lambda x: x*x/(b*b+x*x)**4, 0., np.inf, epsabs=1e-13)[0]
            direct = 32/pi*integral
            assert abs(shell-kernel(b,p)) < 1e-12 and abs(direct-shell) < 2e-10
        d = lambda k: kernel(k,p)-2*kernel(k+1,p)+kernel(k+2,p)
        for r in (1, 3, 4):
            g = np.array([[d(1+i+j) for i in range(r)] for j in range(r)])
            h = np.array([[d(2+i+j) for i in range(r)] for j in range(r)])
            print("scaled spatial momentum, translates, maximum ratio",p,r,eigvalsh(h,g)[-1])
    remainder = quad(lambda z: z**6*exp(-z)*kv(2,z), 0., np.inf)[0]/48
    assert abs(remainder - 64/429) < 1e-12
    print("worst invariant-mass filter retention in UV", F(365,429), 1-remainder)
    print("zero-momentum window hm <= 1", 1-exp(-1)*sum(1/factorial(i) for i in range(5)))


if __name__ == "__main__":
    main()
