"""Independent positive-integral, light-cone and short-distance checks."""
from fractions import Fraction as F
from math import comb, cosh, exp, factorial, log, sqrt

import numpy as np
from scipy.integrate import quad
from scipy.linalg import eigvalsh
from scipy.special import kv

from scalar.trace_short_time_gram import strictly_positive


def tail(z):
    return .5*z*z*kv(2, z) if z else 1.


def angular_segment(mass, momentum, tau, time_limit):
    """Integrate real Euclidean time after angular averaging; keep all angular orders."""
    energy = np.hypot(mass, momentum)
    def radial(t):
        start = sqrt(max(0., t*t-tau*tau))
        def integrand(y):
            if momentum*y == 0:
                return y*y*exp(-t*energy)
            velocity = momentum*y
            return y*(-np.expm1(-2*velocity))*exp(velocity-t*energy)/(2*momentum)
        return quad(integrand, start, t, epsabs=1e-13)[0]
    return .5*mass**4*quad(radial, 0, time_limit,
                            points=[tau] if time_limit > tau else None)[0]


def truncated(mass, momentum, tau, time_limit, max_order):
    energy = np.hypot(mass, momentum)
    def integrand(t):
        a = sqrt(max(t*t-tau*tau, 0.))
        return sum((t**(2*j+3)-a**(2*j+3))*momentum**(2*j) /
                   (2*factorial(2*j+1)*(2*j+3)) for j in range(max_order+1)) * exp(-t*energy)
    val = quad(integrand, 0., time_limit, points=[tau] if time_limit > tau else None)[0]
    return mass**4*val


def short_entry(k):
    # 640 integral_0^1 t^3/(k+t)^12 dt; expand t=(k+t)-k.
    return 640*sum(F(comb(3, j)*(-k)**(3-j), j-11) *
                   (F(1, (k+1)**(11-j))-F(1, k**(11-j))) for j in range(4))


def main():
    for mass, momentum in ((0., 2.), (.25, 0.), (1., 0.), (1., 1.), (2., 3.)):
        tau = 1.
        target = 1-tail(tau*mass)
        ordered = [truncated(mass, momentum, tau, 3., order) for order in (0, 1, 2, 4, 8)]
        exact_segment = angular_segment(mass, momentum, tau, 3.)
        assert min(np.diff(ordered)) >= -1e-13 and ordered[-1] <= exact_segment+1e-11
        assert exact_segment <= target+1e-11
        if mass:
            # An independent direct integral in the rest frame; a convergent time cutoff.
            near_full = angular_segment(mass, momentum, tau, 240. if mass < 1. else 100.)
            assert abs(near_full-target) < 2e-8
        print("mass, momentum, J=0, finite cone, scalar multiplier",
              mass, momentum, ordered[0], exact_segment, target)
    assert short_entry(1) == F(227, 528)
    for size, lower in enumerate((F(42,100), F(133,1000), F(35,1000),
                                  F(10,1000), F(37,10000), F(14,10000)), start=1):
        g = [[F(1, (1+i+j)**8) for i in range(size)] for j in range(size)]
        a = [[short_entry(1+i+j) for i in range(size)] for j in range(size)]
        assert strictly_positive([[a[i][j]-lower*g[i][j] for j in range(size)]
                                  for i in range(size)])
        print("trace translates",size,"smallest J=0 score",
              eigvalsh(np.array(a, dtype=float), np.array(g, dtype=float))[0])
    density = lambda z: z**6*kv(1, z)
    normal = quad(density, 0, np.inf)[0]
    residual = quad(lambda z: density(z)*tail(z), 0, np.inf)[0]/normal
    assert abs(normal-384) < 1e-9 and abs(residual-1/14) < 1e-12
    print("trace fraction with all orders",1-residual,"first local term",short_entry(1))


if __name__ == "__main__":
    main()
