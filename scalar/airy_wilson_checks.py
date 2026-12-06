"""Finite arithmetic and numerical calibration, not a mass-gap proof."""
from fractions import Fraction as F
from itertools import product


def exact_checks():
    assert (F(2, 3) * F(2, 7) - F(2, 5)**2) / 144 == F(1, 4725)
    for K in ([[2, 1], [1, 3]], [[x*y for y in [2, 1, 1, 2]] for x in [2, 1, 1, 2]]):
        n = len(K)
        Z = sum(x*x for row in K for x in row)
        A = lambda i, j, k, l: F(K[i][j]*K[k][l], Z)
        indices = list(product(range(n), repeat=4))
        u = sum(A(i,j,k,l)*A(i,l,k,j) for i,j,k,l in indices)
        d = sum((A(i,j,k,l)-A(i,l,k,j))**2/2 for i,j,k,l in indices)
        assert u+d == 1
        print('purity:', u, 'determinant loss:', d)
        if n == 4:
            assert u == 1
            for bit in (1, 2):
                affinity = sum(A(i,j,k,l)*A((i&~bit)|(k&bit),j,(k&~bit)|(i&bit),l) for i,j,k,l in indices)
                assert 1-affinity == F(9, 50)
                print('partial swap loss:', 1-affinity)
    import sympy as s
    x = s.symbols('x', positive=True)
    a = x/(x+4)
    b = s.Rational(3,2)/(x*x+4*x+6)
    assert s.cancel(1-3*a/x-a*a-s.diff(a,x)-5*x/(x+4)**2) == 0
    v = a*(3/x**2-2*b)-3*b/x-s.diff(b,x)
    assert s.cancel(v-3*(7*x*x+32*x+46)/(2*(x+4)*(x*x+4*x+6)**2)) == 0
    print('Riccati comparison algebra: passed')


def calibrate():
    import numpy as np
    from scipy.integrate import quad
    from scipy.special import ive
    print('beta, longitudinal variance, lower bound, aligned loss, uniform two-link bound')
    for beta in (1., 2.299188, 2.510363, 4., 8., 16., 32.):
        k = 6*beta
        A = ive(2,k)/ive(1,k)
        actual = 1-A*A-3*A/k
        b = 1.5/(k*k+4*k+6)
        low = beta**2*b*b*(b+3/(k+4))
        assert actual >= b-1e-12 and A/k >= 1/(k+4)-1e-12
        def pars(t):
            s = beta*np.sqrt(26+10*t)
            w = np.exp(5*beta*t+s-11*beta)*2*ive(1,s)/s*np.sqrt(max(0.,1-t*t))
            A = ive(2,s)/ive(1,s)
            return w,A,A*beta*(5+t)/s
        def integral(f):
            return quad(lambda t: pars(t)[0]*f(*pars(t)[1:]),-1,1,epsabs=1e-13,epsrel=1e-11)[0]
        Z = integral(lambda a,g:1)
        mean = integral(lambda a,g:g)/Z
        loss = integral(lambda a,g:a*a)/Z-mean*mean
        assert loss >= low-1e-12
        print(f'{beta:.6f}, {actual:.9g}, {b:.9g}, {loss:.9g}, {low:.9g}')


if __name__ == '__main__':
    exact_checks()
    calibrate()
