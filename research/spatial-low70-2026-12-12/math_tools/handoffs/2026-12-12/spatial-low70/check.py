"""Independent finite consistency tests. No Wilson sampling or network access."""
from fractions import Fraction as Q
from itertools import product
from math import exp, log, log1p, pi, sin, sinh, cosh, sqrt
from pathlib import Path
import re
import numpy as np


def require(ok, details):
    if not ok:
        raise ArithmeticError(details)


def gaussian_moment(n):
    if n & 1:
        return 0
    a = 1
    for k in range(1, n, 2):
        a *= k
    return a


def conditional_shift():
    """The last two coordinates are high. A term with two low inputs is retained."""
    # P=x^3+2 x^2 y-3xyz. v=(x^2,2x^2,-3xy). u=(0,0,-3xy).
    # High Jacobian is unit triangular. The quadratic term after substitution is
    # 9x^2 y^2/2. First-order remainder is x^3+2x^2 y.
    checks = 0
    for j in range(-13, 14):
        x = Q(j, 7)
        direct = (x**6 + 4*x**4 + 9*x**2) / 2
        after = 9*x*x / 2 + (x**6 + 4*x**4) / 2
        require(after == direct, (x, direct, after))
        for y, z in product(range(-2, 3), repeat=2):
            t = Q(-5, 17)
            v = -3*x*y
            p = x**3 + 2*x*x*y - 3*x*y*(z + t*v)
            lhs = t*p - ((z+t*v)**2 - z*z)/2
            rhs = t*(x**3 + 2*x*x*y) + t*t*9*x*x*y*y/2
            require(lhs == rhs, (x, y, z))
            checks += 1
    direct_eq = Q(gaussian_moment(6)+4*gaussian_moment(4)+9, 2)
    require(direct_eq == 18 and direct_eq != Q(gaussian_moment(6)+9, 2), direct_eq)
    return checks, direct_eq


def rare_top():
    """Tiny relative trace weight does not certify the spectral maximum."""
    n = 100000
    # Trace e^{-K}(n+1) compared with ne^{-K}+1, K=3.
    delta = (exp(3.)-1)/(n+1)
    require(delta < .0002, delta)
    require(1-exp(-1) > .63, 'missed isolated top')
    return delta


def logdet_identity():
    """Four-dimensional scalar log determinant by momentum and by time product."""
    shapes = [(4, 5, 6, 7), (4, 4, 4, 11), (5, 7, 7, 13), (7, 8, 9, 10)]
    errs = []
    for dims in shapes:
        s = [4*np.sin(pi*np.arange(L)/L)**2 for L in dims]
        total = sum(np.ix_(*s))
        reference = np.log(total[total > 0]).sum()
        for t in range(4):
            spatial = sum(np.ix_(*(s[i] for i in range(4) if i != t)))
            w = 2*np.arcsinh(np.sqrt(spatial[spatial > 0])/2)
            T = dims[t]
            rhs = 2*log(T) + T*w.sum() + 2*np.log(-np.expm1(-T*w)).sum()
            errs.append(abs(reference-rhs)/float(reference))
    require(max(errs)<5e-15, errs)
    return len(errs), max(errs)


def reciprocal_sum(a, n=24):
    """Sum over the first winding direction analytically and subtract the continuum tail."""
    # Use the difference only, the transverse term missing from both values cancels.
    x,y,z = a
    v = 2*pi*pi/(45*x**4)*.5
    for i,j in product(range(-n,n+1), repeat=2):
        if not (i or j):
            continue
        r = sqrt((i*y)**2+(j*z)**2)
        e = exp(-2*pi*r/x)
        v += (e/(pi*x*r**3*(1-e))+2*e/(x*x*r*r*(1-e)**2))
    return v


def casimir_fast(a, n=24):
    # Exact (positive) two-dimensional inverse-cube lattice sum by one Poisson step.
    # The Bessel K_1 terms are evaluated with the integral, truncated at t=8.
    x,y,z = a
    if z < y:
        y,z = z,y
    u,wt = np.polynomial.legendre.leggauss(80)
    ch = np.cosh(4*(u+1))
    base = 2*1.2020569031595942854/y**3 + 2*pi**2/(3*y*z*z)
    for k in range(1, 10):
        for j in range(1, 10):
            alpha = 2*pi*k*j*z/y
            bessel = 4*wt.dot(ch*np.exp(-alpha*ch))
            base += 16*pi*k*bessel/(y*y*j*z)
    return reciprocal_sum((x,y,z),n) + base/(2*pi*x)


def thermal(K, a, n=23):
    p = np.arange(-n, n+1)
    p2 = sum(np.ix_(*[(p/x)**2 for x in a]))
    f = -np.log(-np.expm1(-2*pi*K*np.sqrt(p2[p2 > 0])))
    return .5*log(np.prod(a)/K**3)+2*f.sum()


def shape_and_extension():
    # Phi is symmetric under exchanging any two axes, but Psi alone is not.
    tests = [(1., 1., 1., 1.), (1.,1.2,1.4,1.6), (1.25,.97,1.1,1.58)]
    err = []
    misses = []
    for shape in tests:
        vals, h = [], []
        for i, t in enumerate(shape):
            a = shape[:i]+shape[i+1:]
            e = thermal(t,a)
            vals.append(t*np.prod(a)*casimir_fast(a)+e)
            h.append(e)
        err.append(max(vals)-min(vals))
        misses.append(max(h)-min(h))
    require(max(err)<3e-12 and max(misses)>.1, (err,misses))
    rows = 0
    # Directly check the convex two-anchor extension of the reference shape,
    # adding one large intercept to every length. No absolute bulk term needed.
    for a in [(1.,1.5,2.), (4.,1.,6.), (8.,2.,4.)]:
        slope = np.prod(a)*casimir_fast(a)
        for b in (2.,5.,11.):
            for H in (0., 1.e4):
                F = lambda x: H+thermal(x,a)+x*slope
                for x in (3*b,9*b,101*b):
                    lo = F(2*b)+(x/b-2)*(F(2*b)-F(b))
                    hi = F(2*b)+(x-2*b)*slope
                    require(lo <= F(x)+2.e-9 and F(x) <= hi+2.e-9, (a,b,x))
                    require((hi-lo)/(x*np.prod(a)) <= 12/b, (a,b,x))
                    rows += 1
    return max(err), max(misses), rows


def plaquette_and_entropy():
    q = Q(1,2)
    c1 = Q(6,24)*3*q**2
    require(c1 == Q(3,16) and c1/6 == Q(1,32), c1)
    c = pi*pi/45
    require(abs(2*c-c/8-pi*pi/24)<2e-15, c)
    # The log term in the action generates exactly 3 d v / 2 for the variance.
    for d,v in product((1,3,8,14),(Q(1,9),Q(1),Q(9,4))):
        require(Q(3*d,4)*v*2==Q(3*d,2)*v, (d,v))
        for xi in (.001, .3, 3., 50.):
            u = (3*d*c/xi)**.25
            expected = 4*d*c*(xi/(3*d*c))**.75
            require(abs(u*xi+d*c/u**3-expected)<1e-12*expected,(d,v,xi))
    return c1


def inventory():
    base = Path(__file__).resolve().parent
    labels = []
    for name in ['LOW','TAIL','INTEGRAL','READ','VACUUM','BULK','ACTION','COEFFICIENT']:
        raw = (base/(name+'.md')).read_text()
        labels.extend(map(int,re.findall(r'\\tag\{(\d+)\}',raw)))
    require(labels==list(range(1,34)), labels)
    return labels[-1]


if __name__ == '__main__':
    print('conditions and square correction', *conditional_shift())
    print('rare top at K=3', rare_top())
    print('scalar time products', *logdet_identity())
    print('axis symmetry, missing slope, convex extensions', *shape_and_extension())
    print('circle first coefficient', plaquette_and_entropy())
    from su2wick import compare
    print('SU(2) scalar and gauge checks', *compare())
    print('numbered formulas', inventory())
