"""Finite checks for Density.md. Standard library only, with rational comparisons."""
from fractions import Fraction as Q
from math import cos, exp, factorial, fsum, gcd, lcm, log, pi, sqrt
from random import Random


def kernel_checks():
    count = 0
    previous, current = [1], [0, 1]
    for j in range(1, 129):
        assert sum(abs(c) for c in current) <= 3**j
        following = [0] + [2*c for c in current]
        for index, value in enumerate(previous):
            following[index] -= value
        previous, current = current, following
        count += 1
    for m in range(1, 257):
        zero = sum((m-abs(j))**2 for j in range(-m, m+1))
        one = sum((m-abs(j))*max(0, m-abs(j-1)) for j in range(-m, m+1))
        assert 3*zero == 2*m**3 + m and zero-one == m
        assert (zero-one)*(2*m)**2 <= 6*zero
        n = 2*m
        # Bound the square of the largest derivative of cos(theta)**n.
        assert n*n*(n-1)**(n-1) <= n*n**n
        count += 1
    return count


def threshold_checks():
    count = 0
    half = Q(1, 2)
    grid = [Q(j, 72) for j in range(73)]
    for a in grid:
        for b in grid:
            knots = sorted({half, Q(1), max(a, half), max(b, half)})
            total = Q(0)
            for left, right in zip(knots, knots[1:]):
                s = (left+right)/2
                fa = 1/a if s <= a else 0
                fb = 1/b if s <= b else 0
                total += (right-left)*abs(fa-fb)
            assert total <= 4*abs(a-b)
            count += 1
    return count


def moment_checks():
    # z = U*y**n. All fractional powers of z/U reduce to rational powers of y.
    rng = Random(476)
    count = 0
    for n in (2, 4, 6, 12, 16, 22):
        for _ in range(25):
            upper = Q(rng.randrange(1, 8), 8)
            nodes = [Q(1)] + [Q(rng.randrange(1, 12), 12) for _ in range(7)]
            nodes += [nodes[3]]*2
            coeff = [rng.randrange(-17, 18) for _ in range(n+1)]
            def evaluate(y):
                ans = 0
                for c in reversed(coeff):
                    ans = ans*y + c
                return ans
            direct = sum(y**n*evaluate(y) for y in nodes)
            via_moments = sum(c*sum(upper*y**n*y**j for y in nodes)/upper
                              for j, c in enumerate(coeff))
            assert via_moments == direct
            count += 1
    return count


def primitive(x):
    """Integral of dist(y,Z) from zero to the nonnegative rational x."""
    k = x//1
    v = x-k
    return Q(k, 4) + (v*v/2 if 2*v <= 1 else Q(1, 4) - (1-v)**2/2)


def arithmetic_checks():
    grids = averages = 0
    for D in range(2, 8):
        stride = factorial(D)
        Y = 2*D*stride*256
        moduli = [1+j*stride for j in range(256, 512)]
        assert Y//(2*D) <= moduli[0] <= moduli[-1] <= Y//D
        assert lcm(*moduli)*factorial(len(moduli)-1) >= product(moduli)
        for a,b,c in zip(moduli, moduli[1:], moduli[2:]):
            assert all(gcd(q, stride) == 1 for q in (a,b,c))
            assert gcd(a,b) == gcd(b,c) == gcd(a,c) == 1
            assert a*b*c > Y**2
            grids += 1
        # Exact average on Voronoi intervals in the q0/r variable.
        for q0 in (moduli[0], moduli[127], moduli[-1]):
            lam = Q(q0*D, Y)
            cuts = [lam] + [Q(2*q0, 2*q+stride) for q in moduli[:-1][::-1]] + [2*lam]
            cells = list(zip(cuts, cuts[1:], reversed(moduli)))
            assert all(left < right for left,right,q in cells)
            for ell in range(1, 17):
                mean = (primitive(2*lam*ell)-primitive(lam*ell))/(lam*ell)
                assert mean >= Q(1,16)
                discrete = sum((right-left)*Q(min((ell*q0)%q, (-ell*q0)%q), q)
                               for left,right,q in cells)/lam
                # q>=Y/(2D), q0/r>=Y/(2D), q0<=Y/D.
                assert abs(mean-discrete) <= Q(4*ell*D*stride,Y)
                assert discrete >= Q(1,32)
                averages += 1
    return grids, averages


def product(values):
    result = 1
    for value in values:
        result *= value
    return result


def gaussian_checks():
    count = 0
    for Y in (64, 121, 225, 400):
        L = sqrt(log(Y))
        for q in (Y//4, Y//3, Y//2, 3*Y//4, Y):
            for r in (0,1,q//3,q-1):
                for t in (1, 1.25, 1.5, 2, 3, 4):
                    direct = fsum(L**(-t)*exp(-pi*t*((r+j*q)/(Y*L))**2)
                                  for j in range(-120,121))
                    base = (Y/q)*L**(1-t)/sqrt(t)
                    alpha = pi*(Y*L/q)**2/t
                    dual = base*(1+2*fsum(exp(-alpha*h*h)*cos(2*pi*h*r/q)
                                          for h in range(1, 20)))
                    assert abs(direct-dual) < 2e-13*base
                    assert abs(direct-base) <= base*(2*exp(-alpha)/(1-exp(-alpha))+2e-13)
                    count += 1
    return count


if __name__ == '__main__':
    print('kernel and Chebyshev', kernel_checks())
    print('threshold integrals', threshold_checks())
    print('moment identities', moment_checks())
    grids, averages = arithmetic_checks()
    print('modulus triples', grids, 'exact averages', averages)
    print('Gaussian sums', gaussian_checks())
