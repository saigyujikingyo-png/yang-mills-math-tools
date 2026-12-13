"""Quadratures are diagnostics. The inequality proof uses no quadrature."""
from math import sqrt, exp, expm1, log, log1p, fsum
from random import Random


def series(z):
    if abs(z) >= .1:
        return expm1(-z) + z
    y = z*z/2
    total = y
    for k in range(3, 22):
        y *= -z/k
        total += y
    return total


def g(w, a, delta):
    return series(a*max(0, w-delta))


def mean_bounds():
    rng = Random(67391)
    checked = 0
    for a in (.125, 1., 3., 15., 31.):
        for delta in (0., .01, .125, .5):
            for _ in range(100):
                n = rng.randrange(2, 28)
                w = [rng.random()**3*4 for _ in range(n)]
                w[0] = 0.
                z = fsum(exp(-y) for y in w)
                def avg(v):
                    return fsum(exp(-y)*x for y, x in zip(w, v))/z
                y = [sqrt(g(x,a,delta)) for x in w]
                q = [0. if x <= delta else rng.random()*6 for x in w]
                mu = avg(q)
                m = avg(w)
                var = avg((x-avg(y))**2 for x in y)
                z2 = avg(series(a*(x-m)) for x in w)
                assert var <= z2 + 1e-12
                assert abs(log1p(z2)-log(avg(exp(-a*(x-m)) for x in w))) < 1e-12
                if mu < 3.9:
                    value = avg((r-4)*x*x for r,x in zip(q,y))
                    b = -4*avg(x*x for x in y)+(sqrt(6*var)+sqrt(mu)*avg(y))**2
                    assert value <= b+1e-11
                    assert b <= (24/(4-mu)-4)*var + 1e-11
                    checked += 1
    return checked


def endpoints():
    from scipy.integrate import quad
    for a in (.125, 1., 3., 15., 31.):
        ref = a-log1p(a)
        last = float("inf")
        for d in (0., 1e-6, .0001, .01, .125, .5):
            def f(w):
                return quad(lambda z: exp(-z)*g(z,a,d)/z,
                            max(w,d), float("inf"), epsabs=1e-13)[0]
            value = f(0.)
            assert 0 < value <= last
            last = value
            if d == 0.:
                assert abs(value-ref) < 1e-11
            for w in (0., .1, .5, 1., 3., 7.):
                p = f(w)*exp(w)
                assert value - 1e-11 <= p <= a + 1e-11
    assert 3*(15-log(16))/4 > 9.17055
    return 30


if __name__ == "__main__":
    print("方差及均值校正表", mean_bounds())
    print("梯度计数积分", endpoints())
