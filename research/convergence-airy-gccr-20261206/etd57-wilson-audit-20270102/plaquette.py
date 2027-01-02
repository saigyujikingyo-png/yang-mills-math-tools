"""PL: positive series with rational tails. No floating-point comparisons."""
from fractions import Fraction as Q


def expo(x):
    assert x >= 0
    s = term = Q(1)
    for k in range(1, 141):
        term *= x/k
        s += term
    r = x/141
    assert r < 1
    return s, s+term*r/(1-r)


def bessel(x):
    assert x > 0
    s = term = Q(1)
    deriv = Q(0)
    for k in range(1, 81):
        term *= x*x/(4*k*(k+1))
        s += term
        deriv += 2*k*term/x
    r = x*x/(4*81*82)
    assert r < 1
    return s, s+term*r/(1-r), deriv


def cap(x):
    return expo(x)[1]/bessel(x)[0]


def gap(x):
    _, hi, deriv = bessel(x)
    a = deriv/hi
    return 144*cap(5*x)**4*cap(x)**4*(1+1/(4*a**4))


def strong(beta, q, j, limit):
    assert 0 < q < 1 and j >= 4
    assert (beta*(12+q+1/q))**2 <= 12
    assert 12*beta*(2*j)**3*q**(j-1) < limit < Q(23,1000)


if __name__ == "__main__":
    beta, q = Q(6,25), Q(27,50)
    strong(beta, q, 30, Q(108,10000))
    strong(Q(1,14), Q(1,30), 4, Q(1626,100000))
    assert q*expo(Q(616,1000))[1] < 1
    assert gap(beta) < expo(Q(1988,100))[0]
    actual = Q("2.299188")
    assert gap(actual) < expo(Q(2921,100))[0]
    assert (14*actual)**2 > 12
    print("PL: beta=.24, A_30<.0108, .616<lim gap<19.88. beta=2.299188: upper <29.21 only.")
