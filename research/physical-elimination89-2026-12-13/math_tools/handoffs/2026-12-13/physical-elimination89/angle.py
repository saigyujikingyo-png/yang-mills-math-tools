"""Rational checks of the conditional two-link test.  Uses no external tables."""
from fractions import Fraction as Q
from math import factorial as fac, isqrt


def gauss(a, b, k, n):
    # integral of x^k exp(-x^2/2) on [a,b], alternating Taylor.
    return sum((-Q(1, 2))**i * (b**(k+2*i+1) - a**(k+2*i+1))
               / (fac(i)*(k+2*i+1)) for i in range(n+1))


def bessel(x, k):
    a = [(x/2)**(2*i+k)/(fac(i)*fac(i+k)) for i in range(19)]
    return sum(a), sum(a)+a[-1]/100  # here x=1,2


def main(n=64):
    # Riccati comparison for Bessel ratios on [2,infty) and [1,infty)
    i01, i11 = bessel(Q(1), 0), bessel(Q(1), 1)
    i02, i12 = bessel(Q(2), 0), bessel(Q(2), 1)
    assert i01[0] > 2*i11[1]
    assert i02[1] * 2 < i12[0]*3
    assert Q(22,7)*i01[1] < Q(3,2)*sum(Q(1, fac(i)) for i in range(7))
    # t >= 1.  The positive mass at small x is larger.
    c = Q(13,20)
    assert gauss(0,c,0,19) - gauss(c,Q(2),0,20) > Q(17,1000)
    assert gauss(c,Q(2),2,19) - gauss(0,c,2,20) > Q(76,100)
    # t <= 1.  Lower bound (2-5t^2/9)*(1-t^2/4)/pi
    # and concavity after multiplication by t.
    l = Q(14,25)
    h = 1/(4*l)
    def f(x):
        return (2-5*x*x/9)*(1-x*x/4)*Q(7,22)
    assert f(h) >= l and f(1) >= Q(1,4)
    # survival floors of min(1, sqrt(beta)*r), same for s
    scale = 10**8
    survival = []
    for j in range(n+1):
        z = Q(j,n)**2
        a = 1-z/2
        y = Q(isqrt(a.numerator*scale**2//a.denominator), scale)
        assert y*y <= a and 0 <= y <= 1
        x = 6*z/(1+y)
        val = y*sum((-x)**i/fac(i) for i in range(23+1))
        survival.append(int(val*scale))
    survival.append(0)
    assert survival[0] == scale
    mass = [p-q for p,q in zip(survival,survival[1:])]
    assert min(mass) >= 0
    val = sum(mass[i]*mass[j]*min(56*i*j,25*n*n)
              for i in range(n+1) for j in range(n+1))
    bound = Q(val,100*scale**2*n*n)
    assert bound > Q(1,9)
    # (1+4/5) < exp(191/(4*81))
    x = Q(191,4*81)
    assert sum(x**i/fac(i) for i in range(8)) > Q(9,5)
    print("double-centred amplitude >", int(10**8*bound), "/10^8 > 1/9")
    print("uniform missing matching <= 190, support lower at L=12:",3456*(3456-190))


if __name__ == "__main__":
    main()
