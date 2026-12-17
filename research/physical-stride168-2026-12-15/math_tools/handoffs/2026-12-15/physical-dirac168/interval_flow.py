"""Outward enclosure of the Cheng--Tomboulis second-step inner coefficient.

Fixed-point arithmetic with integer endpoints. ln, exp and sqrt alone use
Decimal at 100 digits with one extra absolute interval unit on either side.
"""
from decimal import Decimal, Context, ROUND_FLOOR, ROUND_CEILING
from fractions import Fraction as R
from functools import lru_cache
from math import factorial, comb

SCALE = 10**72
CTX = Context(prec=100)


class I:
    __slots__ = ('a', 'b')
    def __init__(self, x, y=None):
        if y is None:
            x = R(x)*SCALE
            self.a, self.b = x.numerator//x.denominator, -((-x.numerator)//x.denominator)
        else:
            self.a, self.b = x, y
        assert isinstance(self.a, int) and isinstance(self.b, int) and self.a <= self.b

    def __add__(self, other):
        other = iv(other)
        return I(self.a+other.a, self.b+other.b)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.b, -self.a)

    def __sub__(self, other):
        return self + (-iv(other))

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        if isinstance(other, int):
            return I(min(self.a*other, self.b*other), max(self.a*other, self.b*other))
        other = iv(other)
        z = self.a*other.a, self.a*other.b, self.b*other.a, self.b*other.b
        return I(min(z)//SCALE, -((-max(z))//SCALE))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = iv(other)
        assert other.a > 0
        return self * I(SCALE**2//other.b, -((-SCALE**2)//other.a))

    def __rtruediv__(self, other):
        return iv(other) / self

    def apply(self, func):
        def endpoint(x, lo):
            # Exact conversion, then one correctly rounded transcendental.
            assert abs(x) < 10**99
            arg = Decimal(x).scaleb(-72, context=CTX)
            val = func(arg)
            assert val.is_finite() and abs(val.adjusted()) < 200 and val.adjusted() <= 10
            scaled = val.scaleb(72, context=CTX)
            if lo:
                return int(scaled.to_integral_value(rounding=ROUND_FLOOR))-1
            return int(scaled.to_integral_value(rounding=ROUND_CEILING))+1
        return I(endpoint(self.a, True), endpoint(self.b, False))

    def power(self, expo):
        assert self.a >= 0 and iv(expo).a > 0
        if self.a == 0:
            if self.b == 0:
                return I(0)
            return I(0, I(self.b, self.b).power(expo).b)
        ans = (self.apply(CTX.ln)*expo).apply(CTX.exp)
        return I(max(0, ans.a), ans.b)

    def bounds(self):
        return self.a/SCALE, self.b/SCALE


def iv(x):
    return x if isinstance(x, I) else I(x)


def bessel(n, x):
    # I_n(x), positive series. The remaining terms have ratio below 1/2.
    term = (x/2)**n/factorial(n)
    s = term
    for j in range(1, 62):
        term *= (x/2)**2/(j*(n+j))
        s += term
    assert (x/2)**2/(62*(62+n)) < R(1, 2)
    return I(I(s).a, I(s+term).b)


def ct_coefficients(inputs_truncated):
    x = R(128, 25)  # beta=2, p=(2(1-0.1*4/beta))^2 = 64/25
    # W=e^(2 cos(theta)). Optional character truncation of W at any
    # 20 <= N <= 50 before taking the pointwise power.
    if inputs_truncated:
        base = R(21, factorial(21))*R(22, 21)
        assert base**2/(1-R(1, 20)**2) < R(5, 10**19)**2
        assert 21*base/(1-R(1, 10)) < R(1, 10**16)
        assert R(64, 25)**25 * 8**39 < 80**25
    delta = R(4, 10**17) if inputs_truncated else R(0)
    tf = []
    for n in range(1, 51):
        t = bessel(n, x)*2/x
        slack = I(delta/n).b
        # If a retained inner coefficient is negative the real-power
        # iteration has failed still earlier. Enclose all surviving branches.
        tf.append(I(max(0, t.a-slack), t.b+slack))
    w = []
    for i, y in enumerate(tf):
        v = (y / tf[0]).power(R(64, 25))*(i+1)
        if i >= 20:
            v = I(0, v.b)
        w.append(v)
    return w


def certify_strip(w):
    # chi_n(cos(theta)) = U_{n-1}(2z-1) for z=(1+cos(theta))/2.
    # Its z^k coefficient is (-1)^(n-1-k)*4^k*binomial(n+k,2k+1).
    poly = []
    for k in range(len(w)):
        p = sum(w[n-1]*((-1)**(n-1-k)*4**k*comb(n+k, 2*k+1))
                for n in range(k+1, len(w)+1))
        poly.append(p)
    lower = poly[0].a + sum(min(0, a.a) for a in poly[1:])
    assert lower > SCALE//50
    # exp(|m|/32) <= 3^ceil(|m|/32), for all character frequencies m.
    upper = second = 0
    for n, a in enumerate(w, 1):
        for m in range(1-n, n, 2):
            u = a.b * 3**((abs(m)+31)//32)
            upper += u
            second += u*m*m
    assert upper < 30*SCALE and lower*2*32**2 > second
    return lower/SCALE, upper/SCALE, second/SCALE


M = 1024


@lru_cache(maxsize=None)
def cosine(index):
    # cos(index*pi/M), M a power of two. Use half angles.
    k = index % (2*M)
    if k > M:
        k = 2*M-k
    if k > M//2:
        return -cosine(M-k)
    if k == 0 or k == M//2:
        return I(int(k == 0))
    return ((1+cosine(2*k))/2).apply(CTX.sqrt)


def certificate(inputs_truncated):
    w = ct_coefficients(inputs_truncated)
    strip = certify_strip(w)
    kappa = sum(a*(n*n-1)*n for n, a in enumerate(w, 1)) / (
        3*sum(a*n for n, a in enumerate(w, 1)))
    p = 2*(1-I(R(2, 5))/kappa)
    p = p*p
    assert 160379*SCALE < 100000*kappa.a <= 100000*kappa.b < 160380*SCALE
    assert 225354*SCALE < 100000*p.a <= 100000*p.b < 225356*SCALE
    # cos(m theta) coefficients of the character sum.
    c = [sum(w[j::2])*(1 if j == 0 else 2) for j in range(50)]
    total = I(0)
    for j in range(1, M):
        W = sum(c[k]*cosine((j*k) % (2*M)) for k in range(50))
        total += W.power(p)*(cosine(18*j)-cosine(20*j))
    # Discrete average on 2M points of 2W^p sin(theta)sin(19theta).
    err = R(4*30**3*3, 1) / (R(8, 3)**64-1)
    assert err < R(1, 10**21)
    ans = total/M + I(-I(err).b, I(err).b)
    assert -148*SCALE//10**16 < ans.a <= ans.b < -141*SCALE//10**16, ans.bounds()
    return kappa.bounds(), p.bounds(), ans.bounds(), strip


if __name__ == '__main__':
    for flag in (False, True):
        print('input truncated', flag, certificate(flag))
