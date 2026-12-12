"""Integer and rational certificate for the scalar twisted potential on a cube."""

from fractions import Fraction as F
from functools import lru_cache
from math import factorial, isqrt

D = 10**64
CUT = 14
N = 320


def require(test, what):
    if not test:
        raise ArithmeticError(what)


def ceil(a, b):
    return -((-a) // b)


class Box:
    """Closed interval [lo / D, hi / D], with directed integer rounding."""
    __slots__ = "lo", "hi"

    def __init__(self, lo, hi):
        require(lo <= hi, "reversed interval")
        self.lo, self.hi = lo, hi

    @staticmethod
    def of(x):
        if isinstance(x, Box):
            return x
        if type(x) is int:
            return Box(D*x, D*x)
        require(isinstance(x, F), "only exact input")
        a = D*x.numerator
        return Box(a//x.denominator, ceil(a, x.denominator))

    def __neg__(self):
        return Box(-self.hi, -self.lo)

    def __add__(self, other):
        y = Box.of(other)
        return Box(self.lo+y.lo, self.hi+y.hi)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-Box.of(other))

    def __rsub__(self, other):
        return Box.of(other) + (-self)

    def __mul__(self, other):
        y = Box.of(other)
        products = [x*z for x in (self.lo, self.hi) for z in (y.lo, y.hi)]
        return Box(min(products)//D, ceil(max(products), D))

    __rmul__ = __mul__

    def __truediv__(self, other):
        if type(other) is int:
            require(other > 0, "integer divisor")
            return Box(self.lo//other, ceil(self.hi, other))
        y = Box.of(other)
        require(y.lo > 0, "positive divisor")
        return self*Box(D*D//y.hi, ceil(D*D, y.lo))

    def __rtruediv__(self, other):
        return Box.of(other)/self

    def __pow__(self, k):
        require(type(k) is int and k >= 0, "integer power")
        if k == 0:
            return Box.of(1)
        if k == 1:
            return self
        a = self**(k//2)
        return a*a*(self if k % 2 else 1)

    def sqrt(self):
        require(self.lo >= 0, "square root")
        return Box(isqrt(self.lo*D), isqrt(self.hi*D)+1)

    def pad(self, bound):
        r = Box.of(bound).hi
        return Box(self.lo-r, self.hi+r)

    def line(self, places=27):
        def fmt(k):
            a, b = divmod(abs(k), 10**places)
            return ("-" if k < 0 else "") + str(a) + "." + str(b).zfill(places)
        h = D//10**places
        return "["+fmt(self.lo//h)+", "+fmt(ceil(self.hi, h))+"]"


def atan_inv(n):
    def term(j):
        return F((-1)**j, (2*j+1)*n**(2*j+1))
    return Box.of(sum(term(j) for j in range(60))).pad(abs(term(60)))


PI = 16*atan_inv(5)-4*atan_inv(239)


def cos_box(t):
    require(-4*D <= t.lo <= t.hi <= 4*D, "cosine domain")
    y = -t*t
    z = Box.of(1)
    for j in range(48, 0, -1):
        z = 1+y*z/(2*j*(2*j-1))
    return z.pad(F(4**97, factorial(97)))


def exp_box(t):
    if t.hi <= -126*D:
        return Box(0, D//10**54)
    require(-128*D <= t.lo <= t.hi <= 128*D, "exponential domain")
    x = t/128
    z = Box.of(1)
    for j in range(56, 0, -1):
        z = 1+x*z/j
    return z.pad(F(3, factorial(57)))**128


@lru_cache(maxsize=None)
def cosh_grid(j):
    t = Box.of(j)/16
    return (exp_box(t)+exp_box(-t))/2


@lru_cache(maxsize=None)
def bessel(s):
    # Orders 0, 1 and 4 at the common argument 2 pi sqrt(s).
    z = 2*PI*Box.of(s).sqrt()
    sums = [Box.of(0)]*3
    for j in range(65):
        y = exp_box(-z*cosh_grid(j))*(2 if j else 1)
        for k, nu in enumerate((0, 1, 4)):
            sums[k] += y*cosh_grid(nu*j)
    return tuple((a/32).pad(F(1, 10**42)) for a in sums)


def coefficients():
    f, g = [Box.of(0)]*(CUT+1), [Box.of(0)]*(CUT+1)
    for n in range(1, CUT+1):
        for q in range(1, CUT//n+1):
            for b in range(q+1):
                count = 4 if b in (0, q) else 8
                s = q*q+b*b
                r = Box.of(s).sqrt()
                k0, k1, k4 = bessel(n*n*s)
                f[n] += count*4*r*k1/n
                zeta = F(q**4+b**4, s*s)
                g[n] += count*(2*PI*r)**4*(k4+(3+4*zeta)*k0)/(48*PI)
    return f, g


def trig_values(x):
    # cos(n*pi*(1-cos(t))) by the Chebyshev recurrence, x=cos(t).
    v = cos_box(PI*(1-x))
    r = [Box.of(1), v]
    for _ in range(2, CUT+1):
        r.append(2*v*r[-1]-r[-2])
    return [1-z for z in r]


def sample(j, f, g):
    if j == 0:
        return Box.of(0), Box.of(1), Box.of(0)
    x = cos_box(2*j*PI/N)
    y = 1-x*x
    values = trig_values(x)
    phi = sum(a*b for a, b in zip(f, values))
    eps = (2*phi/(PI*y)).pad(F(1, 10**33))
    G = (PI**3*y*y/48 + sum(a*b for a, b in zip(g, values))).pad(F(1, 10**28))
    root = (1+eps).sqrt()
    return y*root, 1/root, G/root


def numbers():
    f, g = coefficients()
    sums = [Box.of(0)]*3
    for j in range(N//4+1):
        multiplicity = 2 if j in (0, N//4) else 4
        for k, y in enumerate(sample(j, f, g)):
            sums[k] += multiplicity*y
    a, b, c = [(y/N).pad(F(1, 10**31)) for y in sums]
    I = PI*PI.sqrt()*a/2
    S = PI*Box.of(2).sqrt()*I
    T = PI*(2*PI).sqrt()*b/2
    C = PI*(2*PI).sqrt()*c/2
    peak = (PI+4*sum(f[1::2])).pad(F(1, 10**33))
    out = {"I": I, "S": S, "2S": 2*S, "T": T, "peak": peak, "S2": C}
    for n in range(1, 5):
        out["a"+str(n)] = (PI*f[n]/2).pad(F(1, 10**33))
    return out


def exp_lower(x, n=22):
    return sum(x**k/factorial(k) for k in range(n+1))


def weighted_sum(p, m, start):
    # Positive majorant for sum_{k >= start} k^p/m^k.
    k = start+20
    r = F((k+1)**p, k**p*m)
    require(0 < r < 1, "summable series")
    return sum(F(i**p, m**i) for i in range(start, k)) + F(k**p, m**k)/(1-r)


def bounds():
    require(F(314, 100)*D < PI.lo < PI.hi < F(22, 7)*D, "pi")
    for x, b in [(5, 148), (6, 400), (80, 10**34), (126, 10**54)]:
        require(exp_lower(F(x), 240) > b, "exponential lower bound")
    require(71*weighted_sum(3, 148, 1) < F(3, 5), "analytic strip")
    require(3+4096*weighted_sum(6, 148, 1) < 100, "second coefficient strip")
    require(71*weighted_sum(3, 400, CUT+1) < F(1, 10**33), "first tail")
    require(4096*weighted_sum(6, 400, CUT+1) < F(1, 10**28), "second tail")
    require(N == 320 and 400*F(1, 10**34-1) < F(1, 10**31), "outer strip")
    # Entries have denominator 100: starting radius, ending radius,
    # lower bound on r-2 asinh(r/2), exp lower, image upper.
    for b, c, v, lo, hi in [(200, 275, 23, 250, 220),
                             (275, 295, 50, 730, 700),
                             (295, 300, 58, 1010, 990),
                             (300, 0, 61, 1100, 900)]:
        t = F(b-v, 200)
        require(sum(t**j/factorial(j) for j in (1, 3, 5, 7)) > F(b, 200),
                "asinh comparison")
        require(exp_lower(F(4*v, 100)) > F(lo, 100), "main image")
        if c:
            require(1+27/exp_lower(8*F(314-c, 100)) < F(hi, 100), "other images")
        require(lo-hi >= 20 and hi <= 1000, "image margin")


def j_bessel(n, m):
    # J_n(m pi), n=0 or 1, m=1 or 2, sixty alternating terms.
    v = m*PI/2
    term = v**n
    ans = term
    for j in range(1, 60):
        term = -term*v*v/(j*(j+n))
        ans += term
    return ans.pad(F(4**(120+n), factorial(60)*factorial(60+n)))


def published(a, b):
    x, y = j_bessel(1, 1), j_bessel(1, 2)
    p, q = j_bessel(0, 1), j_bessel(0, 2)
    lead = PI*(2*PI).sqrt()/2
    u = 1-2*a*x/PI
    v = 2*a*a/(PI**3)
    w = 4*x+2*y
    corr = u+v*(w-2*PI*(p+q))
    upper = lead*corr
    old = lead*(u+4*b*y/(PI**2)+v*(w-PI*(3*p+q)))
    new = lead*(corr+4*b*y/PI)
    require(upper.hi*10**4 < 39184*D, "one-mode analytic upper bound")
    require(39185*D < old.lo*10**4 < old.hi*10**4 < 39187*D, "printed terms")
    print("one-mode upper bound from quadratic truncation", upper.line(12))
    print("printed and corrected terms", old.line(12), new.line(12))


def check():
    bounds()
    output = numbers()
    published(output["a1"], output["a2"])
    for name, interval in output.items():
        require(0 < interval.lo <= interval.hi, "positive output")
        require(interval.hi-interval.lo < D//10**25, "enclosure width")
        print(name, interval.line())
    print("small-coulomb76 checks passed")


if __name__ == "__main__":
    check()
