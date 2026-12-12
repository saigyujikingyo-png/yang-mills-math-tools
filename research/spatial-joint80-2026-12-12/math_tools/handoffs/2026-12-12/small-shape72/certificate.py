"""Rational certificates for small-shape72.  Python standard library only."""
from collections import Counter
from fractions import Fraction as F
from math import isqrt, factorial

S = 10**32


def floor_div(x, y):
    return x // y


def ceil_div(x, y):
    return -(-x // y)


def scaled_sqrt(t):
    return isqrt((t.numerator*S*S)//t.denominator)


def exp_bounds(lo, hi):
    """Bounds on S*exp(-x) for 0 <= lo <= S*x <= hi <= 256*S."""
    assert 0 <= lo <= hi <= 256*S
    q = lo // 1024
    v = S
    for k in range(22, 0, -1):
        v = S-q*v//(k*S)
    for _ in range(10):
        v = v*v//S
    err = 8192+hi-lo
    return max(0, v-err), min(S, v+err)


class Interval:
    def __init__(self, lo, hi=None):
        self.lo = F(lo)
        self.hi = F(lo if hi is None else hi)
        assert self.lo <= self.hi

    @staticmethod
    def make(x):
        return x if isinstance(x, Interval) else Interval(x)

    def __add__(self, x):
        x = self.make(x)
        return Interval(self.lo+x.lo, self.hi+x.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, x):
        return self + (-self.make(x))

    def __rsub__(self, x):
        return -self + x

    def __mul__(self, x):
        x = self.make(x)
        v = [a*b for a in (self.lo, self.hi) for b in (x.lo, x.hi)]
        return Interval(min(v), max(v))

    __rmul__ = __mul__

    def inv(self):
        assert self.lo * self.hi > 0
        return Interval(1/self.hi, 1/self.lo)

    def __truediv__(self, x):
        return self * self.make(x).inv()

    def __rtruediv__(self, x):
        return self.inv() * x

    def sqrt(self):
        return Interval(F(scaled_sqrt(self.lo), S), F(scaled_sqrt(self.hi)+1, S))

    def exp_neg(self):
        lo, hi = exp_bounds(floor_div(self.lo*S, 1), ceil_div(self.hi*S, 1))
        return Interval(F(lo, S), F(hi, S))

    def inside(self, a, b):
        assert F(a) < self.lo and self.hi < F(b), (self.lo, self.hi, a, b)
        return self

    def decimals(self, places=15):
        unit = 10**places
        def show(n):
            sg = "-" if n < 0 else ""
            return f"{sg}{abs(n)//unit}.{abs(n)%unit:0{places}d}"
        return "["+show(floor_div(self.lo*unit, 1))+", "+show(ceil_div(self.hi*unit, 1))+"]"


def atan_inv(q):
    s = sum(F((-1)**j, (2*j+1)*q**(2*j+1)) for j in range(32))
    return Interval(s, s+F(1, 65*q**65))


pi = 16*atan_inv(5) - 4*atan_inv(239)
p_lo = floor_div(pi.lo*S, 1)
p_hi = ceil_div(pi.hi*S, 1)
assert p_hi-p_lo == 1


def signs():
    z = Interval(2).sqrt()
    a_min = ((1+z)/(16*z)).inside(".1066", ".1067")
    a_max = ((1-F(2, 3)*(1-1/(2*z)))/pi).inside(".1811", ".1812")

    def I(m):
        return pi/16*(1/Interval(m).sqrt() - 1/Interval(m+4).sqrt()
                      - 2/((m+2)*Interval(m+2).sqrt()))

    first = (4*I(2)+8*I(4)+8*I(6)+4*I(8)).inside("0", ".062")
    tail = (5*pi/2*(F(1, 3**6)+F(1, 5*3**5))).inside("0", ".018")
    e4 = (4*pi).exp_neg()

    def J(m):
        m = Interval.make(m)
        v = m.exp_neg()
        return (m/(2*pi)).sqrt()*(v+z*v*v)-e4/(pi*(1-e4))

    short1 = (2*J(2*pi/3)+2*J(4*pi/3)).inside(".192", ".193")
    short2 = (4*J(pi)+4*J(pi*z)+4*J(2*pi)+8*J(pi*Interval(5).sqrt())).inside(".184", ".185")
    assert (a_min-first-tail).lo > F(1, 50)
    assert (a_max-short1).hi < -F(1, 100)
    assert (a_max-short2).hi < -F(1, 500)
    print("finite sign margins",
          *(x.decimals(7) for x in (a_min-first-tail, a_max-short1, a_max-short2)))


def tails():
    assert S < 4**23*factorial(23)
    assert pi.lo > F(314, 100)
    assert sum(F(21, 10)**k/factorial(k) for k in range(12)) > 8
    assert sum(F(7, 4)**k/factorial(k) for k in range(12)) > 5
    assert sum(F(50)**k/factorial(k) for k in range(95)) > 10**21
    assert sum(F(52)**k/factorial(k) for k in range(95)) > 10**22
    q = F(1, 8)
    missing = 160*q**23*(23/(1-q)+q/(1-q)**2)
    alias = F(80, 10**21-1)
    truncation = F((45**2-1)*8, 10**22)
    assert missing+alias+truncation < F(1, 10**17)
    print("three tail costs <", "1e-17")


def integrals(ratio, dim=2):
    """Enclose the sums of integrals of B and B^2 for (q,q) or (q,infinity)."""
    q = F(ratio)
    assert F(3, 8) <= q <= 1 and dim in (1, 2)
    radii = Counter(k*k+l*l for k in range(23)
                    for l in range(23 if dim == 2 else 1)
                    for _ in range((1 if k == 0 else 2)*(1 if l == 0 else 2)))
    assert radii.pop(0) == 1
    assert sum(radii.values()) == 45**dim-1
    tlo = thi = t2lo = t2hi = 0
    den = q.denominator**2
    for r2, count in radii.items():
        mlo = floor_div(4*(p_lo*q.numerator)**2*r2, den)
        mhi = ceil_div(4*(p_hi*q.numerator)**2*r2, den)
        for j in range(417):
            x2 = (j*(S//8))**2
            lo = isqrt(x2+mlo)
            hi = isqrt(x2+mhi)+1
            zlo, zhi = exp_bounds(lo, hi)
            assert zhi < S//5
            blo = floor_div(2*zlo*S*S, (S-zlo)**2)
            bhi = ceil_div(2*zhi*S*S, (S-zhi)**2)
            weight = count*(2 if j else 1)
            tlo += weight*blo
            thi += weight*bhi
            t2lo += weight*blo*blo
            t2hi += weight*bhi*bhi
    err = Interval(-F(1, 10**17), F(1, 10**17))
    return (Interval(F(tlo, 8*S), F(thi, 8*S))+err,
            Interval(F(t2lo, 8*S*S), F(t2hi, 8*S*S))+err)


def dual():
    """Cubic momentum shells with an independent heat-kernel tail."""
    weight = Counter()
    multiplicity = Counter()
    for x in range(-4, 5):
        for y in range(-4, 5):
            for z in range(-4, 5):
                m = x*x+y*y+z*z
                if 0 < m <= 17:
                    weight[m] += 5*(x**4+y**4+z**4)-3*m*m
                    multiplicity[m] += 1
    assert 54**241 * 10**40 < factorial(241)
    assert sum(F(3)**k/factorial(k) for k in range(12)) > 20
    assert 162*F(18**3, 20**18)*F(10, 9) < F(1, 10**17)
    assert 3**54 < 10**26
    unit = 10**60
    second = fourth = Interval(0)
    for m in multiplicity:
        t = pi*m
        e = t.exp_neg()
        v = 0
        for j in range(240, -1, -1):
            v = unit//(2*j+1) - p_lo*m*v//(S*(j+1))
        err = F(20, S)
        a = Interval(F(v, unit)-err, F(v, unit)+err)
        half = 1/Interval(m).sqrt()-2*a
        second += multiplicity[m]*(e/t+half)
        u = half
        for k in (1, 3, 5):
            u = (e+F(k, 2)*u)/t
        fourth += F(weight[m], 5)*(u+e/t*(1+1/t))
    tail = Interval(-F(1, 10**17), F(1, 10**17))
    return F(2, 3)*(3-second)+tail, F(5, 9)*pi*pi*fourth+tail


def shapes():
    first, second = integrals(1)
    D = (2-first)/(4*pi)
    A = -(first+3*second)/(48*pi)
    B = 1/(24*pi*pi)-3*A
    c = 4*pi*D
    a4 = -16*pi*pi*(A-B/2)
    for name, v, lo, hi in (
        ("D(1,1)", D, ".150523306293838", ".150523306293840"),
        ("4pi D", c, "1.89153165298707", "1.89153165298709"),
        ("gamma1", -2*D, "-.30104661258768", "-.30104661258767"),
        ("gamma2", 2*A, "-.00144888469529", "-.00144888469528"),
        ("gamma3", 2*B, ".01279008605605", ".01279008605606"),
        ("-(4pi)^2 alpha4", a4, ".61933170863885", ".61933170863888")):
        print(name, v.inside(lo, hi).decimals(16))
    heat2, heat4 = dual()
    print("dual 4pi D", heat2.decimals(16),
          "dual -(4pi)^2 alpha4", heat4.decimals(16))
    for x, y in ((heat2, c), (heat4, a4)):
        assert max(x.lo, y.lo) <= min(x.hi, y.hi)
        assert x.hi-x.lo < F(1, 10**15)
    for q, dim, sign in ((".38527026", 1, -1), (".38527028", 1, 1),
                         (".53688964", 2, -1), (".53688967", 2, 1)):
        D = (2-integrals(q, dim)[0])/(4*pi)
        assert (sign*D).lo > F(1, 10**9)
        print("threshold", q, dim, D.decimals(12))


def check():
    signs()
    tails()
    shapes()
    print("integer interval certificates passed")


if __name__ == "__main__":
    check()
