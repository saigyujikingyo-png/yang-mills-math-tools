"""Integer interval enclosure of the cubic coefficients and the five-size limit."""
from fractions import Fraction as F
from math import factorial, isqrt

S = 10**60


class I:
    """Outward-rounded closed interval on S^-1 times the integer lattice."""
    __slots__ = ("a", "b")

    def __init__(self, a, b=None):
        self.a = a
        self.b = a if b is None else b

    def __neg__(self):
        return I(-self.b, -self.a)

    def __add__(self, t):
        if isinstance(t, int):
            return I(self.a+t*S, self.b+t*S)
        return I(self.a+t.a, self.b+t.b)

    __radd__ = __add__

    def __sub__(self, t):
        return self+(-t)

    def __rsub__(self, t):
        return (-self)+t

    def __mul__(self, t):
        if isinstance(t, int):
            return I(self.a*t, self.b*t) if t >= 0 else I(self.b*t, self.a*t)
        u = (self.a*t.a, self.a*t.b, self.b*t.a, self.b*t.b)
        return I(min(u)//S, -(-max(u)//S))

    __rmul__ = __mul__

    def __truediv__(self, t):
        if isinstance(t, int):
            assert t > 0
            return I(self.a//t, -(-self.b//t))
        assert t.a > 0
        return self*I(S*S//t.b, -(-S*S//t.a))

    def sqrt(self):
        return I(isqrt(S*self.a), isqrt(S*self.b)+1)

    def exp_neg(self):
        assert 0 <= self.a <= self.b <= 256*S
        b = self.a//1024
        v = S
        for j in range(36, 0, -1):
            v = S-b*v//(j*S)
        for _ in range(10):
            v = v*v//S
        e = 8192+self.b-self.a
        return I(max(0, v-e), min(S, v+e))

    def inside(self, l, u):
        assert F(l)*S < self.a <= self.b < F(u)*S, (self.a, self.b)
        return self

    def show(self):
        scale = S//10**9
        def render(x):
            return ("-" if x < 0 else "")+f"{abs(x)//10**9}.{abs(x)%10**9:09d}"
        return f"[{render(self.a//scale)}, {render(-(-self.b//scale))}]"


def arctan_inv(q):
    low = sum(F((-1)**j, (2*j+1)*q**(2*j+1)) for j in range(50))
    high = low+F(1, 101*q**101)
    return I(low*S//1, -(-high*S//1))


pi = 16*arctan_inv(5)-4*arctan_inv(239)


def tails():
    assert S < 4**37*factorial(37)
    pi.inside("3.14", "3.15")
    def lower(x):
        return sum(F(x)**k/factorial(k) for k in range(101))
    assert lower(1) > F(27, 10)
    assert lower(3) > 20
    assert lower(50) > 10**21
    q = F(1, 20)
    assert 8*q/(1-q)**2 < F(1, 2)
    omitted = 5*10**11*8*q**19*(19/(1-q)+q/(1-q)**2)
    alias = F(5*10**11, 10**21-1)
    finite = F(5*10**11, 2*10**21)
    assert omitted+alias+finite < F(1, 10**9)


def coefficients():
    moments = [I(0), I(0), I(0)]
    u2 = [(2*pi*k)*(2*pi*k) for k in range(19)]
    for k in range(1, 19):
        for l in range(0, k+1):
            weight = 4 if l in (0, k) else 8
            mu2 = u2[k]+u2[l]
            H = [I(S)]
            for j in range(1, 5):
                H.append(u2[k] if j == 1 else H[-1]*u2[k])
            y4 = H[2]+u2[l]*u2[l]
            y6 = H[3]+u2[l]*u2[l]*u2[l]
            y8 = H[4]+u2[l]*u2[l]*u2[l]*u2[l]
            for m in range(1025):
                z2 = I(m*m*(S//64))
                r2 = mu2+z2
                r = r2.sqrt()
                r4 = r2*r2
                r6 = r4*r2
                r8 = r4*r4
                z4 = z2*z2
                p4 = (z4+y4)/r4
                p6 = (z4*z2+y6)/r6
                p8 = (z4*z4+y8)/r8
                a = -(1+p4)/24
                b = (p6-1)/720-a/6-a*a/2
                c = -(1+p8)/40320-a*b-b/6-a*a/4-a/120
                u = r.exp_neg()
                assert u.b*100 < S
                v = 1-u
                v3 = v*v*v
                d1 = -2*u*(1+u)/v3
                d2 = 2*u*(1+4*u+u*u)/(v3*v)
                d3 = -2*u*(1+11*u+11*u*u+u*u*u)/(v3*v*v)
                g = (d1*r*r2*a,
                     d1*r*r4*b+d2*r6*a*a/2,
                     d1*r*r6*c+d2*r8*a*b+d3*r*r8*a*a*a/6)
                for h in range(3):
                    moments[h] += g[h]*(weight if m == 0 else 2*weight)
    error = I(-S//10**9, S//10**9)
    axis = [-pi/12, -pi*pi*pi/72, -79*pi*pi*pi*pi*pi/7560]
    return tuple(x-(z/8+error)/(4*pi) for x, z in zip(axis, moments))


def weights():
    w = [F(1)]
    for j in range(4):
        q = F(1, 4**j)
        w = [x-y*q for x, y in zip([F(0)]+w, w+[F(0)])]
    norm = sum(j*x for j, x in enumerate(w))
    w = [x/norm for x in w]
    for k in range(4):
        assert sum(x/4**(j*k) for j, x in enumerate(w)) == 0
    assert sum(j*x for j, x in enumerate(w)) == 1
    assert sum(map(abs, w)) < 4
    print("limit weights", *w, "l1", sum(map(abs, w)))


def check():
    tails()
    a, b, c = coefficients()
    disc = a*c-2*b*b
    for z, name, low, high in (
        (a, "a", "-.49618", "-.49617"),
        (b, "b", "-2.88430", "-2.88429"),
        (c, "c", "-28.94931", "-28.94930"),
        (disc, "ac-2b^2", "-2.27437", "-2.27436")):
        print(name, z.inside(low, high).show())
    weights()


if __name__ == "__main__":
    check()
