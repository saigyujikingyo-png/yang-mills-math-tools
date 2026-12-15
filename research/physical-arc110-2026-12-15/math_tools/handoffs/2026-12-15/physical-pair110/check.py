"""Exact R110 two-edge certificate. No floating-point arithmetic or nonlocal imports."""
from fractions import Fraction as F
from math import isqrt, prod
from pathlib import Path
from runpy import run_path


class Interval:
    def __init__(self, low, high=None):
        self.lo = F(low)
        self.hi = F(high) if high is not None else self.lo
        assert self.lo <= self.hi

    def __add__(self, other):
        other = iv(other)
        return Interval(self.lo+other.lo, self.hi+other.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-iv(other))

    def __rsub__(self, other):
        return iv(other) - self

    def __mul__(self, other):
        other = iv(other)
        corners = [a*b for a in (self.lo, self.hi) for b in (other.lo, other.hi)]
        return Interval(min(corners), max(corners))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = iv(other)
        assert other.lo*other.hi > 0
        return self * Interval(1/other.hi, 1/other.lo)

    def __rtruediv__(self, other):
        return iv(other)/self


def iv(x):
    return x if isinstance(x, Interval) else Interval(x)


def root(x):
    x, scale = iv(x), 1 << 128
    def floor(r):
        u = isqrt((r.numerator*scale**2)//r.denominator)
        assert u*u*r.denominator <= r.numerator*scale**2 < (u+1)**2*r.denominator
        return u
    return Interval(F(floor(x.lo), scale), F(floor(x.hi)+1, scale))


def decimal(x, n=9):
    d = 10**n
    q, r = divmod(iv(x).lo*d//1, d)
    assert q >= 0
    return f"{q}.{r:0{n}d}"


def require(*values):
    assert min(iv(v).lo for v in values) > 0, [iv(v).lo for v in values]


def report(tag, cost, floor):
    require(cost-F(floor))
    print(f"{tag:<28} {decimal(cost)}")


s = root((2-root(2))/4)
c = root((2+root(2))/4)
d = 1-c
m, ell, g = map(F, ('.35', '.26', '.17'))
h0 = g+(ell-m)/2
f0 = m/8-ell/(8*(1+4*ell))
target = F('10.775')
product_bound = F('1.362')
budget = F(1, 100)
require(c-s, s, d, h0, f0)


def det(diag, off):
    p, q = F(0), F(1)
    for a, b in zip(diag, [0] + off):
        p, q = q, a*q-b*b*p
    return q


def price(weights, slope, partial):
    """Complete D by prescribing det(D) and then price both endpoint terms."""
    w = list(map(F, weights))
    v = list(map(F, partial))
    slope = F(slope)
    assert len(v)+2 == len(w) and min(w) > 0 and slope > 0
    off = w[1:-1]
    target_det = prod(w)/slope
    last = (target_det+off[-1]**2*det(v[:-1], off))/det(v, off)
    v.append(last)
    assert all(det(v[:k], off) > 0 for k in range(1, len(v)+1))
    assert det(v, off) == target_det
    left = w[0]**2*det(v[1:], off[1:])
    right = w[-1]**2*det(v[:-1], off[:-1])
    return sum(w)-(sum(v)+(left+right)/target_det)/2


def path_checks():
    schur = quadratic = 0
    for weights, slope, diag, lower, contact in [
            ([1, 1, F(12, 11)], m, ['1.984'], F(1, 20), F(1, 14)),
            ([1, 1, 1, F(9, 8)], ell, ['1.995', '1.995'], F(1, 25), F(1, 28)),
            ([1, 1, F(1, 2), F(1, 2)], g, ['1.996', '1.495'], F(1, 40), F(1, 15))]:
        rho = 1/sum(F(1, w) for w in weights)
        steps = [rho/w for w in weights]
        assert rho*(1-sum(x**3 for x in steps))/6 >= lower
        assert rho+2*lower*contact == slope
        q = 0
        energy = 0
        for a, w in zip(steps, weights):
            v = q+a
            energy += w*(v*(1-v)-q*(1-q))**2/2
            q = v
        assert q == 1 and energy == rho*(1-sum(x**3 for x in steps))/6
        schur += 24*(slope-price(weights, slope, diag))
        quadratic += 24*lower*contact**2
    assert 0 < schur < F('.009713') < budget < quadratic < F('.010013606')
    print("A/B/D losses (floor)", decimal(schur, 12), decimal(quadratic, 12))


def plane(a, b, o):
    """J >= I + mu*a_var + omega*b_var, with a single three-step Schur matrix."""
    require(a, b, 4-a, 4-b, o-1)
    p, q = root(16-a*a), root(16-b*b)
    price_g = (16+a*b-p*q)/12
    mu = (b+a*q/p)/(4*(o*o-1))
    omega = (a+b*p/q)/(4*(o*o-1))
    intercept = 12-4*o-4/(o-1)+3*price_g/(o*o-1)-mu*a-omega*b
    require(mu, omega, 1-omega)
    return intercept, mu, omega


def coefficients(j, z, A, alpha, u, strengthened):
    """A Young coefficients on the two ends, then the row mean and both subspaces."""
    w1 = s+(1-u)/(4*c)
    w2 = s+(1-1/u)/(4*c)
    a1, a2 = alpha*s/w1, alpha*s/w2
    if u == 1:
        a1 = a2 = alpha
    if u != 1:
        require(c/2-a1, a2-c/2)
    b1 = 1/(2*m)-2*s+4*(c/2-a1)
    b2 = 1/(2*m)-2*s+6*(c/2-a2)
    t = 1+m-m/(4*alpha*s)
    j = t if j is None else iv(j)
    nu, k, kp = t-j, j*s, t*s
    h = h0-z
    den = k-4*f0-z
    require(w1, w2, a1, a2, b1-A, b2, k, kp, h, den)
    H = k*h/(k+h)
    Fm = k*(4*f0+z)/(4*den)
    U = 2*k*z/den
    E = s*s*(kp*h/(kp+h)-H) if strengthened else iv(0)
    O = 6+48*(1+m)*d+24*H*s*s-96*Fm*d*d+24*d*U-24*z*z/den-budget
    DL = (1-m)*s-H*s*s-Fm*(4*s*s+16*d*s)+2*U*s-4*E/3
    Dr = ((1+m)*s/2-m*s/3+2*m*s*s/3*(1/(b1-A)+1/b2)
          +H*s*s/2+Fm*(2*s*s-8*d*s)+U*s)
    beta = m/(m/6+5/(12*A)) if A else F(0)
    require(DL, Dr-DL/4, 1-beta)
    return O, DL, Dr, E, beta, nu, H


def small(z, end, floor):
    O, DL, Dr, _, _, _, _ = coefficients(None, F(z), 0, c/2, F(1), False)
    require(Dr-DL/6)
    report("small through "+str(end), O-end-(Dr-DL/6)*end**2, floor)


def middle(rows, y_upper, floors, strengthened):
    last = None
    for i, row in enumerate(rows):
        lo, hi, j, z, A, x, y, o = map(F, row[:8])
        if len(row) == 10:
            alpha, u = map(F, row[8:])
        else:
            alpha, u = c/2, F(1)
        assert lo < hi and (last is None or last == lo)
        last = hi
        O, DL, Dr, E, beta, nu, H = coefficients(j, z, A, alpha, u, strengthened)
        I, mu, omega = plane(x, y, o)
        bh = beta+nu*(omega-1)
        co = DL+nu*(mu-s)
        require(nu, bh, co, F('.4')-beta)
        if strengthened:
            require(E, bh-F('.00058'), co-F('.057'))
        else:
            require(bh-F('.00187'), co-F('.127'), F('.06846')-4*H*s*s)
        for k, r in enumerate((lo, hi)):
            ct = nu*(1+(s-mu)*r-omega)-DL*r/2
            require(ct-F('.099' if strengthened else '.115'))
            value = (O-r-(Dr-DL/4)*r*r+E*(F(44, 3)-r*r/4-4*r/3)
                     +nu*(4-16*d+I+(mu-s)*r+(omega-1)*y_upper(r)))
            report(f"middle {i+1} at {decimal(r, 3)}", value, floors[2*i+k])
            if not strengthened:
                require(value-F('.000013606')-F('10.773'))
            else:
                require(value-F('.000013606')-target)
                if hi == F('.60') and r == hi:
                    # With T discarded, D_L regains 4 E/3.
                    missing = E*(F(44, 3)-r*r/4-4*r/3-r*r/3)
                    assert (value-missing).hi < target
                    print("last row without (P10)      ", decimal(value-missing), "< 10.775")


def old_table():
    print("Original 1/16 calculation, all printed endpoints rounded down")
    eps = F('.067')
    y = lambda x: eps+1/(x-eps)
    a, b = F('.39'), F('.53')
    small(0, a, '10.78233')
    assert 1/b >= F('1.88') and y(a) < F('3.17')
    bound = min(min((4-v)*(2+v), (6-v)*v) for v in (F('1.88'), F('3.17')))
    assert bound/24-F(1, 24)-F('4.12')/60 > F('.06846')
    assert (13-F('4.12'))/6-F(1, 3)+F(1, 60) > 1
    middle([(a, '.43', '.58', '0', '.18', '.4', '3', '1.90'),
            ('.43', b, '.48', '0', '.285', '.4', '2.78', '1.92')],
           y, ('10.77483', '10.77388', '10.77491', '10.77508'), False)
    q, p = F(12, 11), F(15, 14)
    totals = []
    for v, slope, d1, d2, floor in [(1, '.35', '1.98', '2.08', '.3169'),
                                    ('.5', '.35', '1.40', '2.07', '.2516'),
                                    (1, '.29', '2.05', '2.15', '.2869'),
                                    ('.5', '.29', '1.46', '2.11', '.2522')]:
        assert price([v, q, q, q], slope, [d1, d2]) > F(floor)
        totals.append(F(floor))
    assert b+y(b) < 3 and 2*(1+eps) < 3
    assert p*3*(2+eps)/12 < 1 and p/24 < F('.29')/4
    # Along r=e+z, Y=e+1/z the mixed term z*(1/z) is constant.
    # Both linear coefficients and both pure quadratic coefficients are negative.
    assert F('1.29') > p*eps/6
    for r, floor in [(b, '10.7974'), (1+eps, '11.6346')]:
        v = y(r)
        val = (10-r-v+4*sum(totals)-F('.35')*(r+r*r/4)
               -F('.29')*(v+v*v/4)+p*(r+v)**2/24)
        report("old large "+decimal(r, 3), val, floor)
    assert eps/(1+eps) > F(1, 16)
    assert F('10.773')*11/3 == F('39.501')


def stronger():
    print("Strengthened table, all printed endpoints rounded down")
    a, b, top = map(F, ('.414', '.60', '1.168'))
    small('.016', a, F('10.779'))
    assert 1/a == F(500, 207)
    y = lambda r: product_bound/r
    assert y(a) < F('3.3') and 1/b > F('1.6')
    p, K = ell/(1+4*ell), (1+4*ell)/2
    assert 2*K*(1+p)*((1+p)*(1-1/F('1.7')**2)-p*F('4.4')) > F('.406')
    middle([(a, '.437', '.54', '.012', '.18', '.425', '3.2', '1.882'),
            ('.437', '.465', '.44', '.0105', '.27', '.45', '3', '1.896'),
            ('.465', '.51', '.40', '.010', '.335', '.485', '2.8', '1.912'),
            ('.51', '.56', '.382', '.0095', '.38', '.53', '2.58', '1.92'),
            ('.56', b, '.372', '.0089', '.422', '.60', '2.27', '1.937', '.458', '.925')],
           y, [target]*10, True)
    L, R = [1, F(12, 11), F(9, 8), F(9, 8)], [F(12, 11), F(10, 9), F(10, 9)]
    rows = [(L, '.381', ['1.950', '2.084']),
            ([F(3, 5)]+R, '.342', ['1.53', '2.093']),
            (L, '.315', ['2.026', '2.154']),
            ([F(2, 5)]+R, '.243', ['1.394', '2.153'])]
    amount = sum(price(*row) for row in rows)
    ar, br, ay, by = [F(row[1]) for row in rows]
    assert 2*ar > br > 0 and 2*ay > by > 0 and top**2 > product_bound
    I, mu, omega = plane(b, F('2.27'), F('1.937'))
    rate = F(15, 14)
    require(1-rate*(mu*top+omega), 1+ay-rate*omega)
    for r in (b, top):
        v = y(r)
        val = (10-r-v+4*amount-ar*r-br*r*r/4-ay*v-by*v*v/4
               +rate*(I+mu*r+omega*v))
        report("new large "+decimal(r, 3), val, target)
    # lambda_min <= 1/10 implies r<=1.1 and r*y<=r/10+r/(r-1/10).
    assert max(r/10+r/(r-F(1, 10)) for r in (a, F('1.1'))) < product_bound
    assert product_bound > F(7, 6)**2
    require(1-1/root(product_bound)-F('.14313'))
    print("new gamma lower asymptote   ", decimal(1-1/root(product_bound)))


def elementary_pi():
    def atan(q):
        lower = sum(F((-1)**k, (2*k+1)*q**(2*k+1)) for k in range(24))
        return Interval(lower, lower+F(1, 49*q**49))
    pi = 16*atan(5)-4*atan(239)
    require(pi-F('3.14159'), F('3.14160')-pi)
    zeta = target*11/(3*pi*pi)-4
    require(zeta-F('.00303'), F('39.501')/(pi*pi)-4)
    print("new four-volume exponent   ", decimal(zeta))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    run_path(str(Path(__file__).with_name('geometry.py')))['check']()
    path_checks()
    old_table()
    stronger()
    elementary_pi()
    run_path(str(Path(__file__).with_name('bridge.py')))['check']()
