"""Rational replay for the slit comparison and complex contour. Read only."""

from fractions import Fraction as F
from math import isqrt


def root_bounds(x, k):
    """Outward integer rounding for a positive k-th root."""
    x = F(x)
    scale = 10**24
    m = x.numerator * scale**k // x.denominator
    if k == 2:
        n = isqrt(m)
    else:
        n, hi = 0, scale
        while hi**k <= m:
            hi *= 2
        while hi - n > 1:
            mid = (hi + n) // 2
            if mid**k <= m:
                n = mid
            else:
                hi = mid
    lo, high = F(n, scale), F(n + 1, scale)
    assert lo**k <= x < high**k
    return lo, high


def mach_pi():
    def atan(x):
        lo = sum((-1)**n * x**(2*n + 1) / (2*n + 1) for n in range(20))
        return lo, lo + x**41/41
    a, b = atan(F(1, 5))
    c, d = atan(F(1, 239))
    return 16*a - 4*d, 16*b - 4*c


def beta_series(x, alpha, nu):
    """Integral from zero to one of r^(alpha-1) (1-x r)^(-nu)."""
    assert 0 < x < 1 and 0 < alpha < 1 and 0 < nu < 1
    term, low = F(1), F(0)
    n = 100
    for j in range(n):
        low += term / (j + alpha)
        term *= x * (nu + j)/(j + 1)
    return low, low + term/((n + alpha) * (1 - x))


B = F("1.93332")
P = F("1.06667")
D = F("0.4")
KAPPA = F("0.0047")
HALF = F(1, 2)


def endpoint():
    pi_l, pi_h = mach_pi()
    assert F("3.14159265358979") < pi_l < pi_h < F("3.14159265358980")
    # Split B0 at 1/2, reverse the second half.
    a, b = beta_series(HALF, F(1, 3), HALF)
    c, d = beta_series(HALF, HALF, F(2, 3))
    l, h = root_bounds(HALF, 3)
    r, s = root_bounds(HALF, 2)
    b_l, b_h = l*a + r*c, h*b + s*d
    assert F("4.206") < b_l < b_h < F("4.207")
    t_l, t_h = (pi_l/b_h)**3, (pi_h/b_l)**3
    h_l, h_h = (b_l/pi_h)**4/3, (b_h/pi_l)**4/3
    assert F("1.07147") < h_l < h_h < F("1.07148")
    assert t_h < F("0.417") and 2 < B*h_l < B*h_h < 3
    v = F("0.64547")
    a, b = beta_series(v, F(1, 3), HALF)
    z_l = B*v*a/(3*pi_h*t_h)
    z_h = B*v*b/(3*pi_l*t_l)
    assert F("1.06668") < z_l < z_h < F("1.06671")
    q_l, q_h = root_bounds(v, 2)
    r_l, r_h = root_bounds(1 - v, 2)
    _, integral_h = beta_series(v, HALF, HALF)
    # arcsin(sqrt(v)) = sqrt(v) * integral / 2
    original = (4*t_l/q_h - 1)*z_l - B*q_h*integral_h/pi_l
    g_l = q_l*r_l / (1 + D*r_h)**2
    gain = original + B*KAPPA*g_l
    assert gain > F("0.00005") and gain/(2*z_h) > F("0.00002")
    assert F("0.00002") - F("0.000001")*2 > F("0.00001")
    # At p, the old F alone fails. Enclose it from above at v=.6454;
    # F(z)-z is decreasing from there by the old derivative formula.
    v0 = F("0.6454")
    z0_l, z0_h = beta_series(v0, F(1, 3), HALF)
    z0_l *= B*v0/(3*pi_h*t_h)
    z0_h *= B*v0/(3*pi_l*t_l)
    p_l = root_bounds(v0, 2)[0]
    prior_hi = (4*t_h/p_l - 1)*z0_h - B*p_l*beta_series(v0, HALF, HALF)[0]/pi_h
    assert z0_h < P and p_l > t_h and prior_hi < -F("0.002")
    print("beta endpoint z, new lower gain, old upper gain at p",
          float(z_l), float(gain), float(prior_hi))
    return h_l, h_h


def poly_mul(a, b):
    c = [F(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i+j] += x*y
    return c


def bent_terms(h_l, h_h):
    # (8), (15), (16)
    theta = F("0.086")
    y_max = F("0.71")
    assert F("0.12")*y_max < theta
    h_coeff = F(1, 3) + root_bounds(F(4, 3), 2)[1]
    assert (h_coeff + F(1, 3))*theta < 1
    cost = F("1.18")
    assert h_coeff**2 + F(1, 9) < 2*cost - cost**2*theta**2
    assert root_bounds(2, 3)[0]*(1 - cost*theta**2) > F("1.2")
    assert 1 - theta**2/6 > F("0.9985")
    s = F("0.12")
    assert F("0.9985")*s - s*s/2 >= F("0.1126")
    assert F("0.998")/s - HALF > F("7.8")
    left, right = [F(1), F("0.1126")], [F(1)]
    for _ in range(3):
        left = poly_mul(left, [F(1), -cost*s*s])
    for _ in range(4):
        right = poly_mul(right, [F(1), F("0.0144")])
    coeff = [a-b for a,b in zip(left, right)]
    assert coeff[0] == 0
    margin = coeff[1] + sum(min(F(0), c)*y_max**(2*k-2)
                            for k,c in enumerate(coeff) if k >= 2)
    assert margin > F("0.0009")
    base_l = F(4, 3)*root_bounds(3*h_l, 4)[0]
    base_h = F(4, 3)*root_bounds(3*h_h, 4)[1]
    assert base_l*F("0.0144") > F("0.0257")
    assert F("0.0257")*F("0.185") > KAPPA
    assert F("7.8")*h_l / root_bounds(16, 3)[1] > cost
    for u, target in [(F(1), F("0.01")), (F(6, 5), F("0.024"))]:
        diff = root_bounds(2, 3)[0] + h_l*root_bounds(u*u, 3)[0]/2
        assert diff - base_h*root_bounds(u, 6)[1] > target
    assert 2*D*root_bounds(F(6, 5), 2)[1]/5 < F("0.18")
    # G_b <= 5. The polynomial after squaring, shifted to the right by
    # 12 when testing the infinite range, is positive on both ranges.
    def g_sq_check(v):
        return 25*(1 + D**2*v)**4 - 4*D**2*(1 + v)*v**2
    for j in range(240):
        v, w = F(j, 20), F(j+1, 20)
        assert 25*(1 + D**2*v)**4 > 4*D**2*(1 + w)*w**2
    from math import comb
    tail = [25*comb(4,i)*D**(2*i) - (4*D**2 if i in (2,3) else 0)
            for i in range(5)]
    assert g_sq_check(12) > 0
    for j in range(5):
        assert sum(tail[i]*comb(i,j)*12**(i-j) for i in range(j,5)) > 0
    assert 5*KAPPA < F("0.024") and F("0.18")*KAPPA < F("0.01")
    assert B*h_l/2 - P + 1 > B*(root_bounds(2, 3)[1] - 1)
    print("bent inequality polynomial lower margin", float(margin))


def boundary():
    def d0_lower(v):
        terms = []
        for j in range(4):
            x = 1 + (j*j+j+F(1, 3))*v/16
            terms.append(1/root_bounds(x*x, 3)[1])
        return sum(terms)/(2*F("4.207"))

    worst = 1
    for j in range(400):
        lo, hi = F(j, 20), F(j+1, 20)
        y2 = min(d0_lower(hi)**2, F("0.71")**2/hi)
        lhs = (1 + D*D*lo)**2*y2 / (2*D*root_bounds(1 + hi, 3)[1])
        assert lhs > F("0.185")
        worst = min(lhs, worst)
    assert 20*d0_lower(F(20))**2 > F("0.71")**2
    # After v=20, logarithmic derivative has positive numerator
    # 2 D^2 v^2 + (3 D^2 - 4) v - 3.
    assert 2*D*D*20**2 + (3*D*D-4)*20 - 3 > 0
    assert 4*D*D*20 + 3*D*D - 4 > 0
    print("400 intervals and tail, lower ratio", float(worst))


def restart():
    rho, eps = F(16, 15), F(1, 10**7)
    beta2, gamma_lo = F("0.99"), F("0.3333")
    b2 = F("0.9333")
    q_min = F("0.999998")
    assert 1 - 3*eps > q_min > 3*eps
    assert rho + 2*eps < P
    assert 2*q_min-P > b2 and 3*q_min-P > B
    # The chosen gamma strictly exceeds this lower endpoint.
    assert 1 + 3*gamma_lo - 2*beta2 == F("0.0199")
    assert gamma_lo*B > F("0.6") and beta2*b2 > F("0.6")
    # Re-use of the 2-axis test from POWER (41).
    hp = F("24.99999")
    assert 9**100 < 10**99 and F("0.97")**100 < F(1, 10)
    assert 8*b2 > F("7.4")
    assert (F("7.4")+b2)**2 < 4*F("0.97")*hp*b2
    assert F("4.5")*F(22, 14) + F("0.00001")*25 + F("0.004") < F("7.4")
    assert hp - P + 1 > F("7.4")
    for u in [HALF, P]:
        assert F("4.5")**2*2*u/25 > (u+F("0.005"))**2
    assert F(16, 15) > F(17, 16)
    print("restart, two axes, Fourier margins", 2*q_min-P-b2, 3*q_min-P-B)


# (g, ell, h, z*, r, R, delta, g_next, v_ell, v_star)
SLIT = [
    "1       .15 1.8882 .5486 .82  .65 .09873 1.02839 .19130 .64232",
    "1.02839 .17 1.8516 .6014 .80  .71  .12026 1.03994 .23430 .74387",
    "1.03994 .18 1.8308 .6242 .79  .72  .13107 1.04558 .25570 .78679",
    "1.04558 .17 1.8987 .6357 .785 .74  .13666 1.04853 .24582 .80796",
    "1.04853 .20 1.7599 .6418 .78  .74  .14118 1.05046 .28966 .81905",
    "1.05046 .21 1.7229 .6458 .775 .74  .14529 1.05199 .30506 .82627",
    "1.05199 .21 1.7267 .6490 .775 .749 .14601 1.05265 .30633 .83201",
]


def table_beta():
    pi_l, pi_h = mach_pi()
    a, b = beta_series(HALF, F(1, 3), HALF)
    c, d = beta_series(HALF, HALF, F(2, 3))
    l, h = root_bounds(HALF, 3)
    r, s = root_bounds(HALF, 2)
    b_l, b_h = l*a + r*c, h*b + s*d
    return pi_l, pi_h, (pi_l/b_h)**3, (pi_h/b_l)**3


def filter_bounds(g, v):
    pi_l, pi_h, t_l, t_h = table_beta()
    a, b = beta_series(v, F(1, 3), HALF)
    z_l = v*a/(3*pi_h*t_h*g**3)
    z_h = v*b/(3*pi_l*t_l*g**3)
    q_h = root_bounds(v, 2)[1]
    asin_hi = beta_series(v, HALF, HALF)[1]*q_h/2
    f_l = 4*t_l*g**3*z_l/q_h - 2*asin_hi/pi_l
    return z_l, z_h, f_l


def truncate_outwards(x, hi=False, scale=10**17):
    n = x.numerator * scale // x.denominator
    return F(n + int(hi), scale)


def cospi_bounds(x):
    """On the needed range, 16 Taylor terms have alternating remainder."""
    assert 0 <= x < HALF
    pi_l, pi_h = mach_pi()
    def one(u, hi):
        # cos is decreasing. A lower cosine bound needs the larger angle.
        u = truncate_outwards(u, not hi, 10**20)
        assert 0 <= u < 2
        y, term = F(1), F(1)
        for j in range(1, 17):
            term *= -u*u / (2*j*(2*j-1))
            y += term
        return y if hi else y - term*u*u/(34*33)
    return truncate_outwards(one(pi_h*x, False)), truncate_outwards(one(pi_l*x, True), True)


def angle_bounds(z):
    """Bounds on 2 arctan(sqrt(z))/pi by two half-angle reductions."""
    assert 0 <= z < 1000
    if not z:
        return F(0), F(0)
    lo, hi = root_bounds(z, 2)
    for _ in range(2):
        lo = truncate_outwards(lo/(1+root_bounds(1+lo*lo, 2)[1]))
        hi = truncate_outwards(hi/(1+root_bounds(1+hi*hi, 2)[0]), True)
    assert 0 <= lo <= hi < HALF
    pi_l, pi_h = mach_pi()
    def atan(x, upper):
        val = sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(16))
        return val+x**33/33 if upper else val
    return (truncate_outwards(8*atan(lo, False)/pi_h),
            truncate_outwards(8*atan(hi, True)/pi_l, True))


def slit_mass(g, ell, h, cutoff, r, R, cells):
    c_l, c_h = cospi_bounds(R/h)
    d_l, d_h = cospi_bounds(r/h)
    assert c_l > d_h
    t_l, t_h = (1+d_l)/(c_h-d_l), (1+d_h)/(c_l-d_h)

    def cdf(j):
        if j == cells:
            return F(0), F(0)
        lo, hi = cospi_bounds(j*R/(cells*h))
        assert lo > c_h
        z_l, z_h = t_l*(lo-c_h)/(1+lo), t_h*(hi-c_l)/(1+hi)
        return angle_bounds(z_l)[0], angle_bounds(z_h)[1]

    prev, total = cdf(0), F(0)
    if g == 1:
        # Retaining only the minimum boundary cost loses the first step.
        flat = min(g/root_bounds(R, 3)[0]-1, ell*(h-R), cutoff*(1-R))
        assert flat*prev[1] < F("0.082")
        print("constant slit-cost upper bound", float(flat*prev[1]))
    for j in range(1, cells+1):
        x = j*R/cells
        nxt = cdf(j)
        assert prev[0] > nxt[1]
        rate = min(g/root_bounds(x, 3)[1]-1, ell*(h-x), cutoff*(1-x))
        assert rate > 0
        total += truncate_outwards(rate)*(prev[0] - nxt[1])
        prev = nxt
    return total


def slit():
    p, b = F("1.18001"), F("1.81998")
    b2 = F("0.81998")
    assert F(59, 50) + F(2, 10**7) < p
    assert 3*F("0.999998")-p > b and 2*F("0.999998")-p > b2
    assert b*F("0.3333") > F("0.6") and F("0.99")*b2 > F("0.6")
    assert F("0.08")**99 < F(1, 11)**100
    assert F("0.97")**100 < F("0.08")
    assert 10*b2 > F("7.4")
    hp = F("24.99999")
    assert (F("7.4")+b2)**2 < 4*F("0.97")*hp*b2
    assert hp-p+1 > F("7.4")
    for z in [HALF, p]:
        assert F("4.5")**2 * 2*z/25 > (z+F("0.005"))**2
    hi = F("1.053")
    v_max = F("0.834")
    assert F("0.833") < v_max
    s_min = F("1.07147")/hi**3
    assert b*s_min > p and b*F("1.07148") < 3
    assert F("0.417")*hi**3 < F(".49")
    base_h = F(4, 3)*root_bounds(3*F("1.07148"), 4)[1]
    assert root_bounds(F(4, 3), 3)[0] + F(".75")*s_min - base_h > F(".003")
    assert b*(1+s_min-base_h) - p + 1 > F(".06")
    g0 = F(1)
    for j, row in enumerate(SLIT, 1):
        g, ell, h, cutoff, r, R, delta, g1, v, w = map(F, row.split())
        assert g == g0 and 1 <= g < g1 < hi
        assert 0 < R < F(".75") < r < 1 < h
        assert 0 < ell < cutoff
        assert 0 < v < w < v_max and b*(1+delta) < 3
        z_l, z_h, f_l = filter_bounds(g, v)
        m_l, m_h, f2_l = filter_bounds(g, w)
        assert z_l > ell and f_l > h*z_h
        assert m_l > cutoff and f2_l > m_h
        limit = min(ell*(h-r), cutoff*(1-r))
        value = slit_mass(g, ell, h, cutoff, r, R, 300)
        assert min(limit, value) > delta
        assert (1+delta)**3*r > g1**3
        g0 = g1
        print("slit", j, "integral, high, delta, next",
              float(value), float(limit), float(delta), float(g1))
    z_l, z_h, f_l = filter_bounds(g0, F("0.833"))
    assert b*z_l > F("1.18085") > p and f_l > F("1.001")*z_h
    print("final spectral endpoint and lower ratio", float(b*z_l), float(f_l/z_h))


if __name__ == "__main__":
    endpoint_l, endpoint_h = endpoint()
    bent_terms(endpoint_l, endpoint_h)
    boundary()
    restart()
    slit()
