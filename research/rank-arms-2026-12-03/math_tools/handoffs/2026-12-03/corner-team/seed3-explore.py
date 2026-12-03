"""Checks for seed3-explore.md.  Standard library only, no sampling or file output."""
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
from math import ceil, exp, expm1, log, log1p, pi, sqrt

getcontext().prec = 65


def gates():
    def defect(p):
        return (1 - p) * (1 - (2 * (1 - p)).sqrt()) / (2 * p)

    endpoint = D(1601) / 1681
    for p in (D(".54"), endpoint, D(".55"), D(".9382")):
        u = defect(p)
        b = -(1 - u).ln()
        print("gate p, d, B, C", *(f"{v:.12f}" for v in (p, u, b, b / (D(9) / 8).ln())))
    u = min(defect(D(".54")), defect(endpoint))
    assert -(1 - u).ln() > D(".01742730")
    assert -(1 - u).ln() / (D(9) / 8).ln() > D(".14796")
    assert min(defect(D(".55")), defect(D(".9382"))) > D(".0209")
    assert endpoint * D("1.02")**2 < D(".995")
    assert 2 * (D("1.02") / D(".98")).ln() < D(".08002")
    a = lambda j: F(1, j**8)
    g = lambda j: a(j) - 8 * a(j + 1) + 16 * a(j + 2)
    h = lambda j: g(j) - 2 * g(j + 1) + g(j + 2)
    r = (h(10) - h(9) / 2) / g(9)
    assert r > F(11, 10000)
    assert 54 * (F(11, 10000) - F(1, 20000)) == F(567, 10000)
    print("stress excess, band fraction", float(r), .0567)


def finite():
    lam = [F(1), F(3, 4), F(2, 3), F(1, 2)]
    c = [[1, 2, -1, 3], [0, -3, 1, 1], [4, -2, 2, 0], [-1, 1, 2, 3]]
    n, t, d, rho = 12, 1, 2, F(4, 3)
    ell = n - 4 * d
    z = lambda j: sum(x**j for x in lam)
    w = [v**n / z(n) for v in lam]
    x = [v**(-d) * z(n) / z(n - d) for v in lam]
    r = [z(n - j * d) * z(n)**(j - 1) / z(n - d)**j for j in range(5)]
    assert r == [sum(p * v**j for p, v in zip(w, x)) for j in range(5)]
    assert r[:2] == [1, 1]
    q = F(3, 4)**d
    nu = sum(w[i] * l**(-2*t) * c[i][j]**2
             for i, l in enumerate(lam) for j, m in enumerate(lam)
             if F(1, 2) <= m / l <= F(3, 4) or m / l >= F(4, 3))
    g = sum(w[i] * l**(-4*t) * sum(sum(u * v for u, v in zip(c[i], row))**2
                                    for row in c) for i, l in enumerate(lam))
    count = 0
    for j in range(1, 11):
        for k in range(j, (4*j)//3 + 1):
            u, v = F(j, 7), F(k, 7)
            a, b = u + v, u * v
            y = [(1 - u * s) * (1 - v * s) for s in x]
            delta = sum(p * h**2 for p, h in zip(w, y))
            assert delta == 1 - 2*a + (a*a + 2*b)*r[2] - 2*a*b*r[3] + b*b*r[4]
            assert nu**2 * (1/rho - q)**4 <= 4 * (1 + 2**(ell//2))**2 * g * delta
            count += 1
    print("exact finite matrix trials, band, four-word", count, float(nu), float(g))


def fit(r2, r3, r4, rho=4/3):
    """Demonstrate the fixed-width fit. Floating-point demo, no certified rounding."""
    det = r2*r4 - r3*r3
    if det <= 0:
        raise ValueError("use the exact single-energy check if the Gram matrix is singular")
    lo = rho / (1 + rho)**2
    opts = [(1., 0., 0.)]

    def add(a, b):
        f = 1 - 2*a + (a*a + 2*b)*r2 - 2*a*b*r3 + b*b*r4
        opts.append((f, a, b))

    a, b = (r4 - r2*r3) / det, (r3 - r2*r2) / det
    if a >= 0 and lo*a*a <= b <= a*a/4:
        add(a, b)
    for h in (lo, .25):
        # Half the derivative on b=h a^2. Split at its two possible turning points.
        aa, bb, cc = 2*h*h*r4, -3*h*r3, (1 + 2*h)*r2
        fun = lambda a: ((aa*a + bb)*a + cc)*a - 1
        pts = [0., 4*rho]
        disc = bb*bb - 3*aa*cc
        if disc >= 0:
            pts.extend(y for y in ((-bb + sqrt(disc))/(3*aa), (-bb - sqrt(disc))/(3*aa))
                       if 0 < y < 4*rho)
        pts.sort()
        for y in pts:
            add(y, h*y*y)
        for s, t in zip(pts, pts[1:]):
            if fun(s)*fun(t) > 0:
                continue
            for _ in range(75):
                mid = (s + t)/2
                if fun(s)*fun(mid) <= 0:
                    t = mid
                else:
                    s = mid
            add(s, h*s*s)
    return min(opts)


def examples():
    for a in (.1, .5):
        r = [((1 - a)**j + (1 + a)**j)/2 for j in (2, 3, 4)]
        val = fit(*r)[0]
        print("two levels at 1 +/-", a, "constrained defect", val)
        assert abs(val) < 2e-14 if a < .2 else val > .01
    rho, q = 4/3, exp(-1)
    ground = (1 - q) * exp(-((1 + 2/expm1(2*pi/sqrt(3)))**3 - 1)/(1 - q))
    bound = ground * (1 - rho*q)**4 / (4 * (1 + rho**4 * q**4 * exp(8)))
    print("massless ground and 5-circle lower bounds", ground, bound)
    assert ground > .4808 and bound > .00004666
    assert exp(1/4) < rho
    print("slow 3-circle limit", 1 - (1 + exp(-.5))**2 / (2*(1 + exp(-1))))
    print("massive + slow, j=log2(P), lower bound on -log(defect)/ell")
    for j in (8, 12, 16, 24, 32, 64, 128, 256):
        y = j * log(2)
        ell = 6*y
        logw = (1 - ell - log(-expm1(-ell)) +
                3 * (y + log(sqrt(3)/pi) + log1p(pi/sqrt(3)*exp(-y))))
        lf, ls = 2 + logw + exp(logw), 1 - exp(2*y)
        u = max(lf, ls) + log1p(exp(-abs(lf - ls)))
        print(j, f"{-u/ell:.9f}")


if __name__ == "__main__":
    gates()
    finite()
    examples()
