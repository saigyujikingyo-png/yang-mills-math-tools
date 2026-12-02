"""Certified two-dimensional Wilson comparison of the staple cap and holonomy density."""

from decimal import Decimal
from fractions import Fraction as Q
from math import isqrt

if __package__:
    from .mixed_paired_fractional_scale import Interval as I
    from .mixed_paired_kernel_midpoint import bessel
else:
    from mixed_paired_fractional_scale import Interval as I
    from mixed_paired_kernel_midpoint import bessel

P, R = Q(87, 1000), Q(17, 1000)
TAU = Q(9, 11)
D = 5


def interval(r):
    r = Q(r)
    return I(r.numerator)/r.denominator


def root(r):
    scale = 10**15
    base = isqrt(r.numerator*scale**2//r.denominator)
    return Q(base, scale), Q(base+1, scale)


def geometric_sum(q):
    return (4-3*q+q*q)/(1-q)**3


def envelope():
    for nu, limit in [(1, P), (2, R)]:
        s = Q(2*nu+1, 44)
        assert (1-s+s*s/2)**36 < limit
    assert (-interval(3*TAU+Q(25, 2)*TAU*TAU/36)).exp().low > Decimal('.068')
    b = P*geometric_sum(R)
    b2 = P*P*geometric_sum(R*R)
    z = 1+P*P/(1-R*R)
    ell = b2-P*P/(1-R*R)
    g = root((1+b2)*ell)[1]
    g_tail = root((1+b2)*(ell-3*P*P))[1]
    mixed = 2*root(1+b2)[1]*P*P+(b-4*P)*g+4*P*g_tail
    grad_w = 2*root(Q(2))[1]*P*P+2*(b2-4*P*P)
    error = 2*mixed/(1-b)+grad_w
    upper = (2*g+error)**2
    lower_root = 2*Q('.068')*root(3/z)[0]-2*g_tail-error
    assert lower_root > 0
    lower = lower_root**2
    cap = (1+b)**2
    assert lower > Q('.02113') and upper < Q('.14964')
    assert cap < Q('1.85430') and cap*upper/3 < Q('.09250')
    return b, b2, lower, upper, cap


def quadrature_errors(b, b2):
    # Bound sums of (d^power)(b_d^order) from a starting d by term ratios.
    def tail(start, power, order):
        ratio = ((Q(start+1, start))**power)*R**order
        assert ratio < 1
        term = start**power*(P*R**(start-2))**order
        return term/(1-ratio)

    delta_k = tail(D+1, 2, 1)
    delta_grad_k = tail(D+1, 3, 1)
    delta_z = tail(D+1, 0, 2)
    delta_w = tail(D+1, 2, 2)
    delta_grad_w = 2*tail(D+1, 3, 2)
    grad_k = tail(2, 3, 1)
    grad_w = 2*tail(2, 3, 2)
    delta_marginal = delta_w+(1+b2)*delta_z
    score_sup = 2*grad_k/(1-b)+grad_w
    score_error = 2*(delta_grad_k/(1-b)+grad_k*(delta_k/(1-b)**2+b**14/(1-b)))
    score_error += delta_grad_w+grad_w*(delta_w+b2**6/(1-b2))
    err_force = delta_marginal*score_sup**2+(1+b2)*score_error*(2*score_sup+score_error)
    delta_joint = 2*(1+b)*delta_k+(1+b)**2*delta_z
    delta_product = 2*(1+b2)*delta_marginal
    err_log = delta_k/(1-b)+b**25/(25*(1-b))
    err_mu = 2*((delta_joint+delta_product)*b/(1-b)+(1+b)**2*err_log)
    # sup error once for the true integral and once for the truncated node evaluation.
    return 2*err_force, 2*err_mu, delta_k, delta_z


def gaussian_nodes():
    # cos(pi/64) by half-angle, all subsequent cos(i*pi/64) by recurrence.
    c = I(0)
    for _ in range(5):
        c = ((1+c)/2).sqrt()
    prev, now = I(1), c
    result = []
    for _ in range(1, 64):
        s2 = 1-now*now
        assert s2.low > 0
        chi, derivative = [I(1), 2*now], [I(0), I(2)]
        for d in range(2, D):
            chi.append(2*now*chi[-1]-chi[-2])
            derivative.append(2*chi[-2]+2*now*derivative[-1]-derivative[-2])
        result.append((s2/32, s2, chi, derivative))
        prev, now = now, 2*c*now-prev
    assert sum(row[0] for row in result).low <= 1 <= sum(row[0] for row in result).high
    return result


def coefficients(m):
    if m is None:
        tau = interval(TAU)
        return [(-tau*(d*d-1)).exp() for d in range(1, D+1)]
    beta = 11*m*m//18
    assert 18*beta == 11*m*m and beta%2 == 0
    base = bessel(1, beta)
    return [I(1)]+[(bessel(d, beta)/base).power(m*m) for d in range(2, D+1)]


def widen(box, eps):
    return box+I(-interval(eps).high, interval(eps).high)


def certify_point(m, nodes, errors):
    b = coefficients(m)
    b_sq = [v*v for v in b]
    z = sum(b_sq)
    rows = []
    for weight, s2, chi, der in nodes:
        w = sum(c*f*f for c, f in zip(b_sq, chi))
        dw = 2*sum(c*f*g for c, f, g in zip(b_sq, chi, der))
        rows.append((weight, s2, chi, der, w, dw))
    score = mu = I(0)
    for wx, _, cx, _, mx, _ in rows:
        left = [c*f for c, f in zip(b, cx)]
        for wy, s2, cy, dy, my, dmy in rows:
            kernel = sum(x*y for x, y in zip(left, cy))
            deriv = sum(x*y for x, y in zip(left, dy))
            grad = 2*deriv/kernel-dmy/my
            score += wx*wy*mx/z*s2*grad*grad
            mu += 2*wx*wy*(kernel*kernel/z-mx*my/(z*z))*kernel.ln()
    err_score, err_mu, delta_k, delta_z = errors
    score = widen(score, err_score)
    mu = widen(mu, err_mu)
    maximum = sum((i+1)**2*c for i, c in enumerate(b))+I(0, interval(delta_k).high)
    eff = maximum*maximum*score/3
    zfull = z+I(0, interval(delta_z).high)
    purity = (sum(c*c for c in b_sq)+I(0, interval(delta_z).high))/(zfull*zfull)
    raw = None
    if m is not None:
        t = 2*(11*m*m//18)
        cap = I(t).exp()*t/(2*bessel(1, t))
        if m == 6:
            assert cap.low > Decimal('368.96')
        raw = cap*score/3
    return score, mu, eff, purity, raw


def show(box):
    if box is None:
        return 'diverges'
    return f'[{box.low:.11g}, {box.high:.11g}]'


if __name__ == '__main__':
    B, B2, lower, upper, cap = envelope()
    print('Uniform force squared, cap, KL budget:', float(lower), float(upper),
          float(cap), float(cap*upper/3))
    error = quadrature_errors(B, B2)
    print('Two-sided quadrature errors for force squared and KL:', *(float(x) for x in error[:2]))
    nodes = gaussian_nodes()
    published = {
        6: [('.0823504', '.0825019'), ('.0263917', '.0264013'), ('.0489992', '.0490894'),
            ('.98698288', '.98698289'), ('10.1280', '10.1468')],
        12: [('.0899481', '.0900996'), ('.0287269', '.0287365'), ('.0547542', '.0548465'),
             ('.98584868', '.98584869'), ('87.9281', '88.0762')],
        None: [('.0926138', '.0927653'), ('.0295430', '.0295526'), ('.0568155', '.0569085'),
               ('.98545299', '.98545300')]}
    for m in (6, 12, None):
        values = certify_point(m, nodes, error)
        score, mu, eff, purity, raw = values
        assert score.low > Decimal('.02113') and eff.high < Decimal('.09250')
        assert 0 < mu.low < mu.high < eff.high < Decimal('.11655')
        assert purity.low > Decimal('.98') and (raw is None or raw.low > Decimal('2.59'))
        for value, (lo, hi) in zip(values, published[m]):
            assert Decimal(lo) < value.low <= value.high < Decimal(hi)
        print('m', m, ' | '.join(show(v) for v in values))
