"""Lower bounds for heat gaps on a sequence of integer Wilson cubes.

All accepted inequalities use outward Decimal enclosures. The float functions
only choose decimal witnesses. No measured purity is used in this module.
"""
from decimal import Decimal as Dec
import math
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(ROOT))
from scalar.mixed_paired_fractional_scale import Interval as I, odds


def ell(x):
    return (1+(-I.of(x)).exp()).ln()


def entropy(x):
    return ell(x)+x/(1+x.exp())


def h(u, y):
    return ell(u*y)-u*ell(y)


def slope(u, y):
    return u*(1/(1+(u*y).exp())-1/(1+y.exp()))


def initial(L, p, C, n):
    """Certify the common starting y for either a purity or a prefix bound."""
    assert L%2 == 0 and 2*n >= L and n < L
    assert p.low > Dec('.5') and p.high < 1
    y = (-2*odds(p).ln()).low
    if C is not None:
        assert L%4 == 0 and 0 < C.low <= C.high < Dec('.5')
        R = C/(1-C)
        b = I(2*n)/L
        assert ((b-1)*R.power(b-2)-(1+R)).low > 0
        y = min(y, (-2*R.ln()).low)
    return y


def tail(N, y, ratio=I('.6')):
    """Certify all sizes beyond N. Return a lower bound for N times the rate."""
    assert N >= 100
    sm = 1/(ratio+I(1)/(2*N))
    sp = 1/(ratio-I(1)/(2*N))
    assert sm.low > Dec('1.6') and sp.high < Dec('1.8')
    x = y/sp-I(8)/N
    assert x.low > 3
    r = (-x).exp()
    k = (1+r)*((1+r.power(sm))*(1+r).ln()/r+x*r.power(sm-1))/(1-r.power(sm-1))
    assert (3*k).high < 8
    out = y-3*sp*k*(1+I(1)/N)
    assert out.low > 0, out.low
    return out


# Proposal routines. None of their return values serve as an unchecked bound.
def midpoint(a):
    return float(a.low+(a.high-a.low)/2)


def find_zero(f, lo, hi):
    assert f(lo) <= 0 < f(hi)
    for _ in range(52):
        m = (lo+hi)/2
        if f(m) > 0:
            hi = m
        else:
            lo = m
    return hi


def proposed_log_odds(E, C, r, r0, extra=1.e-6):
    e, c, j, m = map(midpoint, (E, C, r, r0))
    def f(t):
        d = 1/(1+math.exp(t))
        b = math.expm1(c)-math.expm1(m*math.log1p(-d))
        return math.log(e)-((1-j)*math.log(b)+(j-m)*math.log(d))/(1-m)
    return I(format(find_zero(f, 0., 60.)+extra, '.11f'))


def propose_out(u, target):
    a, b = map(midpoint, (u, target))
    def f(y):
        return b-math.log1p(math.exp(-a*y))+a*math.log1p(math.exp(-y))
    return I(format(find_zero(f, .01, 20.)-1.e-10, '.11f'))


def verify_tail(E, C, r, r0, t):
    """Check the exclusion of transverse excited probability <= 1/(1+exp t)."""
    assert E.low > 0 and C.low > 0 and t.low > 0
    assert 0 < r0.low <= r0.high < r.low <= r.high < 1
    delta = 1/(1+t.exp())
    B = C.exp()-(1-delta).power(r0)
    test = (1-r0)*E.ln()-(1-r)*B.ln()-(r-r0)*delta.ln()
    assert test.low > 0, test.low
    return test


def pay(u, Y, Yp, b, C, r, r0):
    assert Yp.low > Y.high and r.high < u.low
    E = (u*ell(r*Yp)-r*ell(u*Yp)).exp()-1
    t = proposed_log_odds(E, C, r, r0)
    margin = verify_tail(E, C, r, r0, t)
    gain1 = b*ell(t)-ell(b*t)
    gain2 = b*(ell(u*Y)-ell(u*Yp))-u*(ell(b*Y)-ell(b*Yp))
    gain = I(min(gain1.low, gain2.low))
    assert gain.low > 0
    return gain, margin


def nearest(num, den, n):
    return (2*n*num+den)//(2*den)


def envelope(L, start):
    # Ties go up, irrespective of the float conventions of the host.
    return nearest(71, 125, L) if 3*L < 5*start else nearest(3, 5, L)


def certify(start, N, p, C=None, history=True):
    n0 = envelope(start, start)
    Y = I(initial(start, I(p), I(C) if C else None, n0))
    y0 = Y.low
    saved = {}
    paid, axes = 0, 0
    acc = I(0)
    minima = dict(holder=Dec('Infinity'), advance=Dec('Infinity'))
    y_min, first_paid = y0, None
    rate = (Y/start).low
    for L in range(start, N):
        n = envelope(L, start)
        assert n <= envelope(L+1, start) <= L
        saved[L] = (n, Y, acc)
        y_min = min(y_min, Y.low)
        rate = min(rate, (Y/L).low)
        u = I(n)/L
        b = I(L+1)/L
        r = I(nearest(93, 200, L))/L
        inv = I(1)
        for i in range(4):
            # Include the entropy of the fourth leg as well.
            penalty = (1-1/b)*inv*entropy(Y)/(L**4)
            if i == 3:
                Y = I((b*Y).low)
            else:
                gain = I(0)
                if history and n >= start:
                    n_old, y_old, past = saved[n]
                    r0 = I(n_old)/L
                    if r0.high < r.low and r.high < u.low:
                        A = 1/(inv*u*u)
                        delta = n**4*(acc-past)
                        Yp = Y+I('.11')/L
                        cap = A*(h(I(n_old)/n, y_old)+r0/u*delta)-r0*h(u, Yp)
                        gain, margin = pay(u, Y, Yp, b, cap, r, r0)
                        minima['holder'] = min(minima['holder'], margin.low)
                        if not paid:
                            first_paid = L
                        paid += 1
                target = b*ell(u*Y)-u*ell(b*Y)-gain
                proposal = propose_out(u, target)
                margin = h(u, proposal)-target
                assert proposal.low > 0 and margin.low > 0
                minima['advance'] = min(minima['advance'], margin.low)
                Y = proposal
                axes += 1
            acc += penalty
            inv /= b
    bound = tail(N, Y)*start/N
    assert (I(rate)*start).low >= bound.low
    return dict(L0=start, p=p, C=C, y0_lower=str(y0)[:13],
                minimum_rate_before_tail=str(rate)[:14],
                minimum_at_cube=str(y_min)[:13], first_paid=first_paid,
                paid=paid, spatial_steps=axes, N=N, yN_lower=str(Y.low)[:13],
                min_log_Holder_margin_gt='1e-10' if minima['holder'] > Dec('1e-10') else '0',
                min_axis_margin_gt='1e-14' if minima['advance'] > Dec('1e-14') else '0',
                mass_times_seed_lower=str(bound.low)[:14])


if __name__ == '__main__':
    for test in ((4, 140, '.94345'), (6, 208, '.94012'), (8, 240, '.93795', '.03205'),
                 (12, 512, '.93724', '.03243')):
        print(certify(*test), flush=True)
