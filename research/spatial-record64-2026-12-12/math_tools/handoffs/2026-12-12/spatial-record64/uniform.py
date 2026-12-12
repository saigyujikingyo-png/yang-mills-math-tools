"""Finite enclosures for all integer starting lengths >= 10^6."""
from decimal import Decimal as Dec
from record import I, ell, entropy, h, slope, odds, proposed_log_odds, verify_tail, tail


NMIN = 10**6
EPS = I(0, (I(1)/NMIN).high)
EARLY = I('.568')
LATE = I('.600')
FLOOR = I('6.732')
ACTIVATE = I('6.733')


def cap_and_pay(y, u, gamma):
    # At the old cube n recover a moment at max(n_old, round(.6*n)).
    # The earlier aspect ratio was either .568 or .6, so this is round(.6*n).
    u0 = LATE + I(-1, 1)*EPS/(2*u)
    r0 = u*u0
    r = I('.465')+I(-1, 1)*EPS/2
    A = I(1, (gamma*gamma).high)/(u*u)
    yp = y+I('.11')*EPS
    assert r.high < u.low and r0.high < r.low
    C = A*(h(u0, FLOOR)+u0*(1-u*u/A)*entropy(FLOOR))-r0*h(u, yp)
    E = (u*ell(r*yp)-r*ell(u*yp)).exp()-1
    # Use the worst endpoints in the two tail comparisons.
    Elow, Chigh = I(E.low), I(C.high)
    t = proposed_log_odds(Elow, Chigh, r, r0, .001)
    margin = verify_tail(Elow, Chigh, r, r0, t)
    left = ell(t)+t/(1+(gamma*t).exp())
    right = I('.11')*u*(1/(1+(u*yp).exp())-1/(1+y.exp()))
    return I(min(left.low, right.low)), margin


def band(Late, base, stride, denominator):
    d = I(base, base+stride)/denominator
    y = d-9*EPS
    assert y.low > FLOOR.high
    u = (LATE if Late else EARLY)+I(-1, 1)*EPS/2
    gamma = 1+EPS
    if Late:
        pay, margin = cap_and_pay(y, u, gamma)
        desired = (I('.002')+I('1.25')*(d-ACTIVATE))*gamma.power(I('.25'))
    else:
        pay, margin = I(0), I(1)
        desired = I('1.6')*(d-I('6.805'))
    K = (ell(u*y)+u*y/(1+y.exp())-pay)/slope(u, y)
    assert K.low > 0 and K.high < 3
    v = d-3*gamma*K
    assert (v-desired).low > 0, (base, v.low, desired.high)
    return (v-desired).low, margin.low, pay.low


def uniform():
    p, chord = I('.93672'), I('.03271')
    R = chord/(1-chord)
    b = 2*EARLY+I(-1, 1)*EPS
    assert ((b-1)*R.power(b-2)-(1+R)).low > 0
    c, m = I('6.805'), I('.0314')
    assert min((-2*odds(p).ln()).low, (-2*R.ln()).low) > (c-m).high
    r1 = I(5)/3+EPS
    assert (c-m*r1.power(I('1.6'))).low > ACTIVATE.high
    assert (ACTIVATE+I('.0016')*(I(43).power(I('1.25'))-1)).low > Dec('6.9')
    proof = {}
    for late, x0, x1, step in ((False, 673300, 677400, 4), (True, 673300, 690000, 4)):
        vals = [band(late, j, step, 100000) for j in range(x0, x1, step)]
        lo = [min(col) for col in zip(*vals)]
        proof['after' if late else 'before'] = dict(
            cells=len(vals), comparison_slack=str(lo[0])[:14],
            min_Holder_slack=str(lo[1])[:14] if late else None,
            min_Sigma_times_L=str(lo[2])[:14] if late else '0')
    gap = tail(NMIN, I('6.9'))/(43*r1)
    assert gap.low > Dec('.0013')
    return dict(start_at=NMIN, seed_purity=str(p.low), seed_chord=str(chord.low),
                ratio_at_switch_upper='1.666668', ratio_at_tail_upper='71.66672',
                mass_times_seed_lower=str(gap.low)[:14], proof=proof)


if __name__ == '__main__':
    print(uniform())
