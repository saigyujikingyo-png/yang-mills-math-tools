"""Finite thermal-circle geometry of the unnormalized Ward cross-order pencil."""
import argparse
from fractions import Fraction as F
from math import factorial

if __package__:
    from .energy_range_affine import range_readout_coefficients
else:
    from energy_range_affine import range_readout_coefficients


def polynomial(coefficients, x):
    value = 0
    for c in reversed(coefficients):
        value = x*value+c
    return value


def soft_threshold(order):
    return F(928*order**2-55, 15)


def return_envelope(order, period):
    """Uniform upper bound on the returning cross term divided by the forward norm."""
    t = period-4
    if t <= 8*order:
        return None
    u = F(8*order,t)
    return (1+u)**(t+8*order)*(1-u)**(t-8*order)/2


def diagnose(order, period):
    if order < 1 or period < 1:
        raise ValueError("order and period in transfer steps must be positive")
    degree = 8*order+1
    result = {"order":order,"period_in_steps":period,"last_raw_separation_in_steps":degree,
              "separations_fit":period>=degree,
              "universal_thermal_psd_on_fitting_circle": degree<=period<=degree+2,
              "sign_change_threshold_soft_pair":str(soft_threshold(order))}
    if period>8*order+4:
        # Logarithms keep the display usable even when the rational bound has many digits.
        from math import log, log1p
        t = period-4
        u = 8*order/t
        result["log_return_envelope_approx"] = ((t+8*order)*log1p(u)
                                                +(t-8*order)*log1p(-u)-log(2))
    return result


def check():
    checks = 0
    difference_checks = 0
    for n in range(1,7):
        r = range_readout_coefficients(n,"cross")
        d = 8*n+1
        assert len(r) == d+1 and r[d] > 0 and r[:2] == [0,0] and r[2] == -80*n*n
        for j in range(5):
            aj = F(sum(c*(-k)**j for k,c in enumerate(r)), factorial(j))
            if j <= 2:
                assert aj == 0
            if j == 3:
                assert aj == -80*n*n
            if j == 4:
                assert 2*aj == 80*n*n*soft_threshold(n)
        for period in (d,d+1,d+2):
            for x in (F(1,1000),F(1,16),F(1,2),F(4,5),F(99,100)):
                assert polynomial(r,x)+x**period*polynomial(r,1/x) > 0
                checks += 1
        # A negative two-level system immediately beyond the last universal period.
        x = F(1, 2**(32*n+20))
        assert polynomial(r,x)+x**(d+3)*polynomial(r,1/x) < 0
        extra = range_readout_coefficients(n,"cross_difference")
        for period in (d+1,d+2,d+3):
            for x in (F(1,16),F(1,2),F(9,10)):
                pair = polynomial(extra,x)+x**period*polynomial(extra,1/x)
                assert pair == (1-x)*(polynomial(r,x)-x**(period-1)*polynomial(r,1/x))
                assert pair <= 0
                difference_checks += 1
    for n in (1,2,4):
        period = 4+128*n*n
        bound = return_envelope(n,period)
        assert bound < F(83,100)
        r = range_readout_coefficients(n,"cross")
        for x in (F(1,2),F(7,8),F(99,100)):
            norm = x*(1-x)**2
            assert 0 < x**period*polynomial(r,1/x) < bound*norm
    return {"positive_two_level_checks":checks,"extra_difference_pair_checks":difference_checks,
            "sharp_period_examples":6,
            "soft_threshold_n1":str(soft_threshold(1)),
            "return_envelope_n1_p132":float(return_envelope(1,132))}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--geometry",type=int,nargs=2,metavar=("N","P"))
    args = parser.parse_args()
    print(diagnose(*args.geometry) if args.geometry else check())
