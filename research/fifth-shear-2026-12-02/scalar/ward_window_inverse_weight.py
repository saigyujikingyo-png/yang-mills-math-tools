"""Certify the infrared inverse-moment weight of the published aggregate row."""

from fractions import Fraction as F
from math import factorial

from columns.certificate import exp_upper, lower
from .ward_tent_scale_bridge import A, C, GAMMA, hat


def weighted_slack_lower(t):
    # Both fold evaluations must be rounded in the adverse direction.
    later_low = 1/exp_upper(GAMMA*t)
    earlier_high = 1/sum(t**j/factorial(j) for j in range(49))
    return lower(t**5*(hat(later_low,A)-hat(earlier_high,C)))


def certificate():
    endpoints = [GAMMA**i for i in range(10)]
    values = [weighted_slack_lower(t) for t in endpoints]
    assert min(values) > 0
    captured = lower(GAMMA**5*sum(min(a,b) for a,b in zip(values,values[1:])))
    assert captured > F("41.29478")
    print("nine-step lower coefficient", captured, ">", F("41.29478"))
    return captured


if __name__ == "__main__":
    certificate()
