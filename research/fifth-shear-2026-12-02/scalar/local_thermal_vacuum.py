"""Uniform-in-space error from closing a time interval of the SU(2) Wilson lattice."""

from fractions import Fraction as F

from columns.certificate import endpoint_ratio, exp_upper, upper


def certificate(beta_t, beta_s, block, rate_base):
    if beta_t <= 0 or beta_s < 0 or block < 1 or rate_base <= 1:
        raise ValueError("need positive time coupling, nonnegative space coupling and a decaying rate")
    ratio = exp_upper(8*beta_s*(block-1)) * endpoint_ratio(beta_t, block)
    one_block = upper((ratio-1)/(ratio+1))
    weighted = one_block * rate_base**block
    if weighted >= 1:
        raise ValueError("the block propagation estimate does not contract at this rate")
    temporal_sum = 2*sum(rate_base**j for j in range(block))/(1-weighted)-1
    feedback = upper(12*beta_s*temporal_sum)
    if feedback >= 1:
        raise ValueError("spatial feedback exceeds the budget")
    return one_block, feedback, 2*rate_base**(block-1)/(1-feedback)


def largest_ward_error(volume, period, last_v, base, prefactor):
    span = last_v + 4
    if period <= span:
        raise ValueError("the measured word must fit inside the cut circle")
    distance = (period-span)//2
    return F(512*volume, 3)*prefactor/base**distance


if __name__ == "__main__":
    for spatial, block, base in [(F(1, 200000), 7, F(17, 10)),
                                 (F(1, 1000), 5, F(7, 5))]:
        tau, alpha, prefactor = certificate(F("2.299188"), spatial, block, base)
        print("spatial coupling", spatial, "block", block, "rate base", base)
        print("tau, feedback, two-boundary prefactor", *(float(x) for x in (tau, alpha, prefactor)))
        for time in (24, 48, 96, 128, 192):
            error = largest_ward_error(64, time, 9, base, prefactor)
            print("period", time, "absolute C(v) error for v<=9", float(error))
