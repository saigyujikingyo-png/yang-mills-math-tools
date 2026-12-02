"""Colour-sector bounds and elementary interfacial Wilson contractions for SU(2)."""

from fractions import Fraction as Q

from columns.certificate import bessel


def character_ratio(n, argument):
    """Rational enclosure of I_(n+1)(h)/I_1(h); n is twice the spin."""
    h = Q(argument)
    if n < 0 or int(n) != n or h < 0:
        raise ValueError("Use nonnegative twice-spin and field length.")
    if n == 0:
        return Q(1), Q(1)
    if h == 0:
        return Q(0), Q(0)
    numerator = bessel(n+1, h)
    denominator = bessel(1, h)
    return numerator[0]/denominator[1], numerator[1]/denominator[0]


def independent_stars(beta, spins_degrees, steps):
    """One independent set of vertices, for a specified number of time steps."""
    if steps < 1 or int(steps) != steps:
        raise ValueError("Use a positive number of steps.")
    lo = hi = Q(1)
    for spin, degree in spins_degrees:
        if degree < 1:
            raise ValueError("A charged site must have a nonempty star.")
        a, b = character_ratio(spin, Q(beta)*degree)
        lo *= a
        hi *= b
    return lo**steps, hi**steps


def fundamental_cycle(length):
    """Coefficient of P_left P_right after Haar integration on a simple cut cycle."""
    if length < 3 or int(length) != length:
        raise ValueError("Use a simple cycle of length at least three.")
    return Q(1,4)**(length-1)


def two_loop_moments(beta, steps):
    """Normalized electric-line correlators for adjacent and separated unit faces."""
    if steps < 0 or int(steps) != steps:
        raise ValueError("Use a nonnegative number of time steps.")
    A = character_ratio(1, beta)
    B = character_ratio(2, beta)
    def endpoint(i):
        adjacent = A[i]**(6*steps)*(1+3*B[i]**steps)/4
        separate = A[i]**(8*steps)
        return adjacent, separate
    return endpoint(0), endpoint(1)


if __name__ == "__main__":
    for beta in map(Q, ("0.5", "2.6", "12")):
        for n in (1,2):
            lo, hi = independent_stars(beta, [(n,6)], 1)
            print(beta, "twice_spin", n, "one_step_factor", float((lo+hi)/2))
    for d in (1,2,4,8):
        (lo,_), (hi,sep) = two_loop_moments(Q("2.6"), d)
        print("steps",d,"adjacent",float((lo+hi)/2),"separated",float(sep))
