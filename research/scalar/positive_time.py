"""Finite moment witnesses for the positive-time difference of scalar correlations."""

from fractions import Fraction as Q


def witness_degree(q, edge_min, mass_min):
    """First degree certified by the Chebyshev envelope on a known slow interval.

    The tested measure is normalized by the undifferenced equal-time variance,
    so its total mass is at most one. A witness checks positive times 1..2d+3.
    """
    q, edge_min, mass_min = map(Q,(q,edge_min,mass_min))
    if not (0 < q < edge_min <= 1 and 0 < mass_min <= 1):
        raise ValueError("Require a positive spectral mass strictly beyond q.")
    argument = 2*edge_min/q-1
    previous, current = Q(1), Q(1)
    degree = 0
    while (edge_min-q)*mass_min*current**2 <= q:
        previous, current = current, argument if degree==0 else 2*argument*current-previous
        degree += 1
    margin = (edge_min-q)*mass_min*current**2-q
    return degree, margin


def infinite_box_witness(q):
    """Rational annulus bound for the 3D harmonic magnetic-scalar density."""
    q = Q(q)
    if not 0 < q < 1:
        raise ValueError("Use a proposed contraction strictly between zero and one.")
    r = (1+q)/2
    radius = (1-q)/4
    pi_hi = Q(22,7)
    mass = r*Q(31,32)*radius**6/(15*pi_hi**5)
    return witness_degree(q,r,mass)


def fixed_box_witness(q, cells):
    """Use the lowest singlet shell, after the same positive-time first difference."""
    q = Q(q)
    if cells < 1:
        raise ValueError("Use a spatial box containing a cube.")
    r = 1-Q(9,cells+1)
    weight = Q(2,cells**2*(cells+1)**3)
    difference = Q(5,cells+6)
    return witness_degree(q,r,weight*r*difference)


if __name__ == "__main__":
    for proposed in ("1/2","3/4","9/10","99/100"):
        q = Q(proposed)
        n = int(18/(1-q))-1
        inf_degree, margin = infinite_box_witness(q)
        finite_degree, _ = fixed_box_witness(q,n)
        print("q",q,"infinite_box_degree",inf_degree,"last_time",2*inf_degree+3,
              "margin_approx",float(margin),"finite_box",n,"finite_degree",finite_degree)
