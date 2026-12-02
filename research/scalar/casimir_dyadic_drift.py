"""Linear bounds on an entire propagation interval and exact mass drift checks."""
import argparse
from fractions import Fraction as F
from itertools import combinations, product
import json
from math import prod


def interval_rows(u, v, lam, g, scale_left, scale_right):
    """Rows with residual <= 0, in C,B,D order. g is the square root of gamma."""
    u, v, lam, g, scale_left, scale_right = map(F, (u, v, lam, g, scale_left, scale_right))
    if not 0 < u < v or min(g, scale_left, scale_right) <= 0:
        raise ValueError("ordered positive endpoints, positive budget root and scales required")
    mid = (u+v)/2
    rows = []
    for at_residual, at_mass, scale in ((u, v, scale_left), (v, u, scale_right)):
        rows.append({at_residual: (lam**2/scale, -2*lam/scale, 1/scale),
                     mid: (0, -2*g*at_mass/mid**2, 0),
                     at_mass: (0, scale, 0)})
    return rows


def weighted(values, weights):
    return sum(a*w for a, w in zip(values,weights))/sum(weights)


def moment_check(masses, weights, energies):
    avg = lambda vals: weighted(vals,weights)
    p = avg([m*m for m in masses])
    q = avg([m**4 for m in masses])
    d = q-p*p
    cov = avg([m*m*e for m,e in zip(masses,energies)])-p*avg(energies)
    assert 0 <= cov and cov**2*q <= d*d*p
    return cov**2*q == d*d*p


def checks():
    cases = 0
    for masses in combinations(map(F, range(6)), 3):
        for weights in product((F(1), F(3)), repeat=3):
            for first, second in product((F(0),F(1,3),F(1)), repeat=2):
                e0 = F(7)
                e1 = e0+first*(masses[1]-masses[0])
                energies = [e0,e1,e1+second*(masses[2]-masses[1])]
                moment_check(masses,weights,energies)
                cases += 1
    assert moment_check([F(0), F(3)], [F(40), F(1)], [F(7), F(10)])
    # B,C,D for a finite positive spectral measure. Rational transfer weights.
    xs, masses, ws = [F(1,2),F(1,3),F(1,7)], [0,1,3], [4,2,5]
    u,v,lam,g,z1,z2 = map(F,(2,8,3,2,5,7))
    mid = (u+v)/2
    def moments(t):
        return tuple(sum(w*x**int(t)*m**k for x,m,w in zip(xs,masses,ws)) for k in (0,2,4))
    for row, start, end, z in zip(interval_rows(u,v,lam,g,z1,z2),(u,v),(v,u),(z1,z2)):
        value = sum(sum(c*a for c,a in zip(coeffs,moments(t))) for t,coeffs in row.items())
        C,B,D = moments(start)
        assert value == z*moments(end)[1]+(D-2*lam*B+lam**2*C)/z-2*g*end*moments(mid)[1]/mid**2
    for j in range(1,16):
        assert sum(F(i,2**(i+1)) for i in range(j)) == 1-F(j+1,2**j)
    def beta_moment(k):
        return prod((F(2+i)/(F(11,2)+i) for i in range(k)),start=F(1))
    def mass_fraction_moment(k):
        return (beta_moment(k)+F(5,2)*beta_moment(k+1))/(1+F(5,2)*beta_moment(1))
    p_scaled = 14*15*mass_fraction_moment(1)
    q_scaled = 14*15*16*17*mass_fraction_moment(2)
    eta = (q_scaled-p_scaled**2)/p_scaled
    assert (p_scaled,eta) == (F(1120,13),F(648,13))
    assert p_scaled < eta**2/4-eta
    return {"rational_drift_checks":cases, "sharp_two_point_check":True,
            "linear_interval_rows_checked":2, "weighted_dyadic_checks":15,
            "gapless_shear_t_squared_p":str(p_scaled), "gapless_shear_tail_budget":str(eta)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--interval",nargs=6,metavar=("U","V","LAMBDA","SQRT_GAMMA","Z1","Z2"))
    args = parser.parse_args()
    if args.interval:
        rows = [{str(t):list(map(str,coeff)) for t,coeff in r.items()}
                for r in interval_rows(*args.interval)]
        print(json.dumps({"columns":["C","B","D"],"rows_upper_bounded_by_zero":rows},indent=2))
    else:
        print(json.dumps(checks(),indent=2))
