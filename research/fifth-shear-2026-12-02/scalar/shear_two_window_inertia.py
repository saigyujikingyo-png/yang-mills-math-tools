"""Test one proposed return bound against all supplied orders of one vacuum spectrum."""
import argparse
from fractions import Fraction
import json

from .shear_renewal_single_copy import bordered_pencil
from .wilson_inertia_count import inertia


def check_orders(moments, q):
    if not 0 <= q < 1:
        raise ValueError("q must belong to [0,1)")
    if len(moments) < 2 or len(moments) % 2 or moments[0] <= 0:
        raise ValueError("supply s0 through s(2d+1), with s0 positive")
    size = len(moments) // 2
    # A positive spectral measure on [0,1] gives both nonnegative forms.
    for at_one in (False, True):
        matrix = [[moments[i+j]-moments[i+j+1] if at_one else moments[i+j+1]
                   for j in range(size)] for i in range(size)]
        if inertia(matrix)[1]:
            raise ValueError("the moments violate positivity on [0,1]")
    counts = [inertia(bordered_pencil(q, moments[:2*d+2]))[0] for d in range(size)]
    assert counts[0] == 1 and all(a <= b for a, b in zip(counts, counts[1:]))
    return {"tested_through_degree":size-1, "positive_counts":counts,
            "first_excluded_degree":next((d for d, n in enumerate(counts) if n > 1), None)}


def example():
    points = (Fraction(2,3), Fraction(9,10))
    weights = (Fraction(9,10), Fraction(1,10))
    moments = [sum(w*x**n for w, x in zip(weights, points)) for n in range(8)]
    sharp = weights[1]*points[0] + weights[0]*points[1]
    assert sharp == Fraction(263,300)
    rejected = check_orders(moments, Fraction(17,20))
    boundary = check_orders(moments, sharp)
    assert rejected["positive_counts"] == [1,2,2,2]
    assert boundary["positive_counts"] == [1,1,1,1]
    return {"exact_two_atom_bound":str(sharp), "at_17_over_20":rejected,
            "at_the_sharp_bound":boundary}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--q", type=Fraction)
    parser.add_argument("--moments", nargs="+", type=Fraction)
    args = parser.parse_args()
    if (args.q is None) != (args.moments is None):
        parser.error("supply --q and --moments together")
    try:
        result = example() if args.q is None else check_orders(args.moments, args.q)
    except ValueError as error:
        parser.error(str(error))
    print(json.dumps(result,indent=2))
