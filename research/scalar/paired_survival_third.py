"""Transfer the archived late endpoint score to one additional earlier merge."""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import json


def lower_after_split(z, denominator_upper):
    # Using a lower square root increases the denominator and rounds safely.
    scale = 10**18
    root = F(isqrt((z*scale**2)//1),scale)
    return 3*z*z/(64*denominator_upper*(2-root)**2)


if __name__=="__main__":
    src=Path(__file__).with_name("paired_survival_orbit_data")/"strata.json"
    for row in json.loads(src.read_text(),parse_float=F):
        strata=row["ordinary_axial_diagonal"]
        assert len(strata)==3 and all(s["coordinates"][0]=="late_product_A" for s in strata)
        z=max(F(0),min(s["lower"][0] for s in strata))
        den=row["working"]["first_mass_interval"][1]
        limit=lower_after_split(z,den)
        print(row["side"], "late product >=", z, "third relative loss >=",
              f"{(limit*10**12)//1 / 10**12:.12f}")
