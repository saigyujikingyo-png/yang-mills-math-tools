"""Combine the physical centered plaquette pairs with the common-diagonal Gram bounds."""

from fractions import Fraction as F
import json

from .energy_range_loop_bound import round_up
from .shared_path_remainder_witness import FOLDER, load


def combine(physical,duals,filename):
    norm_m = F(duals["N_M"]["upper_exact"])
    norm_e = F(duals["N_E"]["upper_exact"])
    total_l = F(physical["mixed+shear"]["L_upper_exact"])
    shear_l = F(physical["shear+scalar/4"]["L_upper_exact"])
    # Allocate the coefficient 4 of the single common D between the two squares.
    def charge(a):
        return norm_m/(4*a)+norm_e/(4*(4-a))
    ruler = min((F(i,64) for i in range(1,256)),key=charge)
    results = {"L_E":shear_l, "R_E-8D":shear_l+norm_e/32,
               "R_M+R_E-4D":total_l+charge(ruler)}
    assert results["R_M+R_E-4D"] < F("24.583497092")
    print("common D allocation",ruler,4-ruler)
    for name,value in results.items():
        print(name,round_up(value))
    result = {"ruler_M":str(ruler),"ruler_E":str(4-ruler),
              "upper_exact":{k:str(v) for k,v in results.items()},
              "upper_round_up":{k:round_up(v) for k,v in results.items()}}
    (FOLDER/filename).write_text(json.dumps(result,indent=2)+"\n")


def main():
    physical = {row["channel"]:row for row in json.loads((FOLDER/"signed_adjacent_bounds.json").read_text())
                if row["periods"] == [4,4,4,12]}
    combine(physical,load("shared_joint_certificate.json.gz")["support_duals"],"shared_remainder_support.json")
    sharper = json.loads((FOLDER/"two_link_transverse_bounds.json").read_text())["caps"]
    physical = {k:{"L_upper_exact":v["L_upper"]} for k,v in sharper.items()}
    combine(physical,load("shared_transverse_certificate.json.gz")["support_duals"],"transverse_remainder_support.json")


if __name__ == "__main__":
    main()
