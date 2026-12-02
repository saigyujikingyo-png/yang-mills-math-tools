"""Compare retained-sign blocks at matched physical displacement, depth and thickness."""
import json
from math import exp, log, sqrt
from pathlib import Path

from scipy.stats import t as student


HERE = Path(__file__).parent


def read(relative):
    return json.loads((HERE/relative).read_text())


def bound(side, nt, n, initial, block, xi, weight):
    rate = -log(xi)/n
    prefactor = sqrt(weight)*exp(-rate*(initial+block))
    factor = 2*exp(-rate*block)
    assert 2*(initial+block) >= n
    return dict(side=side, inverse_aTc=nt, short_circle_steps=n, first_arm_steps=initial,
                block_steps=block, xi=xi, amplitude_weight=weight,
                energy_lattice_lower=max(0.,rate), energy_over_Tc_lower=max(0.,nt*rate),
                posterior_square_prefactor=prefactor, layer_multiplier=factor,
                all_mismatch_lower=max(0.,(1-prefactor)/2) if factor<=1 else 0.,
                first_three_mismatch_lower=[max(0.,(1-prefactor*factor**j)/2) for j in range(3)])


def main():
    coarse = read("mixed_paired_purity_data/summary.json")
    sewn = read("mixed_paired_sewn_data/combined.json")
    old = read("mixed_odd_deeper_slice_data/joint-bounds.json")
    axis = old["by_period"]["10"]["partition"]["box"][0][0]
    one_orbit = (1-axis)/12
    lower = exp(sewn["log_ratio"] - student.isf(.02, sewn["df"])*sewn["se_working"])
    if lower>1:
        raise ValueError("The working interval misses the physical purity range.")
    coarse_row = bound(2,4,4,1,2,coarse["xi_working_upper"],1.)
    fine_row = bound(6,8,10,2,4,one_orbit/lower,27/8)
    # All lengths and all blocks use the same four scalar inputs.
    fail = coarse["joint_nominal_failure_upper"]+old["tail"]+.02
    assert fail < .05
    out = dict(common_displacement_Tc=.25, initial_arm_Tc=.25, common_block_Tc=.5,
               box_sides_Tc=[.5,.75], nominal_failure_union=fail, coarse=coarse_row, fine=fine_row,
               fine_axial_seam_lower=axis, fine_mixed_character_cost_upper=one_orbit,
               fine_purity_one_sided_98_lower=lower,
               common_all_mismatch_lower=min(coarse_row["all_mismatch_lower"],fine_row["all_mismatch_lower"]),
               common_filtered_energy_over_Tc_lower=min(coarse_row["energy_over_Tc_lower"],
                                                        fine_row["energy_over_Tc_lower"]))
    Path(__file__).with_suffix(".json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print(json.dumps(out,indent=2))


if __name__=="__main__":
    main()
