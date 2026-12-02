"""Read the prespecified three-time test on the two Wilson archives with period 12 in probe units."""
from fractions import Fraction as F
from hashlib import sha256
import json

import numpy as np
from scipy.stats import t as student

from .ir_two_link_window import RAW, moment_twins, thermal_window
from .rest_diagonal_archive import ARCHIVE, BASELINE, check_orientation, diagonal


def assess():
    check_orientation()
    w = thermal_window()
    m = F(w["midpoint"])
    delta = F(w["direct_residual_allowance"])
    out = []
    precision = None
    for length,step in ((12,1),(24,2)):
        native = length//step
        chains = {"mixed":[],"shear":[]}
        configurations = 0
        for chain in range(12):
            name = f"L{length}_chain{chain:02d}.npz"
            with np.load(ARCHIVE/name) as ar, np.load(BASELINE/name) as ref:
                faces = ref["faces"]
                assert sha256(faces.tobytes()).hexdigest() == str(ar["reference_sha256"])
                assert float(ar["reference_error"]) < 5e-13
                field = diagonal(ar["parts"],faces,step)
            configurations += len(field)
            for key, source in (("mixed",field),("shear",field-field.mean(axis=2,keepdims=True))):
                raw = np.array([native**3*np.mean(source*np.roll(source,-step*k,axis=-1))
                                for k in range(1,7)])
                chains[key].append(raw)
        # Eight two-sided intervals across two boxes, two channels, two comparisons.
        # Independence and a t model apply at the level of the full chain means.
        critical = student.ppf(1-.05/(2*8),11)
        for key, values in chains.items():
            raw = np.asarray(values)*1000
            residual = raw[:,2] - 2*float(m)*raw[:,1] + float(m*m-delta)*raw[:,0]
            signed = raw[:,1:] @ np.asarray(RAW)/12
            for column,target in enumerate(("H-delta W1","L")):
                x = (residual,signed)[column]
                mean = x.mean()
                se = x.std(ddof=1)/np.sqrt(len(x))
                out.append({"box":length,"stride":step,"channel":key,"quantity":target,
                            "configurations":configurations,"chains":len(x),"mean_x1000":mean,
                            "se_x1000":se,"joint_working_interval_x1000":
                                [mean-critical*se,mean+critical*se]})
            if length==12 and key=="shear":
                models = moment_twins()["thermal_measures"]
                predictions = [float(F(row["W_over_W1"][4])) for row in models]
                midpoint = sum(predictions)/2
                discriminant = raw[:,4] - midpoint*raw[:,0]
                half = student.ppf(.975,11)*discriminant.std(ddof=1)/np.sqrt(12)
                half_split = (predictions[1]-predictions[0])*raw[:,0].mean()/2
                precision = {"mean_W2_over_mean_W1":raw[:,1].mean()/raw[:,0].mean(),
                             "mean_W3_over_mean_W1":raw[:,2].mean()/raw[:,0].mean(),
                             "fifth_lag_reference_midpoint":midpoint,
                             "whole_chain_mean_contrast_x1000":discriminant.mean(),
                             "nominal_95_halfwidth_x1000":half,
                             "half_model_split_at_measured_W1_x1000":half_split,
                             "halfwidth_over_half_model_split":half/half_split}
    return {"eight_comparisons":out,"fifth_lag_precision":precision}


if __name__ == "__main__":
    print(json.dumps(assess(),indent=2))
