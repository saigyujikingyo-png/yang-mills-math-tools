"""Connect local Wilson prediction squares to the released twelve-layer signed Haar integral."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

from .midpoint_purity_haar import ETA, V, dot, midpoint_error, quat_mul, star_factor, time_face
from .midpoint_purity_joint import OBS, source
from .shear_spatial_prediction import spatial_shells


DATA = Path(__file__).resolve().parents[1] / "math_tools" / "frontier_2026"
MARGIN = midpoint_error()
BASIS = tuple(tuple(F(j == i) for j in range(4)) for i in range(4))
IDENTITY, I, J, _ = BASIS


def homogeneous_source(old, new):
    # One even temporal link touches one outgoing and one incoming face per axis.
    outgoing = [tuple(time_face(e, new[i], IDENTITY, old[i]) for e in BASIS) for i in range(3)]
    incoming = [tuple(time_face(IDENTITY, new[i], e, old[i]) for e in BASIS) for i in range(3)]
    _, mean = star_factor(outgoing + incoming)
    row = []
    for i in range(3):
        j, k = (i + 1) % 3, (i + 2) % 3
        magnetic = [dot(quat_mul(v[j], v[k]), quat_mul(v[k], v[j])) for v in (old, new)]
        electric = (dot(outgoing[i], mean) + dot(incoming[i], mean)) / 2
        row.append(electric - sum(magnetic) / 2)
    return tuple(x - sum(row) / 3 for x in row)


def residual_on_slices(slices):
    rows = [homogeneous_source(slices[t], slices[(t+1) % 12]) for t in range(12)]
    def lag(k):
        return F(V, 36) * sum(dot(row, rows[(t+k) % 12]) for t, row in enumerate(rows))
    return lag(6) - ETA*lag(1)


def pointwise_witnesses():
    a, b = (I, J, IDENTITY), (I, IDENTITY, J)
    stationary = residual_on_slices([a] * 12)
    alternating = residual_on_slices([a] * 6 + [b] * 6)
    assert stationary == F(512, 9) * (1 - ETA)
    assert F("56.795067") < stationary + MARGIN < F("56.795068")
    assert F("-23.551529") < alternating + MARGIN < F("-23.551528")
    return {"constant_flux_H_tilde": str(stationary),
            "positive_shifted_integrand": float(stationary + MARGIN),
            "switch_after_six_shifted_integrand": float(alternating + MARGIN)}


def signed_loss_control():
    # Strictly positive two-state transition, eigenvalues 1 and 1/2, on the 12-cycle.
    from itertools import product
    z = n5 = n6 = F(0)
    for spins in product((-1, 1), repeat=12):
        w = F(1)
        for i, s in enumerate(spins):
            w *= F(2 + s * spins[(i+1) % 12], 4)
        z += w
        n5 += w * spins[0] * spins[5]
        n6 += w * spins[0] * spins[6]
    c6 = n6 / z
    assert c6 == F(128, 4097) and n5 >= n6
    w1 = F(1, 96)
    local_cost_lower = F(64, 12) * c6**2
    assert -ETA*w1 + 2*MARGIN < 0 < local_cost_lower - ETA*w1
    return {"bit_control_true_residual": str(-ETA*w1),
            "bit_control_three_square_cost_lower": str(local_cost_lower),
            "bit_control_three_square_residual_lower": float(local_cost_lower - ETA*w1)}


def signed_sample():
    import numpy as np
    released = source(OBS)
    assert released["sha256"] == "03eeb5c2ff10dd6947676ee9e4ef1876ec9257c455832c690d914fad59a7f1b4"
    with np.load(OBS, allow_pickle=False) as archive:
        data = archive["midpoint"]
        means = [sum(F.from_float(float(x)) for x in data[:, :, j].flat) / data[:, :, j].size
                 for j in (0, 11)]
    contrast = means[1] - ETA*means[0]
    assert abs(float(contrast) - released["contrast_mean"]) < 1e-17
    upper = F.from_float(released["contrast_upper_98"])
    return {"signed_chain_mean_exact_on_saved_floats": str(contrast),
            "signed_chain_mean": float(contrast),
            "true_H6_working_upper_98": float(upper),
            "released_Haar_working_upper_98_via_bridge": float(upper + 2*MARGIN),
            "equal_b_scale_using_measured_W1": float((ETA*means[0] - 2*MARGIN) / V)}


def bound_row(b_upper, w1_lower):
    if any(x < 0 for x in b_upper) or w1_lower < 0:
        raise ValueError("local upper bounds and the W1 lower bound must be nonnegative")
    cost = sum(n*u for n, u in zip((13, 44, 7), b_upper, strict=True))
    direct = cost - ETA*w1_lower
    shifted = direct + 2*MARGIN
    return {"original_heat_window_sufficient": direct <= 0,
            "released_Haar_sign_sufficient": shifted <= 0, "original_row": str(direct),
            "release_row_decimal": float(shifted)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--direct-upper", type=F, help="certified upper of E_Q[H_tilde]")
    parser.add_argument("--b-upper", nargs=3, type=F, metavar=("B1", "B2", "B3"))
    parser.add_argument("--w1-lower", type=F)
    args = parser.parse_args()
    if (args.b_upper is None) != (args.w1_lower is None):
        parser.error("--b-upper and --w1-lower must be supplied together")
    release = DATA / "midpoint-purity-haar.json"
    assert sha256(release.read_bytes()).hexdigest() == "c17e00df18ddf3003be9e5afd66cdaec4ed02826573092deb7e44ca79bba3141"
    haar = json.loads(release.read_text())
    assert ETA == F(haar["same_source_midpoint_ratio_target"])
    assert MARGIN == F(haar["midpoint_additive_error_upper"]) < F(1037, 10**14)
    assert spatial_shells()["radius_counts"] == {1: 13, 2: 44, 3: 7}
    boundary = bound_row((ETA/64,) * 3, F(1))
    assert boundary["original_heat_window_sufficient"] and not boundary["released_Haar_sign_sufficient"]
    result = {"eta": str(ETA), "twice_release_error": float(2*MARGIN),
              "one_polynomial_kernel": pointwise_witnesses(), "signed_control": signed_loss_control(),
              "original_chain_replay": signed_sample()}
    if args.direct_upper is not None:
        result["direct_release_sign_sufficient_from_supplied_bound"] = args.direct_upper + MARGIN <= 0
    if args.b_upper is not None:
        result["three_square_supplied_bounds"] = bound_row(args.b_upper, args.w1_lower)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
