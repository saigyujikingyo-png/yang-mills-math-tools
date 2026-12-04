"""Rebuild the fixed-cut upper bounds from the raw two-fork observations."""
import argparse
from fractions import Fraction
from hashlib import sha256
import json
from math import sqrt
from pathlib import Path

import numpy as np
from scipy.stats import t as student
import anchors
from replay import HERE, configuration


COEFF = np.array([1, -44, 256], dtype=float) / 256
RAW_HASH = "f8612653b4c6ad955d602d89ba896a284650a2ad1eb3eeb612dd7a71a6176e0e"


def heat(t):
    return .420**(t // 8) * .898**(t % 8)


def moments(values):
    chain = values.reshape(len(values), -1).mean(axis=1)
    return float(chain.mean()), float(chain.std(ddof=1) / sqrt(len(chain)))


def upper(values, risk, thermal, pad):
    center, se = moments(values)
    critical = float(student.ppf(1-risk, len(values)-1))
    return dict(mean=center, se=se, t=critical, risk=risk, thermal=thermal, roundoff=pad,
                upper=center+critical*se+thermal+pad)


def fingerprints(ids):
    assert np.isfinite(ids).all()
    cast = ids.astype(np.uint64)
    assert np.array_equal(cast, ids) and (cast < 2**32).all()
    keys = (cast[..., 0] << np.uint64(32)) | cast[..., 1]
    unique = set(map(int, keys.ravel()))
    assert len(unique) == keys.size
    return unique


def handle():
    cfg = configuration()
    with np.load(HERE / "legacy-h.npz", allow_pickle=False) as z:
        prior = z["frames"]
    assert prior.shape == (32, 96, 5)
    old_ids = fingerprints(prior[..., :2])
    old_h = prior[..., 2:] @ COEFF
    inherited_ids,inherited_values = anchors.source_inputs(COEFF,heat)
    original_ids,confirm_ids,replication_ids = map(fingerprints,inherited_ids)
    assert old_ids == confirm_ids
    assert original_ids.isdisjoint(confirm_ids) and replication_ids.isdisjoint(original_ids|confirm_ids)
    cv = np.cov(prior[..., 2:].mean(axis=1).T) / len(prior)
    h_mean, h_se = moments(old_h)
    assert np.isclose(h_se**2, COEFF @ cv @ COEFF, rtol=5e-12, atol=1e-24)
    h_pad = 1.5e-9 * np.abs(COEFF).sum()
    h_thermal = sum(abs(c)*128*(heat(288-j)+heat(288)) for j, c in enumerate(COEFF, 1))
    h_lo = h_mean - student.ppf(.995, 31)*h_se - h_pad - h_thermal
    with np.load(HERE / "frames.npz", allow_pickle=False) as z:
        ids, cuts = z["ids"], z["cuts"]
    assert ids.shape == (16, 16, 2) and cuts.shape == (16, 16, 16, 29)
    assert np.isfinite(cuts).all() and sha256(cuts.tobytes()).hexdigest() == RAW_HASH
    assert fingerprints(ids).isdisjoint(original_ids|confirm_ids|replication_ids)
    assert ids.size//2 == cfg["chains"] * cfg["frames"]
    h = cuts[..., 0]
    assert np.abs(h).max() <= 8
    raw_arm = cuts[..., 3:9].reshape(16, 16, 16, 2, 3) @ COEFF
    arms = cuts[..., 9:].reshape(16, 16, 16, 2, 10)
    assert np.abs(arms[..., :6]).max() <= 16 and np.abs(arms[..., 6:]).max() <= 8
    F = ((arms[..., :3] + arms[..., 3:6]) / 2) @ COEFF
    A = 5.516e-6
    small_A = 3.011e-7
    R = 3.7199e-5
    threshold = 2e-5
    lam = 12
    F_bound = 16 * np.abs(COEFF).sum()
    vacuum_factor = heat(288-12) + heat(288)
    far_error = 16 * F_bound * 12 * heat(192)
    # Supplement requested after the six frozen endpoints. Assign fresh marginal risks.
    h_cost=upper(h*h,.004,64*2*heat(288),1e-9)
    old_thermal=16*F_bound*8*heat(192)
    old_signal=h_lo-old_thermal
    gh=h*(cuts[...,1]-h/2)
    gh_mean,gh_se=moments(gh)
    gh_pad=1e-9
    gh_thermal=96*2*heat(288)
    gh_half=float(student.ppf(.9975,15))*gh_se+gh_pad+gh_thermal
    gh_hi=gh_mean+gh_half
    gh_endpoint=16*12*8*heat(192)
    assert old_signal>0 and gh_hi+gh_endpoint<0
    result = dict(
        original_source_cap=A, retrospective_source_cap=small_A, contact_lower=R,
        inherited_risk=.017, joint_working_risk=.046, joint_with_retrospective_source=.071,
        target=threshold, far_endpoint_error=far_error, cuts=int(np.prod(cuts.shape[:3])),
        new_parent_frames=int(np.prod(ids.shape[:2])), historical_H_frames=len(old_ids),
        inherited_readback=inherited_values, prior_H=dict(mean=h_mean, se=h_se, lower=h_lo,
            t=float(student.ppf(.995,31)), thermal=h_thermal, roundoff=h_pad),
        new_parent_raw_H_mean_se=moments(raw_arm.mean(axis=-1) * h),
        new_two_leg_F_square_mean_se=moments(F[..., 0]*F[..., 1]),
        old_h_supplement=dict(h_cost=h_cost,endpoint_pairing_abs_cap=old_thermal,
            positive_endpoint_subtracted_contact=old_signal,
            measured_cost_share=old_signal**2/(h_cost["upper"]*A),
            deterministic_cost_share=old_signal**2/(64*A),
            original_denominator=A,old_measured_alone_union=.025,
            old_deterministic_alone_union=.021,union_with_main_measured=.050,
            h_times_original_g=dict(mean=gh_mean,se=gh_se,t=float(student.ppf(.9975,15)),
                risk_two_sided=.005,lower=gh_mean-gh_half,upper=gh_hi,
                thermal=gh_thermal,roundoff=gh_pad),
            h_component_signed_upper=h_lo*gh_hi/h_cost["upper"],
            endpoint_gh_abs_cap=gh_endpoint,
            endpoint_subtracted_h_component_signed_upper=old_signal*(gh_hi+gh_endpoint)/h_cost["upper"],
            union_main_including_gh=.055,union_retrospective_including_both=.080),
        layouts={})
    for title, raw_col, q_col, alpha in (("innovation41_new_new",1,6,1/16),
                                         ("strip45_old_new",2,8,1/4)):
        q = arms[..., q_col:q_col+2].mean(axis=-1)
        D = q-alpha*h[..., None]
        X = lam*F+D/lam
        ff = F[..., 0]*F[..., 1]
        dd = D[..., 0]*D[..., 1]
        fd = (F[..., 0]*D[..., 1]+F[..., 1]*D[..., 0])/2
        composite = X[..., 0]*X[..., 1]
        np.testing.assert_allclose(composite, lam**2*ff+2*fd+dd/lam**2, rtol=4e-13, atol=2e-16)
        D_bound = 8*(1+alpha)
        xrow = upper(composite, .004, (lam*F_bound+D_bound/lam)**2*vacuum_factor, 1e-8)
        drow = upper(dd, .004, D_bound**2*vacuum_factor, 1e-9)
        # Raw single-cut g square on one time slice.
        g = cuts[..., raw_col]-h/2
        cost = upper(g*g, .004, 12**2*2*heat(288), 1e-9)
        base = (alpha-.5)*h_lo
        correct = max(0.,drow["upper"])
        rank_bound = base+xrow["upper"]/4
        CS_bound = base+sqrt(A*correct)
        u_hi = min(rank_bound, CS_bound)
        tighter = min(rank_bound, base+sqrt(small_A*correct))
        paid = threshold-base
        er = far_error
        def derived(u, cap):
            r = R-u-er
            return dict(U_upper=u, net_lower=r,
                        passes_requested_threshold=bool(u<=threshold),
                        positive_fraction=max(0.,r)**2 / (cap*cost["upper"]))
        # Values of (h,F,Q) and their products above use common time, cut and polarization.
        result["layouts"][title] = dict(
            alpha=alpha, lambda_fixed=lam, signed_old_H_contribution_upper=base,
            two_leg_D_square=drow, two_leg_plus_square=xrow, fixed_forward_cost=cost,
            uncentered_g_fork_mean_se=moments((q[...,0]-h/2)*(q[...,1]-h/2)),
            signed_F_D_fork_mean_se=moments(fd),
            forward_Q_times_h_mean_se=moments(cuts[...,raw_col]*h),
            norm_upper_by_polarization=rank_bound, norm_upper_by_Cauchy=CS_bound,
            required_D_square_at_original_cap=paid**2/A,
            required_source_cap_at_measured_D_upper=paid**2/correct if correct else None,
            required_plus_square=4*paid,
            original=derived(u_hi, A), retrospective=derived(tighter, small_A))
    return result


def reverse_check():
    # A and B independent fair signs; keep old A, attenuate B by a factor 3/4.
    # The finite-branch cross of A+2B, A-2B has the opposite sign to the true old cross.
    rho=Fraction(3,4)
    assert 1-4*rho**2 == Fraction(-5,4)
    assert (2**2)/4 == 1  # The plus-norm upper is exact for this example.


def compare(actual,saved):
    if isinstance(actual,dict):
        assert actual.keys()==saved.keys()
        for key in actual:
            compare(actual[key],saved[key])
    elif isinstance(actual,list):
        assert len(actual)==len(saved)
        for x,y in zip(actual,saved):
            compare(x,y)
    elif isinstance(actual,float):
        assert np.isclose(actual,saved,atol=2e-19,rtol=2e-11),(actual,saved)
    else:
        assert actual==saved


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--purity", action="store_true")
    args = parser.parse_args()
    reverse_check()
    if args.purity:
        print(json.dumps(anchors.purity(),indent=2))
    result = json.loads(json.dumps(handle()))
    archive = HERE / "report.json"
    if args.write:
        archive.write_text(json.dumps(result, ensure_ascii=False, indent=2) + "\n")
    else:
        compare(result,json.loads(archive.read_text()))
    print(json.dumps(result, ensure_ascii=False, indent=2))
