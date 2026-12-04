"""Read original arm vectors and recompute the one registered denominator and its signed-wall uses."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from math import comb, factorial, sqrt
from pathlib import Path
import subprocess
import sys
import tempfile
from zipfile import ZipFile

import numpy as np
from scipy.stats import t as student

from replay import CFG, HERE

COEF = np.array([1, -44, 256], dtype=float)/256
WEIGHT = np.array([COEF[i]*COEF[j]*(1 if i == j else 2)
                   for i in range(3) for j in range(i, 3)])
CAP = 6.38072e-7
FILES = {"frames.npz": "3573ded2c8dc2ad40b51f9343add763f16bc976aaca8b3abbba5edd1b75d15cd",
         "prior.npz": "0ac5e87d742c5f4f9b883c940658679fb7771982f8bc7c1a198b78c736fd6e7f",
         "local_tile.hpp": "a34834f2128da75766876607d7207949f28a50c6e921ac6d06332b5483fecd70",
         "historical-purity.zip": "c74dba9f3945f4af5bc633edbdaae1ae7b041989bb61e73dac21034d9a1b165f"}


def short_circle():
    with tempfile.TemporaryDirectory(prefix="denom48-trace-") as directory:
        work = Path(directory)
        with ZipFile(HERE/"historical-purity.zip") as z:
            assert z.namelist() == ["upstream.py", "purity-design.json", "purity-ladders.zip"]
            for name in z.namelist():
                (work/name).write_bytes(z.read(name))
        raw = subprocess.check_output([sys.executable, "-B", "-c",
                "import json, upstream; print(json.dumps(upstream.purity()))"], cwd=work)
    return json.loads(raw)


def heat(n):
    return .420**(n//8)*.898**(n%8)


def stats(chains):
    return (float(chains.mean()), float(chains.std(ddof=1)/sqrt(len(chains))))


def chainwise(x):
    return x.reshape(len(x), -1).mean(axis=1)


def endpoint(chain, risk, budget=0, direction=1):
    mean, se = stats(chain)
    return mean+direction*(student.ppf(1-risk, len(chain)-1)*se+budget)


def source_upper(chains):
    return float(endpoint(chains, .025, 1e-9*np.abs(COEF).sum()**2)*(1+heat(288)))


def ids(array):
    assert array.dtype == np.dtype("<u4") and array.shape[-1] == 2
    halves = array.reshape(-1, 2).astype(np.uint64)
    keys = set(map(int, (halves[:, 0]<<np.uint64(32)) | halves[:, 1]))
    assert len(keys) == len(halves)
    return keys


def integral_bounds():
    # Each normalized SU(2) character has modulus <= 1. Derivatives of its
    # exponentially tilted mean satisfy B_n <= 1+sum_{k>=1} binom(n,k) B_{n-k}.
    derivatives = [1]
    for n in range(1, 8):
        derivatives.append(1+sum(comb(n, k)*derivatives[n-k] for k in range(1, n+1)))
    interpolation = F(derivatives[7], factorial(7)*512**7)
    # A terminal ratio I_{56+1}/I_{56} is between 0 and 1; backward errors
    # below k=55 contract by at most 12^2/[4(k+1)^2]. All needed j <= 20.
    cf = F(1)
    errors = []
    for j in range(55, 0, -1):
        cf *= F(36, (j+1)**2)
        if j <= 20:
            errors.append(cf)
    # Products of at most 20 ratios (each <= 1) affect the tabulated moments.
    cf_error = max(errors)
    assert 20*(1+cf_error)**19 < 21
    moments_error = 21*cf_error
    # A quotient coefficient inherits numerator error <= delta/k!. A perturbed
    # denominator coefficient has size <= (1+delta)/k! <= 2/k!.
    quotient = [F(1)]
    for n in range(1, 7):
        quotient.append(F(1, factorial(n))+sum(
            (2*quotient[n-k]+F(derivatives[n-k], factorial(n-k)))/factorial(k)
            for k in range(1, n+1)))
    assert sum(v/F(512)**k for k, v in enumerate(quotient)) < 512
    table = interpolation+moments_error*512
    assert table < F(3, 10**18)
    # g_j=I_{j+1}(r)/I_1(r) decreases in j and increases in r; bound g_13(12)
    # by an upper/lower continued fraction interval at r=12.
    low, high = F(0), F(1)
    g13 = F(1)
    for j in range(55, 0, -1):
        low, high = 12/(2*(j+1)+12*high), 12/(2*(j+1)+12*low)
        if j <= 13:
            g13 *= high
    assert g13 < F(1, 1500)
    # coefficient d_j=(j+1)I_{j+1}(beta)/I_1(beta) <= (6/5)^j/j!.
    # For j>=13 the successive (j+1) d_{j-1} majorants have ratio <1/8;
    # this dominates numerator and denominator tails separately.
    tail = g13**4 * 14*F(6,5)**12/F(factorial(12))*F(8,7)
    assert tail < F(1, 10**18)
    # Bound both finite coefficient sums by enlarging them to a common sum.
    series = sum((j+1)*(F(6,5)**j/F(factorial(j))+
                         (F(6,5)**(j-1)/F(factorial(j-1)) if j else F(0))+
                         F(6,5)**(j+1)/F(factorial(j+1))) for j in range(14))
    assert series+F(1,1000) < 25
    # den >= exp(-2 beta)>1/101; |exact mean|<=1. At this precision den_approx>1/102.
    exp_arg = F(23, 5)
    exp_upper = sum(exp_arg**n/factorial(n) for n in range(40))
    exp_upper += exp_arg**40/factorial(40)/(1-exp_arg/41)
    assert exp_upper < 101
    coefficient_error = 13**4*21*max(errors)
    coord = tail + 25*4*table*(1+table)**3+coefficient_error
    face = 2*102*coord
    product = 2*16*(16*face)+(16*face)**2
    assert product < F(1, 10**9)
    return dict(normalized_Bessel_table_real_error=float(table),
                omitted_character_sum_each_real_error=float(tail),
                face_mean_real_error=float(face), magnetic_product_real_error=float(product))


def sharing_control():
    # A common innovation at all three lags on each arm is legal. Copying it
    # across the two arms changes their product even with exactly correct marginals.
    c = (F(1, 256), -F(11, 64), F(1))
    a = sum(v*F(1, 4)**j for j, v in enumerate(c, 1))
    gain = sum(c)
    independent = sum((a*w+gain*u)*(a*w+gain*v) for w in (-1, 1)
                      for u in (-1, 1) for v in (-1, 1))/8
    shared = sum((a*w+gain*u)**2 for w in (-1, 1) for u in (-1, 1))/4
    assert independent == a*a and shared-independent == F(213, 256)**2


def source_observations(arms):
    # For inter-slab wall b, slab b-1's positions 5,4,3 and slab b's 1,2,3
    # have the identical wall, polarization and parent. Arrays are [chain,frame,wall,j,normal].
    left = np.roll(arms, 1, axis=2)[:, :, :, [4, 3, 2], :]
    right = arms[:, :, :, :3, :]
    l = np.einsum("j,cfbjn->cfbn", COEF, left)
    r = np.einsum("j,cfbjn->cfbn", COEF, right)
    grid = l*r
    gram = np.stack([(left[..., i, :]*right[..., j, :]+left[..., j, :]*right[..., i, :])/2
                    for i in range(3) for j in range(i, 3)], axis=-1)
    residue = float(np.max(np.abs(grid-gram@WEIGHT)))
    assert residue < 2e-15
    chains = chainwise(grid)
    six = gram.mean(axis=(1, 2, 3))
    ordered = np.einsum("cfbin,cfbjn->cij", left, right)/(left.shape[1]*left.shape[2]*left.shape[4])
    np.testing.assert_allclose(np.einsum("i,cij,j->c", COEF, ordered, COEF), chains,
                               atol=2e-16, rtol=0)
    np.testing.assert_allclose(six@WEIGHT, chains, atol=2e-16, rtol=0)
    m, se = stats(chains)
    cov = np.cov(six.T)/len(six)
    np.testing.assert_allclose(WEIGHT@cov@WEIGHT, se*se, rtol=2e-12, atol=1e-28)
    return chains, dict(mean=m, chain_se=se, abs_wall_reconstruction_max=residue,
                        weighted_gram_mean=(six.mean(axis=0)*WEIGHT).tolist(),
                        weighted_gram_se=(six.std(axis=0, ddof=1)*np.abs(WEIGHT)/sqrt(len(six))).tolist(),
                        ordered_gram_mean=ordered.mean(axis=0).tolist(),
                        ordered_gram_se=(ordered.std(axis=0, ddof=1)/sqrt(len(ordered))).tolist(),
                        gram_chain_mean_cov=cov.tolist(), hot_mean=float(chains[1::2].mean()),
                        cold_mean=float(chains[::2].mean()))


def signed(prior, cap):
    contact = prior["original_contact"]@COEF
    contact_pad = sum(abs(c)*(192*(heat(288-j)+heat(288))+1.5e-9)
                      for j, c in enumerate(COEF, 1))
    contact_raw = endpoint(chainwise(contact), .0005, contact_pad, -1)
    contact_lower = 3.7199e-5
    assert contact_raw > contact_lower
    h = prior["old_h"]@COEF
    h_pad = sum(abs(c)*(128*(heat(288-j)+heat(288))+1.5e-9)
                for j, c in enumerate(COEF, 1))
    hlo = endpoint(chainwise(h), .005, h_pad, -1)
    f_bound = 16*np.abs(COEF).sum()
    far = 16*f_bound*12*heat(192)
    cuts = prior["cuts"]
    assert cuts.shape == (16, 16, 16, 11)
    old = cuts[..., 0]
    q = cuts[..., 3:].reshape(16, 16, 16, 2, 4)
    result = {}
    for name, raw, lo, alpha in (("Q(1,2)", 1, 0, 1/16), ("Q(0,1)", 2, 2, 1/4)):
        residual = q[..., lo:lo+2].mean(axis=-1)-alpha*old[..., None]
        cost = endpoint(chainwise(residual[..., 0]*residual[..., 1]), .004,
                        (8*(1+alpha))**2*(heat(276)+heat(288))+1e-9)
        assert cost > 0
        forward = endpoint(chainwise((cuts[..., raw]-old/2)**2), .004, 288*heat(288)+1e-9)
        base = (alpha-.5)*hlo
        bound = base+sqrt(cap*cost)
        net = contact_lower-bound-far
        result[name] = dict(alpha=alpha, fixed_forward_cost=forward, residual_square_upper=cost,
                            historical_signed_upper=base, required_cap=(2e-5-base)**2/cost,
                            U_upper=bound, net_lower=net, new_fraction=max(0, net)**2/(cap*forward))
    h_cost = endpoint(chainwise(old**2), .004, 128*heat(288)+1e-9)
    h_signal = hlo-16*f_bound*8*heat(192)
    return dict(layouts=result, H_lower=hlo, recomputed_contact_lower=contact_raw,
                used_contact_lower=contact_lower, endpoint_error=far, old_h_square=h_cost,
                old_h_endpoint_corrected=h_signal, old_fraction=h_signal**2/(h_cost*cap))


def calculate():
    sharing_control()
    for file, pin in FILES.items():
        assert sha256((HERE/file).read_bytes()).hexdigest() == pin
    with np.load(HERE/"frames.npz", allow_pickle=False) as z:
        new_ids, raw = ids(z["ids"]), z["arms"]
        assert z["ids"].shape == (32, 16, 2)
    assert raw.shape == (32, 16, 48, 3, 5, 3)
    assert np.isfinite(raw).all() and np.abs(raw).max() <= 16
    np.testing.assert_allclose(raw.sum(axis=-1), 0, atol=3e-13, rtol=0)
    # The two per-epoch methods differ only at the midpoint.
    np.testing.assert_array_equal(raw[:, :, :, 0, [0, 1, 3, 4], :], raw[:, :, :, 1, [0, 1, 3, 4], :])
    results = {}
    for i, name in enumerate(("nested", "single_midpoint", "first_epoch")):
        chains, summary = source_observations(raw[:, :, :, i])
        results[name] = summary
        if not i:
            primary = chains
    cap = source_upper(primary)
    assert 0 < cap < CAP
    with np.load(HERE/"prior.npz", allow_pickle=False) as prior:
        all_ids = new_ids.copy()
        for name in ("original_ids", "confirm_ids", "replication_ids", "wall_ids"):
            old = ids(prior[name])
            assert all_ids.isdisjoint(old)
            all_ids |= old
        old = prior["replication_direct"]
        np.testing.assert_allclose(prior["replication_gram"]@WEIGHT, old, atol=2e-17, rtol=0)
        historical = dict(zip(("mean", "chain_se"), stats(chainwise(old))))
        historical["upper"] = source_upper(chainwise(old))
        assert 5.1016e-6 < historical["upper"] < 5.1017e-6
        derived = signed(prior, cap)
    assert derived["layouts"]["Q(1,2)"]["U_upper"] < 0
    assert derived["layouts"]["Q(0,1)"]["U_upper"] > 2e-5
    leave = [source_upper(np.delete(primary, i)) for i in range(len(primary))]
    threshold_t = (CAP/(1+heat(288))-1e-9*np.abs(COEF).sum()**2-primary.mean())/stats(primary)[1]
    q1 = derived["layouts"]["Q(1,2)"]
    paired_cap = source_upper(primary.reshape(16, 2).mean(axis=1))
    nonpositive_cap = q1["historical_signed_upper"]**2/q1["residual_square_upper"]
    derived["old_and_new_fraction"] = derived["old_fraction"]+q1["new_fraction"]
    derived["source_lower_via_H"] = derived["H_lower"]**2/derived["old_h_square"]
    return dict(chains=CFG["chains"], frames=len(new_ids), slabs=int(np.prod(raw.shape[:3])),
                distinct_ids_including_prior=len(all_ids), source_cap=cap, target=CAP,
                passes=True, ratio_target_to_upper=CAP/cap,
                same_parent_methods=results, historical_independent=historical, derived=derived,
                short_circle=short_circle(), numerical=integral_bounds(), working_risk=dict(source_only=.04, U1=.049,
                    net_contact=.05, new_fraction=.054, old_fraction=.049,
                    new_and_old_fractions=.058, both_fractions_and_adjacent_U=.062),
                diagnostics=dict(historical_se_ratio=historical["chain_se"]/stats(primary)[1],
                     same_parent_se_ratio=results["single_midpoint"]["chain_se"]/stats(primary)[1],
                     cold_hot_paired_upper=paired_cap,
                     cold_hot_paired_U1=q1["historical_signed_upper"]+sqrt(paired_cap*q1["residual_square_upper"]),
                     A_for_U1_zero=nonpositive_cap,
                     leave_one_chain_upper_min=min(leave), leave_one_chain_upper_max=max(leave),
                     threshold_t=threshold_t))


def compare(actual, saved):
    if isinstance(actual, dict):
        assert set(actual) == set(saved)
        for k, value in actual.items():
            compare(value, saved[k])
    elif isinstance(actual, list):
        np.testing.assert_allclose(actual, saved, rtol=2e-11, atol=2e-22)
    elif isinstance(actual, (float, np.floating)):
        np.testing.assert_allclose(actual, saved, rtol=2e-11, atol=2e-22)
    else:
        assert actual == saved


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true", help="refresh the derived report.json")
    args = parser.parse_args()
    report = calculate()
    target = HERE/"report.json"
    if args.record:
        with target.open("w") as out:
            out.write(json.dumps(report, indent=2, ensure_ascii=False, allow_nan=False)+"\n")
    else:
        compare(report, json.loads(target.read_text()))
    print("New denominator, previously contracted target:", report["source_cap"], report["target"])
    for key, row in report["derived"]["layouts"].items():
        print(key, "signed upper", row["U_upper"], "net lower", row["net_lower"], "fraction", row["new_fraction"])
    print("Old-plane fraction", report["derived"]["old_fraction"])
