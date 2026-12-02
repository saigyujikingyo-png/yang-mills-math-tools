"""Sharp short-circle purity propagation and a projected Wilson trace bound on 4^3."""

import argparse
from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
from io import BytesIO
import json
from math import ceil, exp, floor, isqrt, log
from pathlib import Path
from zipfile import ZipFile

from columns.certificate import bessel, lower, upper


DATA = Path(__file__).resolve().parents[1] / "math_tools" / "frontier_2026"
BETA = F("2.299188")
TARGET = F(13, 18)
ARCHIVE_HASH = "81efdf2700a780002d69966fa60f7164a4eecaea1859156c85fd07de7a269697"


def triple_floor(u):
    if not F(1, 2) <= u <= 1:
        raise ValueError("The high-purity branch requires 1/2 <= u <= 1")
    return 1 - (1-u)**3 / (3*u-1)**2


def purity(weights, k=1):
    terms = [F(w)**k for w in weights]
    return sum(x*x for x in terms) / sum(terms)**2


def gauss_trace():
    def haar_mass(beta):
        left, right = bessel(1, beta)
        return lower(2*left/beta), upper(2*right/beta)

    vertices, edges = 64, 192
    tree_edges = vertices - 1
    tree_power = F(edges, tree_edges)
    c_lower, _ = haar_mass(BETA)
    _, cq_upper = haar_mass(tree_power*BETA)
    bound = cq_upper**tree_edges / c_lower**edges
    rounded = F("9.088e53")
    assert bound < rounded
    tail2 = rounded * F(2, 1000)**23
    tail3 = rounded * F(3, 1000)**23
    assert tail2 < F("7.624e-9") and tail3 < F("8.556e-5")
    middle_budget = F(17661, 100000)
    assert (1 + middle_budget + tail3)**2 * TARGET < 1
    unconditional = F("7.824e-56")
    assert unconditional**47 * rounded**48 < 1
    return dict(trace_upper=float(bound), trace_upper_rounded=str(rounded),
                tail_at_002_upper=float(tail2), tail_at_003_upper=float(tail3),
                middle_budget=str(middle_budget), purity_unconditional_floor=float(unconditional))


def spectral_checks():
    bounds = (F("0.534318350302870"), F("0.534318350302871"))
    assert triple_floor(bounds[0]) < TARGET < triple_floor(bounds[1])
    assert purity([1, F(1, 5)]) == TARGET
    assert purity([1, F(1, 4)]) == F(17, 25) < TARGET
    assert purity([1, F(1, 10), F(1, 10)]) == F(17, 24) < TARGET
    for m in range(1, 11):
        weights = [12, m]
        assert triple_floor(purity(weights)) == purity(weights, 3)
        for n in range(1, m+1):
            weights = [12, m, n]
            p = purity(weights)
            if p >= F(1, 2):
                assert triple_floor(p) <= purity(weights, 3)
    return dict(short_threshold_bracket=[str(x) for x in bounds],
                necessary_first_gap=log(5)/24,
                two_excitation_control="17/24", gauss_trace=gauss_trace())


def read_scores(archive):
    import numpy as np

    plan = json.loads((DATA/"midpoint-purity-design.json").read_text())
    assert sha256(archive.read_bytes()).hexdigest() == ARCHIVE_HASH
    assert (plan["spatial_side"], plan["short_period"], F(plan["coupling"])) == (4, 8, BETA)
    assert plan["ladders"] == 16 and plan["windows"] == 33
    scores, endpoints = [], []
    with ZipFile(archive) as source:
        names = [f"ladder-{i:02}.txt.gz" for i in range(16)]
        assert source.namelist() == names
        for i, name in enumerate(names):
            lines = decompress(source.read(name)).splitlines()
            tokens = lines[0].decode().split()[1:]
            meta = dict(zip(tokens[::2], tokens[1::2], strict=True))
            expected = dict(L=4, T=8, K=33, warm=1024 if i < 8 else 2048, measured=4096,
                            stride=4, hot=i % 2, seed=plan["seed_base"] + i*plan["seed_stride"], sewn=1)
            assert F(meta["beta"]) == BETA and all(int(meta[k]) == v for k, v in expected.items())
            rows = np.loadtxt(BytesIO(b"\n".join(lines[2:-1])))
            assert rows.shape == (1024, 38) and np.isfinite(rows).all()
            assert np.array_equal(rows[:, 0], np.arange(4, 4097, 4))
            assert np.abs(rows[:, 34:36]).max() <= 1
            scores.append(rows[:, 1:34])
            endpoints.append(rows[:, -2:].astype(int))
    return np.stack(scores), endpoints


def reproduce(archive):
    import numpy as np
    from scipy.optimize import brentq
    from scipy.stats import t as student
    from .mixed_wilson_measure import bar, round_trips

    scores, endpoints = read_scores(archive)
    n_ladders, n_rows, n_windows = scores.shape
    estimate, overlaps, influence = bar(scores)
    increments = []
    for j in range(n_windows-1):
        work = scores[:, :, j:j+2].reshape(-1)/(n_windows-1)
        root = brentq(lambda f: np.tanh((work-f)/2).mean(),
                      work.min()-1, work.max()+1, xtol=2e-13)
        increments.append(root)
    assert abs(estimate-sum(increments)) < 1e-9
    deleted = [bar(np.delete(scores, i, axis=0))[0] for i in range(n_ladders)]
    errors = {"delete_one_ladder": float(np.std(deleted)*np.sqrt(n_ladders-1))}
    for width in (512, 1024, 2048):
        panels = influence.reshape(n_ladders, -1, width//4).mean(axis=2)
        errors[str(width)] = float(panels.std(ddof=1)/np.sqrt(panels.size))
    working_se = max(errors.values())
    endpoint = exp(estimate - student.ppf(0.985, n_ladders-1)*working_se)
    p8 = F(floor(10**6*endpoint), 10**6)
    assert p8 == F(583473, 10**6)
    p24 = triple_floor(p8)
    radicand = 2*p24 - 1
    scale = 10**14
    sqrt_lower = F(isqrt(radicand.numerator*scale**2//radicand.denominator), scale)
    coefficient = (1-sqrt_lower)/(2*p24)

    record = json.loads((DATA/"fifth-statistics.json").read_text(), parse_float=F)["results"]
    rounding = 10**12

    def endpoint_at(circle, lag, side):
        value = record[f"circle{circle}"]["C"][str(lag)]["interval"][side]
        return F((ceil if side else floor)(rounding*value), rounding)

    lo, hi, norm = endpoint_at(48, 2, 0), endpoint_at(24, 2, 1), endpoint_at(48, 1, 1)
    anchor = (lo-coefficient*hi)/norm
    assert p24 > F("0.871671879") and anchor > F("0.014862040")
    rounds = [round_trips(a, n_windows) for a in endpoints]
    chain_logs = np.array([bar(chain)[0] for chain in scores])
    half_changes = np.array([bar(chain[n_rows//2:])[0]-bar(chain[:n_rows//2])[0] for chain in scores])
    threshold_upper = F("0.534318350302871")
    anchor_tails = F("0.015") + 3*F("0.0025")
    with_window = anchor_tails + F("0.025")
    assert anchor_tails == F("0.0225") and with_window == F("0.0475")
    return dict(archive_sha256=ARCHIVE_HASH, ladders=n_ladders, log_u8=estimate,
                working_se=working_se, error_components=errors, short_purity=exp(estimate),
                u8_lower_985=endpoint, u8_lower_rounded=str(p8), u24_lower=float(p24),
                vacuum_anchor_lower=float(anchor), eta4_lower=float(anchor**4),
                log_bias_margin=log(float(p8/threshold_upper)), min_overlap=float(min(overlaps)),
                split_log_contributions=[sum(increments[:16]), sum(increments[16:])],
                hot_minus_cold=float(chain_logs[1::2].mean()-chain_logs[::2].mean()),
                half_difference=float(half_changes.mean()),
                min_round_trips_per_label=int(np.min(rounds)),
                anchor_working_failure_budget=str(anchor_tails),
                with_fifth_window_working_failure_budget=str(with_window))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--analytic-only", action="store_true", help="omit the Monte Carlo readback")
    parser.add_argument("--archive", type=Path, default=DATA/"midpoint-purity-ladders.zip")
    args = parser.parse_args()
    result = spectral_checks()
    if not args.analytic_only:
        result["working"] = reproduce(args.archive)
    print(json.dumps(result, indent=2))
