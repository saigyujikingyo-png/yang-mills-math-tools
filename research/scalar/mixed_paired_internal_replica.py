"""Joint replica label, endpoint work, and an exactly enumerated Wilson sewing."""

import argparse
import gzip
from itertools import product
import json
from math import atanh, ceil, comb, log
from pathlib import Path

import numpy as np
from scipy.special import expit, ive, logsumexp


ROOT = Path(__file__).resolve().parent


def logmeanexp(values):
    values = np.asarray(values)
    return float(logsumexp(values) - np.log(values.size))


def witness_threshold(seed):
    q = np.sqrt(seed)
    return float(q / (1 + q))


def su2_log_z(x):
    if x == 0:
        return 0.
    return float(x + np.log(2 * ive(1, x) / x))


def even_wilson_chi_bound(beta, volume, intervals):
    a = beta / intervals
    return volume * (su2_log_z(6 * (beta + a)) - su2_log_z(6 * (beta - a))
                     + su2_log_z(6 * a))


def strip_counts(length, parity):
    """Haar counts for the signs of the plaquettes of one Z2 time strip."""
    return [(length - 2 * k, comb(length, k) / 2**(length - 1))
            for k in range(length + 1) if (-1)**k == parity]


def finite_wilson(beta, m=4, length=2):
    """Unnormalised counts at the straight end of the identical two-cut geometry."""
    values = np.arange(-4 * length, 4 * length + 1, 4)
    weights = np.zeros(len(values))
    internal = np.tanh(beta)**(length * (m - 1))
    for u, v, w, x in product((-1, 1), repeat=4):
        parities = (u * v, w * x, u * x, w * v)
        for four in product(*(strip_counts(length, s) for s in parities)):
            h1, h2, h3, h4 = (row[0] for row in four)
            delta = h3 + h4 - h1 - h2
            assert (delta - values[0]) % 4 == 0
            prior = (1 + internal * u * v) * np.prod([row[1] for row in four]) / 16
            weights[(delta - values[0]) // 4] += prior * np.exp(beta * (h1 + h2))
    assert np.all(weights > 0)
    return values, weights


def check_finite_wilson(tanh_beta, intervals):
    beta = atanh(tanh_beta)
    m, length = 4, 2
    values, weights = finite_wilson(beta, m, length)
    score = beta * values

    def pressure(t):
        return float(logsumexp(np.log(weights) + t * score))

    def law(t):
        return np.exp(np.log(weights) + t * score - pressure(t))

    q = np.exp(pressure(1) - pressure(0))
    expected_q = 1 / (1 + tanh_beta**(length * m))
    assert abs(q - expected_q) < 2e-14
    work = float((law(1) - law(0)) @ score)
    results = []
    for k in intervals:
        h = 1 / k
        joint = np.ones(1)
        jeffreys = 0.
        for i in range(k):
            left, right = law(i * h), law((i + 1) * h)
            joint = np.convolve(joint, left)
            jeffreys += (right - left) @ (np.log(right) - np.log(left))
        assert abs(joint.sum() - 1) < 2e-12
        assert abs(jeffreys - work / k) < 2e-13
        log_x = beta * (k * values[0] + 4 * np.arange(joint.size)) / k
        j = float(joint @ expit(log_x))
        gap = q / (1 + q) - j
        assert -2e-13 <= gap <= q * jeffreys / (2 * (1 + q)**2) + 2e-13
        assert abs(joint @ np.exp(log_x) - q) < 3e-13
        chi_log = pressure(1 + h) - pressure(1) - pressure(h) + pressure(0)
        assert abs(np.log(joint @ np.exp(2 * log_x) / q**2) - chi_log) < 3e-13
        results.append(dict(K=k, j=j, label_deficit=gap, J=jeffreys,
                            deficit_over_J=gap / jeffreys,
                            log_one_plus_forward_chi2=chi_log))
    return dict(tanh_beta=tanh_beta, beta=beta, L=length, m=m, q=q, endpoint_work=work,
                limiting_deficit_over_J=q**2 / (1 + q)**3, intervals=results)


def read_scores(data, segment, chain):
    name = data / f"s{segment}_c{chain}.csv.gz"
    with gzip.open(name, "rt") as stream:
        header = stream.readline().rstrip()
        assert header == "record,node,walker,S,plus_even,plus_odd,minus_even,minus_odd"
        rows = np.loadtxt(stream, delimiter=",", comments="#", usecols=(0, 1, 3))
    rows = rows.reshape(128, 13, 3)
    assert np.all(rows[:, :, 0] == np.arange(128)[:, None])
    assert np.all(rows[:, :, 1] == np.arange(13))
    return rows[:, :, 2]


def endpoint_summary(values):
    chains = values.mean(axis=1)
    work_se = chains.std(ddof=1) / np.sqrt(chains.size)
    for block_size in (8, 16, 32):
        blocks = values.reshape(values.shape[0], -1, block_size).mean(axis=2)
        work_se = max(work_se, blocks.std(ddof=1) / np.sqrt(blocks.size))
    half = np.array_split(values, 2, axis=1)
    return dict(mean=float(values.mean()), work_se=float(work_se), chains=chains.tolist(),
                hot_minus_cold=float(chains[1::2].mean() - chains[::2].mean()),
                second_minus_first=float(half[1].mean() - half[0].mean()))


def actual_wilson(data):
    beta, v = 2.299188, 12**3
    forward = np.zeros((8, 128))
    reverse = np.zeros_like(forward)
    terminals = {}
    for segment in range(8):
        rows = np.array([read_scores(data, segment, chain) for chain in range(8)])
        forward += rows[:, :, :-1].sum(axis=2) / 96
        reverse -= rows[:, :, 1:].sum(axis=2) / 96
        if segment in (0, 7):
            terminals[segment] = rows[:, :, 0 if segment == 0 else -1]
    left, right = terminals[0], terminals[7]
    left_summary, right_summary = endpoint_summary(left), endpoint_summary(right)
    delta = right_summary["mean"] - left_summary["mean"]
    crude = 12 * beta * v
    bessel = crude * ive(2, 6 * beta) / ive(1, 6 * beta)
    moments = []
    for k in (96, 1000, 10000, 50000):
        chi_forward = logmeanexp(right / k) - logmeanexp(left / k)
        chi_reverse = logmeanexp(-left / k) - logmeanexp(-right / k)
        chi_bound = even_wilson_chi_bound(beta, v, k)
        moments.append(dict(K=k, estimated_J=delta/k, log_one_plus_chi2_forward=chi_forward,
                            log_one_plus_chi2_reverse=chi_reverse,
                            su2_analytic_log_chi_bound=chi_bound))
    return dict(L=12, m=6, beta=beta, left=left_summary, right=right_summary,
                work=delta, work_se=float(np.hypot(left_summary["work_se"],
                                                    right_summary["work_se"])),
                absolute_work_bound=crude, su2_work_bound=bessel,
                K_for_deficit_001=dict(absolute=ceil(crude / .008),
                                       su2=ceil(bessel / .008),
                                       empirical=ceil(delta / .008)),
                terminal_moments=moments, raw_96_panel=dict(panels=forward.size,
                forward_mean_work=float(forward.mean()), reverse_mean_work=float(reverse.mean()),
                forward_log10_sample_mean=logmeanexp(-np.logaddexp(0, -forward)) / log(10),
                reverse_log10_sample_mean=logmeanexp(-np.logaddexp(0, -reverse)) / log(10)),
                solver_thresholds={str(s):witness_threshold(s)
                                   for s in (.94636, .94418, .942305524)})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=ROOT / "mixed_paired_internal_sewing_data")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    output = dict(finite_z2=[check_finite_wilson(t, (1, 4, 16, 64, 256))
                            for t in (.5, .75)], actual_su2=actual_wilson(args.data))
    report = json.dumps(output, indent=2, allow_nan=False) + "\n"
    if args.output:
        args.output.write_text(report)
    else:
        print(report, end="")


if __name__ == "__main__":
    main()
