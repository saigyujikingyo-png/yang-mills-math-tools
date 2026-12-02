"""Rebuild the two registered comparisons from primitive CSV rows without the main analysis."""
import csv
import json
from math import isclose, sqrt
from pathlib import Path
from statistics import fmean, stdev

from scipy.optimize import brentq
from scipy.stats import t


HERE = Path(__file__).resolve().parent
METRICS = ("lower_c", "upper_c", "lower_d", "upper_d", "cross_c", "ordinary_b4",
           "gap_dc", "gap_ca")


def rows(path):
    with path.open() as f:
        yield from csv.DictReader(f)


def rebuild(row):
    offset = int(row["offset"])
    def loop(s):
        return float(row[f"w{s % 24}"])
    def arm(side, level):
        return [float(row[f"{level}{side}{k}"]) for k in range(4)]
    result = {}
    for level, distance, coefficient in (("c", 2, -.07), ("d", 4, -.90)):
        lowers, uppers, means = [], [], []
        for sign, side in ((1, "p"), (-1, "m")):
            values = arm(side, level)
            mean = fmean(values)
            h = coefficient * (loop(offset + sign * distance) - .44)
            lowers.append(h * (2 * mean - h))
            uppers.append(sum(x * y for x in values[:2] for y in values[2:]) / 4)
            means.append(mean)
        result[f"lower_{level}"] = fmean(lowers)
        result[f"upper_{level}"] = fmean(uppers)
        if level == "c":
            result["cross_c"] = means[0] * means[1]
    result["ordinary_b4"] = fmean((loop(s + 6) - loop(s + 4)) *
                                  (loop(s - 6) - loop(s - 4)) for s in range(24))
    result["gap_dc"] = result["lower_d"] / 2 - result["upper_c"]
    result["gap_ca"] = result["lower_c"] / 2 - result["cross_c"]
    return result


def lower(x):
    return fmean(x) - t.ppf(.975, len(x) - 1) * stdev(x) / sqrt(len(x))


def summarize(x):
    center = fmean(x)
    return dict(mean=center, lo=lower(x), hi=2 * center - lower(x))


def independent_difference(x, y):
    vx, vy = stdev(x)**2 / len(x), stdev(y)**2 / len(y)
    degrees = (vx + vy)**2 / (vx**2 / (len(x)-1) + vy**2 / (len(y)-1))
    mu = fmean(x) - fmean(y)
    half = t.ppf(.975, degrees) * sqrt(vx + vy)
    return dict(mean=mu, lo=mu-half, hi=mu+half)


def fieller_roots(den, num):
    def accepted(r):
        v = [y - r * x for x, y in zip(den, num)]
        return abs(fmean(v)) - t.ppf(.975, len(v) - 1) * stdev(v) / sqrt(len(v))
    # The finite-interval inversion requires a denominator separated from zero.
    assert abs(fmean(den)) > t.ppf(.975, len(den) - 1) * stdev(den) / sqrt(len(den))
    center = fmean(num) / fmean(den)
    step = 1.
    while min(accepted(center - step), accepted(center + step)) <= 0:
        step *= 2
    return (brentq(accepted, center - step, center), brentq(accepted, center, center + step))


def check(group):
    directory = HERE / group
    summary = json.loads((directory / "summary.json").read_text())
    grouped = list(rows(directory / "chains.csv"))
    assert len(grouped) == 16
    chain_values = {k: [] for k in METRICS}
    for i, advertised in enumerate(grouped):
        observations = [rebuild(row) for row in rows(directory / "raw" / f"chain-{i:02d}.csv")]
        assert len(observations) == 192
        for key in METRICS:
            value = fmean(row[key] for row in observations)
            assert isclose(value, float(advertised[key]), rel_tol=1e-12, abs_tol=3e-17)
            chain_values[key].append(value)
    leave_one = {}
    for key in ("gap_dc", "gap_ca"):
        values = chain_values[key]
        assert isclose(lower(values), summary[key]["one_sided_bonferroni_lower"], abs_tol=1e-16)
        lower_limits = [lower(values[:i] + values[i+1:]) for i in range(len(values))]
        leave_one[key] = [min(lower_limits), max(lower_limits)]
    for output, denominator, numerator in (("ratio_upper_dc", "lower_d", "upper_c"),
                                          ("ratio_upper_ca", "lower_c", "cross_c")):
        advertised = summary[output]
        if advertised["kind"] == "bounded":
            bounds = fieller_roots(chain_values[denominator], chain_values[numerator])
            for key, value in zip(("lo", "hi"), bounds):
                assert isclose(value, advertised[key], abs_tol=2e-12)
        else:
            den = chain_values[denominator]
            assert abs(fmean(den)) <= t.ppf(.975, len(den)-1) * stdev(den) / sqrt(len(den))
    primary = chain_values["cross_c"]
    historical = HERE.parent / "reflected-sampling"
    if group == "replication":
        historical = historical / group
    old = [float(r["primary_b4"]) for r in rows(historical / "chains.csv")]
    assert len(old) == 24
    splits = {}
    for label, parity in (("cold", 0), ("hot", 1)):
        splits[label] = {k: summarize(chain_values[k][parity::2])
                         for k in ("gap_dc", "gap_ca")}
    return dict(rows=16 * 192, audited_per_chain=METRICS,
                leave_one_chain_out_lower_limits=leave_one, posthoc_start_subgroups=splits,
                ordinary_b4_minus_conditional=summarize([
                    a-b for a, b in zip(chain_values["ordinary_b4"], primary)]),
                conditional_b4_minus_archived_b4=independent_difference(primary, old),
                half_lower_c_minus_archived_b4=independent_difference(
                    [v/2 for v in chain_values["lower_c"]], old))


if __name__ == "__main__":
    result = {name: check(name) for name in ("first", "replication")}
    report = json.dumps(result, indent=2)
    (HERE / "audit.json").write_text(report + "\n")
    print(report)
