"""Independent check of the two published ensembles from their 24-slice raw rows."""

import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.stats import t


ROOT = Path(__file__).resolve().parent


def pair_matrix(j):
    """A fixed 24-by-24 bilinear form in coordinates relative to the first seam."""
    eye = np.eye(24)
    terms = []
    radius = (0, 1, 1, 2)[j-1]
    for origin in (0, 12):
        for shift in range(-radius, radius+1):
            near = j+shift
            other = j-shift
            lhs = eye[(origin+near+2) % 24] - eye[(origin+near) % 24]
            rhs = eye[(origin-other-2) % 24] - eye[(origin-other) % 24]
            terms.append(np.outer(lhs, rhs))
    form = np.mean(terms, axis=0)
    np.testing.assert_allclose(form.sum(axis=0), 0, atol=2e-16)
    np.testing.assert_allclose(form.sum(axis=1), 0, atol=2e-16)
    return form


def student_lower(values):
    return values.mean() - t.ppf(.975, len(values)-1)*values.std(ddof=1)/np.sqrt(len(values))


def invert_student(denominator, numerator):
    n = len(denominator)
    critical = t.ppf(.975, n-1)
    center = numerator.mean()/denominator.mean()
    assert student_lower(denominator) > 0
    def signed_statistic(r):
        v = numerator - r * denominator
        return v.mean()*np.sqrt(n)/v.std(ddof=1)
    roots = []
    for direction in (-1, 1):
        span = .05
        def equation(x):
            return signed_statistic(x) + direction*critical
        while equation(center)*equation(center+direction*span) > 0:
            span *= 2
        roots.append(brentq(equation, *sorted((center, center+direction*span))))
    return [center, *sorted(roots)]


def check(directory):
    forms = [pair_matrix(j) for j in range(1, 5)]
    with (directory / "chains.csv").open() as f:
        reference = list(csv.DictReader(f))
    estimates = []
    for ch, ref in enumerate(reference):
        with (directory / "raw" / f"chain-{ch:02d}.csv").open() as f:
            rows = list(csv.DictReader(f))
        data = np.array([[(float(row[f"first{(i+int(row['offset']))%24}"])
                           + float(row[f"last{(i+int(row['offset']))%24}"]))/2
                          for i in range(24)] for row in rows])
        data -= data.mean(axis=1, keepdims=True)
        w = np.array([[float(row[f"w{i}"]) for i in range(24)] for row in rows])
        w -= w.mean(axis=1, keepdims=True)
        c = [(w * np.roll(w, -2*j, axis=1)).mean() for j in range(7)]
        chain = []
        for j, matrix in enumerate(forms, start=1):
            actual = np.einsum("ni,ij,nj->n", data, matrix, data).mean()
            np.testing.assert_allclose(actual, float(ref[f"primary_b{j}"]), rtol=1e-12, atol=2e-17)
            np.testing.assert_allclose(c[j]-2*c[j+1]+c[j+2], float(ref[f"direct_b{j}"]), atol=2e-17)
            chain.append(actual)
        estimates.append(chain)
    estimates = np.array(estimates)
    b2, b4 = estimates[:, 1], estimates[:, 3]
    ratio = invert_student(b2, b4)
    with (directory / "summary.json").open() as f:
        summary = json.load(f)
    published = summary["primary"]["b4_over_b2"]
    np.testing.assert_allclose(ratio, [published[k] for k in ("point", "lo", "hi")], atol=1e-11)
    leave_one = [student_lower(np.delete(b4, k)) for k in range(len(b4))]
    rng = np.random.default_rng(192852004191)
    size = len(b4)//2
    cold = 2*rng.integers(size, size=(50000, size))
    hot = 2*rng.integers(size, size=(50000, size))+1
    boot = b4[np.concatenate((cold, hot), axis=1)].mean(axis=1)
    results = dict(checked_chains=len(estimates), fieller_by_test_inversion=ratio,
                   b4_balanced_chain_percentile_bootstrap=np.quantile(boot, [.025, .975]).tolist(),
                   b4_leave_one_lower_range=[min(leave_one), max(leave_one)],
                   b4_leave_one_positive_lower_count=int(np.count_nonzero(np.array(leave_one)>0)))
    with (directory / "audit.json").open("w") as f:
        json.dump(results, f, indent=2)
        f.write("\n")
    print(directory.name, results)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--first-only", action="store_true")
    args = parser.parse_args()
    check(ROOT)
    if not args.first_only:
        check(ROOT/"replication")
