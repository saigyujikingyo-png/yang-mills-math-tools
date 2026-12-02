"""Paired positive heat-circle window certificates on the frozen matched data."""
import csv
from fractions import Fraction as F
import hashlib
import json
from math import sqrt
from pathlib import Path

import numpy as np
from scipy.stats import t as student

from scalar.matched_sample import chain_means


ROOT = Path(__file__).resolve().parent
W = F(5, 4)
G = 2 * W**2 - 1


def candidates():
    # Coefficients against Q1, Q2, Q3 (respectively 2y²-1, y, 1).
    yield "constant", (0, 0, G)
    yield "linear", (0, G / W, 0)
    for s in (2, 3, 4, 6, 8, 12, 16, 24, 32, 64):
        a = G / (s - W)**2
        yield f"s={s}", (a / 2, -2 * s * a, (s**2 + F(1, 2)) * a)


def exact_check():
    for x in (F(1, 19), F(1, 3), F(1, 2), F(3, 4), F(99, 100)):
        cs = [x**j + x**(8-j) for j in range(9)]
        q = [cs[n]-2*cs[n+1]+cs[n+2] for n in (1, 2, 3)]
        y = (x + 1/x)/2
        assert q[0] == (2*y**2-1)*q[2] and q[1] == y*q[2]
        for _, coeffs in candidates():
            upper = sum(a*b for a, b in zip(coeffs, q))
            assert upper >= (q[0] if y <= W else 0)


def archive(filename):
    path = ROOT / "matched" / filename
    with path.open() as source:
        rows = list(csv.DictReader(source))
    assert all(int(row["T"]) == 8*int(row["b"]) for row in rows)
    d1, d2, d3 = chain_means(rows, ["d1ww", "d2ww", "d3ww"]).T
    return np.column_stack([d1-d2, d2-d3, 2*d3]), hashlib.sha256(path.read_bytes()).hexdigest()


def choose(pilots):
    def score(coeffs):
        scores = []
        for q in pilots:
            if q[:, 0].mean() > 0:
                z = q @ coeffs - 0.5 * q[:, 0]
                scores.append((z.mean()+z.std(ddof=1)/sqrt(len(z))) / q[:, 0].mean())
        return max(scores, default=float("inf"))

    return min(candidates(), key=lambda pair: score(np.array(pair[1], dtype=float)))


def fieller_right(q, coeffs, alpha):
    den = q[:, 0]
    num = q @ coeffs
    d, n = den.mean(), num.mean()
    vdd, vdn, vnn = np.cov(den, num, ddof=1)[[0, 0, 1], [0, 1, 1]] / len(den)
    t = student.ppf(1-alpha, len(den)-1)
    if d <= t*sqrt(vdd):
        return 1., "denominator"
    a = d*d-t*t*vdd
    b = n*d-t*t*vdn
    k = n*n-t*t*vnn
    disc = b*b-a*k
    if disc < 0:
        raise ArithmeticError("Fieller discriminant should be nonnegative")
    upper = (b+sqrt(disc))/a
    assert abs(upper*d-n-t*np.std(num-upper*den, ddof=1)/sqrt(len(den))) < 1e-12
    return upper, "ok" if upper >= 0 else "incompatible"


def main():
    exact_check()
    nt = (4, 6, 8)
    pilots = [archive(f"nt{k}-pilot.csv")[0] for k in nt]
    name, coeffs = choose(pilots)
    print("pilot-selected certificate", name, tuple(map(str, coeffs)))
    coeffs = np.array(coeffs, dtype=float)
    paths = [f"nt{k}.csv" for k in nt] + ["replication/nt4.csv", "larger-space/nt4.csv"]
    for i, path in enumerate(paths):
        q, digest = archive(path)
        center = q.mean(axis=0)
        upper, status = fieller_right(q, coeffs, 0.05/(3 if i < 3 else 2))
        print(path, "chains", len(q), "ratio", center @ coeffs / center[0],
              "upper", upper, status, "constant, linear",
              float(G)*center[2]/center[0], float(G/W)*center[1]/center[0],
              "sha256", digest[:16])
        # This is the consequence of the project's older fixed D2/D1 test.
        original = np.array([0., 17/14, 17/28])
        original_upper, _ = fieller_right(q, original, 0.05/(3 if i < 3 else 2))
        print("  earlier threshold, paired upper", original_upper)
    hex_data = json.loads((ROOT / "word_loop_gram_archive.json").read_text())
    assert hex_data["source_sha256"]
    ratios = hex_data["conditioned"]
    print("six-slice sup across two bare directions",
          float(W)*max(ratios["generalized"]), "leave-one-chain",
          [float(W)*max(d["generalized"]) for d in ratios["leave_one_out"]])


if __name__ == "__main__":
    main()
