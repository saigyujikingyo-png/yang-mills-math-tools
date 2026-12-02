"""Translated reflection norms from the archived matched SU(2) Wilson chains."""

import csv
from pathlib import Path

import numpy as np
from scipy.stats import t as student

from scalar.matched_sample import chain_means
from scalar.periodic_sample import ratio_interval


ROOT = Path(__file__).resolve().parent / "matched"


def summarize(path, near, far, family_size):
    with path.open() as stream:
        rows = list(csv.DictReader(stream))
    fields = [f"d{n}ww" for n in (near, near+1, far, far+1)]
    terms = chain_means(rows, fields)
    early, late = terms[:, 0] - terms[:, 1], terms[:, 2] - terms[:, 3]
    ratio, low, high = ratio_interval(early, late)
    contrast = .5 * early - late
    half = (student.ppf(1-.05/family_size, len(terms)-1)
            * contrast.std(ddof=1)/np.sqrt(len(terms)))
    lo = 1e6 * (contrast.mean() - half)
    return (len(terms), 1e6*early.mean(), 1e6*late.mean(), ratio, low, high, lo)


if __name__ == "__main__":
    comparisons = [(path, 1, 2) for path in sorted(ROOT.rglob("nt[468].csv"))]
    comparisons.append((ROOT / "longer-time/nt4.csv", 2, 4))
    print("run,near,far,chains,B_near*1e6,B_far*1e6,ratio,lo95,hi95,contrast_lower*1e6")
    for path, near, far in comparisons:
        n, *result = summarize(path, near, far, len(comparisons))
        print(f"{path.relative_to(ROOT)},{near},{far},{n},"
              + ",".join(f"{v:.5f}" for v in result))
