"""Analyse centered Dirichlet-slab Gram matrices using independent whole chains."""

import argparse
import csv
from itertools import combinations_with_replacement, product
from pathlib import Path

import numpy as np
from scipy.linalg import eigvalsh
from scipy.stats import t as student

from scalar.matched_sample import chain_means
from scalar.open_gram_sample import ROOT
from slabs.sample import save


LABELS = "pwz"
PAIRS = list(combinations_with_replacement(range(3), 2))
FIELDS = ([s + k for s in ("l", "r") for k in LABELS]
          + [LABELS[i] + LABELS[j] for i, j in PAIRS]
          + ["direct_lw", "direct_rw", "direct_ww"])


def matrices(values):
    out = np.empty((*values.shape[:-1], 3, 3))
    for k, (i, j) in enumerate(PAIRS):
        out[..., i, j] = out[..., j, i] = values[..., k]
    return out


def center_estimate(chains):
    # Products from distinct stationary chains remove the squared mean without
    # assuming that batches or successive measurements within one chain are independent.
    means = (chains[:, :3] + chains[:, 3:6]) / 2
    raw = (chains[:, 12] + chains[:, 13]) / 2
    reps = len(chains)
    sums = means.sum(axis=0)
    distinct = (np.outer(sums, sums) - means.T @ means) / (reps * (reps - 1))
    centered = chains[:, 6:12].mean(axis=0) - [distinct[i, j] for i, j in PAIRS]
    raw_cov = chains[:, 14].mean() - (raw.sum()**2 - raw @ raw) / (reps * (reps - 1))
    return np.r_[means.mean(axis=0), centered, raw_cov]


def jackknife(chains):
    n = len(chains)
    full = center_estimate(chains)
    deleted = np.array([center_estimate(np.delete(chains, i, axis=0)) for i in range(n)])
    return full, n * full - (n - 1) * deleted


def box_lower(matrix, widths, reference):
    """Worst eigenvalue over an interval of symmetric matrices, in reference units."""
    scale = np.sqrt(np.outer(np.diag(reference), np.diag(reference)))
    values = []
    for signs in product((-1, 1), repeat=3):
        extreme = matrix - np.diag(np.diag(widths))
        for sign, (i, j) in zip(signs, ((0, 1), (0, 2), (1, 2))):
            extreme[i, j] += sign * widths[i, j]
            extreme[j, i] = extreme[i, j]
        values.append(np.linalg.eigvalsh(extreme / scale)[0])
    return min(values)


def uncertainty(pseudo, family):
    size = len(pseudo)
    quantile = student.ppf(1 - .05 / (2 * family), size - 1)
    return quantile * np.std(pseudo, axis=0, ddof=1) / np.sqrt(size)


def interval_distance(interval1, interval2):
    return max(0., interval1[0] - interval2[1], interval2[0] - interval1[1])


def read_tables(root=ROOT):
    data = {}
    for path in sorted(Path(root).glob("nt*-buffer*-lag*.csv")):
        with path.open() as stream:
            rows = list(csv.DictReader(stream))
        row = rows[0]
        key = tuple(int(row[name]) for name in ("nt", "buffer", "lag"))
        samples = chain_means(rows, FIELDS)
        full, pseudo = jackknife(samples)
        data[key] = full, pseudo
    return data


def chain_checks(root):
    paths=sorted(Path(root).glob("nt*-buffer*-lag*.csv"))
    output=[]
    for path in paths:
        with path.open() as source:
            rows=list(csv.DictReader(source))
        count=int(rows[0]["blocks"])
        sets=[[r for r in rows if r["start"]==start] for start in ("hot","cold")]
        sets += [[r for r in rows if (int(r["block"])<count//2)==first] for first in (True,False)]
        (hot,ph),(cold,pc),(early,pe),(late,pl)=[jackknife(chain_means(group,FIELDS)) for group in sets]
        family=4*len(paths)  # two diagnostics, each on W's mean and covariance
        result={k:int(rows[0][k]) for k in ("nt","buffer","lag")}
        for name,i in (("mean",1),("cov",6)):
            vh=ph[:,i].var(ddof=1)/len(ph)
            vc=pc[:,i].var(ddof=1)/len(pc)
            df=(vh+vc)**2/(vh**2/(len(ph)-1)+vc**2/(len(pc)-1))
            result["hot_minus_cold_"+name]=hot[i]-cold[i]
            result["hot_cold_width_"+name]=np.sqrt(vh+vc)*student.ppf(1-.05/(2*family),df)
            result["early_minus_late_"+name]=early[i]-late[i]
            result["early_late_width_"+name]=uncertainty(pe[:,i]-pl[:,i],family)
        output.append(result)
    return output


def summaries(data):
    scalar, forms, doubling = [], [], []
    scales = sorted({(nt, buf) for nt, buf, _ in data})
    for nt, buf in scales:
        records = {lag: row for (grid, width, lag), row in data.items() if (grid, width) == (nt, buf)}
        bounds = {}
        for lag, (value, pseudo) in sorted(records.items()):
            means, matrix = value[:3], matrices(value[3:9])
            widths = uncertainty(pseudo, family=max(32,2*len(data)))  # W means and covariances
            cov_w = matrix[1, 1]
            bounds[lag] = ((max(0., cov_w - widths[6]), max(0., cov_w + widths[6])),
                           (means[1] - widths[1], means[1] + widths[1]))
            # The direct estimator and the conditional estimator share the outer chain.
            direct_error = uncertainty(pseudo[:, 9] - pseudo[:, 6], family=1)
            scalar.append(dict(nt=nt, buffer=buf, lag=lag, mean_w=means[1], mean_width=widths[1],
                               cov_w=cov_w, cov_width=widths[6], direct_w=value[9],
                               direct_minus_cond=value[9]-cov_w, direct_minus_cond_width=direct_error))
        if 0 not in records or 1 not in records:
            continue
        v0, p0 = records[0]
        v1, p1 = records[1]
        K0, K1 = matrices(v0[3:9]), matrices(v1[3:9])
        contrast = .5 * K0 - K1
        # Pair independent seed indices across the two lengths before the t calculation.
        # Thick-buffer control forms its own six-entry family.
        geom_count=sum(width==buf for _,width in scales)
        family=max(18,6*geom_count) if buf==1 else 6*geom_count
        widths = matrices(uncertainty(.5*p0[:, 3:9] - p1[:, 3:9], family=family))
        robust = box_lower(contrast, widths, K0)
        forms.append(dict(nt=nt, buffer=buf, tested_q=.5, pencil_max=eigvalsh(K1, K0)[-1],
                          box_lower=robust, supports=bool(robust > 0),
                          **{f"margin_{LABELS[i]}{LABELS[j]}":contrast[i,j] for i,j in PAIRS},
                          **{f"width_{LABELS[i]}{LABELS[j]}":widths[i,j] for i,j in PAIRS}))
        for lag in (1, 2):
            if lag not in records or 2*lag not in records:
                continue
            v, _ = records[lag]
            v2, _ = records[2*lag]
            K, K2 = matrices(v[3:9]), matrices(v2[3:9])
            var0, cov, cov2 = K0[1,1], K[1,1], K2[1,1]
            (low0, hi0), mean0 = bounds[0]
            (low, hi), mean = bounds[lag]
            (low2, hi2), mean2 = bounds[2*lag]
            ratio = cov2*var0/cov**2 if cov else np.nan
            ratio_lo = low2*low0/hi**2 if hi > 0 else np.nan
            ratio_hi = hi2*hi0/low**2 if low > 0 else np.inf
            j_means = 1 + (v[:3]-v0[:3]) @ np.linalg.solve(K0, v[:3]-v0[:3])
            chi_lower = 1 + interval_distance(mean, mean0)**2/hi0
            spread = K2 + np.outer(v2[:3]-v[:3], v2[:3]-v[:3])
            captured = K.T @ np.linalg.solve(K0, K)
            point_leak = (j_means*spread[1,1] - captured[1,1]) / var0
            lower_leak = (chi_lower*(low2+interval_distance(mean, mean2)**2)/hi0
                          - (hi / low0)**2 if low0 > 0 else -np.inf)
            doubling.append(dict(nt=nt, buffer=buf, lag=lag, k=cov/var0, twice_k=cov2/var0,
                                 doubling=ratio, doubling_lo=ratio_lo, doubling_hi=ratio_hi,
                                 j_from_means=j_means, j_from_w_lower=chi_lower,
                                 three_probe_leak_lower_plugin=point_leak,
                                 one_probe_leak_lower=max(0., lower_leak)))
    return scalar, forms, doubling


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT)
    args = parser.parse_args()
    results = summaries(read_tables(args.root))
    for name, rows in zip(("measurements", "contraction", "doubling"), results):
        if rows:
            save(args.root / f"{name}.csv", rows)
    checks=chain_checks(args.root)
    if checks:
        save(args.root/"chain-checks.csv",checks)
    for row in results[1]:
        print(f"Nt={row['nt']} buffer={row['buffer']}, projected max={row['pencil_max']:.5f}, "
              f"simultaneous box margin={row['box_lower']:.5f}")
    for row in results[2]:
        print(f"Nt={row['nt']} buffer={row['buffer']} n={row['lag']} "
              f"open doubling={row['doubling']:.3g} [{row['doubling_lo']:.3g},{row['doubling_hi']:.3g}]")


if __name__ == "__main__":
    main()
