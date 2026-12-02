"""Conditional projection norms from three slices of a single reflected Wilson cylinder."""

import argparse
import csv
from pathlib import Path

import numpy as np
from scipy.linalg import eigvalsh

from scalar.matched_sample import chain_means
from scalar.open_gram_analysis import LABELS, PAIRS, FIELDS, matrices, box_lower, uncertainty
from scalar.open_gram_sample import ROOT
from slabs.sample import save


def distinct_product(x, y):
    count = len(x)
    return (np.outer(x.sum(axis=0), y.sum(axis=0)) - x.T @ y) / (count*(count-1))


def estimate(chains, conditional_side=True):
    endpoints = (chains[:, :3]+chains[:, 3:6])/2
    middle = chains[:, 15:18]
    averaged = chains.mean(axis=0)
    endpoint_centers = distinct_product(endpoints, endpoints)
    K = matrices(averaged[6:12])-endpoint_centers
    V = matrices(averaged[18:24])-endpoint_centers
    if not conditional_side:
        direct_w=(chains[:,12:13]+chains[:,13:14])/2
        V[1,1]=averaged[21]-distinct_product(direct_w,direct_w)[0,0]
    U = matrices(averaged[24:30])-distinct_product(middle, middle)
    C = averaged[30:39].reshape(3,3)-distinct_product(endpoints, middle)
    captured = C @ np.linalg.solve(U,C.T)
    L = K-captured
    marginal_ratio = eigvalsh(K,V)[-1] if conditional_side else np.nan
    # The part of the neutral winding pair orthogonal to both magnetic loops.
    fit=np.linalg.solve(U[:2,:2],U[:2,2])
    winding_variance=U[2,2]-U[2,:2]@fit
    winding_signed=(C[1,2]-C[1,:2]@fit)/np.sqrt(V[1,1]*winding_variance)
    return np.r_[K[1,1]/V[1,1], captured[1,1]/V[1,1], L[1,1]/V[1,1],
                 marginal_ratio, [(.5*V-K)[i,j] for i,j in PAIRS],winding_signed], V


def analyse(root):
    fields = (FIELDS + ["m"+k for k in LABELS]
              + [s+LABELS[i]+LABELS[j] for s in ("side_", "mid_") for i,j in PAIRS]
              + ["cross_"+i+j for i in LABELS for j in LABELS])
    result = []
    paths=sorted(root.glob("nt*-buffer*-lag*.csv"))
    for path in paths:
        with path.open() as source:
            rows = list(csv.DictReader(source))
        samples = chain_means(rows,fields)
        conditional_side = rows[0].get("side_estimator") in ("inner","joint_raw")
        full, V = estimate(samples,conditional_side)
        count = len(samples)
        deleted = np.array([estimate(np.delete(samples,i,axis=0),conditional_side)[0] for i in range(count)])
        pseudo = count*full - (count-1)*deleted
        # Four geometries and three fixed scalar quantities. No delta-method
        # interval is used for the largest of potentially neighbouring eigenvalues.
        widths = uncertainty(pseudo[:, :3], family=max(12,3*len(paths)))
        form_width = matrices(uncertainty(pseudo[:,4:10], family=max(24,6*len(paths))))
        row = {k:int(rows[0][k]) for k in ("nt","L","b","buffer","lag")}
        row["half_lattice_steps"]=row["b"]*row["lag"]//2
        for i,name in enumerate(("transmitted","captured","unobserved")):
            row[name]=full[i]
            row[name+"_width"]=widths[i]
        row["largest_projected_ratio"]=full[3]
        row["q_half_box_margin"]=(box_lower(matrices(full[4:10]), form_width, V)
                                  if conditional_side else np.nan)
        wmargin=uncertainty(pseudo[:,10],family=max(4,len(paths)))
        row["winding_signed"]=full[10]
        row["winding_signed_width"]=wmargin
        row["winding_added"]=full[10]**2
        row["winding_added_lo"]=max(0.,abs(full[10])-wmargin)**2
        row["winding_added_hi"]=(abs(full[10])+wmargin)**2
        result.append(row)
    return result


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root",type=Path,default=ROOT/"marginals")
    args=parser.parse_args()
    rows=analyse(args.root)
    if rows:
        save(args.root/"projection.csv", rows)
    for row in rows:
        print(f"Nt={row['nt']} gap={row['lag']} ell, W transmission {row['transmitted']:.5f}, "
              f"captured {row['captured']:.5f}, outside middle {row['unobserved']:.5f} "
              f"+/-{row['unobserved_width']:.5f}, matrix margin {row['q_half_box_margin']:.5f}")
