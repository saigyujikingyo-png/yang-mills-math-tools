"""Delete independent whole histories per ensemble, retaining both neighboring BAR bridges."""

import argparse
from pathlib import Path

import numpy as np
from scipy.special import expit
from scipy.stats import t

from scalar.slab_partition_analysis import write_csv


def solve(left, right, start=None):
    """Equal-ensemble-weight BAR, including the slightly unequal delete-one samples."""
    if start is None:
        x = (left.mean(axis=(1,2)) + right.mean(axis=(1,2))) / 2
    else:
        x = start.copy()
    for _ in range(12):
        fl = expit(x[:, None, None] - left)
        fr = expit(right - x[:, None, None])
        difference = fl.mean(axis=(1,2)) - fr.mean(axis=(1,2))
        if np.abs(difference).max() < 1.e-12:
            return x
        deriv = (fl*(1-fl)).mean(axis=(1,2)) + (fr*(1-fr)).mean(axis=(1,2))
        x -= difference/deriv
    raise ArithmeticError("Nonconverged delete-one bridge")


def window_jackknife(histories, beta):
    """Return log Z, independent-window variances, and joint-delete replicate diagnostics."""
    nrep, nwin, _ = histories.shape
    values = histories.transpose(1,0,2)
    delta = np.diff(beta)[:, None, None]
    left, right = values[:-1]*delta, values[1:]*delta
    base = solve(left, right)
    influence = np.zeros((nrep,nwin))
    joint = []
    for rep in range(nrep):
        keep = np.arange(nrep) != rep
        change_l = solve(left[:,keep],right,base) - base
        change_r = solve(left,right[:,keep],base) - base
        influence[rep,:-1] += (nrep-1)*change_l
        influence[rep,1:] += (nrep-1)*change_r
        joint.append(-solve(left[:,keep],right[:,keep],base).sum())
    raw = -base.sum()
    bias_corrected = raw + influence.mean(axis=0).sum()
    variances = influence.var(axis=0,ddof=1)/nrep
    joint = nrep * raw - (nrep-1)*np.array(joint)
    return raw, bias_corrected, variances, joint, influence


def load_group(path, tag):
    records = {}
    files = sorted(path.glob(f"{tag}-[0-9][0-9].npz"))
    for file in files:
        with np.load(file) as f:
            chain = int(f["chain"])
            beta = f["beta"]
            for s, data in zip(f["length"], f["action"]):
                records.setdefault(int(s), {})[chain] = data
    if not records:
        raise FileNotFoundError(f"The raw batch {tag} is missing")
    return beta, {s:np.stack([rows[i] for i in sorted(rows)]) for s,rows in records.items()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, nargs="?", default=Path(__file__).with_name("slab-partition"))
    parser.add_argument("--phase", choices=("initial","validation","combined"), default="combined")
    args=parser.parse_args()
    sets = ["primary","extension"] if args.phase=="initial" else ["validation"]
    if args.phase=="combined":
        sets=["primary","extension","validation"]
    datasets = {}
    for tag in sets:
        beta, batch = load_group(args.directory,tag)
        for s,samples in batch.items():
            if s in datasets:
                datasets[s] = np.concatenate([datasets[s],samples],axis=2)
            else:
                datasets[s] = samples
    length = np.array(sorted(datasets))
    cases = [(r,n) for r,n in [(2,2),(2,4),(4,2)] if set((2*r,2*r+n,2*r+2*n)) <= set(length)]
    coeff = np.array([(length==2*r).astype(int)-2*(length==2*r+n)+(length==2*r+2*n) for r,n in cases])
    outputs = [window_jackknife(datasets[s],beta) for s in length]
    raw = np.array([o[0] for o in outputs])
    corr = np.array([o[1] for o in outputs])
    variance = np.stack([o[2] for o in outputs])
    nrep = datasets[length[0]].shape[0]
    cov = (coeff * variance.sum(axis=1)) @ coeff.T
    joint = coeff @ np.stack([o[3] for o in outputs])
    joint_se = joint.std(axis=1,ddof=1)/np.sqrt(nrep)
    tag = f"{args.phase}-joint"
    cols = [f"logj-r{r}-n{n}" for r,n in cases]
    write_csv(args.directory/f"{tag}-covariance.csv", ["contrast",*cols],
              [[name,*vals] for name,vals in zip(cols,cov)])
    variance_rows = [[s,k,beta[k],variance[i,k]] for i,s in enumerate(length) for k in range(len(beta))]
    write_csv(args.directory/f"{tag}-windows.csv",["length","window","beta","variance_of_logZ"],variance_rows)
    estimates = []
    for i,(r,n) in enumerate(cases):
        center = coeff[i]@corr
        contributions = coeff[i,:,None]**2*variance
        se = np.sqrt(cov[i,i])
        df = (contributions.sum()**2)/(np.square(contributions).sum()/(nrep-1))
        margin = t.ppf(.975,df)*se
        simultaneous = t.ppf(1-.025/len(cases),df)*se
        estimates.append([r,n,coeff[i]@raw,center,se,df,center-margin,center+margin,
                          center-simultaneous,center+simultaneous,joint[i].mean(),joint_se[i]])
        print(f"r={r} n={n} log j={center:.6f}, se={se:.6f}, df={df:.1f}, "
              f"j={np.exp(center):.5f}, 95%={np.exp([center-margin,center+margin])}, "
              f"simultaneous={np.exp([center-simultaneous,center+simultaneous])}, "
              f"whole-run se={joint_se[i]:.6f}")
    write_csv(args.directory/f"{tag}-estimates.csv",
              ["r","n","raw_log_j","jackknife_log_j","window_se","effective_df","lower95_log",
               "upper95_log","simultaneous_lower95_log","simultaneous_upper95_log",
               "whole_run_jackknife","whole_run_se"],estimates)
    print("Covariance\n",cov)


if __name__ == "__main__":
    main()
