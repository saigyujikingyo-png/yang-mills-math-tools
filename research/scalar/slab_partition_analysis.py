"""Adjacent-window Bennett estimates and independent-history checks for Dirichlet slabs."""

import argparse
import csv
from pathlib import Path

import numpy as np
from scipy.special import expit, logsumexp
from scipy.stats import t


def bridges(energies, betas, step=1):
    """Equal counts in both ensembles. Return log Z_final/Z_0, overlap and FEP checks."""
    if (len(betas) - 1) % step:
        raise ValueError("The stride must reach the target coupling.")
    values = energies[:, :, ::step, :].transpose(0, 2, 1, 3)
    # [slab, window, independent history, sweep]
    values = values.reshape(values.shape[0], values.shape[1], -1)
    delta = np.diff(betas[::step])[None, :, None]
    left, right = values[:, :-1] * delta, values[:, 1:] * delta
    free = (left.mean(axis=2) + right.mean(axis=2)) / 2
    for _ in range(12):
        forward = expit(free[:, :, None] - left)
        reverse = expit(right - free[:, :, None])
        residual = forward.mean(axis=2) - reverse.mean(axis=2)
        if np.max(np.abs(residual)) < 2.e-12:
            break
        slope = (forward * (1 - forward)).mean(axis=2) + (reverse * (1 - reverse)).mean(axis=2)
        free -= residual / slope
    else:
        raise ArithmeticError("Bennett equations did not converge")
    overlap = forward.mean(axis=2) + reverse.mean(axis=2)
    log_count = np.log(values.shape[-1])
    fep_left = logsumexp(-left, axis=2) - log_count
    fep_right = log_count - logsumexp(right, axis=2)
    return -free.sum(axis=1), overlap, fep_left.sum(axis=1), fep_right.sum(axis=1)


def analyse_series(values):
    """Initial-positive-pair autocorrelation estimator in sweeps, tau=1 for iid."""
    centered = values - values.mean(axis=-1, keepdims=True)
    samples = values.shape[-1]
    size = 1 << (2 * samples - 1).bit_length()
    fourier = np.fft.rfft(centered, n=size)
    cov = np.fft.irfft(fourier * fourier.conj(), n=size)[..., :samples//2]
    cov = cov.real / np.arange(samples, samples - cov.shape[-1], -1)
    acf = cov / cov[..., :1]
    pair_count = (acf.shape[-1]-1)//2
    pairs = acf[..., 1:2*pair_count+1].reshape(*acf.shape[:-1], pair_count, 2).sum(axis=-1)
    nonnegative = np.logical_and.accumulate(pairs > 0, axis=-1)
    return 1 + 2 * (pairs * nonnegative).sum(axis=-1)


def write_csv(path, field_names, rows):
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(field_names)
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, nargs="?", default=Path(__file__).with_name("slab-partition"))
    parser.add_argument("--tag", default="primary")
    parser.add_argument("--extra-tag")
    parser.add_argument("--second-tag")
    parser.add_argument("--prefix", default="primary")
    args = parser.parse_args()
    files = sorted(args.directory.glob(f"{args.tag}-*.npz"))
    if not files:
        raise FileNotFoundError("No independent Wilson histories were found")
    chains, hot, records = [], [], []
    for file in files:
        with np.load(file) as f:
            chains.append(int(f["chain"]))
            hot.append(bool(f["hot"]))
            length = f["length"]
            beta = f["beta"]
            L = int(f["size"])
            action = f["action"]
        if args.second_tag:
            with np.load(args.directory / f"{args.second_tag}-{chains[-1]:02d}.npz") as f:
                if not (np.array_equal(f["beta"], beta) and np.array_equal(f["length"], length)
                        and bool(f["hot"]) == hot[-1]):
                    raise ValueError("Repeated batches require equal geometry, couplings and initial conditions.")
                action = np.concatenate([action, f["action"]], axis=-1)
        if args.extra_tag:
            with np.load(args.directory / f"{args.extra_tag}-{chains[-1]:02d}.npz") as f:
                if not np.array_equal(f["beta"], beta) or int(f["chain"]) != chains[-1]:
                    raise ValueError("The extra histories must use matching windows and chain indices.")
                length = np.r_[length, f["length"]]
                action = np.concatenate([action, f["action"]])
        records.append(action)
    all_energy = np.stack(records, axis=1)
    nrep, nkeep = all_energy.shape[1], all_energy.shape[-1]
    nface = (6*length - 3)*L**3
    cases = [c for c in [(2, 2), (2, 4), (4, 2)] if set([2*c[0], 2*c[0]+c[1], 2*c[0]+2*c[1]]) <= set(length)]
    coefficients = np.array([np.array([float(s == 2*r) - 2*(s == 2*r+n) + (s == 2*r+2*n) for s in length]) for r,n in cases])
    crit = t.ppf(.975, nrep-1)

    central, overlap, fep_l, fep_r = bridges(all_energy, beta)
    pooled = coefficients @ central
    per_rep = []
    per_chain_est = []
    for k, cid in enumerate(chains):
        logs, ov, left, right = bridges(all_energy[:, k:k+1], beta)
        per_rep.append(coefficients @ logs)
        per_chain_est.append([cid, int(hot[k]), *logs, *(coefficients@logs),
                              *(coefficients@left), *(coefficients@right), ov.min()])
    header = ["chain", "hot"] + [f"logZ{s}" for s in length]
    for method in ["BAR", "forward", "backward"]:
        header += [f"logJ_r{r}_n{n}_{method}" for r,n in cases]
    write_csv(args.directory / f"{args.prefix}-chains.csv", header + ["min_overlap"], per_chain_est)
    per_rep = np.array(per_rep)

    loo = []
    for k in range(nrep):
        include = np.arange(nrep) != k
        loo.append(coefficients @ bridges(all_energy[:, include], beta)[0])
    pseudo = nrep * pooled - (nrep-1) * np.array(loo)
    jack, se = pseudo.mean(axis=0), pseudo.std(axis=0, ddof=1)/np.sqrt(nrep)
    mean_rep, rep_se = per_rep.mean(axis=0), per_rep.std(axis=0,ddof=1)/np.sqrt(nrep)
    check_rows = []

    def record(name, result):
        check_rows.append([name, *result])
        print(name, np.array2string(np.asarray(result), precision=6))

    record("pooled BAR", pooled)
    record("jackknife", jack)
    record("jackknife se", se)
    record("95% lower log", jack - crit*se)
    record("95% upper log", jack + crit*se)
    record("mean of independent replicates", mean_rep)
    record("replicate se", rep_se)
    for name, mask in [("cold", ~np.array(hot)), ("hot", np.array(hot))]:
        record(f"{name} BAR", coefficients @ bridges(all_energy[:, mask], beta)[0])
    for name, selection in [("first half", slice(0, nkeep//2)), ("second half", slice(nkeep//2,None)),
                            ("second half, every fourth", slice(nkeep//2,None,4)),
                            ("every second", slice(None,None,2)), ("every fourth", slice(None,None,4))]:
        record(name, coefficients @ bridges(all_energy[..., selection], beta)[0])
    for step in [2, 3]:
        logz, ov, *_ = bridges(all_energy, beta, step)
        record(f"every {step} beta windows", coefficients @ logz)
        print(f"  minimum overlap (stride {step})", ov.min(axis=1))
    record("forward FEP", coefficients @ fep_l)
    record("backward FEP", coefficients @ fep_r)
    write_csv(args.directory / f"{args.prefix}-checks.csv", ["method", *(f"r{r}_n{n}" for r,n in cases)], check_rows)

    comparisons = []
    pooled_checks = dict((row[0], np.asarray(row[1:])) for row in check_rows)
    for index, (r, n) in enumerate(cases):
        group = np.asarray(hot)
        pieces = [per_rep[group, index], per_rep[~group, index]]
        variances = np.array([x.var(ddof=1)/len(x) for x in pieces])
        group_se = np.sqrt(variances.sum())
        df = variances.sum()**2 / sum(v**2/(len(x)-1) for v, x in zip(variances, pieces))
        observed = pooled_checks["hot BAR"][index] - pooled_checks["cold BAR"][index]
        center = pieces[0].mean() - pieces[1].mean()
        margin = t.ppf(.975,df)*group_se
        comparisons.append(["hot minus cold",r,n,observed,center,group_se,df,center-margin,center+margin])

    selection_cases = [
        ("late minus early", "second half", "first half", slice(nkeep//2,None), slice(0,nkeep//2), 1,1),
        ("lag 2 minus full", "every second", "pooled BAR", slice(None,None,2), slice(None), 1,1),
        ("lag 4 minus full", "every fourth", "pooled BAR", slice(None,None,4), slice(None), 1,1),
        ("beta stride 2 minus full", "every 2 beta windows","pooled BAR",slice(None),slice(None),2,1),
        ("beta stride 3 minus full", "every 3 beta windows","pooled BAR",slice(None),slice(None),3,1),
    ]
    for name, tag_a, tag_b, sel_a, sel_b, stride_a, stride_b in selection_cases:
        differences = []
        for k in range(nrep):
            data = all_energy[:, k:k+1]
            x = coefficients @ bridges(data[...,sel_a],beta,stride_a)[0]
            y = per_rep[k] if tag_b == "pooled BAR" else coefficients @ bridges(data[...,sel_b], beta, stride_b)[0]
            differences.append(x-y)
        differences = np.array(differences)
        center, delta_se = differences.mean(axis=0), differences.std(axis=0,ddof=1)/np.sqrt(nrep)
        for idx, (r,n) in enumerate(cases):
            value = pooled_checks[tag_a][idx] - pooled_checks[tag_b][idx]
            margin = crit*delta_se[idx]
            comparisons.append([name,r,n,value,center[idx],delta_se[idx],nrep-1,
                                center[idx]-margin,center[idx]+margin])
    write_csv(args.directory / f"{args.prefix}-comparisons.csv",
              ["comparison","r","n","pooled_difference","replicate_difference","standard_error",
               "degrees_freedom","lower95","upper95"], comparisons)

    taus = analyse_series(all_energy)
    diagnostics = []
    for si, steps in enumerate(length):
        pooled_by_beta = all_energy[si].transpose(1,0,2).reshape(len(beta),-1)
        for k, coupling in enumerate(beta):
            overlap_next = overlap[si,k] if k+1<len(beta) else None
            diagnostics.append([steps, k, coupling, pooled_by_beta[k].mean(), pooled_by_beta[k].std(ddof=1),
                                np.median(taus[si,:,k]), taus[si,:,k].max(), overlap_next])
        haar = pooled_by_beta[0]
        print(f"s={steps}: logZ={central[si]:.7f}, minimum overlap={overlap[si].min():.4f}, "
              f"median/max tau={np.median(taus[si]):.2f}/{np.max(taus[si]):.2f}, "
              f"Haar mean obs/pred={haar.mean():.3f}/{nface[si]}, "
              f"variance obs/pred={haar.var(ddof=1):.3f}/{nface[si]/4:.3f}")
    write_csv(args.directory / f"{args.prefix}-windows.csv",
              ["s","window","beta","action_mean","action_sd","median_tau","max_tau","next_overlap"],
              diagnostics)


if __name__ == "__main__":
    main()
