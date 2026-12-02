"""Periodic transfer bounds and independent-chain analysis in physical block units."""

import csv
import numpy as np
from scipy.stats import t as student

from scalar.matched_sample import PAIRS, ROOT, chain_means
from scalar.periodic_sample import interval, ratio_interval
from slabs.sample import save, split_rhat


def thermal_ratio(period, n, x):
    """D[n+1]/D[n] for one transition with x=exp(-energy difference * step)."""
    if period % 2 or n < 0 or n+1 >= period//2 or not 0 <= x <= 1:
        raise ValueError("Require two forward differences on an even circle and 0 <= x <= 1.")
    power = period - 2*n - 1
    if x == 1:
        return (power-2)/power
    return x*(1-x**(power-2))/(1-x**power)


def midpoint_moments(d):
    """First three moments of 2(cosh(energy difference * step)-1) at the midpoint.

    The last index of d runs over D[0] through D[M-1] on a circle of 2M steps.
    """
    values = np.asarray(d)
    if values.shape[-1] < 3:
        raise ValueError("Three forward differences are needed.")
    a,b,c = values[...,-1],values[...,-2],values[...,-3]
    return np.stack((a,b-3*a,c-5*b+10*a),axis=-1)


def batch_array(rows, field):
    runs = {}
    for row in rows:
        runs.setdefault(int(row["rep"]),[]).append((int(row["block"]),float(row[field])))
    return np.array([[v for _,v in sorted(runs[r])] for r in sorted(runs)])


def summarize(path, root=ROOT):
    with path.open() as stream:
        rows = list(csv.DictReader(stream))
    metadata = {s:int(rows[0][s]) for s in ("nt","L","T","b")}
    period = metadata["T"]//metadata["b"]
    base = dict(dataset=str(path.relative_to(root)),**metadata)
    ratios, moments, matrices = [], [], []
    for pair in PAIRS:
        fields = [f"d{n}{pair}" for n in range(period//2)]
        samples = chain_means(rows,fields)
        for n in range(len(fields)-1):
            x,y = samples[:,n],samples[:,n+1]
            value,lo,hi = ratio_interval(x,y)
            target = thermal_ratio(period,n,.5)
            contrast = target*x-y
            d,d_lo,d_hi = interval(x)
            c,c_lo,c_hi = interval(contrast)
            # A family of three preselected square-probe contrasts at n=1.
            joint = c-student.ppf(1-.05/3,len(x)-1)*contrast.std(ddof=1)/np.sqrt(len(x))
            ratios.append(dict(**base,pair=pair,n=n,d=d,d_lo=d_lo,d_hi=d_hi,
                               ratio=value,ratio_lo=lo,ratio_hi=hi,cut=target,
                               kinematic_max=thermal_ratio(period,n,1),contrast=c,
                               contrast_lo=c_lo,contrast_hi=c_hi,
                               primary_joint_lo=(joint if pair=="ww" and n==1 and
                                                 path.parent==root else ""),
                               hot_minus_cold=contrast[1::2].mean()-contrast[::2].mean(),
                               rhat_d=split_rhat(batch_array(rows,fields[n]))))
        for k,values in enumerate(midpoint_moments(samples).T):
            m,lo,hi = interval(values)
            moments.append(dict(**base,pair=pair,power=k,mean=m,lo=lo,hi=hi))
    # A simultaneous 95% entrywise rectangle for a two-probe matrix, for each
    # given geometry/lag. A positive determinant lower bound needs positive diagonals.
    for n in range(1,period//2-1):
        pairs=("ww","wz","zz")
        a=chain_means(rows,[f"d{n}{p}" for p in pairs])
        b=chain_means(rows,[f"d{n+1}{p}" for p in pairs])
        samples=thermal_ratio(period,n,.5)*a-b
        mean=samples.mean(axis=0)
        widths=student.ppf(1-.05/(2*len(pairs)),len(samples)-1)*samples.std(axis=0,ddof=1)/np.sqrt(len(samples))
        w,z=mean[0]-widths[0],mean[2]-widths[2]
        cross=abs(mean[1])+widths[1]
        passes=w>0 and z>0 and w*z>cross*cross
        matrices.append(dict(**base,n=n,ww_lower=w,wz_abs_upper=cross,zz_lower=z,
                             supports_positive=bool(passes)))
    return ratios,moments,matrices


def main():
    tables = [[],[],[]]
    for path in sorted(ROOT.rglob("nt*.csv")):
        if not path.stem[2:].isdigit():
            continue
        for combined,result in zip(tables,summarize(path)):
            combined.extend(result)
    for name,rows in zip(("ratios","moments","matrices"),tables):
        save(ROOT/f"{name}.csv",rows)
    for row in tables[0]:
        if row["pair"]=="ww" and row["n"] in (1,2):
            print("{dataset:28s} n={n} ratio {ratio: .4f} [{ratio_lo: .4f},{ratio_hi: .4f}] "
                  "corrected cut {cut:.4f} contrast*1e6".format(**row),
                  np.round(1e6*np.array([row[k] for k in ("contrast","contrast_lo","contrast_hi")]),2))


if __name__ == "__main__":
    main()
