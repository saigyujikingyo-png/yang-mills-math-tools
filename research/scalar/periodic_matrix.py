"""Two-dimensional finite-time contrast for an independent periodic Wilson run."""

import csv
from collections import defaultdict
from fractions import Fraction as Q
from pathlib import Path

import numpy as np
from scipy.stats import t as student
from scalar.periodic_sample import ratio_interval


def matrix_report(rows):
    # Fixed using the direct pilot; the independent conditional run is the test.
    # Columns are the observables raw-2*smooth and smooth.
    change = np.array([[1.,0.],[-2.,1.]])
    series = defaultdict(list)
    for r in rows:
        for n in (1,2):
            rr,rs,ss = [float(r[f"d{n}{p}"])/2-float(r[f"d{n+1}{p}"]) for p in ("rr","rs","ss")]
            basis = change.T @ np.array([[rr,rs],[rs,ss]]) @ change
            series[n,int(r["rep"])].append(int(r["L"])**3*basis)
    result = []
    for n in (1,2):
        samples = np.array([np.mean(values,axis=0) for (m,_),values in series.items() if m==n])
        count = len(samples)
        # Two lags, three distinct real entries each. Nominal joint coverage 95%.
        mean = samples.mean(axis=0)
        half = student.ppf(1-.05/12,count-1)*samples.std(axis=0,ddof=1)/np.sqrt(count)
        conservative = np.diag(np.diag(mean-half))
        conservative[0,1]=conservative[1,0]=abs(mean[0,1])+half[0,1]
        result.append((n, mean, half, float(np.linalg.eigvalsh(conservative)[0])))
    return result


def slow_fraction(rows):
    """Bounds on the D1-weighted transition mass, using the directly estimated D4/D1."""
    by_rep = defaultdict(list)
    for r in rows:
        by_rep[int(r["rep"])].append([float(r["d1ss"]),float(r["d4ss"])])
    averages=np.array([np.mean(values,axis=0) for values in by_rep.values()])
    ratio=ratio_interval(*averages.T)
    if not np.isfinite(ratio[2]):
        raise ValueError("The ratio is unresolved in this dataset.")
    bounds=[]
    for x in (Q(1,2),Q(4,5),Q(19,20)):
        # T=16, start lag n=1, additional separation k=3.
        factor=x**3*(1-x**7)/(1-x**13)
        bounds.append((x,min(1.,max(0.,ratio[2]/float(factor)))))
    return ratio,bounds


if __name__ == "__main__":
    file = Path(__file__).resolve().parent/"periodic"/"conditional"/"chains.csv"
    with file.open() as f:
        rows=list(csv.DictReader(f))
    for n,mean,half,low in matrix_report(rows):
        print("lag",n,"volume-scaled entries x1e6 (mean, simultaneous half width)")
        for i,j in ((0,0),(0,1),(1,1)):
            print(i,j,round(1e6*mean[i,j],4),round(1e6*half[i,j],4))
        print("minimum eigenvalue conservative lower x1e6", round(1e6*low,4))
    ratio,bounds=slow_fraction(rows)
    print("D4/D1 (central, lower, upper)",*ratio)
    for x,bound in bounds:
        print("node threshold",x,"upper for D1-weighted fraction",bound)
