"""Evaluate the frozen whole-chain rows on the thermal circle."""
from pathlib import Path
import json
import numpy as np
from scipy.stats import t as student

HERE = Path(__file__).resolve().parent
RHO = .75
SHIFT = .05


def bands(frames, lags, comparisons):
    n, f, d = frames.shape
    units = dict(zip(lags, np.eye(d), strict=True))
    a = RHO*units[2] - units[3]
    b0 = RHO*units[3] - units[4]
    rows = dict(Q=.25*units[2] - units[3], A=a, B=b0-SHIFT*a,
                Z=RHO*units[4] - units[5] - 2*SHIFT*b0 + SHIFT**2*a,
                L5=.25*units[5] - units[6])
    if 10 in units:
        rows["L10"] = .25*units[10] - units[11]
    critical = student.ppf(1-.05/(2*comparisons), n-1)
    result = {}
    for name, coefs in rows.items():
        series = frames @ coefs
        chains = series.mean(axis=1)
        mean = chains.mean()
        se = chains.std(ddof=1)/np.sqrt(n)
        error = critical*se + 1e-9*abs(coefs).sum()
        result[name] = dict(mean=mean, se=se, low=mean-error, high=mean+error,
                            hot_minus_cold=chains[1::2].mean()-chains[::2].mean(),
                            second_minus_first=series[:,f//2:].mean()-series[:,:f//2].mean())
    lower = result["A"]["low"]
    cross = max(abs(result["B"][key]) for key in ["low","high"])
    schur = result["Z"]["low"] - cross**2/lower if lower > 0 else None
    return dict(chains=n, frames=f, critical=critical, joint_comparisons=comparisons,
                raw_means=dict(zip(map(str,lags), frames.mean(axis=(0,1)), strict=True)),
                rows=result, schur_lower=schur, passed=bool(schur is not None and schur>0))


def report():
    with np.load(HERE / "archive.npz", allow_pickle=False) as archive:
        assert archive["frames"].shape == (2,48,48,5)
        old = {str(side):bands(data, list(range(2,7)), 10)
               for side,data in zip((4,6), archive["frames"], strict=True)}
    with np.load(HERE / "frames.npz", allow_pickle=False) as fresh:
        assert fresh["frames"].shape == (16,12,15)
        new = bands(fresh["frames"][...,:12], [*range(2,12),22,23], 6)
        anchor = list(fresh["anchor"][12:])
    return dict(historical=old, independent_four=new, anchor=anchor)


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
