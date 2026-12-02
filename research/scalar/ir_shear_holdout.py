"""Test signed overlap rows on held-out chains after projecting the cubic shear channel."""
from fractions import Fraction
from hashlib import sha256

import numpy as np
from scipy.stats import t as student

from .rest_diagonal_archive import ARCHIVE, BASELINE, LENGTHS, check_orientation, diagonal


def channel_pairs(length):
    stride = 2 if length == 24 else 1
    period = length//stride
    lags = (3,4,5,7) if period == 16 else (3,4,5)
    channels = {"mixed":[],"scalar":[],"shear":[]}
    configurations = 0
    for chain in range(12):
        name = f"L{length}_chain{chain:02d}.npz"
        with np.load(ARCHIVE/name) as archive, np.load(BASELINE/name) as baseline:
            faces = baseline["faces"]
            if sha256(faces.tobytes()).hexdigest() != str(archive["reference_sha256"]) or float(archive["reference_error"]) >= 5e-13:
                raise ValueError(f"archive mismatch on {name}")
            raw = diagonal(archive["parts"],faces,stride)
        configurations += len(raw)
        diff = raw-np.roll(raw,-stride,axis=-1)
        scalar = diff.mean(axis=2,keepdims=True)
        for key,field in (("mixed",diff),("scalar",scalar),("shear",diff-scalar)):
            channels[key].append([-1000*period**3*np.mean(field*np.roll(field,-lag*stride,axis=-1))
                                  for lag in lags])
    tables = {key:np.array(values) for key,values in channels.items()}
    np.testing.assert_allclose(tables["mixed"],tables["scalar"]+tables["shear"],rtol=1e-12,atol=1e-12)
    return [lag-2 for lag in lags],tables,configurations


def main():
    check_orientation()
    budgets = (2,8,32)
    rulers = [Fraction(1,2**k) for k in range(8)]
    records = []
    for length in LENGTHS:
        times,tables,count = channel_pairs(length)
        for channel in ("shear","mixed"):
            values = tables[channel]
            for j in ((0,1) if length == 16 else (0,)):
                step = 2**j
                select = [times.index(s) for s in (1,1+step,1+2*step)]
                a,b,c = values[:,select].T
                for prefactor in budgets:
                    cap = prefactor*2**(5*j)*(j+1)
                    def row(z):
                        return float(z)*a-2*b+c/float(cap*z)
                    z = min(rulers,key=lambda ruler:row(ruler)[:6].mean())
                    held = row(z)[6:]
                    records.append((length,count,channel,j,prefactor,z,held.mean(),
                                    held.std(ddof=1)/np.sqrt(len(held)),sum(held<0)))
    critical = student.ppf(1-.05/len(records),5)
    print("L configurations channel level prefactor trained_ruler holdout_mean holdout_SE simultaneous_upper negative_chains")
    for length,count,channel,j,prefactor,z,mean,error,negative in records:
        print(length,count,channel,j,prefactor,z,f"{mean:.6f}",f"{error:.6f}",
              f"{mean+critical*error:.6f}",negative)
    print("fixed 6 training / 6 holdout chains per box; simultaneous one-sided working t critical",critical)


if __name__ == "__main__":
    main()
