"""Re-use the original small-coupling transfer certificate and twelve-slice loop dictionary."""

from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
import sys

import numpy as np

from check import power_row, raw_row, window

sys.path.insert(0, str(Path(__file__).resolve().parents[4]))
from scalar.ir_fifth_chains import ARCHIVE
from scalar.ir_fifth_transfer import MAGNETIC_LIMIT, bounds
from scalar.rest_variance_endpoints import expand_raw
from scalar.ward_overlap_attack.indirect_thermal import combination, compile_times


def paired_polynomial(row, period):
    """Remove a common positive factor; expand T_|N/2-t|(1+y) in ascending powers of y."""
    distances = {t:abs(period//2-t) for t in row}
    order = max(distances.values())
    terms = [[F(1)], [F(1),F(1)]]
    while len(terms) <= order:
        previous, current = terms[-2:]
        following = [F(0)]*(len(current)+1)
        for k,c in enumerate(current):
            following[k] += 2*c
            following[k+1] += 2*c
        for k,c in enumerate(previous):
            following[k] -= c
        terms.append(following)
    poly = [F(0)]*(order+1)
    for t,coeff in row.items():
        for k,c in enumerate(terms[distances[t]]):
            poly[k] += coeff*c
    return poly


def inspect_circle(row, index):
    # Numerators of the three paired kernels in y=cosh(omega)-1, for N=12.
    expected = ((32,[0,63,65]), (32,[0,63,-63,-524,-264]), (24,[0,47,433,584,196]))
    denom, nums = expected[index]
    for period in (12,24,48):
        poly = paired_polynomial(row,period)
        assert poly[0] == 0 and poly[1] > 0
        if period == 12:
            assert poly == [F(v,denom) for v in nums]
        if period > 12 or index == 1:
            assert poly[-1] < 0
            status = "takes both signs"
        else:
            assert min(poly) >= 0
            status = "nonnegative on every thermal spectrum"
        print(f"  N={period}: {status}")
    with np.load(ARCHIVE,allow_pickle=False) as samples:
        for group in ("confirm","target"):
            chain_means = samples[group].mean(axis=1)[:,6:]
            # On N=12, W(t)=W(12-t). Columns are the six slab estimators W(1)...W(6).
            values = sum(float(w)*chain_means[:,min(t,12-t)-1] for t,w in row.items())
            stderr = float(values.std(ddof=1)/np.sqrt(len(values)))
            print(f"  {group} N=12, {len(values)} chains: retrospective {values.mean():.12g} +/- {stderr:.12g} SE")


def main():
    certificate = bounds(MAGNETIC_LIMIT)
    upper = F(certificate["largest_excited_transfer_upper"])
    assert upper < F(1,3)
    print(f"4^3 time vacuum, beta_s<={MAGNETIC_LIMIT}, excited transfer upper={upper}")
    tilt = (1-upper)/upper
    for degree in (32,128,512):
        # Markov at the half-binomial threshold, optimized for the certified upper endpoint.
        bound = (4*upper*(1-upper))**(degree//2)
        assert (1-upper+tilt*upper)**degree / tilt**(degree//2) == bound
        assert bound < F(8,9)**(degree//2)
        print(f"d={degree}   uniform Bernstein upper on this spectral support <= {float(bound):.12g}")
    table = compile_times("shear")
    for index,(j,degree) in enumerate(((0,4),(0,6),(1,6))):
        nodes,_,_ = window(j,degree,5)
        moments = power_row(nodes)
        row = raw_row(moments,1,1,1,1)
        assert row == expand_raw({1+k:w for k,w in moments.items()},1,F(1))
        assert row.keys() <= table.keys()
        loops = combination([(coeff,table[t]) for t,coeff in row.items()])
        assert loops
        # Use a canonical byte order, independent of hash and enumeration order.
        data = "".join(f"{','.join(map(str,word))} {coeff}\n"
                       for word,coeff in sorted(loops.items()) if coeff)
        print(f"4^3 x 12   j={j} degree={degree} nonzero loops={sum(bool(v) for v in loops.values())} "
              f"sha256={sha256(data.encode('ascii')).hexdigest()}")
        print("W coefficients", " ".join(f"{k}={v}" for k,v in row.items()))
        inspect_circle(row,index)


if __name__ == "__main__":
    main()
