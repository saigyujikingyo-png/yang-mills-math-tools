"""Re-use the original small-coupling transfer certificate and twelve-slice loop dictionary."""

from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
import sys

from check import power_row, raw_row, window

sys.path.insert(0, str(Path(__file__).resolve().parents[4]))
from scalar.ir_fifth_transfer import MAGNETIC_LIMIT, bounds
from scalar.rest_variance_endpoints import expand_raw
from scalar.ward_overlap_attack.indirect_thermal import combination, compile_times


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
    for j,degree in ((0,4),(0,6),(1,6)):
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


if __name__ == "__main__":
    main()
