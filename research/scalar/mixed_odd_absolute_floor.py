"""Evaluate the analytic plaquette lower bound on a full Wilson circle, in log units."""
import math
from pathlib import Path
import json

from scipy.special import ive

from scalar.mixed_odd_paired_blocks import electric_orbit_bound


def covariance_lower(beta):
    # The longitudinal covariance is the smaller eigenvalue and decreases
    # along the entire interval. The proof uses the Riccati equation for I2/I1.
    k = 4*beta
    mean = ive(2,k)/ive(1,k)
    return 1-mean**2-3*mean/k


def absolute_floor(side, shift, beta):
    edges = 3*side**3
    order = side//math.gcd(side,shift)
    if order < 2:
        raise ValueError("the spatial filter must be nonzero")
    orbit = electric_orbit_bound(side,beta)
    low, high = orbit["log_electric_lower"], orbit["log_electric_upper"]
    log_rho = low-high
    log_q = edges*(beta+math.log(2*ive(1,beta)/beta))
    cov = covariance_lower(beta)
    lam = ive(2,beta)/ive(1,beta)
    log_h1 = (2*(low+log_q-2*high) + 8*math.log(lam) +
              4*math.log(cov) + math.log(1 if order==2 else 9/16))
    log_loss = math.log(4)+log_rho-2*math.log1p(math.exp(log_rho))
    return dict(side=side, shift=shift, order=order, beta=beta, covariance_floor=cov,
                log10_H1_over_W_floor=log_h1/math.log(10),
                log10_relative_loss_floor=log_loss/math.log(10),
                log10_absolute_loss_floor=(log_h1+log_loss)/math.log(10))


if __name__ == "__main__":
    rows = [absolute_floor(l,s,b) for l,s,b in ((2,1,2.299188),(5,1,2.299188),(6,2,2.510363))]
    Path(__file__).with_suffix(".json").write_text(json.dumps(rows,indent=2,allow_nan=False)+"\n")
    for r in rows:
        print(r["side"], r["covariance_floor"], r["log10_absolute_loss_floor"])
