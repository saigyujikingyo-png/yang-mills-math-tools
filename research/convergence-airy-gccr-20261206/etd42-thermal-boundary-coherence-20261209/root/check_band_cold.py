#!/usr/bin/env python3
"""BW3 continuous charge-kernel quadrature; diagnostics, not interval proofs."""
from __future__ import annotations
import argparse
import json
import math
from pathlib import Path
import numpy as np
from scipy import linalg, special


def kernel_grid(order: int):
    nodes, weights = special.roots_legendre(order)
    x = 4 * (nodes + 1)  # [0,8], Gaussian tail omitted explicitly in scope
    weights = 4 * weights
    xx, yy = x[:, None], x[None, :]
    kernel = (np.exp(-1.5*(xx*xx+yy*yy)+xx*yy)
              - np.exp(-1.5*(xx*xx+yy*yy)-xx*yy))/math.sqrt(2*math.pi)
    sym = np.sqrt(weights[:,None]*weights[None,:])
    return x, weights, kernel*sym


def spline(u):
    v = np.abs(u)
    return np.where(v<=1,1-1.5*v*v+0.75*v*v*v,
                    np.where(v<=2,(2-v)**3/4,0.0))


def run(order: int):
    r = 3-math.sqrt(8)
    s = math.sqrt(8)
    lam = r**1.5
    x, w, g = kernel_grid(order)
    f0 = 2*s**0.75/math.pi**0.25*x*np.exp(-s*x*x/2)*np.sqrt(w)
    f1 = math.sqrt(8*s**3.5/(3*math.sqrt(math.pi)))*x*(x*x-3/(2*s))*np.exp(-s*x*x/2)*np.sqrt(w)
    assert abs(np.dot(f0,f0)-1)<3e-12
    assert abs(np.dot(f1,f1)-1)<3e-12
    assert abs(np.dot(f0,f1))<3e-12
    assert np.linalg.norm(g@f0-lam*f0)<3e-12
    assert np.linalg.norm(g@f1-lam*r*r*f1)<3e-12
    bridge_xy = 2/math.pi*(3*r/math.sqrt(1-r*r)+(1+2*r*r)*math.asin(r)/(1-r*r))
    c0 = 3*(3/(2*s)-bridge_xy)
    direct_xy = float(np.dot(x*f0,g@(x*f0))/lam)
    assert abs(direct_xy-bridge_xy)<5e-12
    xy1 = float(np.dot(x*f1,g@(x*f1))/(lam*r*r))
    gamma = r*r*(3*(xy1-7/(2*s))+c0)
    lower = 2/(math.pi*s)-21*r*r/(2*s)+r*r*c0
    assert gamma >= lower > 0
    assert abs(np.dot(f0,x*f1)**2-2/(3*math.pi*s))<5e-12
    out=[]
    for c in (0.25,0.5,1.0,2.0,4.0,8.0,16.0,32.0):
        gc=spline((x[:,None]-x[None,:])/c)*g
        ev=linalg.eigh(gc,eigvals_only=True,subset_by_index=[order-2,order-1],check_finite=False)
        pr=float(ev[-1]/lam)
        qr=float(ev[-2]/ev[-1])
        assert 0<pr<1
        out.append({"c":c,"perron_ratio":pr,"normalized_second_ratio":qr,
                    "scaled_perron_loss":c*c*(1-pr),
                    "scaled_normalized_ratio_change":c*c*(qr-r*r)})
    assert abs(out[-1]['scaled_perron_loss']-c0)<0.01
    assert abs(out[-1]['scaled_normalized_ratio_change']-gamma)<0.015
    return {"quadrature_order":order,"halfline_cutoff":8,
            "r":r,"lambda0":lam,"q0":r*r,
            "sharp_perron_coefficient":c0,"sharp_second_ratio_coefficient":gamma,
            "second_ratio_coefficient_rigorous_formula_lower_bound_evaluated_float":lower,
            "bridge_XY_exact_formula_evaluated_float":bridge_xy,
            "bridge_XY_independent_quadrature":direct_xy,"cases":out}


def main():
    p=argparse.ArgumentParser();p.add_argument('--output',default='band_cold_results.json');args=p.parse_args()
    a,b=run(256),run(512)
    err=max(abs(x[k]-y[k]) for x,y in zip(a['cases'],b['cases'])
            for k in ('perron_ratio','normalized_second_ratio'))
    assert err<3e-6
    d={"status":"PASS","models":[a,b],"refinement_max_difference":err,
       "scope":"Floating Gauss-Legendre diagnostics on the analytic limiting half-line kernel, with displayed cutoff. The analytic BW3 proof, not this quadrature, establishes the limit and signs; no interval or target4D claim."}
    Path(args.output).write_text(json.dumps(d,indent=2,sort_keys=True)+'\n')
    print('PASS', 'kernel cases',16,'refinement difference',format(err,'.6g'))
    print('sharp Perron coefficient',format(b['sharp_perron_coefficient'],'.15g'))
    print('sharp normalized ratio coefficient',format(b['sharp_second_ratio_coefficient'],'.15g'))


if __name__=='__main__':main()
