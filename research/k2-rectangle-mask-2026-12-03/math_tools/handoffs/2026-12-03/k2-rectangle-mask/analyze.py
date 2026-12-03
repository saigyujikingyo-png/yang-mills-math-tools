"""Whole outer-chain inference on the two frozen k=2 residual probes."""
import json
from math import sqrt

import numpy as np
from scipy.stats import t

from run import HERE, load, digest, fit, cost, matrix


def report():
    locked=json.loads((HERE/"frozen.json").read_text())
    assert locked==fit()
    assert digest(HERE/"design.json")=="51e670299a257c1efb9c987560434eaafca9a4c944f816df19490a7a69e63b4e"
    frames=load("keep")
    means=frames.mean(axis=1)
    n=len(means)
    assert n==80
    critical=t.isf(.035/8,n-1)
    upper=t.isf(.035/4,n-1)
    thermal=.43**27+.43**28

    def stats(x):
        return {"estimate":float(np.mean(x)), "se":float(np.std(x,ddof=1)/sqrt(n))}

    def evaluate(coeff):
        c=np.asarray(coeff,dtype=float)
        w,b=c[:2],c[2:]
        # At most four plaquettes or eight height-two rectangles contain a z link.
        force=lambda v:(4*abs(v[0])+8*abs(v[1]))*(3+6*2.299188)
        a0,a1=force(w),force(b)
        amp,neighbour=4*a0,4*a1
        response_pad=thermal*(6+4/64)*8*amp+1e-9
        cost_pad=thermal*(2*amp**2+4*amp*neighbour+2*neighbour**2+
                          (1/.2402907280-1)*a0**2/2)+1e-9
        response=means[:,2:4]@w
        signed=stats(response)
        d=critical*signed["se"]+response_pad
        signed.update(pad=response_pad,lo=signed["estimate"]-d,hi=signed["estimate"]+d)
        distance=max(0.,signed["lo"],-signed["hi"])
        penalties={start:np.array([c@cost(row,start)@c for row in means])
                   for start in (10,13,16)}
        k=stats(penalties[10])
        k.update(pad=cost_pad,hi=k["estimate"]+upper*k["se"]+cost_pad)
        assert k["hi"]>0
        gain=distance**2/k["hi"]
        z=np.array([w@matrix(row,4)@w for row in means])
        diag=np.array([w@matrix(row,19)@w for row in means])
        no_control=np.array([w@cost(row)[:2,:2]@w for row in means])
        details={"raw_response":stats(means[:,:2]@w),
                 "cold_hot_response":[float(np.mean(response[i::2])) for i in (0,1)],
                 "G_full":stats(z),"G_link_diagonal":stats(diag),"cross_correction":stats(z-diag),
                 "cost_without_neighbour":stats(no_control),
                 "cost_separate_inverse":stats(penalties[13]),"cost_flat":stats(penalties[16]),
                 "neighbour_saving":stats(no_control-penalties[10]),
                 "relative_to_flat":1-k["estimate"]/penalties[16].mean(),
                 "separate_minus_coin":stats(penalties[13]-penalties[10])}
        return dict(coefficients=c.tolist(),signed_response=signed,inverse_cost=k,
                    D_lower=gain,half_energy_lower=.5*gain,diagnostics=details)

    rows={"trained":evaluate(np.array(locked["coefficients_over_1024"])/1024),
          "rectangle":evaluate([0,1,0,0])}
    best=max(s["D_lower"] for s in rows.values())
    return dict(keep_sha256=digest(HERE/"keep.npz"),frozen=locked,chains=n,
                t_two_sided=critical,t_one_sided=upper,thermal_factor=thermal,
                working_risk={"four_scalar_events":.035,"purity":.015},
                rows=rows,D_lower=best,omission_lower=best/2)


if __name__=="__main__":
    print(json.dumps(report(),indent=2,allow_nan=False))
