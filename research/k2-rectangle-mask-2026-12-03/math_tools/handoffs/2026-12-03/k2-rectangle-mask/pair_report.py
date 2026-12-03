"""Price just the pair-union consequence on its separately declared working event."""
import json
import numpy as np
from scipy.stats import t

from analyze import report as basic
from pair_controls import THETA
from run import load, matrix, cost


def report():
    base=basic()
    means=load("keep").mean(axis=1)
    n=len(means)
    thermal=base["thermal_factor"]
    theta=float(THETA)
    rows={}
    for name,row in base["rows"].items():
        v=np.array(row["coefficients"])
        w=v[:2]
        cross=np.array([w@(matrix(r,4)-matrix(r,19))@w for r in means])
        corrected=np.array([v@cost(r)@v for r in means])-theta*cross
        cross_pad=thermal*(16+.5)*((4*abs(w[0])+8*abs(w[1]))*(3+6*2.299188))**2+1e-9
        upper=(corrected.mean()+base["t_one_sided"]*corrected.std(ddof=1)/np.sqrt(n)
               +row["inverse_cost"]["pad"]+theta*cross_pad)
        assert upper>0
        j=row["signed_response"]
        distance=max(0.,j["lo"],-j["hi"])
        rows[name]=dict(cross_mean=cross.mean(),saved_cost=theta*cross.mean(),
                        cost_mean=corrected.mean(),cost_upper=upper,D_lower=distance**2/upper)
        if name=="rectangle":
            lower=cross.mean()-t.isf(.035,n-1)*cross.std(ddof=1)/np.sqrt(n)-cross_pad
    best=max(r["D_lower"] for r in rows.values())
    return dict(rows=rows,theta=str(THETA),separate_rectangle_cross_lower=lower,
                D_lower=best,omission_lower=best/2)


if __name__=="__main__":
    print(json.dumps(report(),indent=2,allow_nan=False))
