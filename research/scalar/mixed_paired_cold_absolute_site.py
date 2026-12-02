"""First local change of a replica sewing seam, from archived ordinary 12^3 x 6 links."""

import json
from pathlib import Path

import numpy as np
from scipy.special import iv
from scipy.stats import t

try:
    from .mixed_paired_plaquette_projection import adjoint, multiply, shift, vecnorm
    from .mixed_paired_cold_absolute_run import DIR
except ImportError:
    from mixed_paired_plaquette_projection import adjoint, multiply, shift, vecnorm
    from mixed_paired_cold_absolute_run import DIR


def one_box(path):
    links=np.fromfile(path,"<f4").reshape(6,12,12,12,4,4).astype(float)
    # Normalize the float32 snapshots before the independent secondary diagnostic.
    links/=vecnorm(links)[...,None]
    temporal=links[...,0,:]
    total=np.zeros_like(temporal)
    for axis in (1,2,3):
        spatial=links[...,axis,:]
        total+=multiply(multiply(spatial,shift(temporal,axis)),adjoint(shift(spatial,0)))
        total+=shift(multiply(multiply(adjoint(spatial),temporal),shift(spatial,0)),axis,-1)
    kap=2.299188*vecnorm(total)
    phi=kap/(2*iv(1,kap))
    assert np.min(phi)>0 and np.max(phi)<=1
    return phi.reshape(-1)


def computed(fields):
    rows=np.stack((fields.mean(axis=(1,2)),(fields**2).mean(axis=(1,2))),axis=1)
    phi,phi2=rows.mean(axis=0)
    n=len(rows)
    d=(rows[:,0].sum()**2-rows[:,0]@rows[:,0])/(n*(n-1))
    observed=0.
    for i in range(n):
        for j in range(i):
            weights=fields[i,:,None,:]*fields[j,None,:,:]
            observed+=(weights/(d+weights)).mean()
    return {"mean_inverse_z":phi,"second_moment":phi2,"first_switch_ratio":d,
            "first_switch_overlap":2*observed/(n*(n-1)),
            "overlap_lower_function":1/(1+(phi2/(phi*phi))**2)}


def main():
    arms=Path(__file__).with_name("mixed_paired_cover_probe_data")
    samples=np.array([[one_box(arms/f"chain{j}_draw{k}.f32") for k in (16,48)] for j in range(8)])
    value=computed(samples)
    leave=[computed(np.delete(samples,j,axis=0)) for j in range(8)]
    result={}
    for key,pt in value.items():
        se=np.std([x[key] for x in leave])*np.sqrt(7)
        radius=se*t.ppf(.975,7)
        result[key]=dict(estimate=pt,se=se,low=pt-radius,high=pt+radius)
    constants=[]
    z=lambda x:2*iv(1,x)/x if x else 1
    for k in range(7):
        constants.append(1/(1+z(2.299188*k)*z(2.299188*(6-k))))
    result["one_switch_overlap_deterministic_floors"]=constants
    result["replica_means"]=samples.mean(axis=(1,2)).tolist()
    (DIR/"site_first.json").write_text(json.dumps(result,indent=2)+"\n")
    for name in value: print(name,result[name])
    print("volume-free deterministic overlap floors",constants)


if __name__=="__main__":
    main()
