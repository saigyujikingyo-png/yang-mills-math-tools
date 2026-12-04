"""Check the pointwise W,H supplement on the identical parent frames."""
import argparse
from hashlib import sha256
import json
from math import sqrt

import numpy as np

from check import HERE, WORDS, G, G1, band, calculate as plane_results, check_equal, distance, triangles


def calculate():
    with np.load(HERE/"point.npz", allow_pickle=False) as f:
        point=f["frames"]
    with np.load(HERE/"frames.npz", allow_pickle=False) as f:
        plane=f["frames"]
    assert point.shape==(24,16,42) and np.isfinite(point).all()
    digest=sha256(point.tobytes()).hexdigest()
    assert digest=="9337046cf33cb604f2a2f210225ecd6d6830fc1d3dbf17726bb09b661fe9f87a"
    anchor_error=float(np.abs(point[...,22:]-plane[...,12:32]).max())
    assert anchor_error<1.e-13
    w=triangles(point[...,:10],4)
    h=triangles(point[...,10:20],4)
    np.testing.assert_array_equal(w[...,3,:],h[...,3,:])
    for matrix in (w,w+h,w-h):
        assert np.linalg.eigvalsh(matrix).min()>=-1.e-12
    np.testing.assert_allclose(point[...,20],G@w@G,atol=4.e-14,rtol=0)
    np.testing.assert_allclose(point[...,21],G@h@G,atol=4.e-14,rtol=0)
    names=[f"{tag}_{WORDS[i]}{WORDS[j]}" for tag in ("W","H")
           for i,j in zip(*np.triu_indices(4))]+["W_GG","H_GG"]
    chain=point[...,:22].mean(axis=1)
    rows={n:band(col,.025/22,G1*G1 if n.endswith("_GG") else 1.)
          for n,col in zip(names,chain.T)}
    original=plane_results()["rows"]
    gates={}
    for lag in ("1","2","3","c"):
        d=original["D_c" if lag=="c" else f"D_{lag}{lag}"]["hi"]
        gates[lag]={}
        for word in (*WORDS,"G"):
            rho=distance(original["R_"+word+lag])/6
            wupper=rows["W_"+word+word]["hi"]
            hupper=min(wupper,rows["H_"+word+word]["hi"])
            assert min(d,wupper)>0 and hupper>=0
            share=max(0.,rho/sqrt(d)-sqrt(hupper))**2/wupper
            gates[lag][word]=dict(response_distance=rho,required=sqrt(d*hupper),
                 upper_H=hupper,upper_W=wupper,old_subtracted_share_lower=float(np.nextafter(share,0.)))
    return dict(frame_sha256=digest,shape=list(point.shape),plane_anchor_maximum=anchor_error,
        cost_names=names,conditional_working_failure=.025,rows=rows,gates=gates,
        chain_means=chain.tolist(),covariance_of_mean=(np.cov(chain.T)/24).tolist())


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write",action="store_true",help="create point-report.json once")
    args=p.parse_args()
    out=calculate()
    if args.write:
        with (HERE/"point-report.json").open("x") as f:
            json.dump(out,f,indent=1,allow_nan=False)
            f.write("\n")
    else:
        check_equal(out,json.loads((HERE/"point-report.json").read_text()))
    print("point-to-plane raw cross-cost maximum error",out["plane_anchor_maximum"])
    for word in ("P","G"):
        print("point",word,"unit time",out["gates"]["1"][word],"c*",out["gates"]["c"][word])
