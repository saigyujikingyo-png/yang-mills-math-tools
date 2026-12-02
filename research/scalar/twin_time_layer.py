"""Paired whole-chain comparison of the two calibrated Wilson thermal spectra."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from scipy.stats import t as student

from .ir_two_link_window import moment_twins
from .rest_diagonal_archive import ARCHIVE, BASELINE, BASIS, centered, diagonal
from .shear_wilson_archive import SOURCE, shear_modes


HERE=Path(__file__).resolve().parent
TARGET=HERE/"ward_overlap_attack"/"twin_time_layer.json"


def read_chain(binary,chain,frames):
    stem=f"L12_chain{chain:02d}"
    raw=subprocess.run([binary,str(chain),str(frames),SOURCE/(stem+"_warm.csv")],
                       capture_output=True,check=True).stdout
    samples=np.frombuffer(raw,dtype=np.float64).reshape(frames,3,4,6,12)
    chains=[]
    with np.load(BASELINE/(stem+".npz")) as ref,np.load(ARCHIVE/(stem+".npz")) as other:
        reference=ref["faces"]
        digest=sha256(reference.tobytes()).hexdigest()
        assert digest == str(other["reference_sha256"])
        archived_parts=other["parts"][:frames]
        for mode in range(3):
            parts,faces=shear_modes(samples[:,mode])
            if mode==0:
                np.testing.assert_allclose(faces,reference[:frames],rtol=0,atol=5e-13)
                np.testing.assert_allclose(parts,archived_parts,rtol=0,atol=5e-13)
            data=diagonal(parts,faces,1)
            data-=data.mean(axis=2,keepdims=True)
            chains.append([float(12**3*np.mean(data*np.roll(data,-k,axis=-1))) for k in range(1,7)])
    return {"chain":chain,"frames":frames,"reference_sha256":digest,
            "raw":chains[0],"even":chains[1],"odd":chains[2]}


def summary(chains):
    models=moment_twins()["thermal_measures"]
    curves=np.array([[float(F(s)) for s in row["W_over_W1"]] for row in models])
    raw=np.array([c["raw"] for c in chains])
    integrated=np.array([(np.array(c["even"])+c["odd"])/2 for c in chains])
    count=len(chains)
    critical=student.ppf(1-.05/8,count-1)  # four two-sided model comparisons
    out={}
    for lag in (4,5):
        model=curves[:,lag-1]
        mid=model.mean()
        def stats(values):
            contrast=values[:,lag-1]-mid*values[:,0]
            width=student.ppf(.975,count-1)*contrast.std(ddof=1)/np.sqrt(count)
            halves=abs(model[1]-model[0])*values[:,0].mean()/2
            bands=[]
            for prediction in model:
                diff=values[:,lag-1]-prediction*values[:,0]
                half=critical*diff.std(ddof=1)/np.sqrt(count)
                bands.append([diff.mean()-half,diff.mean()+half])
            return dict(mean=float(contrast.mean()),se=float(contrast.std(ddof=1)/np.sqrt(count)),
                        nominal_halfwidth_over_half_model_split=float(width/halves),
                        simultaneous_model_contrast_intervals=bands)
        out[str(lag)]={"predicted_ratios":model.tolist(),"raw":stats(raw),"integrated":stats(integrated)}
    return out


def magnetic_projection():
    # Only the first choice of temporal axis is used, so there is one common
    # sigma-algebra of fixed spatial links for both variables in the projection.
    curves=moment_twins()["thermal_measures"]
    midpoint=sum(F(model["W_over_W1"][4]) for model in curves)/2
    samples=[]
    def contrast(x):
        return 12**3*np.mean(x*(np.roll(x,-5,axis=-1)-float(midpoint)*np.roll(x,-1,axis=-1)),axis=(1,2))
    for chain in range(12):
        name=f"L12_chain{chain:02d}.npz"
        with np.load(BASELINE/name) as ref,np.load(ARCHIVE/name) as arc:
            parts=arc["parts"]
            all_terms=diagonal(parts,ref["faces"],1)[:,0]
            all_terms-=all_terms.mean(axis=1,keepdims=True)
            space=-np.einsum("ai,fat->fit",BASIS,centered(parts[:,0,1],1))
        samples.append(np.column_stack((contrast(all_terms),contrast(space))))
    def squared_correlation(frames):
        return float(np.corrcoef(np.concatenate(frames),rowvar=False)[0,1]**2)
    leaves=[squared_correlation(samples[:i]+samples[i+1:]) for i in range(12)]
    return {"time_axis":0,"single_configuration_squared_correlation":squared_correlation(samples),
            "leave_one_chain_out_range":[min(leaves),max(leaves)]}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--replay",action="store_true")
    parser.add_argument("--workers",type=int,default=8)
    args=parser.parse_args()
    if args.replay:
        with TemporaryDirectory() as tmp:
            binary=Path(tmp)/"layer"
            subprocess.run(["g++","-O3","-march=native","-std=c++17",str(HERE/"twin_time_layer_replay.cpp"),
                            "-o",str(binary)],check=True)
            with ThreadPoolExecutor(max_workers=args.workers) as workers:
                chains=list(workers.map(lambda i:read_chain(binary,i,192),range(12)))
        result={"periods":[12]*4,"beta":"2.299188","chains":chains,"comparison":summary(chains)}
        TARGET.write_text(json.dumps(result,indent=2)+"\n")
    else:
        result=json.loads(TARGET.read_text())
        assert len(result["chains"])==12 and all(c["frames"]==192 for c in result["chains"])
        for row in result["chains"]:
            with np.load(BASELINE/f"L12_chain{row['chain']:02d}.npz") as archive:
                assert sha256(archive["faces"].tobytes()).hexdigest()==row["reference_sha256"]
        assert summary(result["chains"])==result["comparison"]
    print(json.dumps(result["comparison"],indent=2))
    print(json.dumps(magnetic_projection(),indent=2))


if __name__=="__main__":
    main()
