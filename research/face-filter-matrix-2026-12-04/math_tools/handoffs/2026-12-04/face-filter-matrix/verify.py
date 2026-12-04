"""Replay all stored signed contractions, independent parent denominators and exact controls."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
import tempfile
from zipfile import ZipFile
import gzip

import numpy as np
from scipy.stats import t
from analysis import HERE,study
from calibration import analyze
from controls import exact,radial

def close(a,b):
    if isinstance(a,dict):
        assert a.keys()==b.keys()
        for k in a:close(a[k],b[k])
    else:np.testing.assert_allclose(a,b,atol=8e-17,rtol=4e-12)

def independent(l,ref):
    # Explicitly visit each cut, each labelled plane and each pair of independent arms.
    d=np.array(ref["coefficient_rows_are_readers"])
    gamma=np.array(ref["old_tangent_coefficients"])
    total=np.zeros((2,2)); direct=np.zeros((2,2)); raw=np.zeros((2,2))
    old=np.zeros((4,4)); zero=np.zeros((2,2)); lag=np.zeros((l,2,2))
    form=np.array([[1.,0.,0.],[1/256,-11/64,1.]])
    with np.load(HERE/f"confirm-{l}.npz",allow_pickle=False) as z:
        slots=z["central"];rings=z["old"];arms=z["arms"];forks=z["forks"]
    for c,j,s in np.ndindex(slots.shape[:3]):
        k=(c+3*j+s)%l
        y=np.array([((slots[c,j,s,(k0+1)%l,:2]-slots[c,j,s,(k0+1)%l,2:])-rings[c,j,s,k0]*gamma)@d
                    for k0 in range(l)])
        f=np.empty((2,2,2))
        for h,n in np.ndindex(2,2):
            local=arms[c,j,s,h,n]
            diff=local[...,0]-local[...,2]
            f[h,n]=form@(diff.sum(axis=1)/np.sqrt(l))
        for h,n in np.ndindex(2,2):
            total+=np.outer(f[h,n],f[1-h,1-n])/4
            direct+=np.outer(f[h,n],y.mean(axis=0))/4
        raw+=y.T@y/l
        zero+=np.outer(y.mean(axis=0),y.mean(axis=0))
        for shift in range(l):lag[shift]+=y.T@np.roll(y,-shift,axis=0)/l
        v=forks[c,j,s].copy()
        for h in range(2):v[h,2:]=(v[h,2:]-rings[c,j,s,k]*gamma)@d
        old+=(np.outer(v[0],v[1])+np.outer(v[1],v[0]))/2
    ct=np.prod(slots.shape[:3]);rows=ref["fitted"]["rows"]
    for key,val in (("A",total),("contact",direct),("G",raw),("G0",zero),("fork",old)):
        np.testing.assert_allclose(val/ct,rows[key]["mean"],rtol=1e-11,atol=2e-16)
    np.testing.assert_allclose(lag/ct,ref["fitted"]["translation_lag_means"],rtol=1e-11,atol=2e-16)
    return int(ct)

def upstream():
    day=HERE.parent; root=HERE.parents[3]
    purity_zip=day/"denom48/historical-purity.zip"
    assert sha256(purity_zip.read_bytes()).hexdigest()=="c74dba9f3945f4af5bc633edbdaae1ae7b041989bb61e73dac21034d9a1b165f"
    with tempfile.TemporaryDirectory() as name, ZipFile(purity_zip) as z:
        assert z.namelist()==["upstream.py","purity-design.json","purity-ladders.zip"]
        z.extractall(name)
        output=subprocess.check_output([sys.executable,"-B","-c","import json,upstream;print(json.dumps(upstream.purity()))"],cwd=name)
        p4=json.loads(output)
    sys.path.insert(0,str(root/"scalar"))
    from mixed_wilson_measure import bar
    data=[]
    pins=json.loads((day/"six-strip-response/pins.json").read_text())["six_short_inputs"]
    for n in range(16):
        filename=root/"scalar/mixed_paired_expansion_data/sewn"/f"ladder{n:02d}.txt.gz"
        assert sha256(filename.read_bytes()).hexdigest()==pins[filename.name]
        with gzip.open(filename,"rt") as stream:data.append(np.loadtxt(stream,usecols=range(1,42)))
    data=np.array(data);assert data.shape==(16,1536,41)
    logz,_,inf=bar(data);jack=np.array([bar(np.delete(data,i,axis=0))[0] for i in range(16)])
    se=np.sqrt(15)*jack.std()
    for width in (128,256,512):
        group=inf.reshape(-1,width).mean(axis=1)
        se=max(se,group.std(ddof=1)/np.sqrt(len(group)))
    p6=np.exp(logz-t.isf(.015,15)*se)
    assert .675653956<p6<.675653957
    # Replicate the stage-49 local face contact, including both signs of the original weak source.
    sys.path.insert(0,str(day/"winding-channel"))
    import face
    face.check()
    return p4,float(p6)

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--lean",action="store_true");p.add_argument("--fixture",action="store_true")
    p.add_argument("--upstream",action="store_true");p.add_argument("--seeds",action="store_true")
    p.add_argument("--jobs",type=int,default=8)
    a=p.parse_args()
    cache=study()
    close(cache,json.loads((HERE/"report.json").read_text()))
    close(analyze(cache),json.loads((HERE/"calibration.json").read_text()))
    assert sha256((HERE/"design.json").read_bytes()).hexdigest()=="08c8dd54e0bdb33cb91cf28e710066bb660edc86b12fd47c7bf15717ec77c657"
    for side in (4,6):
        assert independent(side,cache[str(side)])==3072
    all_ids=set()
    for side in (4,6):
        for cohort in ("train","confirm"):
            with np.load(HERE/f"{cohort}-{side}.npz",allow_pickle=False) as z:ids=set(map(tuple,z["ids"].reshape(-1,2)))
            assert not (ids&all_ids)
            all_ids.update(ids)
    assert len(all_ids)==896
    print("6144 confirmatory cuts, 896 distinct training/confirmation parents, all signed costs reproduced.")
    print(exact(),radial(),"Haar quadratures.")
    if a.lean:subprocess.run(["lean","FaceFilter.lean"],cwd=HERE,check=True)
    if a.fixture:subprocess.run([sys.executable,"-B",str(HERE/"sample.py"),"--fixture"],check=True)
    if a.upstream:print("Replayed both short ordinary ladders",upstream())
    if a.seeds:
        for c in ("train","confirm"):
            subprocess.run([sys.executable,"-B",str(HERE/"sample.py"),"--cohort",c,"--jobs",str(a.jobs)],check=True)
if __name__=="__main__":main()
