"""Evaluate the frozen two-box Wilson displacement rows using the whole-chain means."""
import json
from pathlib import Path
from fractions import Fraction
import sys
import numpy as np
from scipy.stats import t

HERE=Path(__file__).resolve().parent
critical=t.isf(.05/72,31)
def largest_verified_step(lo,hi):
    # Exact tests on the stored outward-padded double intervals. The grid covers [0,2].
    def exact(x):
        return Fraction.from_float(float(x))
    dmin=list(map(exact,lo[:3]))
    dmax=list(map(exact,hi[:3]))
    qmin=list(map(exact,lo[3:]))
    qmax=list(map(exact,hi[3:]))
    best=None
    for j in range(2001):
        k=Fraction(j,1000)
        a=qmin[0]-k*dmax[0]
        b=qmin[2]-k*dmax[2]
        c=max(abs(qmin[1]-k*dmax[1]),abs(qmax[1]-k*dmin[1]))
        if min(a,b)>0 and a*b>c*c:
            best=j
    return best

def main():
    with np.load(HERE/"frames.npz",allow_pickle=False) as f:
        streams=f["streams"]
        anchors=f["anchors"]
    assert streams.shape==(2,32,24,12)
    with np.load(HERE.parent/"prefix34-measure/frames.npz",allow_pickle=False) as ref:
        err=float(np.max(np.abs(ref["fresh"][:,0,0,:3]-anchors[:,9:])))
    assert err<1e-13 and np.isfinite(streams).all()
    out=dict(critical=float(critical),anchor_error=err,boxes={})
    for side,frames in zip((4,6),streams):
        raw=frames.mean(axis=1)
        d,c,b=raw[:,:3],raw[:,3:6],raw[:,6:9]
        rows=np.column_stack((d,c,b,d-c,d-b,6*c-2*b-4*d))
        mean=rows.mean(axis=0)
        se=rows.std(axis=0,ddof=1)/np.sqrt(rows.shape[0])
        lo=mean-critical*se-1e-9
        hi=mean+critical*se+1e-9
        limits=[]
        for j in (9,12):
            limits.append(largest_verified_step(np.r_[lo[:3],lo[j:j+3]],np.r_[hi[:3],hi[j:j+3]]))
        out["boxes"][str(side)]=dict(avg=mean.tolist(),se=se.tolist(),lo=lo.tolist(),hi=hi.tolist(),
                grid_milli=limits,cold=rows[::2].mean(axis=0).tolist(),hot=rows[1::2].mean(axis=0).tolist())
        print(side,limits,"L diagonal bands",list(zip(lo[15::2],hi[15::2])))
    path=HERE/"report.json"
    if sys.argv[1:]==["--record"]:
        path.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    else:
        assert not sys.argv[1:]
        saved=json.loads(path.read_text())
        for side,row in out["boxes"].items():
            for key,values in row.items():
                if key=="grid_milli": assert values==saved["boxes"][side][key]
                else: np.testing.assert_allclose(values,saved["boxes"][side][key],rtol=1e-11,atol=1e-14)
        assert abs(critical-saved["critical"])<1e-12
if __name__=="__main__": main()
