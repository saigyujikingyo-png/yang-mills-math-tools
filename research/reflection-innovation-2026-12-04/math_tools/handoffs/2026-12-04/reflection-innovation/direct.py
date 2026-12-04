"""Separate predeclared validation of the two spatial positions of the analytic proof."""
from pathlib import Path
from itertools import product
from fractions import Fraction
import json
import sys

import numpy as np
from scipy.stats import t

HERE=Path(__file__).resolve().parent
with np.load(HERE/"direct-frames.npz",allow_pickle=False) as archive:
    data,anchors=archive["data"],archive["anchors"]
assert data.shape==(2,24,24,13) and np.isfinite(data).all()
with np.load(HERE.parent/"prefix34-measure/frames.npz",allow_pickle=False) as orig:
    err=float(np.max(np.abs(anchors[:,[0,11,12]]-orig["fresh"][:,0,0,:3])))
assert err<1e-13
q=float(t.isf(.05/44,23))
out=dict(critical=q,anchor_error=err,boxes={})
for side,box in zip((4,6),data):
    rows=box.mean(axis=1)
    mean=rows.mean(axis=0)
    se=rows.std(axis=0,ddof=1)/np.sqrt(24)
    lo,hi=mean-q*se-1e-9,mean+q*se+1e-9
    def products(i,j):
        return [x*y for x,y in product((lo[i],hi[i]),(lo[j],hi[j]))]
    det=[min(products(2,10))-max(products(4,9)),max(products(2,10))-min(products(4,9))]
    one=[max(0.,lo[i],-hi[i])**2/(hi[0]*hi[j]) for i,j in ((2,6),(3,8))]
    denom=(hi[6]+hi[8])*2*hi[0]*sum(max(lo[i]**2,hi[i]**2) for i in (2,3,4,5))
    assert denom>0 and hi[8]>0
    all_rows=max(0.,det[0],-det[1])**2/denom
    # Additional deterministic consequence of the same eleven paid intervals.
    # For a positive 2 by 2 matrix the smaller eigenvalue is at least det/trace.
    def iv(i):
        return (Fraction.from_float(float(lo[i])),Fraction.from_float(float(hi[i])))
    def neg(pair):
        return -pair[1],-pair[0]
    def mul(a,b):
        vals=[x*y for x,y in product(a,b)]
        return min(vals),max(vals)
    Wadj=[[iv(0),neg(iv(1))],[neg(iv(1)),iv(0)]]
    Dadj=[[iv(8),neg(iv(7))],[neg(iv(7)),iv(6)]]
    C=[[iv(2),iv(3)],[iv(4),iv(5)]]
    upper=sum(mul(mul(Dadj[i][j],C[k][j]),mul(Wadj[k][l],C[l][i]))[1]
              for i,j,k,l in product(range(2),repeat=4))
    exact_lower=mul(iv(2),iv(10))[0]-mul(iv(4),iv(9))[1]
    assert upper>0
    adj=float(max(0,exact_lower)**2/upper)
    out["boxes"][str(side)]=dict(means=mean.tolist(),se=se.tolist(),lo=lo[:11].tolist(),hi=hi[:11].tolist(),
        even=rows[::2].mean(axis=0).tolist(),odd=rows[1::2].mean(axis=0).tolist(),
        determinant=det,individual=one,all_rows=all_rows,adjugate=adj,
        check_difference=float(mean[3]-mean[6]/2),
        check_difference_se=float((rows[:,3]-rows[:,6]/2).std(ddof=1)/np.sqrt(24)))
    print(side,det,one,all_rows,adj)
path=HERE/"direct-report.json"
if sys.argv[1:]==["--write"]:
    path.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
else:
    assert not sys.argv[1:]
    saved=json.loads(path.read_text())
    for side,row in out["boxes"].items():
        for key,val in row.items():
            np.testing.assert_allclose(val,saved["boxes"][side][key],rtol=1e-10,atol=1e-13)
    assert abs(saved["critical"]-q)<1e-12

