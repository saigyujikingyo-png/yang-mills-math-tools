"""Frozen two-box signed moments. Statistical replicates are entire chains."""
from pathlib import Path
from itertools import product
import json
import sys
import numpy as np
from scipy.stats import t

HERE=Path(__file__).resolve().parent
names="W G12 G22 C1 C2 R1 R2 D11 D12 D22 Wodd twice_C1 old_C old_D twice_C2 mean_g".split()
with np.load(HERE/"odd-frames.npz",allow_pickle=False) as archive:
    data,anchors=archive["data"],archive["anchors"]
assert data.shape==(2,12,12,16) and np.isfinite(data).all()
with np.load(HERE.parent/"prefix34-measure/frames.npz",allow_pickle=False) as archive:
    err=float(np.max(np.abs(archive["fresh"][:,0,0,:3]-anchors[:,[0,12,13]])))
assert err<1e-13
q=float(t.isf(.05/40,11))
out=dict(critical=q,columns=names,anchor_error=err,boxes={})
for side,box in zip((4,6),data):
    rows=box.mean(axis=1)
    avg=rows.mean(axis=0)
    se=rows.std(axis=0,ddof=1)/np.sqrt(12)
    lo,hi=avg-q*se-1e-9,avg+q*se+1e-9
    def products(i,j):
        return [p*r for p,r in product((lo[i],hi[i]),(lo[j],hi[j]))]
    det=[min(products(3,6))-max(products(4,5)),max(products(3,6))-min(products(4,5))]
    norm=sum(max(lo[j]**2,hi[j]**2) for j in (3,4,5,6))
    detabs=max(0.,det[0],-det[1])
    floor=detabs**2/(norm*(hi[0]+hi[2])*(hi[7]+hi[9]))
    fixed=[max(0.,lo[i],-hi[i])**2/(hi[0]*hi[j]) for i,j in ((3,7),(4,9))]
    out["boxes"][str(side)]=dict(mean=avg.tolist(),se=se.tolist(),lo=lo[:10].tolist(),hi=hi[:10].tolist(),
        even_chains=rows[::2].mean(axis=0).tolist(),odd_chains=rows[1::2].mean(axis=0).tolist(),
        one_sided_relative=fixed,det_interval=det,all_relative=floor,
        parity_diff=float(avg[11]-2*avg[3]),parity_diff_se=float(np.std(rows[:,11]-2*rows[:,3],ddof=1)/np.sqrt(12)))
    print(side,fixed,det,floor)
dest=HERE/"report.json"
if sys.argv[1:]==["--write"]:
    dest.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
else:
    assert len(sys.argv)==1
    saved=json.loads(dest.read_text())
    for side,b in out["boxes"].items():
        for key,x in b.items():
            np.testing.assert_allclose(x,saved["boxes"][side][key],rtol=1e-10,atol=1e-13)
    assert abs(saved["critical"]-q)<1e-12 and err<1e-13

