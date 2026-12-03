"""Retrospective only. No claim of coverage or calibration."""
from pathlib import Path
import json
import numpy as np
from math import sqrt

here=Path(__file__).resolve().parent
def summarize(counts):
    # Use independent centre flips for the three axes as a symmetry of *both*
    # endpoints together. No symmetry is assumed for an isolated endpoint flip.
    delta,diag=counts[:8],counts[8:]
    b8=sqrt(8*delta[0])
    b64=np.sum(np.sqrt(8*diag))
    C=np.sqrt(delta[np.arange(8)[:,None]^np.arange(8)]/8)
    y=np.linalg.svd(C,compute_uv=False)
    return np.array([delta[0],b8,b64,1/b8**2,1/b64**2,
                     1-b8/b64,np.sum(y**4),1-delta[0]])
def compute():
    old=np.loadtxt(here.parent/'circle-pins/frames.csv',delimiter=',').reshape(5,16,96,9)
    lines=(here/'labels.csv').read_text().splitlines()
    assert len(lines)==3072
    out={}
    for n in (4,8):
        start=(n//4-1)*1536
        arr=np.array([[float(x) for x in z.split(',')] for z in lines[start:start+1536]])
        labels=arr[:,:n].astype(int)
        assert np.all(arr[:,:n]==labels) and np.all((0<=labels)&(labels<64))
        G=arr[:,n:].reshape((16,96,n//2,3)).mean(axis=-1)
        gap=max(np.max(np.abs((G**a).mean(axis=-1)-old[n-4,:,:,3+a])) for a in (1,2))
        assert gap<1e-13
        labels=labels.reshape(16,96,n)
        rows=[]
        for chain in labels:
            x=chain[:,:n//2].ravel()
            y=chain[:,n//2:].ravel()
            diff=np.bincount((x^y)&7,minlength=8)
            both=np.bincount(x[x==y]>>3,minlength=8)
            assert both.sum()<=diff[0] and diff.sum()==len(x)
            rows.append(np.r_[diff,both])
        rows=np.asarray(rows)
        denom=96*n//2
        r=rows/denom
        full=r.mean(axis=0)
        values=summarize(full)
        replicates=np.vstack([summarize(np.delete(r,j,axis=0).mean(axis=0)) for j in range(16)])
        jack=(15/16*np.sum((replicates-replicates.mean(axis=0))**2,axis=0))**.5
        cols=['p_same8','B8','B64','purity_u_half_via_8','purity_u_half_via_64',
              'eta8_lower','purity_u_full_table8_upper','long_binary_miss']
        nums={k: [float(round(v,10)) for v in (values[i],jack[i],replicates[:,i].min(),
                replicates[:,i].max(),summarize(r[::2].mean(axis=0))[i],summarize(r[1::2].mean(axis=0))[i])]
                for i,k in enumerate(cols)}
        out[str(n)]=dict(total=denom*16,xor_hist=rows.sum(axis=0)[:8].tolist(),
                         diagonal64_by_magnitude=rows.sum(axis=0)[8:].tolist(),
                         values=nums)
    return dict(columns=['plug_in','jackknife_se','leave_one_min','leave_one_max','cold','hot'],
                retrospective=out)
if __name__=='__main__':print(json.dumps(compute(),indent=2))
