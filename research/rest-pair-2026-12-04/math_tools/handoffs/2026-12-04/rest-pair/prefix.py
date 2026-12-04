"""One-step and two-step sources on the same two antipodal temporal sections."""
import json
from math import sqrt
import numpy as np
from scipy.stats import t as student
from analysis import HERE

def band(x):
    lo=x.mean()-4*x.std(ddof=1)/sqrt(len(x))-1e-9
    hi=x.mean()+4*x.std(ddof=1)/sqrt(len(x))+1e-9
    return [float(lo),float(hi)]
def sr(a):
    return [0 if a[0]*a[1]<=0 else min(t*t for t in a),max(t*t for t in a)]
def report():
    pilot=np.load(HERE/"joint.npz",allow_pickle=False)["frames"][:,:,:,45:66].mean((1,2)).reshape(2,7,3)
    fresh=np.load(HERE/"final.npz",allow_pickle=False)["frames"]
    pre=np.load(HERE/"prefix.npz",allow_pickle=False)["frames"]
    np.testing.assert_allclose(fresh[:,:,:,:3],pre[:,:,:,6:9],atol=1e-13,rtol=1e-13)
    data=fresh[:,:,:,45:66].mean(2).reshape(2,48,7,3)
    costs=pre[:,:,:,:6].mean(2)
    out=[]
    for side,z,obs,center in zip((4,6),data,costs,pilot):
        c=round(center[2,0]/center[1,0],6)
        C=z[:,1:3,:2].transpose(0,2,1)
        D=np.stack([z[:,2,0],z[:,3,0],z[:,4,0]],axis=1)
        g=np.array([-17/16,1.])
        coeff=np.array([-c,1.])
        geom=np.array([g[0]**2,2*g[0],1])
        den=D@np.array([c*c,-2*c,1])
        inner=np.einsum("i,kij,j->k",g,C,coeff)
        w,h=obs[:,:3]@geom,obs[:,3:]@geom
        cb,db,wb,hb=map(band,(inner,den,w,h))
        hu=min(wb[1],hb[1]);hl=max(0,min(wb[0],hb[0]))
        interval=[sr(cb)[0]-max(0,db[1])*max(0,hu),sr(cb)[1]-max(0,db[0])*hl]
        words=["W11","W12","W22","H11","H12","H22"]
        # Deterministic consequences of simultaneous entries already in the frozen table.
        coordinate=[]
        for i in (0,1):
            norm=band(obs[:,2*i]);mirror=band(obs[:,3+2*i])
            for j in (0,1):
                cc=band(C[:,i,j]);dd=band(D[:,2*j])
                lo=sqrt(sr(cc)[0]/(dd[1]*norm[1]))
                upper=sqrt(max(0,min(1,mirror[1]/norm[0])))
                gain=max(0,lo*sqrt(1-upper**2)-upper*sqrt(1-lo**2))**2
                coordinate.append(dict(word=i,source=j+1,relative_lower=gain))
        out.append(dict(side=side,old_blind_coefficient=c,old_mirror_response=band(C[:,0,:]@coeff),
            C_full=[[band(C[:,i,j]) for j in range(2)] for i in range(2)],
            D_full=[band(D[:,i]) for i in range(3)],
            cost_full={key:band(x) for key,x in zip(words,obs.T)},linear_means=dict(
                C=float(inner.mean()),D=float(den.mean()),W=float(w.mean()),H=float(h.mean())),
            C=cb,D=db,W=wb,H=hb,homogeneous_gate=interval,coordinate_gate=coordinate,
            sufficient_D_upper=sr(cb)[0]/hu,
            combined_nominal_risk=2*18*2*student.sf(4,47),max_raw_frame_error=float(np.max(abs(
                pre[(side-4)//2,:,:,6:]-fresh[(side-4)//2,:,:,:3])))))
    return out
if __name__=="__main__":print(json.dumps(report(),indent=2,allow_nan=False))
