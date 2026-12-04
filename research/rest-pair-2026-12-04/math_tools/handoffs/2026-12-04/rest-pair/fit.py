"""Calibrate a rank-one control using only the historical and first hybrid cohorts."""
from pathlib import Path
import json
import numpy as np
from scipy.linalg import solve_triangular
from scipy.optimize import lsq_linear, minimize, nnls

HERE=Path(__file__).resolve().parent
def design(par):
    x1,x2,z,k=par
    x=np.array([.002,x1,x2,.17,.28,.39,.50])
    r=k/(z-x)
    v=x[None,:]**np.arange(7)[:,None]
    block=np.zeros((7,3,14))
    block[:,0,:7]=v;block[:,1,:7]=v*r;block[:,2,:7]=v*r**2
    block[:,2,7:]=v
    return block.reshape(21,14)

def fit(side, include_validation=False):
    from analysis import HIST
    i=(side-4)//2
    hist=np.array([r["conditional"] for r in json.loads(HIST.read_text())["runs"][i]["rows"]])
    hist[:,:,2]-=hist[:,:,3];hist=hist[:,:,:3]
    early=np.load(HERE/"joint.npz",allow_pickle=False)["frames"][i,:,:,45:66].mean(1).reshape(24,7,3)
    lower=np.array([.00004,.01,.005,.000007,.000004,.000002,.000002,
                    .04,.0003,.00025,.000075,.00005,.00004,.00003])
    clouds=[s.reshape(len(s),21) for s in (hist,early)]
    if include_validation:
        late=np.load(HERE/"final.npz",allow_pickle=False)["frames"][i,:,:,45:66].mean(1)
        clouds.append(late)
    chol=[np.linalg.cholesky(np.cov(a.T)/len(a)) for a in clouds]
    wh=[solve_triangular(c,np.eye(21),lower=True) for c in chol]
    if include_validation:
        # Scale the three Hotelling distances by their own working 95% radii.
        from scipy.stats import f
        wh=[w/np.sqrt(21*(len(s)-1)/(len(s)-21)*f.ppf(.95,21,len(s)-21)) for w,s in zip(wh,clouds)]
    y=np.concatenate([w@a.mean(0) for w,a in zip(wh,clouds)])
    w=np.vstack(wh)
    def objective(v,out=False):
        a=w@design(v)
        scales=np.linalg.norm(a,axis=0)
        rhs=y-a@lower
        try:
            b,_=nnls(a/scales,rhs,maxiter=700)
        except RuntimeError:
            b=lsq_linear(a/scales,rhs,bounds=(0,np.inf),tol=1e-12).x
        coeff=b/scales+lower
        loss=np.linalg.norm(a@coeff-y)**2
        return (v,coeff,loss) if out else loss
    bounds=[(.006,.026),(.056,.113),(.115,.155),(.085,.145)]
    best=None
    for x in [(.017,.085,.14,.108),(.021,.080,.13,.100),(.016,.095,.15,.130)]:
        sol=minimize(objective,x,method="Nelder-Mead",bounds=bounds,
                     options={"maxiter":900,"xatol":5e-12,"fatol":1e-9})
        v=np.round(sol.x,8);p=objective(v,True)
        if best is None or p[-1]<best[-1]:best=p
    v,c,loss=best
    text=lambda a:[f"{w:.10f}" for w in a]
    return dict(shape=text(v),mu=text(c[:7]),slack=text(c[7:]),objective=float(loss))
if __name__=="__main__":
    import sys
    print(json.dumps({s:fit(s,"--retrospective" in sys.argv) for s in (4,6)},indent=2))
