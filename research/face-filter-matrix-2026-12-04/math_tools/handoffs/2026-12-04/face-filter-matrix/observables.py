"""Read the two signs of each local Wilson plaquette before filtering either time arm."""
from pathlib import Path
import json
import numpy as np

HERE=Path(__file__).resolve().parent
FILTER=np.array([[1.,0.,0.],[1/256,-11/64,1.]])
SCALE=np.array([1.,32.])

def outer(a,b):
    return a[..., :,None]*b[...,None,:]

def sym(a):
    return (a+a.swapaxes(-1,-2))/2

def collect(side,cohort):
    with np.load(HERE/f"{cohort}-{side}.npz",allow_pickle=False) as a:
        g=a["central"][...,:2]-a["central"][...,2:]
        x=np.roll(g,-1,axis=-2)
        o=a["old"]
        signed=a["arms"][...,:2]-a["arms"][...,2:]
        local=np.einsum("...tzv,it->...zvi",signed,FILTER)
        f=local[...,0,:].sum(axis=-2)/np.sqrt(side)
        forks=a["forks"]
        ids=a["ids"]
    n,m,c=o.shape[:3]
    ci,fr,cut=np.indices((n,m,c))
    k=(ci+3*fr+cut)%side
    assert len(np.unique(ids.reshape(-1,2),axis=0))==n*m
    # Average over all translated layouts in the projection identity, including both cross times.
    np.testing.assert_allclose(local[...,0,:].mean(axis=-2),f/np.sqrt(side),atol=1e-14)
    return x,o,f,local,forks,(ci,fr,cut,k)

def fit(side):
    x,o,f,_,_,_=collect(side,"train")
    gamma=np.rint(np.mean(o[...,None]*x,axis=(0,1,2,3))/np.mean(o**2)*65536)/65536
    y=(x-o[...,None]*gamma).mean(axis=-2)
    mean_f=f.mean(axis=(-3,-2))*SCALE/np.sqrt(side)
    cov=outer(y,y).mean(axis=(0,1,2))
    cross=outer(y,mean_f).mean(axis=(0,1,2))
    d=np.linalg.solve(cov+1e-6*np.trace(cov)*np.eye(2),cross)
    return {"gamma":gamma.tolist(),"scaled_D":(np.rint(d*65536)/65536).tolist()}

def freeze():
    weights={str(l):fit(l) for l in (4,6)}
    with (HERE/"weights.json").open("x") as out:
        json.dump(weights,out,indent=2,sort_keys=True)
        out.write("\n")
    return weights

if __name__=="__main__":
    print(json.dumps(freeze(),indent=2))
