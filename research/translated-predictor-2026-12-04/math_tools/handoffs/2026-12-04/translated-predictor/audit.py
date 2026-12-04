"""Reconstruct every frozen primitive by enumerating the twelve distinct branch pairs."""
import numpy as np
from analysis import HERE,CANCEL,grams,matrices


def independently(a,c):
    n=len(a);a=a.reshape(n,-1,98)
    raw=a[...,:6]
    ua,ub,gj=np.split(raw,3,axis=-1)
    parts=[]
    for k in range(4):
        off=18+20*k
        arm=a[...,off:off+16].reshape(n,-1,4,2,2).copy()
        arm[...,1]=16*(arm[...,1]-c*arm[...,0])
        mean=arm.mean(axis=-2)
        x0,x1,j,y=[mean[:,:,i] for i in range(4)]
        yp,ym=arm[:,:,3,0],arm[:,:,3,1]
        ca=a[...,off+16:off+18]-ua/16
        cb=a[...,off+18:off+20]-ub/16
        parts.append(dict(x=(x0-x1)/2,ea=x0-ua/256,eb=x1-ub/256,
                          z=ua-ub+(ca-cb)/2,h=(ca+cb)/2,yp=yp,ym=ym,j=j,y=y))
    def bilinear(x,y):
        return np.einsum("nfi,nfj->nij",x,y)/x.shape[1]
    def forks(key,other=None):
        return sum(bilinear(x[key],y[other or key]) for i,x in enumerate(parts)
                   for k,y in enumerate(parts) if i!=k)/12
    def exact_left(word):
        return sum(bilinear(word,p["y"]) for p in parts)/4
    d=forks("yp","ym")
    return dict(direct=(forks("x")-forks("ea")-forks("eb"))/2,
                W=forks("z"),H=forks("h"),D=(d+d.swapaxes(-2,-1))/2,Jcost=forks("j"),
                R=exact_left((1-1/16)*(ua+ub)/2),G=bilinear(gj,gj),T=exact_left(gj))


def run():
    with np.load(HERE/"arms.npz",allow_pickle=False) as arc:frames=arc["arms"]
    largest=0.;count=0
    for i,c in enumerate(CANCEL):
        direct=independently(frames[i],c)
        reference=matrices(grams(frames[i],c)[0])
        for key,v in direct.items():
            diff=np.max(np.abs(v-reference[key]));largest=max(largest,float(diff))
            count+=v.size
            np.testing.assert_allclose(v,reference[key],atol=5e-13,rtol=1e-12)
    return dict(chain_matrix_entries=count,max_error=largest,distinct_ordered_pairs=12)


if __name__=="__main__":
    import json
    print(json.dumps(run()))
