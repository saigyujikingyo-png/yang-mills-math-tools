"""All nine linear functionals, with whole-chain covariances preserved."""
from pathlib import Path
import numpy as np,math,json
from scipy.stats import t
p=Path(__file__).resolve().parent
names=['one_11','one_12','one_13','one_22','one_23','one_33','trace_near','trace_both','angular_cost']
X=np.array([1/32,1/625,1/120])
W=np.diag([0.,2.,1.])
def table(v,direct=False):
    D=np.zeros((3,3))
    D[np.triu_indices(3)]=v[:6];D=D+D.T-np.diag(D.diagonal())
    c0=v[12];c4=D[1,1]
    m,h=(v[15],v[16]) if direct else (c4,v[13])
    def B(eta,two=False):
        a=v[6:9]+(v[9:12] if two else 0)
        g=2*(c0+c4) if two else c0
        r=2*(m+h) if two else m
        return np.outer(a,X)+np.outer(X,a)-(g+127*r)*np.outer(X,X)-(1+127*eta)/128*D
    rows=B(1/32)[np.triu_indices(3)]
    return np.r_[rows,np.trace(W@B(1/6)),np.trace(W@B(1/3,True)),.9*D[2,2]-v[14]]
def summary(a,direct=False):
    assert a.shape==(64,64,17)
    M=np.stack([table(v,direct) for v in np.eye(17)])
    y=a.mean(axis=1);z=y@M
    assert np.max(abs(z-np.stack([table(v,direct) for v in y])))<1e-15
    se=z.std(0,ddof=1)/8
    assert np.max(abs(np.diag(M.T@np.cov(y.T)@M)/64-se**2))<1.e-24
    critical=t.isf(.05/9,63)
    lower=z.mean(0)-critical*se
    split=(z[1::2].mean(0)-z[::2].mean(0))/np.sqrt((z[1::2].var(0,ddof=1)+z[::2].var(0,ddof=1))/32)
    rows=[dict(name=names[i],mean=z[:,i].mean(),se=se[i],lower=lower[i],
              cold=z[::2,i].mean(),hot=z[1::2,i].mean(),diff_se=split[i]) for i in range(9)]
    d=2*y[:,3]+y[:,5]
    return dict(critical=critical,rows=rows,means=y.mean(0).tolist(),total_mean=d.mean(),total_se=d.std(ddof=1)/8)
def pretty(x):
    if isinstance(x,dict):return {k:pretty(v) for k,v in x.items()}
    if isinstance(x,list):return [pretty(y) for y in x]
    if isinstance(x,float):return float('%.11g'%x)
    return x
def run():
    a=np.load(p/'rows.npz',allow_pickle=False)['rows']
    assert a.shape==(64,64,2,17) and np.isfinite(a).all()
    assert np.array_equal(a[:,:,0,[12,15,16]],a[:,:,1,[12,15,16]])
    return pretty(dict(primary=summary(a[:,:,1]),raw=summary(a[:,:,0]),direct=summary(a[:,:,1],True),
              nominal_risk=.05,frames=4096,physical_bound=False))
if __name__=='__main__':print(json.dumps(run(),indent=2,sort_keys=True))
