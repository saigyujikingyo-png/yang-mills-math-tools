"""Whole-chain simultaneous lower tests for the three frozen matrices."""
import numpy as np, json
from scipy.stats import t as student
from pathlib import Path
here=Path(__file__).resolve().parent
S=np.array([[1.,-1/20],[0,1]])
def table(a):
    c,b,h=a.T
    D=np.array([[c[2],c[3]],[c[3],c[4]]])
    A=np.array([[c[1],c[2]],[c[2],c[3]]])
    L=np.array([[c[1],c[2]],[b[1],b[2]]])
    G=np.array([[c[0],c[1]],[c[1],c[0]]])
    X=np.array([[7263,355],[2230,403]])/10**6
    Y=np.array([[31227,1645],[664,1645]])/10**6
    B=np.array([[c[1],c[2]],[c[3],c[2]]])
    U=np.array([[c[0],c[4]],[c[4],c[0]]])
    V=np.array([[c[4],h[4]],[h[4],c[4]]])
    def residual(L,G,H,X,tau,eta):
        L=L.T@X
        return L+L.T-X.T@(G+(1/tau-1)*H)@X-(tau+(1-tau)*eta)*D
    return np.stack([residual(L,G,D,X,1/2000,1/2048),
                     residual(B,U,V,Y,1/500,1/32),
                     .875*A-D])
def case(x):
    z=x.mean(1)
    y=np.stack([S.T@table(a)@S for a in z])
    c=y.mean(0)
    err=y.std(0,ddof=1)/len(y)**.5
    critical=student.ppf(1-.05/12,len(y)-1)
    assert np.max(abs(critical-student.isf(.05/12,len(y)-1)))<1e-9
    low=c-critical*err
    high=c+critical*err
    out=[]
    for i in range(3):
        l,r=low[i,0,0],low[i,1,1]
        u=max(abs(low[i,0,1]),abs(high[i,0,1]))
        mat=np.array([[l,-u],[-u,r]])
        bound=float(np.linalg.eigvalsh(mat)[0])
        out.append(dict(transformed=c[i],se=err[i],lower_diags_upper_abs=[l,r,u],
                        lower_det=l*r-u*u,lower_eigenvalue=bound,
                        passed=bool(bound>0),cold=y[::2,i].mean(0),hot=y[1::2,i].mean(0)))
    return dict(critical=critical,mean=z.mean(0),se=z.std(0,ddof=1)/len(y)**.5,
                near=out[0],two=out[1],clock=out[2])
def data():
    raw=np.load(here/'confirm.npz',allow_pickle=False)['x']
    assert raw.shape==(128,64,2,5,3) and np.isfinite(raw).all()
    assert np.array_equal(raw[:,:,0,0],raw[:,:,1,0])
    return dict(arms=case(raw[:,:,1]),raw_diagnostic=case(raw[:,:,0]),
                pilot_mean=np.load(here/'train.npz')['x'][:,:,1].mean((0,1)))
def reduced(x):
    if isinstance(x,dict):return {k:reduced(v) for k,v in x.items()}
    if isinstance(x,np.ndarray):return reduced(x.tolist())
    if isinstance(x,list):return [reduced(i) for i in x]
    if isinstance(x,float):return float('%.10g'%x)
    return x
if __name__=='__main__':print(json.dumps(reduced(data()),indent=2))
