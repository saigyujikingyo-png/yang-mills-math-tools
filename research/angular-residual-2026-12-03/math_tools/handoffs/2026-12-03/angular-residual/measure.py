"""Apply every declared linear form before computing chain errors."""
from pathlib import Path
import numpy as np,json
from scipy.stats import t
p=Path(__file__).resolve().parent
names=['D','orientation','net','covered','residual','response','slope','addition',
       'C','A','B','cross','five','geometry','residual2','orthogonal_response']
def read(a):
    c,b,e,h=a.T
    v=c-b
    D=c[2]-4*c[3]+4*c[4]
    C=4*v[3]
    A=v[2]-4*(b[3]-e[3])+4*(c[4]-h[4])
    cross=b[2]-4*e[3]+4*h[4]
    five=5*c[3]-4*c[4]
    L=v[1]-2*(b[2]-e[2]);M=v[2]-2*(b[3]-e[3])
    x=.027;y=.0002;s=.029
    B=2*x*L-x*x*v[0]
    u=x-s*y
    B2=2*(u*L+y*M)-(u*u+y*y)*v[0]-2*u*y*v[1]
    assert np.max(abs(A-C-D+cross))<2e-14
    return np.stack([D,C-D/10,B-C-9*D/32,2*B-A,A-B,L,s*v[0]-v[1],
                     2*y*(M-s*L)-y*y*v[0]-D/65536,C,A,B,cross,five,
                     cross-five,A-B2,M-s*L],axis=-1)
def stats(rows):
    a=rows.reshape(-1,5,4)
    z=read(a).reshape(64,48,-1).mean(1)
    m=z.mean(0);se=z.std(0,ddof=1)/8
    mat=read(np.eye(20).reshape(20,5,4))
    raw=rows.mean(1).reshape(64,20)
    assert np.max(abs(z-raw@mat))<1.e-14
    assert np.max(abs(mat.T@np.cov(raw.T)@mat/64-np.cov(z.T)/64))<1.e-21
    crit=t.isf(.05/16,63)
    dif=(z[1::2].mean(0)-z[::2].mean(0))/np.sqrt(
        (z[1::2].var(0,ddof=1)+z[::2].var(0,ddof=1))/32)
    result={}
    for i,name in enumerate(names):
        t0=dict(mean=m[i],se=se[i],cold=z[::2,i].mean(),hot=z[1::2,i].mean(),diff=dif[i])
        if i<8:t0.update(lower=m[i]-crit*se[i])
        result[name]=t0
    return dict(rows=result,means=raw.mean(0).tolist(),critical=crit)
def pretty(x):
    if isinstance(x,dict):return {k:pretty(v) for k,v in x.items()}
    if isinstance(x,list):return [pretty(y) for y in x]
    if isinstance(x,float):return float('%.10g'%x)
    return x
def report():
    out={}
    for n in (8,12):
        a=np.load(p/('fresh%d.npz'%n),allow_pickle=False)['raw']
        assert a.shape==(64,48,2,5,4) and np.array_equal(a[:,:,0,0],a[:,:,1,0])
        out[str(n)]=dict(arms=stats(a[:,:,1]),raw=stats(a[:,:,0]))
    return pretty(dict(boxes=out,risk=.05,total_frames=6144,physical_bound=False))
if __name__=='__main__':print(json.dumps(report(),indent=2,sort_keys=True))
