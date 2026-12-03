"""Time-circle diagnostics only. All threshold rows retain their signed same-frame denominator."""
from pathlib import Path
import json
import numpy as np
from scipy.stats import t
from hashlib import sha256
HERE=Path(__file__).resolve().parent
def summary(x):
    assert x.ndim==1 and len(x) in (20,32)
    m=x.mean();s=x.std(ddof=1)/np.sqrt(len(x));w=t.isf(.025,len(x)-1)*s
    return dict(mean=m,se=s,lo=m-w,hi=m+w,cold=x[::2].mean(),hot=x[1::2].mean())
def tri(a):
    g=np.empty(a.shape[:-1]+(6,6));i,j=np.triu_indices(6)
    g[...,i,j]=a;g[...,j,i]=a
    return g
def lin(g,j,c):
    return 2*j@c-np.einsum('a,nab,b->n',c,g,c)
def fit(g,j,size):
    c=np.zeros(6)
    c[:size]=np.linalg.solve(g[:12,:size,:size].mean(0),j[:12,:size].mean(0))
    return c
def quad(w,k,u):
    return w[:,k+16]+2*u*(w[:,k+12]-w[:,k+8])+u*u*(w[:,k]+w[:,k+8]-2*w[:,k+4])
def bern(fun,u):
    a,b,c=(fun(x)[12:] for x in [0.,u/2,u])
    return [summary(z) for z in (a,2*b-(a+c)/2,c)]
def block(raw,old,l,b,u):
    s=0 if b==1 else 57
    a=raw.mean(1);w=a[:,114:]
    g=tri(a[:,s:s+21]);J=a[:,s+21:s+51].reshape(32,5,6)
    assert np.linalg.eigvalsh(g).min()>0
    # Check cyclic mixed moments of M and R against the independent archive.
    def cross(k):
        j=[27,23,12,14,16][k]
        return old[:,:,59+j:59+j+2]
    errs=[]
    for t0,k in enumerate((0,1,2)):
        if k+b<=4:errs.append(float(np.max(abs(raw[:,:,s+21+6*t0:s+23+6*t0]-(cross(k)-cross(k+b))))))
    if b==1:
        errs.append(float(np.max(abs((raw[:,:,s:s+2]-(old[:,:,59:61]-old[:,:,62:64]))))))
    assert max(errs)<1e-13
    out=dict(lag=b,check=max(errs),gram=g.mean(0).tolist(),rows={})
    for name,j,k in [('v',J[:,0],0),('Pv',J[:,1],1),('P2v',J[:,2],2)]:
        modes={}
        for size in (1,3,6):
            c=fit(g,j,size)
            x=lin(g,j,c)
            modes[str(size)]=dict(c=c.tolist(),loss=summary(x[12:]),
                   direct=summary(w[12:,2*k+b]),upper=summary((w[:,2*k]-x)[12:]),
                   excess=summary((w[:,2*k]-x-w[:,2*k+b])[12:]),
                   minus_70pct_W0=summary((x-.7*w[:,0])[12:]),
                   minus_500ppm_W0=summary((x-.0005*w[:,0])[12:]))
        out['rows'][name]=modes
    def signal(x):return J[:,4]+x*(J[:,3]-J[:,1])
    by_size={}
    for size in (1,3,6):
        c=fit(g,signal(u/2),size)
        gain=lambda t:lin(g,signal(t),c)
        by_size[str(size)]=dict(c=c.tolist(),loss=bern(gain,u),
            upper=bern(lambda t:quad(w,2,t)-gain(t),u),
            direct=bern(lambda t:quad(w,2+b,t),u),
            net_quarter=bern(lambda t:gain(t)-quad(w,0,t)/4,u))
    out['rows']['Pz2']=by_size
    # Two simple fixed rational rulers. Do not choose the sign from a frame or a chain.
    out['fixed']={}
    for tag,r,k,target in [('v',.5,0,.8),('Pv',1./64,1,.0005)]:
        y=2*r*J[:,k,0]-r*r*g[:,0,0]
        out['fixed'][tag]=dict(r=r,loss=summary(y),upper=summary(w[:,2*k]-y),
             target=target,paid=summary(y-target*w[:,0]),W0=summary(w[:,0]))
    return out
def main():
    raw=HERE/'blocks.npz'
    assert sha256(raw.read_bytes()).hexdigest()=='f921bb0fa02a3767b902702e4c1c2531510d2724e853a4d2c450c1bde41a34d8'
    x=np.load(raw,allow_pickle=False)['frames']
    ext=np.load(HERE.parent/'prefix-force/extra.npz',allow_pickle=False)['frames']
    ref=json.loads((HERE.parent/'z2-color-paths/reference.json').read_text())['boxes']
    assert x.shape==(2,32,96,137)
    assert np.max(abs(x[...,114:131]-ext[...,42:59]))<5e-14
    return dict(scope='retrospective, individual Student 95% chain intervals; no joint vacuum claim',
        frames=6144,old_cells=374784,new_cells=int(x.size),training=list(range(12)),held=list(range(12,32)),
        boxes=[dict(side=l,u_max=ref[str(l)]['u'][1],slabs=[block(a,y,l,b,ref[str(l)]['u'][1]) for b in (1,4)])
               for l,a,y in zip([4,6],x,ext)])
if __name__=='__main__':print(json.dumps(main(),indent=2))
