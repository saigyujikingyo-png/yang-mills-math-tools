"""Single 6^4 ensemble. Retrospective diagnostics, never confidence bounds."""
from pathlib import Path
from hashlib import sha256
import numpy as np
from scipy.special import logsumexp
import json
here=Path(__file__).resolve().parent
def clean(x):
    if isinstance(x,dict):return {k:clean(v) for k,v in x.items()}
    if isinstance(x,(list,np.ndarray)):return [clean(v) for v in x]
    if isinstance(x,float):return round(x,12)
    return x
def group(x):
    n=len(x)
    y=x.mean()
    z=(x.sum()-x)/(n-1)
    return [y,x.std(ddof=1)/np.sqrt(n),z.min(),z.max(),x[::2].mean(),x[1::2].mean()]
def local(W):
    p=here/'local.csv'
    assert sha256(p.read_bytes()).hexdigest()=='b43870228183d7521b652b4a184ad5c1df4bbf02e8e4914040ee3c6bc90ed297'
    b=np.loadtxt(p,delimiter=',').reshape(8,96,2,10).transpose(0,2,1,3).reshape(16,96,10)
    v,r,f,g,s,h,j,w,o,z=b.mean(1).T
    assert np.max(abs(W-w))<1.e-15
    assert np.max(abs(w-f))<1.e-15
    out={}
    for name,a,c,sig in [('near',0,1/40,False),('both',1/512,27/1024,False),
                          ('near_sign',0,1/256,True)]:
        cross=a*h+c*j if sig else a*f+c*g
        cost=(a*a+c*c)*(1 if sig else v)+2*a*c*(s if sig else r)
        gain=2*cross-cost
        out[name]=dict(gain=group(gain),residual=group(W-gain),
                       second_eight_gain=group(gain[8:])[:2],second_eight_residual=group((W-gain)[8:])[:2])
    out['one_step_mixed']=group(g)
    out['two_step_mixed']=group(f)
    out['diagonal']=group(v)
    return out
def projected(b):
    # Mean over both choices of direction. The source on a half runs 2 or 4 from x.
    labels=b[...,:6].astype(int)
    x=labels&7
    diff=x^np.roll(x,-3,axis=-1)
    cnt=np.bincount(diff.ravel(),minlength=8)
    means=b[...,6:12]
    O=(np.roll(means,-2,axis=-1)+np.roll(means,-4,axis=-1))/2
    mag=np.bincount(diff.ravel(),weights=O.ravel(),minlength=8)/diff.size
    freq=cnt/diff.size
    # x/y coordinate interchange leaves the action and source locations invariant up to sign.
    flip=[0,2,1,3,4,6,5,7]
    mag=(mag-mag[flip])/2
    freq=(freq+freq[flip])/2
    assert freq.min()>0
    cond=mag/freq
    d=np.arange(8)[:,None]^np.arange(8)[None,:]
    G=np.sqrt(freq[d]/8)
    F=G*cond[d]
    norm=(F*F).sum()
    h=G@G.T
    U=(h*h).sum()
    # refine both endpoints with 3 magnitude bins (one bit per axis).
    z=labels
    idx=64*z+np.roll(z,-3,axis=-1)
    raw=np.bincount(idx.ravel(),minlength=4096).reshape(64,64)/idx.size
    assert np.array_equal(raw,raw.T)
    t=np.arange(64)
    swap=np.array([flip[j%8]+8*flip[j//8] for j in t])
    sym=sum(raw[np.ix_(t^g,t^g)] for g in range(8))/8
    sym=(sym+sym[np.ix_(swap,swap)])/2
    v=np.sqrt(sym)
    Uf=((v@v.T)**2).sum()
    assert Uf<=U+1.e-12
    eye=np.eye(8)
    Q=4
    s=1/8
    L=np.linalg.solve(Q*h+s*eye,Q*h)
    D=np.linalg.solve(h+s*eye,G)
    H=L@F@D
    return np.array([U,Uf,norm,b[...,12:18].mean()-norm,(H*H).sum()])
def main():
    p=here/'pairs.csv'
    assert sha256(p.read_bytes()).hexdigest()=='ed4f67f76a2d5dc92540241eda4864423b47eb1ed7eec6de6ded19589161390d'
    a=np.loadtxt(p,delimiter=',')
    assert a.shape==(768,55) and np.max(a[:,-1])<1.e-12
    assert np.array_equal(a[:,0],np.repeat(np.arange(8),96))
    assert np.array_equal(a[:,1],np.tile(np.arange(96),8))
    b=a[:,2:38].reshape(8,96,2,18).transpose(0,2,1,3).reshape(16,96,18)
    assert (b[...,:6].astype(int)==b[...,:6]).all()
    z=b[...,:6].astype(int)&7
    num=np.bincount((z[:,:,:3]^z[:,:,3:]).ravel(),minlength=8)
    W=b[...,12:18].mean((1,2))
    v=projected(b)
    delete=np.stack([projected(np.delete(b,i,0)) for i in range(16)])
    obs=np.stack([v,np.sqrt(15/16*((delete-delete.mean(0))**2).sum(0)),
                  delete.min(0),delete.max(0),projected(b[::2]),projected(b[1::2])]).T
    r=a[:,38:54].reshape(8,96,8,2)
    # At a label heat bath the conditional root is sech(W/2). Keep log values.
    ll=np.log(2.)-np.logaddexp(r/2,-r/2)
    def avg(q):return float((logsumexp(q)-np.log(q.size))/np.log(10))
    maps={}
    for j,name in enumerate(('literal','tree')):
        y=ll[...,j]
        pair=y[::2]+y[1::2]
        assert pair.shape==(4,96,8)
        frac=float(np.exp(pair.max()-logsumexp(pair)))
        works=r[...,j]
        maps[name]=dict(mean_work=float(works.mean()),max_work=float(works.max()),
             log10_root=avg(y),log10_same_group_root=avg(y[:,:,0]),
             log10_group_product=avg(pair),largest_group_product_fraction=frac)
    return clean(dict(thermal_streams=16,primary_frames=1536,opposite_pairs=4608,
        relative_counts=num.tolist(),columns=['point','chain_jackknife_se','delete_min','delete_max','cold','hot'],
        whole_local_cross=group(W),
        grouped=dict(zip(['trace8','trace64','table_F_squared','local_cross_minus_table','table_H_squared_Q4_s1over8'],obs)),
        transport=maps,local=local(W),max_verification_error=float(a[:,-1].max())*1.e14,
        error_units='1e-14'))
if __name__=='__main__':print(json.dumps(main(),indent=2))
