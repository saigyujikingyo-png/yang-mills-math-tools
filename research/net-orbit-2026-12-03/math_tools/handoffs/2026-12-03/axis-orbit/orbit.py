"""Orbit inverse-weight test for the original thermal endpoints, using a saved score."""
from pathlib import Path
import gzip,sys,hashlib,json
import numpy as np
from scipy.stats import t
from scipy.fft import fftn,ifftn
base=Path(__file__).resolve().parent
root=base.parents[3]
src=root/'scalar'/'mixed_paired_spatial_information_probe_data'
def frozen(m):
    src0=json.loads((src/f'results_m{m}.json').read_bytes())
    return {k:src0[k] for k in ('m','L','beta','training','validation','basis')} | dict(weights=src0['methods']['nonzero']['weights'])
def features(data):
    # Promote the recorded feature values before the FFT.
    a=data[:,:,:1080].astype(float).reshape(-1,2,5,6,6,6)
    mid=a[:,:,1:4].mean(axis=2)
    spread=((a[:,:,1:4]-mid[:,:,None])**2).mean(axis=2)
    return np.stack([a[:,:,0],mid,a[:,:,4],spread,(a[:,:,1]-a[:,:,2])/np.sqrt(2),
                       (a[:,:,1]+a[:,:,2]-2*a[:,:,3])/np.sqrt(6)],axis=-1)
freq=np.rint(6*np.fft.fftfreq(6)).astype(int)
shells=np.sort(abs(np.stack(np.meshgrid(freq,freq,freq,indexing="ij"),axis=-1).reshape(-1,3)),axis=1)
def scores(arr,cfg):
    z=fftn(arr,axes=(2,3,4),norm="ortho").reshape(-1,2,216,6)
    weights=cfg['weights']
    coeff=np.zeros((len(arr),216),dtype=complex)
    selfterm=np.full(len(arr),weights[0])
    for mo in cfg['basis']:
        if not sum(mo['shape']):continue
        ix=np.flatnonzero((shells==mo['shape']).all(axis=1))
        x=z[:,:,ix,:]
        assert not any(mo['mean'])
        for wt,v,r in [(weights[1],x[:,:,:,:4]@np.asarray(mo['W']),np.array(mo['rho'])),
                        (weights[2],x[:,:,:,4:]/mo['tensor_sd'],np.repeat(mo['tensor_rho'],2))]:
            coeff[:,ix]+=wt*(v[:,0].conj()*v[:,1]*(r/(1-r*r))).sum(axis=-1)
            selfterm+=wt*(-.5*len(ix)*np.log1p(-r*r).sum()-.5*(abs(v)**2*(r*r/(1-r*r))).sum(axis=(1,2,3)))
    allvals=216*ifftn(coeff.reshape(-1,6,6,6),axes=(1,2,3))
    assert np.max(abs(allvals.imag))<1e-11
    return np.clip(allvals.real.reshape(-1,216)+selfterm[:,None],-1.5,1.5)
def pull(m,idx,cfg):
    path=src/f'm{m}_chain{idx:02d}.f32.gz'
    buf=path.read_bytes()
    N=384 if m==6 else 256
    full=np.frombuffer(gzip.decompress(buf),dtype='<f4').reshape(N,2,2169)
    assert np.all(full[:,:,2]-full[:,:,1]==m//2)
    arr=features(full[:,:,3:].reshape(2*N,2,1083))
    val=scores(arr,cfg)
    for move in [(1,2,5),(4,3,1)]:
        test=arr[:6].copy()
        test[:,1]=np.roll(test[:,1],tuple(-i for i in move),axis=(1,2,3))
        direct=scores(test,cfg)[:,0]
        assert np.allclose(direct,val[:6,np.ravel_multi_index(move,(6,6,6))],atol=1.e-11,rtol=0)
    payoff=-np.expm1((val-val[:,:1])/2)
    return dict(chain=idx,sha256=hashlib.sha256(buf).hexdigest(),pairs=2*N,
                orbit=float(payoff.mean()),score=float(val[:,0].mean()),
                translated=float(val.mean()),score2=float((val[:,0]**2).mean()))
def summary(rows):
    x=np.array([r['orbit'] for r in rows]);assert len(x)==16
    se=float(x.std(ddof=1)/4)
    return dict(mean=float(x.mean()),se=se,lower95=float(x.mean()-t.ppf(.95,15)*se),
                lower975=float(x.mean()-t.ppf(.975,15)*se),
                hot=float(x[[r['chain']%2==1 for r in rows]].mean()),
                cold=float(x[[r['chain']%2==0 for r in rows]].mean()))
if __name__=='__main__':
    if not __debug__:raise RuntimeError
    for m in (6,12):
        cfg=frozen(m)
        res=[pull(m,i,cfg) for i in cfg['validation']]
        out=dict(config=cfg,results=res,stats=summary(res))
        if '--write' in sys.argv:(base/f'm{m}.json').write_text(json.dumps(out,indent=2)+'\n')
        else:assert json.loads((base/f'm{m}.json').read_text())==out
        print(m,summary(res),flush=True)
