"""Frozen scalar and six joint lower limits from whole-chain means."""
import json
from pathlib import Path
import numpy as np
from scipy.stats import t
p=Path(__file__).resolve().parent

def estimate(x,risk=None):
    v=np.asarray(x)
    mean=float(np.mean(v))
    se=float(np.std(v,ddof=1)/len(v)**.5)
    out={'mean':mean,'se':se,'cold':float(np.mean(v[::2])),'hot':float(np.mean(v[1::2]))}
    if risk is not None:
        l=mean-t.ppf(1-risk,len(v)-1)*se
        out.update(risk=risk,G_lower=l,implied_lower=l/(1+1/6144))
    return out
def row(x,q,risk=None):
    a,b,c,d,e=x.T
    g=(b-c)/16-(a-b+(b-c)/6)/1024-(6145/6144)*(1-q)*c
    # Independent coefficient expansion, integer arithmetic up to input scaling.
    v=round(8*(1-q))
    g1=(-48*a+3112*b-(3064+6145*v)*c)/49152
    assert np.max(abs(g-g1))<3e-18
    return {'C':[estimate(col) for col in x.T], 'G':estimate(g,risk),
            'direct_descriptive':estimate(q*c-d),
            'chain_correlation':float(np.corrcoef(g,q*c-d)[0,1])}
def data():
    first=np.loadtxt(p/'circle.csv',delimiter=',').reshape(32,64,22)
    assert np.all(first[:,:,0]==np.arange(32)[:,None]) and np.all(first[:,:,1]==np.arange(64))
    f=first[:,:,2:].mean(axis=1)
    base={n:row(f[:,5*i:5*i+5],7/8,.05 if i==2 else None) for i,n in
          enumerate(['raw','raw_second_difference','primary','second_difference'])}
    x=np.load(p/'lines.npz',allow_pickle=False)['rows']
    assert x.shape==(48,72,35) and np.isfinite(x).all()
    a=x[:,:,5:].reshape(48,72,5,6)
    z=np.concatenate([a,a[...,4:0:-1]],axis=-1)
    lam=np.fft.rfft(z,axis=-1)
    assert np.max(abs(lam.imag))<1e-14
    lam=lam.real
    # Independently project the six distinct frequencies, all 3,456 frames.
    idx=(np.arange(10)[:,None]-np.arange(10)[None,:])%10
    m=z[...,idx]
    t=np.arange(10)
    basis=np.exp(2j*np.pi*np.outer(t,t[:6])/10)/np.sqrt(10.)
    err=np.max(abs(m@basis-basis*lam[...,None,:]))
    assert err<1e-14
    block=lam.mean(1)
    part=[row(block[:,:,k],.75,.05/6) for k in range(6)]
    a,b,c,d,_=block.transpose(1,0,2)
    extra=(.75*a-b)/625-2*(.75*b-c)/25+.75*c-d
    pivot=(.75*a-b).mean(0)
    assert np.all(pivot>0)
    schur=(.75*c-d).mean(0)-(.75*b-c).mean(0)**2/pivot
    floors=[k['G']['implied_lower'] for k in part]
    return dict(side=10,beta=2.510363,first=base,first_chains=32,second_chains=48,frames=32*64+48*72,
                second=part,integer_lags=[1,2,3,4,5],multiplicity=[1,2,2,2,2,1],
                exploratory_time_pair=[estimate(extra[:,k]) for k in range(6)],
                exploratory_schur_at_mean=schur.tolist(),
                direct_circulants=int(np.prod(m.shape[:-2])),direct_checked_at=1e-14,
                critical_47=float(t_quantile(1-.05/6,47)),joint_lower=min(floors),
                least_mode=int(np.argmin(floors)),same_event_all_10=bool(min(floors)>0),
                stationarity_certified=False,pooled=False,physical_bound=False)
def t_quantile(p,df):
    return t.ppf(p,df)
def short(y):
    if isinstance(y,dict):return {k:short(v) for k,v in y.items()}
    if isinstance(y,list):return [short(v) for v in y]
    return float('%.10g'%y) if isinstance(y,float) else y
if __name__=='__main__':print(json.dumps(short(data()),ensure_ascii=False,indent=2))
