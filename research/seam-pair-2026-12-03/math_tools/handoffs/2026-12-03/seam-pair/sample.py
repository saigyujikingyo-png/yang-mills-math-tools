"""One simultaneous family. Secondary diagnostics are kept separate."""
from pathlib import Path
import numpy as np
from scipy.stats import t
from hashlib import sha256
import json,math
p=Path(__file__).resolve().parent
def stats(x):
    return dict(mean=x.mean(),se=x.std(ddof=1)/math.sqrt(len(x)),cold=x[::2].mean(),
                hot=x[1::2].mean(),hot_minus_cold_se=(x[1::2].mean()-x[::2].mean())/
                math.sqrt((x[1::2].var(ddof=1)+x[::2].var(ddof=1))/16))
def pretty(x):
    if isinstance(x,dict):return {k:pretty(v) for k,v in x.items()}
    if isinstance(x,list):return [pretty(v) for v in x]
    if isinstance(x,float):return float('%.11g'%x)
    return x
def run():
    raw=p/'rows.npz'
    a=np.load(raw,allow_pickle=False)['rows']
    assert a.shape==(32,64,2,2,12) and np.isfinite(a).all()
    err=np.max(abs(a[...,3:7]-a[...,7:11]))
    assert err<1e-14
    bases=[7301327431193,39246570381389,59462081714263]
    assert len({base+1000003*i+j for base in bases for i in range(32)
                for j in [0,500000000003,600000000011]})==288
    tcrit=t.ppf(1-.05/3,31)
    b=a.mean(1)
    tests={}
    cols=b[:,1,0]
    for name,indices,eta in [('matrix',[3,4],.5),('cross',[4],.125),('quadratic',[5,6],.005)]:
        x=cols[:,indices].sum(1)-eta*cols[:,0]
        y=cols[:,[i+4 for i in indices]].sum(1)-eta*cols[:,0]
        assert np.max(abs(x-y))<1e-16
        co=np.zeros(12);co[indices]=1;co[0]=-eta
        s=stats(x)
        assert abs(co@np.cov(cols.T)@co/32-s['se']**2)<1e-25
        s.update(eta=eta,lower=s['mean']-tcrit*s['se'])
        tests[name]=s
    extra={}
    for mode,n in [('raw',0),('inner',1)]:
        for lag in [0,1]:
            x=b[:,n,lag];D=x[:,0];H=x[:,3]+x[:,4];C=x[:,4];Q=x[:,5]+x[:,6]
            data=dict(D=D,H=H,C=C,Q=Q,scalar=x[:,11],mat_minus_scalar=H-x[:,11],
                      mat_minus_half=H-D/2,cross_minus_eighth=C-D/8,quad_minus_200=Q-D/200,
                      first=x[:,1],second=x[:,2],diagonal=x[:,3],quad_cross=x[:,6])
            extra[mode+'_'+str(1+lag)]={k:stats(v) for k,v in data.items()}
    return pretty(dict(simultaneous=tests,diagnostics=extra,frame_identity=err,
                       rows_sha256=sha256(raw.read_bytes()).hexdigest(),df=31,
                       critical=tcrit,nominal_group_risk=.05,rows=a.size,physical_bound=False))
if __name__=='__main__':print(json.dumps(run(),sort_keys=True,indent=2))
