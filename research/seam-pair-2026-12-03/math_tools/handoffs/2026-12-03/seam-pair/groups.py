"""Separate the two starts. Eight working lower endpoints, no recycled data."""
import numpy as np
from sample import p,pretty,sha256,math,json,t
def run():
    name=p/'strata.npz'
    a=np.load(name,allow_pickle=False)['rows']
    assert a.shape==(32,64,2,2,12) and np.isfinite(a).all()
    err=np.max(abs(a[...,3:7]-a[...,7:11]))
    assert err<1e-14
    bases=[7301327431193,39246570381389,59462081714263,85370349952241]
    assert len({b+1000003*i+j for b in bases for i in range(32)
                for j in [0,500000000003,600000000011]})==384
    tcrit=t.ppf(1-.05/8,15)
    x=a.mean(1)[:,1]
    def lines(x):
        d=x[:,0];h=x[:,3]+x[:,4]
        return dict(matrix=h-d/2,cross=x[:,4]-d/8,quadratic=x[:,5]+x[:,6]-d/200,
                    benefit=h-x[:,11]-d/20)
    def stat(y):
        assert len(y)==16
        return dict(mean=y.mean(),se=y.std(ddof=1)/4)
    table={};others={}
    for k,key in enumerate(['cold','hot']):
        main=x[k::2,0];aux=x[k::2,1]
        z=lines(main)
        table[key]={}
        for j,v in z.items():
            s=stat(v)
            s.update(lower=s['mean']-tcrit*s['se'])
            table[key][j]=s
        others[key]=dict(one_D=stat(main[:,0]),one_H=stat(main[:,3]+main[:,4]),
                         one_binary=stat(main[:,11]),two_D=stat(aux[:,0]),
                         two_H=stat(aux[:,3]+aux[:,4]),two_diff=stat(lines(aux)['matrix']))
    l=table['hot']['cross'];r=table['cold']['cross']
    return pretty(dict(simultaneous=table,diagnostics=others,df=15,critical=tcrit,
         cross_diff_se=(l['mean']-r['mean'])/math.hypot(l['se'],r['se']),
         frame_identity=err,rows_sha256=sha256(name.read_bytes()).hexdigest(),
         nominal_group_risk=.05,rows=a.size,physical_bound=False))
if __name__=='__main__':print(json.dumps(run(),sort_keys=True,indent=2))
