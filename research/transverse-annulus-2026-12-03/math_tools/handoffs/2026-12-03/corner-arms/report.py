import numpy as np
import json,sys
from pathlib import Path
from scipy.stats import t
base=Path(__file__).resolve().parent
def run(file):
    x=np.loadtxt(file,delimiter=',').reshape(32,192,14)
    np.testing.assert_array_equal(x[:,:,0],np.repeat(np.arange(32)[:,None],192,axis=1))
    np.testing.assert_array_equal(x[:,:,1],np.repeat(np.arange(192)[None,:],32,axis=0))
    assert np.isfinite(x).all()
    c=x[:,:,2:].mean(1).reshape(32,2,2,3)
    v=t.ppf(1-.05/8,31)
    def fmt(x):return float('%.10g'%x)
    def desc(x):
        return {k:fmt(y) for k,y in dict(mean=np.mean(x),se=np.std(x,ddof=1)/np.sqrt(32),cold=x[::2].mean(),hot=x[1::2].mean()).items()}
    rows=[]
    for k in range(2):
        def read(y):
            h,d,g=y.T
            return np.stack([h,d-2*h/5,d-h,9*h/20-g,d,g])
        raw=read(c[:,0,k])
        arms=read(c[:,1,k])
        for j,label in enumerate(('H','D-2H/5','D-H','9H/20-G','D','G')):
            r=arms[j];u=raw[j]
            row=dict(lag=2+2*k,label=label,arms=desc(r),raw=desc(u),SE_gain=fmt(u.std()/r.std()),
                     paired_difference=desc(r-u))
            if j<4: row['joint_lower']=fmt(r.mean()-v*np.std(r,ddof=1)/np.sqrt(32))
            rows.append(row)
    return dict(critical=fmt(v),chains=32,frames=6144,rows=rows)
if __name__=='__main__':print(json.dumps(run(sys.argv[1] if len(sys.argv)>1 else base/'chains.csv'),indent=2))
