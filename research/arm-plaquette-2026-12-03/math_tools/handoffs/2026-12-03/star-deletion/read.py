"""Replay the normalized six-face deletion on archived b=0 data, with chain-level errors."""
import hashlib,json,math
from pathlib import Path
import numpy as np
from scipy.special import iv
here=Path(__file__).resolve().parent
data=here.parent/'cut-balance/star.npz'
assert hashlib.sha256(data.read_bytes()).hexdigest()=='e7e101888a85a717746f8666f6fbb23982420c6ac8637f3bbe006f355de33e9b'
A=np.load(data,allow_pickle=False)['frames']
assert A.shape==(2,32,96,7,16)
def summary(y):
    return [float('%.10g'%v) for v in [y.mean(),y.std(ddof=1)/math.sqrt(len(y))]]
def ratio(y,x):
    t=y.mean()/x.mean()
    return [float('%.10g'%v) for v in [t,summary(y-t*x)[1]/x.mean()]]
def read(a,L):
    z=2*iv(1,2.299188)/2.299188
    u=a.mean(1)
    g=u[:,0,0]
    assert (g>0).all()
    out=dict(L=L,number_of_chains=len(u),frames_per_chain=96,thermal_constant_sector=summary(z**6*g))
    for i,key in [(1,'M'),(2,'Pv'),(3,'Pz2_at_u0')]:
        y=u[:,0,i];x=u[:,6,i]
        r=y.mean()/g.mean()
        out[key]=dict(original=summary(x),deleted=ratio(y,g),deleted_minus_original=[float('%.10g'%(r-x.mean())),summary((y-r*g)/g.mean()-x)[1]])
    out['M']['degree12_over_original']=ratio(u[:,3,1],u[:,6,1])
    out['M']['thermal_M_sector']=ratio(z**6*u[:,0,1],u[:,6,1])
    return out
if __name__=='__main__':print(json.dumps([read(x,L) for x,L in zip(A,[4,6])],indent=2))
