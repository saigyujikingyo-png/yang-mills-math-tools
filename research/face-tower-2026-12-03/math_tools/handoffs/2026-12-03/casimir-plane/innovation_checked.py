"""Independent response of new equal-time G to the old p time residual."""
from fractions import Fraction as Q
import numpy as np
from scipy.stats import t
from pathlib import Path
import json, sys, hashlib, tempfile
from concurrent.futures import ThreadPoolExecutor
from generate import build,run,here
import measure
B={4:[-1225,-1227,-1229],6:[-1219,-1220,-1222,-1223]}
R={4:[374,295,241],6:[402,351,277,248]}
def generate():
    with tempfile.TemporaryDirectory() as tmp,ThreadPoolExecutor(16) as pool:
        for L in (4,6):
            exe=Path(tmp)/str(L)
            build(exe,L)
            arr=np.stack([np.frombuffer(row,dtype='=f8').reshape(56,5,5,4)
                          for row in pool.map(lambda i:run(exe,i,1),range(2048,2064))])
            out=here/f'new{L}.npz'
            if out.exists():assert np.array_equal(arr,np.load(out)['x'])
            else:np.savez_compressed(out,x=arr)
            print(L,'done',flush=True)
def data(L):
    a=np.load(here/f'new{L}.npz')['x']
    assert a.shape==(16,56,5,5,4) and np.isfinite(a).all()
    assert np.array_equal(a[:,:,1,0],a[:,:,0,0]) and np.max(abs(a[:,:,3,0]-a[:,:,4,0])) <= 2e-15
    g,p,u,v=(a[:,:,1:].mean(1)@np.array(measure.rows[L]).T).transpose(1,0,2,3)
    b=np.array(B[L])/1000
    r=np.array(R[L])/10000
    c=(u+v)/2
    x=c[:,0]-b*p[:,0]
    y=p[:,1]-r*p[:,0]
    line=np.stack([c[:,1]-b*p[:,1]-r*x,x,y,p[:,0],g[:,0]-2*b*c[:,0]+b*b*p[:,0],
                   p[:,2]-2*r*p[:,1]+r*r*p[:,0]],1)
    c=t.isf(.02/56,15)
    err=2*float(measure.error(L))+1e-13
    out=[]
    for j in range(line.shape[-1]):
        h=line[:,:,j]
        m=h.mean(0)
        se=h.std(0,ddof=1)/4
        lo,hi=np.floor((m-c*se-err)*1e13).astype('int64'),np.ceil((m+c*se+err)*1e13).astype('int64')
        Lw,Uw=lambda k:Q(int(lo[k]),10**13),lambda k:Q(int(hi[k]),10**13)
        ab=lambda k:max(abs(Lw(k)),abs(Uw(k)))
        ok=Lw(3)>0 and Uw(4)>0 and Uw(5)>0
        d=Lw(0)-ab(1)*ab(2)/Lw(3) if ok else Q(0)
        gain=max(Q(0),d)**2/(Uw(4)*Uw(5)) if ok else Q(0)
        out.append(dict(mode=j,mean=m,se=se,cold=h[::2].mean(0),hot=h[1::2].mean(0),
                        low=[int(lo[k]) for k in (0,1,2,3)],high=[int(hi[k]) for k in (1,2,4,5)],
                        response_floor=str(d),gain_floor=str(gain),floor_1e9=int(gain*10**9),passed=d>0))
    return measure.reduce(dict(critical=c,thermal_pad=err,report=out))
if __name__=='__main__':
    if '--generate' in sys.argv:generate()
    else: print(json.dumps({str(L):data(L) for L in (4,6)},indent=2))

