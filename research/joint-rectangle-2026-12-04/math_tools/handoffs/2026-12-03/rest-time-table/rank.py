"""Two time columns, independent archival screening. No writes and no simulation."""
import json
from hashlib import sha256
from pathlib import Path
import sys

import numpy as np
from scipy.stats import t

data = Path(sys.argv[1])
assert sha256(data.read_bytes()).hexdigest() == "fb092c32a7e22175c2cd03d5298ee9b695f0f4de095e577ec6a08c7f11575ced"

def controlled(side, base):
    location=Path(sys.argv[2])
    pins=json.loads((data.parent.parent/"arm-plaquette/streams.json").read_text())
    out=base.copy()
    for i,row in enumerate(out):
        p=location/f"arm-{side}-{i}.bin"
        assert sha256(p.read_bytes()).hexdigest() == pins[p.name]
        q=np.fromfile(p,dtype="<f8").reshape(96,288*25)
        q=q[:,7*288:].reshape(96,288,3,6)
        m,d=q[...,3],q[...,5]
        for j in range(2,6):
            dd=(d*np.roll(d,-j,axis=1)).mean()
            md=(m*np.roll(d,-j,axis=1)+d*np.roll(m,-j,axis=1)).mean()/2
            assert abs(dd-row[j,0])<1e-14
            row[j,1]-=(17/16)*(md-dd)
    return out

def interval_mul(x, y):
    vals = [u*v for u in x for v in y]
    return (min(vals), max(vals))

def evaluate(x):
    m0,m1,m2,h0,h1,h2,h3 = x
    unprojected = np.array([[h1,h2],[h2,h3]])
    residual = unprojected - np.outer([h0,h1],[m1,m2])/m0
    det = np.linalg.det(residual)
    bordered = np.array([[m0,m1,m2],[h0,h1,h2],[h1,h2,h3]])
    assert abs(det-np.linalg.det(bordered)/m0) < 1e-18
    return np.r_[residual.ravel(),det]

def error_budget(means, se, eps):
    # The seven finite means lie in means +-4*SE on the stated auxiliary event.
    # Every point on their segment to the true vacuum lies in this enlarged box.
    lo = means-4*se-eps
    hi = means+4*se+eps
    bounds, changes = [], []
    for i in range(2):
        for j in (1,2):
            z, h = 3+i+j, 3+i
            hj = interval_mul((lo[h],hi[h]),(lo[j],hi[j]))
            ratio = interval_mul(hj,(1/hi[0],1/lo[0]))
            bounds.append(max(abs(lo[z]-ratio[1]),abs(hi[z]-ratio[0])))
            hj_abs = max(abs(lo[h]),abs(hi[h]))
            nj_abs = max(abs(lo[j]),abs(hi[j]))
            changes.append(eps[z]+nj_abs*eps[h]/lo[0]+hj_abs*eps[j]/lo[0]
                           +hj_abs*nj_abs*eps[0]/lo[0]**2)
    assert lo[0]>0
    return np.dot(bounds[::-1],changes)

for run in json.loads(data.read_text())["runs"]:
    if run["period"] != 288:
        continue
    side = run["side"]
    for mode in ["raw","conditional"]+(["DMcontrol"] if len(sys.argv)>2 else []):
        arr=np.array([chain["conditional" if mode=="DMcontrol" else mode] for chain in run["rows"]])
        if mode=="DMcontrol":
            arr=controlled(side,arr)
        lagged=arr[:,:-2]-arr[:,2:]
        x=np.column_stack([lagged[:,:3,0],lagged[:,:4,1]])
        n=len(x)
        point=evaluate(x.mean(axis=0))
        deletes=np.array([evaluate((x.sum(axis=0)-v)/(n-1)) for v in x])
        cov=(n-1)**2/n*np.cov(deletes,rowvar=False)
        se=np.sqrt(cov.diagonal())
        bias_corrected=n*point-(n-1)*deletes.mean(0)
        jac=point[[3,2,1,0]]*np.array([1,-1,-1,1])
        linearized_s=np.sqrt(jac@cov[:4,:4]@jac)
        lag=np.array([0,1,2,0,1,2,3])
        power,rate=(8,.43) if side==4 else (6,.27)
        eps=8*side**3*(rate**((288-lag)//power)+rate**((286-lag)//power))
        x_se=x.std(axis=0,ddof=1)/np.sqrt(n)
        heat=error_budget(x.mean(0), x_se, eps)
        rounding=np.full(7,2e-10)
        if mode=="DMcontrol":
            rounding[3:]+=(17/16)*2e-10*np.array([1,1,2,2])
        total=error_budget(x.mean(0), x_se, eps+rounding)
        lower=min(point[-1],bias_corrected[-1])-3*se[-1]-total
        upper=max(point[-1],bias_corrected[-1])+3*se[-1]+total
        print(side,mode,"K(1e-6)",point[:4]*1e6,"SE",se[:4]*1e6,
              "det*1e8",point[-1]*1e8,"bias",bias_corrected[-1]*1e8,
              "SE",se[-1]*1e8,"linear_SE",linearized_s*1e8,
              "heat",heat,"heat+float",total,"interval*1e8",lower*1e8,upper*1e8,
              "delta3",x[:,6].mean(),x_se[6])
print("nominal risk",14*(2*t.sf(4,31))+2*(2*t.sf(3,31))+.03)
