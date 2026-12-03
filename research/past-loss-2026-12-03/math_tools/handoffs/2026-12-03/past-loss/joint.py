"""Independent space-time reconstruction with exact rational LDL at all vertices."""
import json
from fractions import Fraction as Q
from itertools import product
import numpy as np
from measure import arms,interval,purity,here,scale

def pivots(a):
    n=len(a)
    L=[[Q(0)]*n for _ in range(n)]
    D=[]
    minor=Q(1)
    out=[]
    for i in range(n):
        for j in range(i):
            L[i][j]=(a[i][j]-sum(L[i][k]*L[j][k]*D[k] for k in range(j)))/D[j]
        d=Q(a[i][i])-sum(L[i][k]**2*D[k] for k in range(i))
        assert d>0
        D.append(d)
        minor*=d
        assert minor.denominator==1
        out.append(minor.numerator)
    return out

def audit(side,mode):
    m=mode=='moments'
    y=arms(side)[:,:,:4,:].mean(1)
    if side==4:
        a,b,c=np.moveaxis(y,-1,0)
        y=np.stack([a+2*b+c,a-c,a-2*b+c],axis=-1)
    if not m:y=y[:,:3,:]-3*y[:,1:,:]
    grid=interval(y,.02/(48 if m else 36))
    thermal=purity(side)[1]
    outward=-((-scale*thermal*(4 if side==4 else 1)*(1 if m else 4))//1)
    ends=[[x-outward,z+outward] for x,z in zip(*grid)]
    known=json.loads((here.parent/'forward-loss'/'result.json').read_text())[mode][str(side)]
    assert ends==known['bounds'] and outward==known['error_pad']
    n=1 if side==4 else 3
    den=(2 if side==4 else 4) if m else 3
    floor=0 if m else (24000000 if side==4 else 125000000)
    mins=[]
    for group in ([ends[l::3] for l in range(3)] if side==4 else [ends]):
        for c in product(*group):
            def val(i,j):
                k=n*(i//n+j//n)+abs(i%n-j%n)
                return c[k]-den*c[k+n] if m else c[k]
            a=[[val(i,j) for j in range(2*n)] for i in range(2*n)]
            mins.append(pivots(a))
            if floor:
                for i,row in enumerate(a):row[i]-=den*floor
                pivots(a)
    assert known['vertices']==len(mins) and known['leading_min']==[min(x) for x in zip(*mins)]
    return dict(side=side,table=mode,vertices=len(mins),q='1/'+str(den),
                pd_floor_1e14=floor,all_minors_match=True)
out=[audit(side,mode) for mode in ('moments','direct') for side in (4,6)]
assert sum(z['vertices'] for z in out)==4680
print(json.dumps(out,indent=2))
