"""A finite, strictly positive, reversible control with the shear doublet."""
import json
from fractions import Fraction as F
from math import prod, sqrt
import numpy as np
from analysis import HERE, weights, combine, CT, RT, RAW_M, R0, M1, M2

def specs():
    lin=[weights(a,b) for a in RT for b in CT]+[weights(a,b) for a in RT for b in RT]
    lin.extend(weights(a,b,False) for a,b in ((M1,M1),(M1,M2),(M2,M2)))
    lin.extend(weights(a,a) for a in (combine((1,M1),(-F(3,100),RAW_M)),combine((1,M2),(-F(1,672),RAW_M))))
    lin.append(weights(R0,[('M',3,F(1))]))
    # Event retains 18 distinct rows. Primitive observations are supplementary.
    assert len(set(map(tuple,lin)))==18
    lin.extend([int(j==i) for i in range(21)] for j in range(21))
    return sorted(set(map(tuple,lin)))

def energy_table(model,perturb,period=0):
    pole=F(model['pole'],1000)
    delta=F(model['delta'],100000)
    modes=[(F(k,1000),F(n,10**13),False) for k,n in model['main']]
    modes.extend((F(k,1000),F(n,10**13),True) for k,n in model['extra'])
    rows=[[F(0) for _ in range(3)] for j in range(7)]
    for i,(x,weight,extra) in enumerate(modes):
        u=0 if extra else delta/(x-pole)+int(i==0)*perturb
        coeff=(0,0,weight) if extra else (weight,weight*u,weight*u*u)
        for j,row in enumerate(rows):
            corr=(x**j+x**(period-j)+x**period)/(1+2*x**period) if period else x**j
            for k in range(3):row[k]+=corr*coeff[k]
    return rows,modes

def diagnose(rows):
    v,h,g=([rows[j][i]-rows[j+2][i] for j in range(5)] for i in range(3))
    b=[[h[i+j]-h[i]*v[j]/v[0] for j in (1,2)] for i in range(2)]
    det=b[0][0]*b[1][1]-b[0][1]*b[1][0]
    q=[[g[i+j]-h[i]*h[j]/v[0] for j in range(2)] for i in range(2)]
    y=[[v[i+j]-v[i]*v[j]/v[0] for j in (1,2)] for i in (1,2)]
    assert all(m[0][0]>0 and m[0][0]*m[1][1]>m[0][1]**2 for m in (q,y))
    assert v[1]*b[0][1]-v[2]*b[0][0]>0
    return det,h[3]

def audit():
    data=json.loads((HERE/'chains.json').read_text())['runs']
    boxes=data+[json.loads((HERE/'hold224.json').read_text())]
    models=json.loads((HERE/'control-models.json').read_text())
    out=[]
    for box in boxes:
        side,period=box['side'],box.get('period',288)
        model=models[str(side)]
        vectors=specs()
        arr=[[F.from_float(float(x)) for row in r['matrix']['six17'] for x in row] for r in box['rows']]
        n=len(arr)
        ref=[]
        for v in vectors:
            samples=[sum(c*x for c,x in zip(v,row) if c) for row in arr]
            m=sum(samples)/n
            var=sum((x-m)**2 for x in samples)/(n*(n-1))
            assert var>0
            ref.append((v,m,var))
        ds=[];errors=[];hvals=[]
        for eps in (F(-1,10**7),F(0),F(1,10**7)):
            vac, modes=energy_table(model,eps)
            det,h3=diagnose(vac)
            finite,_=energy_table(model,eps,period)
            flat=sum(finite,[])
            max_error=max((sum(c*x for c,x in zip(v,flat) if c)-m)**2/var for v,m,var in ref)
            assert max_error < F(5,2)**2
            ds.append(det);errors.append(sqrt(float(max_error)));hvals.append(float(h3))
        assert ds[0]*ds[2]<0 and ds[1]==0
        k=8 if side==4 else 6
        z=lambda s:prod(1+2*x**s for x,_,_ in modes)
        purity=z(2*k)/z(k)**2
        assert z(k)-1 < (F(43,100) if side==4 else F(27,100))
        assert purity > (F(58347,100000) if side==4 else F(675654,1000000))
        out.append(dict(side=side,period=period,finite_circle_rows=len(vectors),
                        actual_short_purity=float(purity),short_trace_minus_one=float(z(k)-1),
                        h3=hvals,determinants=list(map(float,ds)),worst_whole_chain_SE=errors))
    return out
if __name__=='__main__':print(json.dumps(audit(),indent=2))
