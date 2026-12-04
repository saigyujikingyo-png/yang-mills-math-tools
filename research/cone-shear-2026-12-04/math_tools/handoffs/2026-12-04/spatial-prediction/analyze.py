"""One joint whole-chain interval family for positive longitudinal Fourier weights."""
import argparse
from fractions import Fraction
from itertools import product
import json
from math import sqrt
from pathlib import Path

import numpy as np
from scipy.stats import t as student

HERE=Path(__file__).resolve().parent
COS={4:[1,0,-1,0],6:[1,.5,-.5,-1,-.5,.5]}

def prediction_bounds(low,high,side):
    mult=[1]+[2]*(side//2-1)+[1]
    if any(x<=0 for x in high):
        raise ValueError("simultaneous intervals exclude positivity")
    weights=[Fraction(i,side) for i in mult]
    low=[max(Fraction(0),Fraction(str(v))) for v in low]
    high=[Fraction(str(v)) for v in high]
    if min(low)>0:
        def normalized(xs):
            return 1/(sum(w*x for w,x in zip(weights,xs))*sum(w/x for w,x in zip(weights,xs)))
        lower=min(normalized(x) for x in product(*zip(low,high)))
    else:
        lower=Fraction(0)
    extra=Fraction(0)
    for i in range(len(weights)):
        for j in range(i):
            for large,small in ((low[i],high[j]),(low[j],high[i])):
                if large>small:
                    extra+=weights[i]*weights[j]*(large-small)**2/(large*small)
    return float(lower),float(1/(1+extra))

def adjacent_lower(low,high,side):
    weights=[Fraction(w,side) for w in [1]+[2]*(side//2-1)+[1]]
    cosines=list(map(Fraction,COS[side][:len(weights)]))
    low=[max(Fraction(0),Fraction(str(x))) for x in low]
    high=[Fraction(str(x)) for x in high]
    if min(low)==0:
        return 0.
    remaining=[]
    for xs in product(*zip(low,high)):
        norm=sum(w*x for w,x in zip(weights,xs))
        cross=sum(w*x*c for w,x,c in zip(weights,xs,cosines))
        cost=sum(w*x*c*c for w,x,c in zip(weights,xs,cosines))
        remaining.append(1-cross*cross/(norm*cost))
    return float(min(remaining))

def calculate():
    cfg=json.loads((HERE/"design.json").read_text())
    result={}
    with np.load(HERE/"frames.npz",allow_pickle=False) as raw:
        for side in cfg["sides"]:
            data=raw["L"+str(side)]
            expected=(cfg["chains"],cfg["frames"],5,side//2+1)
            assert data.shape==expected
            chains=data.mean(axis=1)
            corr=chains[:,:-2]-2*chains[:,1:-1]+chains[:,2:]
            mult=[1]+[2]*(side//2-1)+[1]
            table=np.array([[w*COS[side][(j*k)%side] for j,w in enumerate(mult)]
                            for k in range(len(mult))])
            modes=corr@table.T
            np.testing.assert_allclose(modes@mult/side,corr[:,:,0],rtol=2e-12,atol=2e-16)
            centers=modes.mean(0)
            se=modes.std(0,ddof=1)/sqrt(cfg["chains"])
            half=student.isf(.05/42,cfg["chains"]-1)*se+1.e-9
            low=centers-half
            high=centers+half
            estimates=[]
            neighbors=[]
            for k in cfg["steps"]:
                bounds=prediction_bounds(low[k],high[k],side)
                estimates.append(list(bounds))
                neighbors.append(adjacent_lower(low[k],high[k],side))
                print("L",side,"k",k,"relative prediction error",bounds,
                      "mode lower endpoints",low[k].tolist())
            result[str(side)]=dict(mean=centers.tolist(),se=se.tolist(),low=low.tolist(),high=high.tolist(),
                                   heat_start=modes[1::2].mean(0).tolist(),cold_start=modes[::2].mean(0).tolist(),
                                   residual=estimates,adjacent_lower=neighbors)
    return result

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record",action="store_true")
    args=parser.parse_args()
    report=calculate()
    file=HERE/"report.json"
    if args.record:
        file.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    else:
        old=json.loads(file.read_text())
        for side,values in report.items():
            for name,v in values.items():
                np.testing.assert_allclose(v,old[side][name],atol=5.e-13,rtol=1.e-11)
