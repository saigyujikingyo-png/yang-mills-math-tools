"""Read the registered paired original-field targets and their whole-chain intervals."""
import argparse
import json
from math import pi, sin, sqrt
from pathlib import Path

import numpy as np
from scipy.stats import t as student

HERE=Path(__file__).resolve().parent

def compute():
    design=json.loads((HERE/"design.json").read_text())
    n=design["chains"]
    quant=student.isf(.05/(2*18),n-1)
    report={"critical":float(quant),"boxes":{}}
    with np.load(HERE/"frames.npz",allow_pickle=False) as frames:
        for l in design["sides"]:
            data=frames[str(l)]
            assert data.shape==(n,design["frames"],2,5,3)
            assert np.max(np.abs(data[:,:,0,2:]-data[:,:,1,2:]))<3e-14
            chains=data.mean(axis=1)
            differences=chains[:,:,:-2]-2*chains[:,:,1:-1]+chains[:,:,2:]
            floor=4*sin(pi/l)**2
            first=np.array([2.,-2.,0.])
            second=np.array([6.,-8.,2.])
            target=second-(floor+.5)*first
            means={}
            for k in range(3):
                arr=differences[:,:,k,:]
                stats={}
                for name,coeff in (("first",first),("excess_half",target)):
                    values=arr@coeff
                    avg=values[:,0].mean()
                    se=values.std(axis=0,ddof=1)/sqrt(n)
                    pad=4e-9*np.abs(coeff).sum()
                    stats[name]={"mean":float(avg),"se":float(se[0]),"legacy_se":float(se[1]),
                                 "lower":float(avg-quant*se[0]-pad),"upper":float(avg+quant*se[0]+pad),
                                 "cold":float(values[::2,0].mean()),"hot":float(values[1::2,0].mean())}
                q1=stats["first"]["mean"]
                stats["descriptive_ratio"]=(float((arr[:,0]@second).mean()/q1) if q1>0 else None)
                means[str(k+2)]=stats
            report["boxes"][str(l)]={"floor":floor,"lags":means}
    return report

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write",type=Path)
    args=parser.parse_args()
    results=compute()
    if args.write:
        args.write.write_text(json.dumps(results,indent=2)+"\n")
    else:
        assert json.loads((HERE/"report.json").read_text())==results
    for side,box in results["boxes"].items():
        for lag,row in box["lags"].items():
            print(side,lag,*(tuple(round(row[name][k]*1e6,4) for k in ("lower","upper","se","legacy_se")) for name in ("first","excess_half")))

