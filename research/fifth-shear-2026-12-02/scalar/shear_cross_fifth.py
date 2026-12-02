"""An exterior fifth-lag test at opposite corners of the original Wilson box."""
import argparse
from fractions import Fraction as F
import gzip
import json
from pathlib import Path

import numpy as np
from scipy.stats import t as student

from .shear_displaced_cert import ZERO, crossed_fifth
from .shear_displaced_loop_row import compile_terms, termwise_bounds
from .shear_displaced_scores import DATA, column, load


Z=(2,2,2)
TICKS=10**7


def terms(data):
    readings={"C5_origin":column(data[5],ZERO),"C1_opposite":column(data[1],Z),
              "C0_origin":column(data[0],ZERO),"C4_opposite":column(data[4],Z)}
    a=2*(readings["C5_origin"]-readings["C1_opposite"])
    b=readings["C0_origin"]-readings["C4_opposite"]
    return readings,a,b


def analyze_cross(folder):
    geometry=crossed_fifth()
    train,train_frames=load(folder/"cross5-train.json")
    test,test_frames=load(folder/"cross5-test.json")
    _,a0,b0=terms(train)
    assert b0.mean()>0
    ticks=int(np.rint(TICKS*a0.mean()/(2*b0.mean())))
    u=ticks/TICKS
    raw,a,b=terms(test)
    score=u*a-u*u*b
    critical=float(student.ppf(1-.05/6,len(score)-1))
    def interval(samples):
        center=float(samples.mean())
        err=float(samples.std(ddof=1)/np.sqrt(len(samples)))
        return {"mean":center,"chain_se":err,"working":[center-critical*err,center+critical*err]}
    ia,ib,iscore=map(interval,(a,b,score))
    lo,hi=ia["working"]
    bmin,bmax=ib["working"]
    assert bmin>0
    amin=max(lo,-hi,0.0)
    return {"geometry":geometry,"training":[len(a0),train_frames],"test":[len(a),test_frames],
            "ruler_over_1e7":ticks,"training_linear_mean":float(a0.mean()),
            "training_quadratic_mean":float(b0.mean()),"reading_means":{k:float(v.mean()) for k,v in raw.items()},
            "linear":ia,"quadratic":ib,"frozen_score":iscore,"working_directed_endpoints":6,
            "optimal_score_working":[max(0.,iscore["working"][0],amin**2/(4*bmax)),
                                     max(abs(lo),abs(hi))**2/(4*bmin)]}


def linear_row():
    return compile_terms({(5,ZERO):F(2),(1,Z):F(-2)})


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data",type=Path,default=DATA)
    parser.add_argument("--write-linear-row",type=Path)
    parser.add_argument("--verify-linear-row",type=Path)
    args=parser.parse_args()
    if args.write_linear_row or args.verify_linear_row:
        row=linear_row()
        contents=json.dumps(row,sort_keys=True,separators=(",",":")).encode()
        if args.write_linear_row:
            args.write_linear_row.write_bytes(gzip.compress(contents,mtime=0))
        if args.verify_linear_row:
            assert gzip.decompress(args.verify_linear_row.read_bytes())==contents
        print(json.dumps({"loop_terms":len(row["loop_terms"]),"bounds":termwise_bounds(row)}))
    else:
        print(json.dumps(analyze_cross(args.data),indent=2))
