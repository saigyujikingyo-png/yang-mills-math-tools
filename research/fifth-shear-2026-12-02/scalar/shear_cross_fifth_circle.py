"""Validate the two-dimensional whole-circle shear space on the frozen training/holdout pair."""
import argparse
from fractions import Fraction as F
import gzip
import json
from pathlib import Path

import numpy as np
from scipy.stats import t as student

from .shear_cross_fifth import TICKS,Z
from .shear_crossed_midpoint import EVEN, OPPOSITE, exterior_and_projection, private_links, row
from .shear_displaced_cert import ZERO, covariance_floor
from .shear_displaced_loop_row import compile_terms
from .shear_displaced_scores import DATA,column,load


def matrix(folder,name):
    base=folder/f"cross5-{name}.json"
    extra=folder/f"cross6-{name}.json"
    inputs=[json.loads(p.read_text()) for p in (base,extra)]
    assert inputs[0]["design"]==inputs[1]["design"]
    assert [r["chain"] for r in inputs[0]["records"]]==[r["chain"] for r in inputs[1]["records"]]
    assert inputs[0]["frames"]==inputs[1]["frames"]
    a,_=load(base)
    b,_=load(extra)
    x=lambda t,w:column((a if t!=6 else b)[t],w)
    u=x(0,ZERO)-x(4,Z)
    v=x(2,ZERO)-x(6,Z)
    g=np.column_stack((2*(x(5,ZERO)-x(1,Z)),2*(x(6,ZERO)-x(0,Z))))
    gram=np.array([[u+v,2*(x(1,ZERO)-x(5,Z))],
                   [2*(x(1,ZERO)-x(5,Z)),2*(x(0,ZERO)-x(6,Z))]]).transpose(2,0,1)
    return g,gram,u,max(r["max_archived_error"] for r in inputs[1]["records"])


def analyze(folder):
    assert len(exterior_and_projection())==10
    assert private_links(set(EVEN))==12 and private_links(set(EVEN)|set(OPPOSITE))==18
    tau=covariance_floor()
    g0,G0,u0,e0=matrix(folder,"train")
    g,G,u,e=matrix(folder,"test")
    gram=G0.mean(axis=0)
    assert np.linalg.eigvalsh(gram)[0]>0
    ticks=np.rint(TICKS*np.linalg.solve(gram,g0.mean(axis=0))).astype(int)
    single=int(np.rint(TICKS*g0[:,0].mean()/(2*u0.mean())))
    t=single/TICKS
    theta=ticks/TICKS
    # Two target scores, the observed gain, two linear and three Gram entries.
    critical=student.ppf(1-.05/16,len(g)-1)
    def interval(samples):
        center=float(samples.mean())
        se=float(samples.std(ddof=1)/np.sqrt(len(samples)))
        return {"mean":center,"chain_se":se,"working":[center-critical*se,center+critical*se]}
    stats=[interval(x) for x in (g[:,0],g[:,1],G[:,0,0],G[:,0,1],G[:,1,1])]
    a,b,aa,ab,bb=(s["working"] for s in stats)
    floor=max(float(2*tau/3),min(aa[0],bb[0])-max(map(abs,ab)))
    mirror=interval(t*g[:,0]-.5*t*t*G[:,0,0])
    improved=interval(t*t*(u-G[:,0,0]/2))
    full=interval(g@theta-.5*np.einsum("i,cij,j->c",theta,G,theta))
    return {"training_rulers_over_1e7":ticks.tolist(),"single_ruler_over_1e7":single,
            "training_chains":len(g0),"test_chains":len(g),"lag6_archive_errors":[e0,e],
            "holdout_entries":dict(zip(("g1","g2","G11","G12","G22"),stats)),
            "same_ruler_mirror":mirror,"mirror_minus_one_side":improved,"full_score":full,
            "rounding_grid":TICKS,"working_directed_endpoints":16,"working_gram_eigenvalue_floor":floor,
            "best_two_direction_working":[max(0,full["working"][0],mirror["working"][0]),
                                         (max(map(abs,a))**2+max(map(abs,b))**2)/(2*floor)],
            "strict_mirror_gain_at_same_ruler":str(tau*F(single,TICKS)**2/3),
            "strict_gram_floor_in_metric_diag_1_2":str(2*tau/3)}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data",type=Path,default=DATA)
    p.add_argument("--write-row",type=Path)
    p.add_argument("--verify-row",type=Path)
    args=p.parse_args()
    result=analyze(args.data)
    if args.write_row or args.verify_row:
        ticks=result["training_rulers_over_1e7"]
        loops=compile_terms(row(*(F(i,TICKS) for i in ticks)))
        contents=json.dumps(loops,sort_keys=True,separators=(",",":")).encode()
        if args.write_row:
            args.write_row.write_bytes(gzip.compress(contents,mtime=0))
        if args.verify_row:
            assert gzip.decompress(args.verify_row.read_bytes())==contents
        result["frozen_loop_terms"]=len(loops["loop_terms"])
    print(json.dumps(result,indent=2))
