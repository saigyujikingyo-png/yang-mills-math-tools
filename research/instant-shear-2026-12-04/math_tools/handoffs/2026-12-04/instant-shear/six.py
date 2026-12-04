"""Check a common response table inside both original six-box joint ellipsoids."""
from fractions import Fraction as F
from pathlib import Path
import json
import sys

import numpy as np
import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"stratified-audit"))
import extended


def radius_squared(folder, rows):
    with np.load(HERE.parent/folder/"frames.npz",allow_pickle=False) as source:
        chains=source["frames"][1,:,:,:12]
    n=len(chains)
    assert n==32
    vals=sp.Matrix([[sp.Rational(sum(map(lambda x:F(float(x)),chain[:,j]))/len(chain))
                     for j in range(12)] for chain in chains])
    mean=sp.ones(1,n)*vals/n
    centered=vals-sp.ones(n,1)*mean
    cov=centered.T*centered/(n*(n-1))
    det=cov.det(method="domain-ge")
    assert det>0
    e=sp.Matrix([x for row in rows for x in row])-mean.T
    aug=cov.row_join(e).col_join(e.T.row_join(sp.zeros(1)))
    return -aug.det(method="domain-ge")/det


def run():
    doc=json.loads((HERE/"six-witness.json").read_bytes())
    wave=tuple(map(F,doc["wave"]))
    assert wave==(F(1,256),-F(11,64),F(1))
    extended.WAVE=wave
    history=extended.upstream()
    tables=[json.loads(f.read_bytes())["boxes"] for f in extended.joint.FILES]
    forms=extended.build(6,history,history.sources(),tables)
    coeff=list(map(F,doc["first_two_columns"]))
    assert len(coeff)==26
    _,slack=extended.verify(forms,coeff[:18])
    def row(x):
        return [*x,-sum(a*b for a,b in zip(x,wave))]
    table=[row(coeff[i:i+2]) for i in range(0,26,2)]
    b,m=table[:2]
    bare=[m,[x-3*y/8 for x,y in zip(b,m)],table[9],table[10]]
    wind=[m,b,table[11],table[12]]
    a=radius_squared("conditional-shear",bare)
    c=radius_squared("innovation41",wind)
    assert a<49 and c<64 and all(sum(x*y for x,y in zip(r,wave))==0 for r in table)
    assert b[0]*m[1]!=b[1]*m[0]
    read=lambda sub: json.loads((HERE.parent/sub/"report.json").read_text(),parse_float=F)
    adj=read("conditional-shear")["experiment"]["6"]["primary"]["interval"]
    assert adj[0]<0<adj[1]
    ref=read("innovation41")["boxes"]["6"]
    assert ref["Gc"]["lo"]<0<ref["Gc"]["hi"] and ref["primary"]["hi"]>0
    pulse=(F(17,4096),-F(659,4096),F(1))
    for label,r in zip("MBQh",wind):
        tests=[*(zip("123",r)),("c",0)]
        if label in "MB":
            tests.append(("p",sum(i*j for i,j in zip(pulse,r))))
        for name,val in tests:
            edge=ref["rows"][f"R_{label}{name}"]
            assert edge["lo"]<val<edge["hi"]
    return dict(history_distinct=len(forms)-32,min_relative_slack=float(slack),
                first12_distance2=float(a),second12_distance2=float(c),
                common_rank=2,common_null=doc["wave"])
if __name__=="__main__":
    print(json.dumps(run(),indent=2))
