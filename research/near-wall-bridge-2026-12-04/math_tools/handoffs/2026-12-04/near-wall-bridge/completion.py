"""A single, exact six-box linear response table in the three archived sets of constraints."""
import argparse
from fractions import Fraction as F
import json
import sys

from scipy.optimize import linprog
from matrix import DAY, HERE, original

sys.path.insert(0,str(DAY/"bent-shear"))
import history as folded


def row3(pair):
    return [*pair,-sum(x*y for x,y in zip(folded.WAVE,pair))]


def fit(forms,fixed):
    # The first four coordinates are fixed to the rational 12-dimensional
    # ellipsoid witness. Search is only used to propose the other 14.
    a,b=[],[]
    scale=F(1,10000)
    for row,lo,hi in forms:
        price=sum(x*y for x,y in zip(row,fixed))
        width=hi-lo
        free=[float(x*scale/width) for x in row[4:]]
        a.extend((free+[1],[-y for y in free]+[1]))
        b.extend((float((hi-price)/width),float((price-lo)/width)))
    opt=linprog([0]*len(free)+[-1],A_ub=a,b_ub=b,
                bounds=[(None,None)]*len(free)+[(None,.5)],method="highs")
    assert opt.success and opt.x[-1]>.01
    return [F(round(x*10**14),10**18) for x in opt.x[:-1]]


def calculate(record=False):
    mod,archive,history,objects,inputs=folded.previous()
    forms=mod.build(6,history,objects,inputs)
    info=json.loads((DAY/"innovation41/report.json").read_text(),parse_float=F)["boxes"]["6"]
    witness=original.six_witness(original.read_chains()[1],info)
    m,b,q,h=[[F(x) for x in row] for row in witness["response_matrix"]]
    fixed=[*b[:2],*m[:2]]
    saved=HERE/"completion.json"
    if record:
        free=fit(forms,fixed)
        with saved.open("x") as f:
            json.dump([str(x) for x in free],f,indent=2)
            f.write("\n")
    free=list(map(F,json.loads(saved.read_text())))
    absolute,relative=mod.verify(forms,fixed+free)
    assert archive["volumes"]["6"]["distinct_signed_margins"]==len(forms)-32==94

    rows=json.loads((DAY/"bent-shear/report.json").read_text())["boxes"]["6"]["rows"]
    G=row3([F(round(rows["CG"+str(i)]["mean"]*1e12),10**12) for i in (1,2)])
    checks={}
    for name,values in (("B",b),("M",m),("G",G)):
        for i in range(3):
            checks["C"+name+str(i+1)]=values[i]
        checks["C"+name+"s"]=checks["L"+name+"s"]=sum(x*y for x,y in zip(values,folded.WAVE))
    checks["CQs"]=sum(x*(y+z) for x,y,z in zip(folded.WAVE,G,m))
    assert len(checks)==16
    for name,value in checks.items():
        assert F(rows[name]["lo"])<value<F(rows[name]["hi"]),name
    # r41: 12 individual signed entries, four null combinations, M/B on p6,
    # the prechosen Gc and one-sided Bc (the latter is a second budget on Bc).
    assert len(info["rows"])>18 and info["Gc"]["lo"]<0<info["Gc"]["hi"]
    assert info["primary"]["hi"]>0
    assert all(row==row3(row[:2]) for row in (m,b,q,h,G))
    return dict(old_distinct=94,folded_margins=16,winding_margins=20,
                margin_checks=130,old_min_absolute=float(absolute),old_min_fraction=float(relative),
                rank=2,ellipsoid_distance_squared=float(F(witness["distance_squared"])))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--record",action="store_true")
    print(calculate(p.parse_args().record))
