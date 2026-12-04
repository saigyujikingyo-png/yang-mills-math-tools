"""Rational certificates for rank, partition gains and admissible zero responses."""
from fractions import Fraction as F
from itertools import product

import numpy as np
from scipy.optimize import linprog


def determinant(a,b,c):
    return sum(c[j]*(a[(j+1)%3]*b[(j+2)%3]-a[(j+2)%3]*b[(j+1)%3]) for j in range(3))


def circular_controls():
    nodes=[F(1,64),F(1,16),F(1,4)]
    r=[[(x**j+x**(288-j))/(1+x**288) for j in (1,2,3)] for x in nodes]
    zero=[F(0)]*3
    scale=F(1,10)
    a,b,additional=r
    hit=[(x+y)/2 for x,y in zip(a,additional)]
    miss=[(x-y)/2 for x,y in zip(a,additional)]
    assert [x+y for x,y in zip(hit,miss)]==a
    assert determinant(a,b,hit)==determinant(a,b,additional)/2
    assert determinant(a,b,[scale*z for z in additional])>0 and determinant(a,b,zero)==0
    # Independent angular sign and the independent copy have the same variance.
    g_cost=(1+1)*scale**2
    assert g_cost==F(1,50)
    checked=0
    for u,v,x,y in product(range(1,7),range(1,7),range(-4,5),range(-4,5)):
        a,b,p,q=map(F,(u,v,x,y))
        assert p*p/a+q*q/b-(p+q)**2/(a+b)==(b*p-a*q)**2/(a*b*(a+b))
        checked+=1
    return dict(partition_identities=checked,period=288,nonzero_det=float(scale*determinant(*r)),
                blind_det=0,raw_marked_cost=str(g_cost))


def relaxed_blind(box,side):
    """Find a common null direction in all signed response margins, then verify exactly."""
    c=[F(n,4096) for n in ((13,-842,4096) if side==4 else (17,-659,4096))]
    # Ten free coordinates, first two columns of five independent response rows.
    labels=["low_CM","low_CB","high_CM","high_CB","Cg"]
    I=np.eye(10,dtype=int)
    rows={}
    for i,name in enumerate(labels):
        left,right=I[2*i].tolist(),I[2*i+1].tolist()
        rows[name]=[left,right,[-c[0]*a-c[1]*b for a,b in zip(left,right)]]
    sign=[[a-b for a,b in zip(h,l)] for h,l in zip(rows["high_CM"],rows["low_CM"])]
    forms={}
    for name,vs in rows.items():
        for j,x in enumerate(vs):
            forms[name+str(j+1)]=x
        forms[name+"c"]=[0]*10
    forms["Csc"]=[0]*10
    for tag,vs in (("Cg",rows["Cg"]),("Cs",sign)):
        for i,j in ((0,1),(1,2)):
            forms[f"{tag}{j+1}minus{i+1}"]=[b-F(a,20) for a,b in zip(vs[i],vs[j])]
    names=list(forms)
    bounds=[[F.from_float(float(box["rows"][k][s])) for s in ("lo","hi")] for k in names]
    a=np.array([forms[k] for k in names],dtype=float)
    lo,hi=np.array(bounds,dtype=float).T
    span=hi-lo
    # Scale the inequalities first so the LP's feasibility tolerance has no bearing
    # on small endpoint units. Acceptance below uses only exact rationals.
    matrix=np.vstack((a/span[:,None],-a/span[:,None]))
    matrix=np.column_stack((matrix,np.ones(len(matrix))))
    result=linprog([0]*10+[-1],A_ub=matrix,b_ub=np.r_[hi/span,-lo/span],
                   bounds=[(None,None)]*10+[(None,1/2)],method="highs")
    if not result.success or result.x[-1]<=0:
        return dict(certified=False)
    point=[F(round(x*10**13),10**13) for x in result.x[:10]]
    vals=[sum(x*y for x,y in zip(forms[k],point)) for k in names]
    if not all(l<x<h for x,(l,h) in zip(vals,bounds)):
        return dict(certified=False)
    # Also produce zeroes in the separately budgeted two-wall rows if feasible.
    # e+o=g is the same observation. Keep their scores and covariances shared.
    etas=[F(j,256) for j in range(257)]
    two=box["two"]["rows"]
    gv=[sum(x*y for x,y in zip(row,point)) for row in rows["Cg"]]
    possible=[]
    for s in etas:
        ok=True
        for label,w in (("e",s),("o",1-s)):
            for j,z in zip(("1","2","3","c"),gv+[F(0)]):
                target=two["C"+label+j]
                ok &= F.from_float(float(target["lo"]))<w*z<F.from_float(float(target["hi"]))
        if ok:possible.append(s)
    return dict(certified=True,forms=len(names),coordinates=[str(x) for x in point],
                inner_fraction=float(min(min(v-l,h-v)/(h-l) for v,(l,h) in zip(vals,bounds))),
                common_two_wall=bool(possible),even_fraction=str(possible[len(possible)//2]) if possible else None)
