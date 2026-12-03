"""Recover the two separate d=1 retrospective information ceilings for M,R."""
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import numpy as np
from scipy.linalg import eigvalsh
from scipy.stats import t as student

PARENT = Path(__file__).resolve().parents[1]/"math_tools/handoffs/2026-12-03"
TIME = PARENT/"spatial-tail/holdout.npz"
STATIC = PARENT/"source-bridge/source-bridge-frames.npz"
NAMES = ("MM","MR","RR")


def intervals(chains, family, pad):
    center=chains.mean(0)
    se=chains.std(0,ddof=1)/np.sqrt(len(chains))
    crit=float(student.isf(.035/(2*family),len(chains)-1))
    radius=crit*se+pad
    # Outward rounding precedes every exact PSD check.
    rect=[(F(int(np.floor(lo*1e12)),10**12),F(int(np.ceil(hi*1e12)),10**12))
          for lo,hi in zip(center-radius,center+radius)]
    return rect,{"whole_chains":len(chains),"center":center.tolist(),"SE":se.tolist(),
                 "critical":crit,"padding":pad,"intervals":[list(map(str,p)) for p in rect]}


def det(t):
    a,b,c=t
    return a*c-b*b


def sym(t):
    a,b,c=t
    return [[a,b],[b,c]]


def upper(k,g,rate):
    worst=0.
    min_det=None
    for vertex in product(*k,*g):
        K=vertex[:3]
        G=vertex[3:]
        q=[rate*a-4*b for a,b in zip(K,G)]
        assert K[0]>0 and det(K)>0 and q[0]>0 and det(q)>0
        cur=float(eigvalsh(np.asarray(sym(G),float)*4,np.asarray(sym(K),float))[-1])
        worst=max(worst,cur)
        min_det=det(q) if min_det is None else min(min_det,det(q))
    return {"qualified_rate":str(rate),"vertices":64,"minimum_exact_determinant":str(min_det),
            "largest_vertex_generalized_eigenvalue":worst}


def report():
    hashes=[sha256(p.read_bytes()).hexdigest() for p in (TIME,STATIC)]
    assert hashes==["d5682ffda173a2a12b9349c44b04a87f1dfedec59197d8ec87b312ed20c1ea8c",
                    "b9c42b56f6230df0b3983192a94b4247be59b6ad5104e1a78ceb3ba2802aaf51"]
    with np.load(TIME,allow_pickle=False) as d:
        time=d["frames"].mean(1)
    with np.load(STATIC,allow_pickle=False) as d:
        external=d["frames"][0].mean(1)[:,:3]
    tp=256*(.43**27+.43**28)+1e-11
    ep=2**16*(.43**33+.43**36)+1e-11
    time_groups=[time[:,[10*j,10*j+1,10*j+4]] for j in range(3)]
    result={"input_sha256":hashes,"primitive_order":list(NAMES),
            "denominators":{"word":"x^t G0 x","target":"||z||^2, projection fraction ||Pi_S z||^2/||z||^2"},
            "events":"Each budget is a separate retrospective .035 rectangle plus the same .015 S8. No pooling."}
    for family,rate in ((6,F(43,1000)),(12,F(23,500))):
        ranges={}
        fields={}
        for j in ((0,2) if family==6 else (0,1,2)):
            key="G"+str(j)
            ranges[key],fields[key]=intervals(time_groups[j],family,tp)
        obj=upper(ranges["G0"],ranges["G2"],rate)
        if family==12:
            ranges["E0"],fields["E0"]=intervals(external,family,ep)
            v={k:tuple(map(F,t.split())) for k,t in {
                "G0":".1675 .1796 .3896","G1":".0049 .0071 .0129",
                "G2":".000570 .000650 .001500","E0":".0778 .0798 .1434"}.items()}
            assert all(lo<=y<=hi for key in v for y,(lo,hi) in zip(v[key],ranges[key]))
            for t in (v["E0"],v["G1"],tuple(a-b for a,b in zip(v["G0"],v["E0"])),
                      tuple(a-b for a,b in zip(v["G1"],v["G2"]))):
                assert t[0]>0 and det(t)>0
            a,b,c=v["E0"]
            left=((v["G1"][0],v["G1"][1]),(v["G1"][1],v["G1"][2]))
            schur=[]
            for ix,(i,j) in enumerate(((0,0),(0,1),(1,1))):
                u,w=left[i]
                x,y=left[j]
                schur.append(v["G2"][ix]-(c*u*x-b*(u*y+w*x)+a*w*y)/(a*c-b*b))
            assert schur[0]>0 and det(schur)>0
            obj["zero_compatible_relaxed_z_color_witness"]={key:list(map(str,val)) for key,val in v.items()}
            obj["schur_det"]=str(det(schur))
        obj["coordinates"]=fields
        result[str(family)]=obj
    return result


if __name__=="__main__":
    print(json.dumps(report(),indent=2))
