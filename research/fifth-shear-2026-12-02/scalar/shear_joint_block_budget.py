"""Compare the 515-loop objective and the three Wilson block budgets on the same chains."""
from collections import defaultdict,deque
from fractions import Fraction as F
from itertools import permutations,product
import json
from math import ceil,floor
from pathlib import Path

import numpy as np
from scipy.stats import t as student

from .shear_block_face_replay import BOX,ROOT
from .wilson_shear_force_range import face_edges


PERIODS=(12,4,4,4)
ORIGIN=(0,0,0,0)
SITES=tuple(product(*(range(n) for n in PERIODS)))
DIRECTIONS=((0,1),(0,2),(0,3),(2,3),(1,3),(1,2))
ETA=F(184528125,111889600832)
TICKS=10**7


def block_geometry():
    all_faces={}
    incident=defaultdict(list)
    start=set()
    for point in SITES:
        for j,(a,b) in enumerate(DIRECTIONS):
            edges=face_edges(point,a,b,1,PERIODS)
            all_faces[(*point,j)]=edges
            for edge in edges:
                incident[edge].append(edges)
            if point==ORIGIN or (point==(1,0,0,0) and a):
                start.update(edges)
    distance=dict.fromkeys(start,0)
    queue=deque(start)
    while queue:
        e=queue.popleft()
        for edges in incident[e]:
            for edge in edges:
                if edge not in distance:
                    distance[edge]=distance[e]+1
                    queue.append(edge)
    assert len(start)==22 and len(distance)==3072
    return distance,{k:min(distance[e] for e in edges) for k,edges in all_faces.items()}


def symmetric(table):
    # The electric faces are based on time links, and the magnetic faces on slices.
    time=np.arange(12)
    avg=np.zeros_like(table)
    for p in permutations(range(3)):
        axes=[p.index(i) for i in range(3)]
        face=axes+[3+i for i in axes]
        transformed=table.transpose(0,1,*(2+i for i in axes),5,6)
        avg+=transformed.take(face,axis=-2).take(face,axis=-1)/6
    result=avg.copy()
    for i,j in product(range(6),repeat=2):
        reflected=(-time+int(j>=3)-int(i>=3))%12
        column=avg[...,i,j]
        result[...,i,j]=(column+column.take(reflected,axis=1))/2
    return result


def covariances(table,features,include_gram=True):
    coord=features[:,:4]
    directions=features[:,4]
    def cross(point,orientation):
        diff=(coord-point)%np.asarray(PERIODS)
        return table[:,*diff.T,orientation,directions]
    source=0.
    for i,coef in enumerate((2/3,-1/3,-1/3)):
        source+=coef*(cross(ORIGIN,i)-(cross(ORIGIN,i+3)+cross((1,0,0,0),i+3))/2)
    if not include_gram:
        return source
    shift=(coord[None,:,:]-coord[:,None,:])%np.asarray(PERIODS)
    gram=table[:,*shift.transpose(2,0,1),directions[:,None],directions[None,:]]
    return source,gram


def block_scores(train,held):
    _,distances=block_geometry()
    scores=[]
    products=[]
    fits=[]
    for radius in (1,2,3):
        available=np.array([k for k,d in sorted(distances.items()) if radius<d<=radius+2],dtype=int)
        cross=covariances(train,available,False).mean(0)
        chosen=np.argsort(-abs(cross),kind="stable")[:96]
        features=available[chosen]
        cross,gram=covariances(train,features)
        # Fix the training choices before reading the 32 validation chains.
        matrix=gram.mean(0)+.015*np.eye(len(features))
        ticks=np.rint(.70*TICKS*np.linalg.solve(matrix,cross.mean(0))).astype(int)
        coefficients=ticks/TICKS
        a,k=covariances(held,features)
        mixed=a@coefficients
        norm=np.einsum("i,cij,j->c",coefficients,k,coefficients)
        scores.append(2*mixed-norm)
        products.append((mixed,norm))
        fits.append({"radius":radius,"eligible":len(available),"features":features.tolist(),"ticks":ticks.tolist()})
    return np.array(scores).T,fits,products


def target_data():
    ref=json.loads((ROOT/"scalar/shear_opposite_confirm_results.json").read_text())
    cols=np.array([r["columns"] for r in ref["records"]])
    z0,z1,z4,z5,z6=cols[:,11:16].T
    c0,c1,c2,c5,c6=cols[:,16:21].T
    g=np.array([2*(c5-z1),2*(c6-z0)]).T
    gram=np.array([[c0+c2-z4-z6,2*(c1-z5)],[2*(c1-z5),2*(c0-z6)]]).transpose(2,0,1)
    return cols,g,gram


def analyze():
    with np.load(BOX/"block-face-pairs.npz",allow_pickle=False) as data:
        train=symmetric(data["train"].mean(axis=0,keepdims=True))
        held=symmetric(data["hold"])
        calibration=data["hold_calibration"]
    block,fits,products=block_scores(train,held)
    cols,g,G=target_data()
    maxerr=float(abs(calibration-cols[:,:6]).max())
    assert maxerr<1e-12
    th=np.array([5209,6449])/TICKS
    fixed=g@th-np.einsum("i,cij,j->c",th,G,th)/2
    radii=np.array([13,44,7])
    raw_budget=block@radii-float(ETA)*cols[:,0]
    residual=raw_budget-fixed
    # 5 joint matrix entries (two-sided), 3 block lower endpoints, budget before
    # and after the fixed row (lower), and the two-sided frozen row itself.
    tails=17
    crit=float(student.isf(.05/tails,len(block)-1))
    def endpoint(series):
        mean=float(np.mean(series))
        err=float(np.std(series,ddof=1)/np.sqrt(len(series)))
        return {"mean":mean,"chain_se":err,"lower":mean-crit*err,"upper":mean+crit*err}
    entries=[endpoint(x) for x in (g[:,0],g[:,1],G[:,0,0],G[:,0,1],G[:,1,1])]
    def outward(e):
        return (F(floor(e["lower"]*10**12),10**12),F(ceil(e["upper"]*10**12),10**12))
    (x,y,aa,ab,bb)=map(outward,entries)
    a,d=aa[0],bb[0]
    assert a>0 and d>0 and a*d>max(map(abs,ab))**2
    best=max((d*i*i-2*c*i*j+a*j*j)/(2*(a*d-c*c)) for i,j,c in product(x,y,ab))
    # A separate twelve-tail family: six one-sided fixed covariances/norms,
    # one anchor upper and both sides of each linear entry (four). The remaining
    # tail is left unspent. The Gram floor is deterministic. The norm of the
    # zero trial is also available if a training direction has the wrong sign.
    critical=float(student.isf(.05/12,len(block)-1))
    def end(x,direction):
        return float(x.mean()+direction*critical*x.std(ddof=1)/np.sqrt(len(x)))
    scaled=[]
    for mixed,norm in products:
        m,n=end(mixed,-1),end(norm,1)
        assert n>0
        scaled.append({"mixed_mean":float(mixed.mean()),"mixed_lower":m,"norm_upper":n,
                       "block_lower":max(0,m)**2/n})
    # The sign of the off-diagonal is not assumed: both exact Gram diagonals
    # have a deterministic floor in the original local shear metric. On this
    # separate event use that floor, avoiding any adaptive sign choice.
    from .shear_displaced_cert import covariance_floor
    gram_floor=float(2*covariance_floor()/3)
    increase=sum(max(abs(end(g[:,j],-1)),abs(end(g[:,j],1)))**2 for j in (0,1))/(2*gram_floor)
    anchor_upper=end(float(ETA)*cols[:,0],1)
    b=endpoint(raw_budget)
    return {"block_fits":fits,"block_lower_statistics":[endpoint(v) for v in block.T],
            "ruler_from_515":[5209,6449],"near_anchor_mean":float(ETA)*float(cols[:,0].mean()),
            "before_515":b,"after_515":endpoint(residual),"fixed_row":endpoint(fixed),
            "entries":dict(zip(("g1","g2","G11","G12","G22"),entries)),
            "maximum_circle_score_upper":str(best),"maximum_circle_score_upper_approx":float(best),
            "budget_after_optimal_circle_lower":b["lower"]-float(best),"directed_endpoints":tails,
            "validation_chains":len(held),"largest_archived_raw_difference":maxerr,
            "scaled_projection":{"separate_directed_budget":12,"used_directions":11,
                    "per_radius":scaled,"anchor_upper":anchor_upper,
                    "max_gain_with_strict_gram_floor":increase,
                    "weighted_residual_lower":sum(s["block_lower"]*r for s,r in zip(scaled,radii))-anchor_upper-increase}}


if __name__=="__main__":
    print(json.dumps(analyze(),indent=2))
