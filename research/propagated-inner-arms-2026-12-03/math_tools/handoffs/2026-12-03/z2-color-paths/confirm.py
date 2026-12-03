"""New-seed genuine propagated colour-score check. Reads no fitted held-out coefficients."""
from hashlib import sha256
import json
from math import sqrt
import numpy as np

from analyze import Rows, RULER_SHA, away, rootplus
from rows import E, FEATURES, HERE, bil, filehash, target


def validate(side, data, conf, upstream):
    au = Rows(data, side, risk=.02, budget=400)
    linear = np.array(conf["linear_endpoint"])
    rulers = np.array(conf["scorefit"])
    ends = [target(u) for u in upstream["u"]]
    def norm(xs):
        return au.curve(lambda x,y:bil("realnorm",x,y),xs)
    def ep(x,y):
        ax,ay=x@linear,y@linear
        return (bil("realnorm",x,y)-bil("realnorm",x,ay@E[:2])
                -bil("realnorm",ax@E[:2],y)+bil("endpoint",np.r_[ax,0.],np.r_[ay,0.]))
    def inspect(xs):
        lower = 0.
        for ell in [*np.eye(3), ((xs[0]+xs[1])/2)@rulers]:
            if not np.any(ell):
                continue
            cost = au.one(bil("score",ell,ell))
            jj = [au.one(bil("transfer",x,ell)) for x in xs]
            lo,hi = min(j["lo"] for j in jj),max(j["hi"] for j in jj)
            assert cost["hi"]>0
            lower = max(lower,away(lo,hi)**2/cost["hi"])
        nn = norm(xs)
        ee = au.curve(ep,xs)
        upper = min(nn["hi"],ee["hi"])
        if lower>upper: raise ValueError("incompatible held-out rows")
        return dict(true_color=[lower,upper],true_norm=nn,additive=ee)
    kthird = conf["third"]
    words = {a:inspect([x,x]) for a,x in
             [("PM",E[0]),("PR",E[1]),(FEATURES[kthird],E[kthird]),
              ("sum",E[0]+E[1]),("diff",E[0]-E[1])]}
    ranges = [words[k]["true_color"] for k in ("PM","PR","sum","diff")]
    a,b,p,m = ranges
    mag = sqrt(a[1]*b[1])
    cross = [max(-mag,(p[0]-m[1])/4,(p[0]-a[1]-b[1])/2,(a[0]+b[0]-m[1])/2),
             min(mag,(p[1]-m[0])/4,(p[1]-a[0]-b[0])/2,(a[1]+b[1]-m[0])/2)]
    assert cross[0]<=cross[1]
    # Every J in the componentwise rectangle is within ||radii||_2 of its midpoint.
    J = [[au.one(bil("transfer",E[i],e)) for e in np.eye(3)] for i in (0,1,kthird)]
    G = [[au.one(bil("score",e,f)) for f in np.eye(3)] for e in np.eye(3)]
    def mid_radius(entries):
        low,hi=[np.array([[w[k] for w in row] for row in entries]) for k in ("lo","hi")]
        return (hi+low)/2,(hi-low)/2
    gm,gr = mid_radius(G)
    jm,jr = mid_radius(J)
    top = np.linalg.eigvalsh(gm)[-1]+np.linalg.norm(gr,2)+1e-12
    matrix = {}
    for n in (2,3):
        sm = np.linalg.svd(jm[:n],compute_uv=False)[-1]
        rad = np.linalg.norm(jr[:n],2)+1e-12
        matrix[str(n)] = dict(smin_center=sm,radius=rad,score_cost_upper=top,
                              whole_true_gram_floor=max(0.,sm-rad)**2/top)
    pivot = next(v for v in conf["pivots"] if v["k"]==conf["third"])
    er = np.array(pivot["residual"])
    coverage=[]
    for fit in conf["fits"]:
        ss = [x@np.array(fit) for x in ends]
        rr = norm([x-s for x,s in zip(ends,ss)])
        sub = inspect(ss)
        lower = max(0.,sqrt(sub["true_color"][0])-rootplus(rr["hi"]))**2
        coverage.append(dict(fit=sub["true_color"],remainder=rr,full_floor=lower))
    tested = inspect(ends)
    schur = inspect([er,er])
    assert len(au.cache)<=400
    return dict(actual_validation_rows=len(au.cache),row_allowance=400,critical=au.crit,
                words=words,true_cross=cross,true_source=tested,score_cross_rows=J,
                score_cost_rows=G,matrix_certificate=matrix,schur=schur,coverage=coverage)


def report():
    assert filehash(HERE/"rulers.json")==RULER_SHA
    f=json.loads((HERE/"rulers.json").read_text())["boxes"]
    ref=json.loads((HERE/"reference.json").read_text())["boxes"]
    with np.load(HERE/"confirm.npz",allow_pickle=False) as z:
        assert z["design"].item()==filehash(HERE/"confirm-design.json")
        assert z["build"].item()==filehash(HERE/"build.py")
        assert z["source"].item()==sha256((HERE/"observe.cpp").read_bytes()+(HERE/"confirm.cpp").read_bytes()).hexdigest()
        assert tuple(z["ids"])==tuple(range(32))
        a=z["frames"]
    assert a.shape==(2,32,96,61) and np.isfinite(a).all()
    return {"confirm_sha256":filehash(HERE/"confirm.npz"),"boxes":{
        str(n):validate(n,data,f[str(n)],ref[str(n)]) for n,data in zip((4,6),a)}}


if __name__=="__main__":
    print(json.dumps(report(),indent=2,allow_nan=False))
