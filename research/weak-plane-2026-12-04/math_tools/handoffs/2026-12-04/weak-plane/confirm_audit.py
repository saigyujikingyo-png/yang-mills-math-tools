"""Frozen independent two-time numerators and the costs on their own thermal circle."""
import argparse
import json
from math import sqrt
from pathlib import Path
import numpy as np
from scipy.stats import t as student
from audit import corrected_fraction, means, angle
from directions import schur

HERE = Path(__file__).resolve().parent

def analyze_case(data, names, side):
    x = data.mean(axis=1)
    alpha = (244 if side == 4 else 232) / 4096
    get = lambda name: x[:, names.index(name)]
    weak = lambda label: get(label+"2")-alpha*get(label+"1")
    d = get("D22")-2*alpha*get("D12")+alpha**2*get("D11")
    m, q = weak("M"), weak("Q")
    gram = x[:, [names.index("W"+s) for s in ("MM","MQ","QQ")]]
    # Worst-case transfer correction on the same box, applied to primitive moments.
    s = (.43 if side==4 else .27)**((288-4)//(8 if side==4 else 6))
    target_norm = (1+alpha)*2*sqrt(side**3)
    rows = {}
    for label, c, v, gnorm in (("Q",q,np.array([0.,1.]),2.641*side),
                               ("Q+7M/16",q+(7/16)*m,np.array([7/16,1.]),(2.641+7/8)*side)):
        p = np.array([v[0]**2,2*v[0]*v[1],v[1]**2])
        w = gram@p
        mir = x[:,[names.index("Hmirror"+s) for s in ("MM","MQ","QQ")]]@p
        cm,dm,wm,hm = map(means,(c,d,w,mir))
        vals = {}
        for b in (2,1):
            err = 2*s if b==1 else 0.
            cu = max(0.,abs(cm[0])-4*cm[1]-1e-9-err*gnorm*target_norm)
            du = dm[0]+4*dm[1]+1e-9+err*target_norm**2
            wu = wm[0]+4*wm[1]+1e-9+err*gnorm**2
            lower = cu**2/(du*wu) if du>0 and wu>0 else 0.
            vals["circle" if b==2 else "vacuum"] = {
                "abs_C_lower":cu,"D_upper":du,"W_upper":wu,"raw_lower":lower,
                "corrected_increment":corrected_fraction(lower,side,b),
                "risk_upper_working":float(6*student.sf(4,len(c)-1))+(0.015 if b==1 else 0.)}
        wl=wm[0]-4*wm[1]-1e-9
        ht=max(0.,hm[0]+4*hm[1]+1e-9)
        rows[label]={"C":cm,"D":dm,"W":wm,"Hmirror":hm,**vals,
                     "direct_circle_mirror_lower":angle(vals["circle"]["raw_lower"],ht/wl) if wl>0 else 0.}
    return {"side":side,"chains":len(x),"frames":data.shape[1],"alpha":alpha,"words":rows,
            "Q_net_after_M":schur(np.column_stack((m,q)),gram),
            "means":x.mean(0).tolist(),"covariance_of_means":(np.cov(x,rowvar=False)/len(x)).tolist()}

def result():
    with np.load(HERE/"confirm.npz",allow_pickle=False) as arc:
        names=list(arc["columns"])
        assert arc["data"].shape==(2,48,64,len(names))
        return {"columns":names,"boxes":[analyze_case(a,names,l) for a,l in zip(arc["data"],(4,6),strict=True)]}

def compare(actual,expected):
    if isinstance(expected,dict):
        assert actual.keys()==expected.keys()
        for k,v in expected.items(): compare(actual[k],v)
    elif isinstance(expected,list):
        assert len(actual)==len(expected)
        for a,b in zip(actual,expected): compare(a,b)
    elif isinstance(expected,(int,float)):
        np.testing.assert_allclose(actual,expected,rtol=2e-10,atol=2e-18)
    else: assert actual==expected

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--write",type=Path);opt=p.parse_args()
    data=result()
    if opt.write:
        with opt.write.open("x") as f: json.dump(data,f,indent=2,allow_nan=False)
    else: compare(data,json.loads((HERE/"confirmation.json").read_text()))
    for row in data["boxes"]:
        for name,r in row["words"].items():
            print(row["side"],name,r["C"],r["D"],r["W"],r["circle"],r["vacuum"],r["direct_circle_mirror_lower"])
        print("Q net of raw M",row["Q_net_after_M"])
