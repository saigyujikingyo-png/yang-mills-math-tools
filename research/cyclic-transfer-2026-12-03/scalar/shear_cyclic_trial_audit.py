"""Independent contraction of a fixed central trial, both in the exact pair and on Wilson chains."""
from fractions import Fraction as Q
from hashlib import sha256
from math import isclose, sqrt
from pathlib import Path
import json
import numpy as np
from scipy.special import stdtrit

HERE=Path(__file__).resolve().parents[1]/"math_tools/handoffs/2026-12-03/cyclic-transfer"


def contract(v):
    # First subtract the sign sector on each individual time slice.
    G=[v[3*i:3*i+3] for i in range(4)]
    A=v[19:23]
    def quadratic(i):
        mm,mr,rr=G[i]
        return 25*mm-30*mr+9*(rr-A[i])
    def mixed(i):
        mm,mr,rr=G[i]
        return (-5*mm-2*mr+3*(rr-A[i]))/64
    def jj(i):
        return (G[i][0]+2*G[i][1]+G[i][2])/4096
    B=-5*(v[12]-v[14])+3*(v[13]-v[15])-mixed(1)+mixed(2)
    H=quadratic(0)-quadratic(1)
    S=(v[14]+v[15]-v[16]-v[17])/32-jj(2)+jj(3)-v[18]/16
    angular=(A[2]-A[3])/4096
    test=(20000*B-H)/10**8
    return {"full":S+angular+test,"trial":test,"angular":angular,"response":B,"S":S,"cost":H}


def pair():
    a=json.loads((HERE/"pair.json").read_text())
    t=list(map(Q,a["nodes"]))+[Q(a["angular_node"])]
    u=Q(a["angular_mass"])
    data=[list(map(Q,r)) for r in a["base_gram"]]+[[0,0,u,0,0,0]]
    def m(k,j):
        return sum(z**k*r[j] for z,r in zip(t,data))
    v=([m(k,j) for k in range(4) for j in (0,1,2)]+
       [m(k,j) for k in (2,3,4) for j in (3,4)]+[m(4,5)]+[t[-1]**k*u for k in range(4)])
    result=contract(v)
    assert result["S"]==0
    q=Q(1,160000000)
    assert result["trial"]>q and result["full"]>q
    out={k:float(z) for k,z in result.items()}
    out["negative_corrected"]=float(result["full"]-q)
    out["positive_corrected"]=float(result["full"]+q)
    return out


def report():
    test=json.loads((HERE/"trial-report.json").read_text())
    path=HERE/"trial.npz"
    assert sha256(path.read_bytes()).hexdigest()==test["sha256"]
    with np.load(path,allow_pickle=False) as f:
        x=f["frames"]
        assert f["freeze"].item()==sha256((HERE/"trial-freeze.json").read_bytes()).hexdigest()
    assert x.shape==(72,64,2,23)
    errors=[]
    def check(x,y):
        errors.append(abs(float(x)-float(y)))
        assert isclose(float(x),float(y),rel_tol=8e-12,abs_tol=4e-17),(x,y)
    bases=[contract([Q(i==k) for i in range(23)]) for k in range(23)]
    limits=[256]*12+[1024]*6+[4096]+[256]*4
    risk={"full":.015,"trial":.006,"angular":.004,"cost":.010}
    for method in (0,1):
        obs=[contract([sum(map(Q.from_float,z))/64 for z in frame.T]) for frame in x[:,:,method]]
        for key,r in test["rows"].items():
            assert list(map(Q,r["weights"]))==[b[key] for b in bases]
            v=[z[key] for z in obs]
            avg=sum(v)/72
            se=sqrt(sum((y-avg)**2 for y in v)/(72*71))
            if not method:
                check(r["raw"],avg)
                check(r["raw_se"],se)
                continue
            check(r["mean"],avg)
            check(r["se"],se)
            check(r["cold"],sum(v[::2])/36)
            check(r["hot"],sum(v[1::2])/36)
            if key in risk:
                pad=sum(abs(b[key])*(Q(143,100)*Q(43,100)**27*n+Q(1,10**10)) for b,n in zip(bases,limits))
                check(r["pad"],pad)
                radius=float(pad)-stdtrit(71,risk[key]/2)*se
                check(r["lower"],float(avg)-radius)
                check(r["upper"],float(avg)+radius)
    rows=test["rows"]
    H,T=rows["cost"],rows["trial"]
    assert H["lower"]>0
    # Both endpoints are already paid for on this event. The one-dimensional
    # maximum is distinct from the full Dirichlet form.
    lo=5000*(T["lower"]+H["lower"]/1e8)
    hi=5000*(T["upper"]+H["upper"]/1e8)
    diff_lo=5000*(T["lower"]-H["upper"]/1e8)
    diff_hi=5000*(T["upper"]-H["lower"]/1e8)
    gain=max(0,diff_lo,-diff_hi)**2/H["upper"]
    result=pair()
    return {"rational_weight_checks":23*6,"statistic_checks":len(errors),"max_error":max(errors),
            "model":result,"pair_cost_in_working_interval":H["lower"]<=result["cost"]<=H["upper"],
            "response_interval":[lo,hi],
            "optimized_one_direction":[max(0,lo,-hi)**2/H["upper"],max(lo**2,hi**2)/H["lower"]],
            "improvement_over_frozen":gain,"full_after_improvement_lower":rows["full"]["lower"]+gain}


if __name__=="__main__":
    print(json.dumps(report(),indent=2))
