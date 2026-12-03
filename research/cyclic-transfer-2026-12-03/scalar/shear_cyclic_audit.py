"""Recompute chain means, working intervals and analytic angular bounds independently."""
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import isclose, sqrt
from pathlib import Path

import numpy as np
from scipy.special import stdtrit

HERE = Path(__file__).resolve().parents[1]/"math_tools/handoffs/2026-12-03/cyclic-transfer"


def independent():
    record = json.loads((HERE/"analysis.json").read_text())
    path = HERE/"validation.npz"
    assert sha256(path.read_bytes()).hexdigest() == record["sha256"]
    lock = HERE/"freeze.json"
    with np.load(path,allow_pickle=False) as obj:
        a = obj["frames"]
        assert obj["freeze"].item()==sha256(lock.read_bytes()).hexdigest()
    assert a.shape==(80,64,2,10)
    assert np.array_equal(a[:,:,0,7:],a[:,:,1,7:])
    rows = record["rows"]
    names = ("A0","A1","A2","A3","A4","b","r","cost","saved","score_square","time")
    # Units of 1/10000 for each tail, with zero denoting an unused endpoint.
    tails = {0:(15,15), 1:(20,20), 5:(Q(75,2),Q(75,2)), 6:(Q(75,2),Q(75,2)),
             7:(0,40), 8:(30,0), 10:(30,30)}
    assert sum(sum(t) for t in tails.values())+150==500
    beta = Q(2299188,10**6)
    edge = (3+6*beta)/2
    total = 32*edge
    cost = total**2+32*edge**2/Q(".2402907280")
    limits = [256]*5+[16*total,Q(97,2)*total,cost,cost,total**2]
    eps = Q(43,100)**27*Q(143,100)
    pads = [e*eps+Q(1,10**10) for e in limits]
    pads.append((9*pads[2]+12*pads[3]+4*pads[4])/32768)
    residuals = []
    def check(a,b):
        residuals.append(abs(float(a)-float(b)))
        assert isclose(float(a),float(b),abs_tol=2e-18,rel_tol=5e-12),(a,b)
    for method in (0,1):
        obs = [[sum(map(Q.from_float,t))/64 for t in frame.T] for frame in a[:,:,method]]
        for r in obs:
            r.append((9*r[2]+12*r[3]+4*r[4])/32768)
        for i,col in enumerate(zip(*obs)):
            m = sum(col)/80
            se = sqrt(sum((v-m)**2 for v in col)/(80*79))
            o = rows[names[i]]
            if not method:
                o = o["raw"]
            for label,z in (("mean",m),("se",se),("cold",sum(col[::2])/40),("hot",sum(col[1::2])/40)):
                check(o[label],z)
            if not method or i not in tails:
                continue
            check(o["pad"],pads[i])
            for sgn,tail,side in zip((-1,1),tails[i],("lower","upper")):
                if tail:
                    check(o[side],float(m)+sgn*(float(pads[i])-stdtrit(79,float(tail)/10000)*se))
                else:
                    assert side not in o
    def endpoint(key, sign):
        v = rows[key]["lower" if sign<0 else "upper"]
        return Q(v)+sign*Q(1,10**18)*max(1,abs(Q(v)))
    m0 = endpoint("A0",1)
    m1 = endpoint("A1",-1)
    hi1 = endpoint("A1",1)
    c = m1/m0
    direct = endpoint("time",1)
    assert 0<c<Q(11,1000) and Q(9,10)**8>Q(".43")
    assert Q(9,10)+2*c<1 and Q(9,10)**2+2*Q(9,10)*c+3*c*c<1
    delta = m0*c*c*(Q(3,2)+c)**2/8192
    response = m0*c*c*(1-c)/64
    energy = m0*c*c*(1-c*c)/8192
    bottom = m0*c*c*(Q(13,8)+3*c/2)/4096
    assert bottom==delta+energy
    boundD = endpoint("b",-1)**2/(4096*endpoint("cost",1))
    assert endpoint("b",-1)>0 and endpoint("r",-1)<0<endpoint("r",1)
    check(boundD,record["D_sym_lower"])
    check(delta,record["time_gain_lower"])
    # Let z=A3/A2. Use A2 <= A1*z and A4 >= A2*z^2.
    left,right = Q(0),Q(9,10)
    def gap(z):
        return hi1*z*(Q(3,2)+z)**2/8192-direct
    assert gap(left)<0<gap(right)
    for _ in range(100):
        z=(left+right)/2
        if gap(z)>0:
            right=z
        else:
            left=z
    assert gap(left)<=0<=gap(right)
    top=hi1*right*(Q(13,8)+3*right/2)/4096
    assert top < direct*Q(13,9) and bottom<top
    # Extremizer of the relaxed upper problem has mass hi1/z away from zero.
    assert hi1/left < endpoint("A0",-1)
    return {"corrected_statistics":len(residuals),"max_float_difference":max(residuals),
            "chain_means_rational":80*2*11,"support_upper":.9,"tangent":float(c),
            "same_event":{"abs_new_time_pairing_lower":float(response),
                "field_D_sym_lower":float(boundD), "time_increment_lower":float(delta),
                "angular_two_step_half_lower":float(energy), "joint_angular_lower":float(bottom),
                "joint_angular_upper":float(top), "upper_intersection":float(right),
                "saved_cost_fraction_lower":float(endpoint("saved",-1)/(endpoint("saved",-1)+endpoint("cost",1)))},
            "independence_check":{"same_Rademacher_noise_false_response":1,
                                   "opposite_independent_noise_response":sum(i*j for i in (-1,1) for j in (-1,1))/4}}


if __name__=="__main__":
    print(json.dumps(independent(),indent=2))
