"""Per-energy Schur capacity and a fourth, separate, retrospective test of the 61-state pair."""
from fractions import Fraction as Q
from hashlib import sha256
from math import comb
from pathlib import Path
import json
import numpy as np

BASE = Path(__file__).resolve().parents[1]/"math_tools/handoffs/2026-12-03"
HERE = BASE/"cyclic-transfer"
ATOMS = BASE/"column-wall-confirm/k2-atoms.json"
OLDER = BASE/"joint-field/validation.npz"


def load():
    assert sha256(ATOMS.read_bytes()).hexdigest() == "e9f226da7f598966fa9669a6d0b57b5e09dd31960bb477a3045f25fb275f13f9"
    spec = json.loads(ATOMS.read_text())
    x = list(map(Q, spec["eigenvalues"]))
    assert sorted(set(x)) == x
    return x, {s: [list(map(Q, row)) for row in mat] for s, mat in spec["grams"].items()}


def columns(x, mat):
    def m(j, k):
        return sum(z**k * row[j] for z, row in zip(x, mat))
    return ([m(j,k) for k in (3,4) for j in (3,4)]
            + [m(j,k) for k in (2,3) for j in (0,1,2)] + [m(5,k) for k in (3,4)])


def capacity(mat):
    # Remove an orthogonal sign component only from the RR diagonal at this eigenvalue.
    out = []
    for a,h,k,b,c,d in mat:
        det = a*d-b*b
        assert a>0 and det>0
        free = k-(d*h*h-2*b*h*c+a*c*c)/det
        assert 0 < free <= k
        assert (k-free)*det == d*h*h-2*b*h*c+a*c*c
        out.append(free)
    return out


def angular(x, caps, interval):
    low, high, lower, upper = interval
    low = max(low, Q(0))
    high = min(high, sum(caps))

    def fill(total, descending):
        result = Q(0)
        seq = list(zip(x,caps))
        for z,w in (seq[::-1] if descending else seq):
            amount = min(total,w)
            result += amount*z
            total -= amount
        assert total == 0
        return result

    result = {"caps": list(map(float,caps)), "A0_max": float(sum(caps)),
              "A1_max": float(sum(z*w for z,w in zip(x,caps))),
              "A0_deficit": float(max(Q(0),low-sum(caps))),
              "compatible_in_Gram_relaxation": False}
    if low <= high:
        lo,hi = fill(low,False),fill(high,True)
        result["A1_given_A0"] = list(map(float,(lo,hi)))
        result["compatible_in_Gram_relaxation"] = max(lo,lower) <= min(hi,upper)
    return result


def solve(cov, delta):
    mat = [r[:] + [z] for r,z in zip(cov,delta)]
    for i in range(len(delta)):
        assert mat[i][i] > 0
        mat[i] = [x/mat[i][i] for x in mat[i]]
        for j in range(len(delta)):
            if j == i:
                continue
            scale = mat[j][i]
            mat[j] = [a-scale*b for a,b in zip(mat[j],mat[i])]
    return [r[-1] for r in mat]


def fourth():
    assert sha256(OLDER.read_bytes()).hexdigest() == "2927ad22ecd72af3415c1fdef9566086e1e8588e17e1c9cbd11a58f261630e0b"
    with np.load(OLDER, allow_pickle=False) as f:
        raw = f["frames"][:,:,1,:12]
    assert raw.shape == (192,96,12)
    data = [[sum(map(Q.from_float,col))/96 for col in t.T] for t in raw]
    n = len(data)
    mean = [sum(col)/n for col in zip(*data)]
    cov = [[sum((row[i]-mean[i])*(row[j]-mean[j]) for row in data)/(n*(n-1))
            for j in range(12)] for i in range(12)]
    S = Q(43,100)
    pad = [(S**27+S**28)*a+Q(1,10**10) for a in [1024]*4+[256]*6+[4096]*2]
    return mean, cov, pad


def retrospective(point, stats):
    mean,cov,pad = stats
    diff = [x-y for x,y in zip(point,mean)]
    u = solve(cov,diff)
    assert all(sum(a*b for a,b in zip(row,u)) == z for row,z in zip(cov,diff))
    d = sum(a*b for a,b in zip(diff,u))
    loss = sum(abs(z)*eps for z,eps in zip(u,pad))
    lower = max(Q(0),d-loss)**2/d
    k = lower.numerator//lower.denominator
    # For n=192, p=12, Pr(T² >= k) = I_(191/(191+k))(90,6).
    z = Q(191,191+k)
    tail = sum(comb(95,j)*z**j*(1-z)**(95-j) for j in range(90,96))
    assert k>=54 and tail<Q(7,10**6)
    return {"distance_sq":float(d), "after_all_coordinate_pads_lower":float(lower),
            "integer_floor":k, "working_survival_upper":float(tail),
            "G2_MM_model":float(point[4]), "G2_MM_observed":float(mean[4]),
            "G2_MM_SE":float(cov[4][4])**.5}


def report():
    x,grams = load()
    c = {s:capacity(mat) for s,mat in grams.items()}
    c["common"] = [min(a,b) for a,b in zip(c["negative"], c["positive"])]
    r = json.loads((HERE/"analysis.json").read_text())["rows"]
    interval = [Q.from_float(r[name][side]) for name in ("A0","A1") for side in ("lower","upper")]
    # Enlarge the reporting box to allow rounding of the Student computation.
    interval = [t + Q((-1)**(i+1),10**12) for i,t in enumerate(interval)]
    stats = fourth()
    points = {s:columns(x,m) for s,m in grams.items()}
    assert points["positive"][:-1] == points["negative"][:-1]
    assert points["positive"][-1]-points["negative"][-1] == -Q(6,10**7)
    for s,p in points.items():
        val = 2*(p[0]+p[1]-p[2]-p[3])/64 - (p[4]+2*p[5]+p[6]-p[7]-2*p[8]-p[9])/4096-p[11]/16
        assert val == (1 if s=="positive" else -1)*Q(3,160000000)
    return {"cyclic_A0_A1_enlarged": list(map(float,interval)),
            "angular": {s:angular(x,cap,interval) for s,cap in c.items()},
            "retrospective_192x96_only": {s:retrospective(p,stats) for s,p in points.items()}}


if __name__ == "__main__":
    print(json.dumps(report(),indent=2))
