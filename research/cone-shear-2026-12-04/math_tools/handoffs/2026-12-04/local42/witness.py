"""An exact extension of the older six-box response table, with the new signed costs."""
from hashlib import sha256
from fractions import Fraction
import json
from math import comb
from pathlib import Path

import numpy as np
from sympy import Matrix, Rational as Q

from check import calculate

HERE = Path(__file__).resolve().parent
C = Matrix([Q(1,256), -Q(11,64), 1])
G = Matrix([-Q(6,5), 0, 1, 0])
WORDS = ("M", "B", "P", "h")


def pdef(matrix):
    # Sylvester's criterion with rational leading minors.
    assert matrix == matrix.T
    leading = [matrix[:n,:n].det() for n in range(1,matrix.rows+1)]
    assert all(v>0 for v in leading)
    return leading


def exact_distance(r):
    with np.load(HERE/"frames.npz", allow_pickle=False) as f:
        raw = f["frames"][...,:12]
    scale = max(float(v).as_integer_ratio()[1] for v in raw.flat)
    def integer(v):
        a,b = float(v).as_integer_ratio()
        return a*(scale//b)
    totals = [[sum(integer(v) for v in chain[:,j]) for j in range(12)] for chain in raw]
    total = [sum(col) for col in zip(*totals)]
    cols = list(zip(*[[24*v-s for v,s in zip(row,total)] for row in totals]))
    delta = [Fraction(int(v.p),int(v.q))*24*16*scale-s for v,s in zip(r,total)]
    gram = [[Fraction(sum(x*y for x,y in zip(a,b))) for b in cols] for a in cols]
    # Positive rational Gaussian-elimination pivots also verify invertibility.
    aug = [row+[x] for row,x in zip(gram,delta)]
    for i in range(12):
        pivot=aug[i][i]
        assert pivot>0
        aug[i]=[x/pivot for x in aug[i]]
        for j in range(12):
            if j!=i:
                a=aug[j][i]
                aug[j]=[x-a*y for x,y in zip(aug[j],aug[i])]
    return 24*23*sum(v*row[-1] for v,row in zip(delta,aug))


def read_witness():
    data=(HERE/"prior-six.json").read_bytes()
    assert sha256(data).hexdigest()=="cbb6cf508c6dda3dcdfa4605dd1490754b511f07606409f5bf23854693b32801"
    prior=json.loads(data)["previous_six"]
    base=Matrix([[Q(x) for x in row] for row in prior["response_matrix"]])
    assert all(v==0 for v in base*C) and Q(prior["distance_squared"])<64
    # Round ONLY the two new rows' first two coordinates, then impose the kernel exactly.
    new=[]
    for i,j in ((2356015,101689),(297347,20160)):
        a,b=Q(i,10**9),Q(j,10**9)
        new.append([a,b,-C[0]*a-C[1]*b])
    r=base[:2,:].col_join(Matrix(new))
    assert all(v==0 for v in r*C)
    assert r[:2,:2].det() == Q(prior["minor"]) > 0
    return r


def main():
    rows = calculate()["rows"]
    r=read_witness()
    w=Matrix([[167029,5507,194470,151],[5507,309926,5546,-1076],
              [194470,5546,244469,185],[151,-1076,185,225170]])/10**6
    h=w[:,3]*w[3,:]/w[3,3]
    d=Matrix([[226,12,5],[12,15,0],[5,0,8]])/10**6
    pdef(w)
    pdef(d)
    pdef(d-r.T*w.inv()*r)  # Every reader/source Cauchy inequality at once.
    pdef((w-h)[:3,:3])
    assert all(x==0 for x in (w-h)[3,:]) and h.rank()==1 and h.trace()>0
    vals={}
    for i,name in enumerate(WORDS):
        for j in range(3):
            vals[f"R_{name}{j+1}"]=r[i,j]
        vals["R_"+name+"c"]=(r*C)[i]
    for tag,matrix in (("W",w),("H",h)):
        for i in range(4):
            for j in range(i,4):
                vals[tag+"_"+WORDS[i]+WORDS[j]]=matrix[i,j]
        vals[tag+"_GG"]=(G.T*matrix*G)[0]
    for i in range(3):
        for j in range(i,3):
            vals[f"D_{i+1}{j+1}"]=d[i,j]
        vals[f"R_G{i+1}"]=(G.T*r)[i]
    vals["R_Gc"]=(G.T*r*C)[0]
    vals["D_c"]=(C.T*d*C)[0]
    assert vals.keys()==rows.keys()
    slack=[min(v-Q(rows[k]["lo"]),Q(rows[k]["hi"])-v) for k,v in vals.items()]
    assert min(slack)>0 and vals["D_c"]>0
    distance=exact_distance(r)
    assert 24<distance<Q(2401,100)
    x=Q(23,87)
    tail=sum(comb(11,i)*x**i*(1-x)**(11-i) for i in range(6,12))
    print("Six joint reader rows keep the same rank-two kernel c*.")
    print("All 49 new signed margins allow the same moment table; min absolute slack",float(min(slack)))
    print("New 12-dimensional T^2",float(distance)," < 64; ellipsoid single-box tail",float(tail))
    print("Trial D(c*)",str(vals["D_c"]),float(vals["D_c"]))


if __name__=="__main__":
    main()
