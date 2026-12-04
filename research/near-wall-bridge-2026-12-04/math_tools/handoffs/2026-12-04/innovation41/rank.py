"""Exact four-box rank, six-box witness and spatial share on the full 12-coordinate ellipsoids."""
import argparse
import ast
from array import array
from fractions import Fraction as F
from itertools import product
from math import comb, isqrt
import json
from pathlib import Path
import struct
import sys
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
K = F(64)
PAD = F(1,10**9)
WEIGHT = (382,14267,100000)
U = ((407,0,0),(-10145,26871,0),(53963,-188865,13708))
T = ((1,F(-526,10000),F(468,100000)), (0,1,F(-1865,10000)), (0,0,1))
LEFT = [[F(v,WEIGHT[i]) for v in row] for i,row in enumerate(U)]
RIGHT = [[F(v)*WEIGHT[j] for j,v in enumerate(row)] for row in T]
N=32


def sqrt_up(v):
    if v<0:raise ValueError("negative square")
    den=10**30
    return F(isqrt(v.numerator*den*den//v.denominator)+1, den)


def read_chains():
    with ZipFile(HERE/"frames.npz") as z, z.open("frames.npy") as inp:
        assert inp.read(6)==b"\x93NUMPY" and inp.read(2)==b"\x01\x00"
        size=struct.unpack("<H",inp.read(2))[0]
        header=ast.literal_eval(inp.read(size).decode("ascii"))
        assert header=={"descr":"<f8","fortran_order":False,"shape":(2,32,32,54)}
        out=[[],[]]
        for box in out:
            for i in range(32):
                buf=array("d")
                buf.frombytes(inp.read(32*54*8))
                if sys.byteorder!="little":buf.byteswap()
                box.append([[sum((F(buf[54*j+3*w+k]) for j in range(32)),F())/32
                            for k in range(3)] for w in range(4)])
    return out


def beta_tail_bound():
    # T² = 12*31/20 F_(12,20). Right tail is the exact I_x(10,6).
    x=F(31,31+K)
    ans=sum(comb(15,j)*x**j*(1-x)**(15-j) for j in range(10,16))
    assert ans<F(719,100000)
    return ans


def z1(r):
    t=s=F(1)
    for j in range(1,101):
        t*=r*r/(4*j*(j+1))
        s+=t
    ratio=r*r/(4*101*102)
    assert 0<ratio<1
    return s,s+t*ratio/(1-ratio)


def four_tree():
    b=F(2299188,10**6)
    s=4*b
    p=F(15,32)
    nu=z1(s)[0]**28/z1(s/p)[1]**30
    tagged=F(68703,10**131)
    assert nu>tagged and float(tagged)==6.8703e-127
    return tagged


def full_covariance(raw):
    # Prove all 12 coordinates have positive-definite sample covariance modulo a prime.
    prime=1000000007
    keyed=[[v.numerator*pow(v.denominator,-1,prime)%prime for row in block for v in row]
           for block in raw]
    pivots=[[ (k-y)%prime for k,y in zip(x,keyed[0])] for x in keyed[1:]]
    for j in range(12):
        k=next(i for i in range(j,len(pivots)) if pivots[i][j])
        pivots[j],pivots[k]=pivots[k],pivots[j]
        inv=pow(pivots[j][j],-1,prime)
        for i in range(j+1,len(pivots)):
            coef=pivots[i][j]*inv%prime
            pivots[i]=[(x-coef*y)%prime for x,y in zip(pivots[i],pivots[j])]


def six_witness(raw, box):
    c=(F(1,256),-F(11,64),F(1))
    p=(F(17,4096),-F(659,4096),F(1))
    coords=[[v for r in x for v in r] for x in raw]
    source=[[sum(t*z for t,z in zip(r,c)) for r in x] for x in raw]
    def avg(v):return sum(v,F())/N
    def cov(x,y):
        u,v=avg(x),avg(y)
        return sum((i-u)*(j-v) for i,j in zip(x,y))/(N*(N-1))
    columns=list(zip(*source))
    m=[avg(x) for x in columns]
    aug=[[cov(x,y) for y in columns]+[mx] for x,mx in zip(columns,m)]
    for j in range(4):
        dia=aug[j][j]
        assert dia>0
        aug[j]=[x/dia for x in aug[j]]
        for i in range(4):
            if i!=j:
                coef=aug[i][j]
                aug[i]=[x-coef*y for x,y in zip(aug[i],aug[j])]
    u=[row[-1] for row in aug]
    cost=sum(x*y for x,y in zip(m,u))
    assert 0<cost<K
    new=[avg(col)-sum(cov(col,v)*h for v,h in zip(columns,u)) for col in zip(*coords)]
    rr=[new[k:k+3] for k in range(0,12,3)]
    registered=box["rows"]
    slack=[]
    for name,row in zip(("M","B","Q","h"),rr):
        assert sum(t*x for t,x in zip(c,row))==0
        values=[*row,0]
        if name in ("M","B"):values.append(sum(t*x for t,x in zip(p,row)))
        for t,v in zip(("1","2","3","c","p"),values):
            interval=registered["R_"+name+t]
            slack.append(min(v-interval["lo"],interval["hi"]-v))
    assert box["primary"]["hi"]>0 and box["Gc"]["lo"]<0<box["Gc"]["hi"]
    assert min(slack)>0
    det=rr[0][0]*rr[1][1]-rr[0][1]*rr[1][0]
    assert det>0
    return dict(null=list(map(str,c)), response_matrix=[[str(x) for x in row] for row in rr],
                distance_squared=str(cost), distance_squared_float=float(cost), minor=str(det),
                min_signed_slack=float(min(slack)))


def estimate():
    raw,six=read_chains()
    full_covariance(raw)
    full_covariance(six)
    errs=[]
    exact=[]
    for i,l in enumerate(LEFT):
        row=[]
        values=[]
        for signs in product((-1,1),repeat=3):
            r=[sum(x*y for x,y in zip(row0,signs)) for row0 in RIGHT]
            y=[sum(l[a]*x[a][b]*r[b] for a in range(3) for b in range(3)) for x in raw]
            m=sum(y,F())/N
            se_sq=sum((t-m)**2 for t in y)/(N*(N-1))
            delta=sqrt_up(K*se_sq)+PAD*sum(map(abs,l))*sum(map(abs,r))
            row.append(abs(m-signs[i])+delta)
            values.append({"sign":signs,"mean":float(m),"radius_upper":float(delta)})
        errs.append(row)
        exact.append(values)
    tail=beta_tail_bound()
    q=max(map(max,errs))
    assert q<F(962,1000)
    sl=max(sum(x*x for x in row) for row in LEFT)
    tr=sum(sum(map(abs,row))**2 for row in RIGHT)
    sigma_sq=(1-q)**2/(sl*tr)
    eps=four_tree()
    # Uniform deterministic sup norms, independent of any additional numerical event.
    l=4
    bare_share=(1-q)**2/((72*l*l)*sl*tr*(12*l**3))
    # Second version uses the six W and six D entries of the preregistered confidence event.
    doc=json.loads((HERE/"report.json").read_text(),parse_float=F)
    rows=doc["boxes"]["4"]["rows"]
    rawlabels=("M","B","Q")
    timed=("1","2","3")
    def quad_upper(vec,prefix,labels):
        value=F(0)
        for i in range(3):
            for j in range(i,3):
                wt=vec[i]*vec[j]*(1 if i==j else 2)
                band=rows[prefix+"_"+labels[i]+labels[j]]
                value+=wt*(band["hi"] if wt>=0 else band["lo"])+abs(wt)*F(1,10**16)
        return value
    w=max(quad_upper(row,"W",rawlabels) for row in LEFT)
    source_upper=sum(sqrt_up(quad_upper(col,"D",timed)) for col in zip(*RIGHT))**2
    projected=(1-q)**2/(w*source_upper)
    return dict(box=4, readers=list(rawlabels), source_lags=[1,2,3],
        coordinate_model="12-dimensional Gaussian independent equilibrated whole-chain means, common covariance in each box",
        all_ellipsoid_readers=["M","B","Q","h"], n=32,df=[12,20],K=str(K),
        hotelling_single_box_tail_exact=str(tail), hotelling_two_box_failure_bound=float(2*tail),
        primitive_numerical_pad=str(PAD),U=U,T=[[str(x) for x in row] for row in T],weight=WEIGHT,
        transformed=exact, weighted_row_upper=[float(max(e)) for e in errs],
        max_row_upper=float(q),min_singular_squared_lower=float(sigma_sq),
        min_singular_lower_decimal="%.8g"%float(sigma_sq**F(1,2)),
        deterministic_reader_cost_and_source=True,
        projected_uniform_share_supnorm=float(bare_share),
        uniform_innovation_share_supnorm=float(2*eps*bare_share/3),
        reader_row_cost_upper=float(w),source_transformed_upper=float(source_upper),
        projected_uniform_share_measured=float(projected),
        uniform_innovation_share_measured=float(2*eps*projected/3),
        measured_canonical_margins=12,
        measured_failure_upper=float(2*tail+12*F(175,10000)/94),
        six_witness=six_witness(six,doc["boxes"]["6"]))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write",action="store_true")
    arg=p.parse_args()
    result=estimate()
    filename=HERE/"rank.json"
    data=json.dumps(result,indent=2,allow_nan=False)+"\n"
    if arg.write:
        with filename.open("x") as f:f.write(data)
    else:
        assert filename.read_text()==data
    print("four-box max normalized error row =",result["max_row_upper"])
    print("squared minimum singular value >=",result["min_singular_squared_lower"])
    print("all-source V/D, deterministic costs =",result["uniform_innovation_share_supnorm"])
    print("all-source V/D, measured costs =",result["uniform_innovation_share_measured"])
    print("nominal joint failure (measured variant) <=",result["measured_failure_upper"])
