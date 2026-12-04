"""Two-neighbor prediction for every two-time wave on the original 21-margin event."""
from fractions import Fraction as F
from itertools import product
import json
from pathlib import Path

HERE=Path(__file__).resolve().parent
WEIGHTS={4:[F(1,4),F(1,2),F(1,4)],6:[F(1,6),F(1,3),F(1,3),F(1,6)]}
COS={4:[1,0,-1],6:[1,F(1,2),F(-1,2),-1]}


def quadratic_bounds(a,b,d,sign,left,right):
    # Coefficients are (s, sign*(1-s)); cross term 2*b*s*sign*(1-s).
    h=a-2*sign*b+d
    v=2*sign*b-2*d
    def value(s):return (h*s+v)*s+d
    vals=[value(left),value(right)]
    if h:
        at=-v/(2*h)
        if left<at<right:vals.append(value(at))
    return min(vals),max(vals)


def intervals(data):
    return {k:[[F.from_float(x) for x in row] for row in data[k]] for k in ("low","high","mean")}


def check_cover(side,data,target):
    lo,hi=data["low"],data["high"]
    weights=WEIGHTS[side];cos=COS[side]
    def one(sign,left,right,depth):
        lower=[];upper=[]
        for j in range(len(weights)):
            low=quadratic_bounds(lo[0][j],(lo if sign>0 else hi)[1][j],lo[2][j],sign,left,right)[0]
            high=quadratic_bounds(hi[0][j],(hi if sign>0 else lo)[1][j],hi[2][j],sign,left,right)[1]
            lower.append(max(F(0),low));upper.append(high)
        good=any(x>0 for x in lower)
        for vertex in product(*zip(lower,upper)):
            if not good:break
            mass=[w*x for w,x in zip(weights,vertex)]
            norm=sum(mass); cost=sum(w*s*s for w,s in zip(mass,cos))
            cross=sum(w*s for w,s in zip(mass,cos))
            good=norm>0 and cost>=0 and (1-target)*norm*cost>=cross*cross
        if good:return [depth]
        if depth>=28:raise AssertionError((side,sign,left,right))
        mid=(left+right)/2
        return one(sign,left,mid,depth+1)+one(sign,mid,right,depth+1)
    depths=one(1,F(0),F(1),0)+one(-1,F(0),F(1),0)
    return dict(lower=str(target),intervals=len(depths),maximum_depth=max(depths),
                vertices=len(depths)*2**len(weights))


def periodic_model(side,data):
    # Positive reversible Gaussian AR modes on the same 288-layer time circle.
    m=data["mean"];x=F(1,41 if side==4 else 39);energy=[]
    for j,w in enumerate(WEIGHTS[side]):
        a,b,c=[row[j] for row in m]
        if j+1==len(WEIGHTS[side]):
            nodes=[(x,a)]
        else:
            u=b/a;y=F(1,128);z=(c/a-y*u)/(u-y)
            assert 0<y<u<z<1
            nodes=[(y,a*(z-u)/(z-y)),(z,a*(u-y)/(z-y))]
        moment=[sum(weight*(p**n+p**(286-n)) for p,weight in nodes) for n in range(3)]
        assert all(data["low"][n][j]<moment[n]<data["high"][n][j] for n in range(3))
        e=x*x*moment[0]-2*x*moment[1]+moment[2]
        assert e>0
        if j+1==len(WEIGHTS[side]):assert e==a*x**284*(1-x*x)**2
        energy.append(e)
    norm=sum(w*y for w,y in zip(WEIGHTS[side],energy))
    reciprocal=sum(w/y for w,y in zip(WEIGHTS[side],energy))
    # One small mode already yields the reported upper bound and avoids
    # float underflow. The actual value was calculated with fractions.
    upper=energy[-1]/(WEIGHTS[side][-1]*norm)
    assert 1/(norm*reciprocal)<=upper<F(1,10**440)
    exponent=0
    while upper<F(1,10**(exponent+1)):exponent+=1
    return dict(time_direction=[str(-x),"1"],full_line_upper=f"1e-{exponent}",
                verified_original_moments=3*len(energy))


def calculate():
    src=json.loads((HERE.parent/"spatial-prediction/report.json").read_text())
    result={}
    for side,target in ((4,F(114,1000)),(6,F(32,100))):
        data=intervals(src[str(side)])
        result[str(side)]=dict(near=check_cover(side,data,target),control=periodic_model(side,data))
    return result


if __name__=="__main__":print(json.dumps(calculate(),indent=2))
