"""Audit frozen Student inputs and derive homogeneous same-wave ceilings without pooling old intervals."""
from fractions import Fraction as Q
from math import sqrt, isclose
from pathlib import Path
import json
from scipy.special import stdtrit
from .shear_physical_refresh import HERE, read, DATA, digest


def check(data,side,record):
    n=36
    s,N,y=(Q(".43"),8,Q(".803728741")) if side==4 else (Q(".27"),6,Q(".698840310"))
    vals=[[[sum(map(Q.from_float,v))/64 for v in frame.T] for frame in chain] for chain in data.transpose(0,2,1,3)]
    raw=[[a for a in v[0]] for v in vals]
    layer=[[a for a in v[1]] for v in vals]
    regular=[[(7*x+y)/8 for x,y in zip(a,b)] for a,b in zip(raw,layer)]
    rows=record["rows"]
    checks=[]
    h=Q("16.795128")
    assert h==3+6*Q("2.299188")
    limits=[36*side**3]*12+[6*side**3*h]*3+[2*h*h/Q(".2402907280")]*2
    thermal=s**((288-26)//N)+s**(288//N)
    def same(x,y):
        assert isclose(float(x),float(y),rel_tol=5.e-12,abs_tol=1.e-16),(x,y)
        checks.append(abs(float(x)-float(y)))
    names=[f"W{2*i}" for i in range(12)]+["r1","r5","r9","cost","saving"]
    for i,(key,col) in enumerate(zip(names,zip(*regular))):
        m=sum(col)/n
        se=sqrt(sum((x-m)**2 for x in col)/(n*(n-1)))
        t=.00075 if i<12 else .002 if i!=15 else .003
        pad=thermal*limits[i]+Q(1,10**10)
        radius=float(pad)-stdtrit(n-1,t)*se
        for z,k in ((m,"mean"),(se,"se"),(sum(col[::2])/18,"cold"),(sum(col[1::2])/18,"hot"),
                    (sum(v[i] for v in raw)/n,"raw"),(sum(v[i] for v in layer)/n,"layered"),(pad,"pad")):
            same(z,rows[key][k])
        if i!=15:same(float(m)-radius,rows[key]["lo"])
        if i!=16:same(float(m)+radius,rows[key]["hi"])
    assert 12*15+3*40+30+20+150==500
    # Add a conservative rounding margin for the printed floats and the independently computed widths.
    high=lambda k:Q(rows[k]["hi"])+Q(1,10**12)
    low=lambda k:Q(rows[k]["lo"])-Q(1,10**12)
    w,W,X=low("W0"),high("W0"),high("W2")
    b=y*y
    assert 0<X<b*w and b*b<Q(3,5)
    # For x=P² on v, x^3(1-x²) and x(2-x²) increase up to b.
    u=X*b**3*(1-b*b)/(w-X*b*(2-b*b))
    assert 0<u<Q(str(record["P_z2"]["u"][1]))
    # Evaluate the least-squares residual at the optimizer of the endpoint model.
    p=X/(b*W)
    A=b**4
    B=1-b*b
    a=p*A*B/(1-p+p*B**2)
    assert 0<a<A/(1+B)
    upper=W*p*(1-p)*A*A/(1-p+p*B*B)
    assert upper==W*((1-p)*a*a+p*(A-a*B)**2)
    for k in range(201):
        t=Q(k,200)
        r=(t*b)**4-a*(1-(t*b)**2)
        assert r*r<=(1-t)*a*a+t*(A-a*B)**2
    low_r=low("r1")
    assert low_r>0
    diag=low_r**2/high("cost")
    gamma=Q(".480581456049")
    field=[]
    for d in range(1,10):
        z=min(b,Q(d,d+1))
        field.append(2*d*z**d*(1-z))
    start=7 if side==4 else 4
    assert all(x>Q(1,4) for x in field[:start-1]) and field[start-1]<Q(1,4)
    assert (start+1)*b<start
    time0=(1-b)**2
    ordinary=max(Q(0),gamma*b-Q(1,4))*upper
    mixed_lo=min(Q(0),time0-Q(1,4))*upper
    # For 0<=x<=b, (3/4-x²)x^7 increases on these two intervals.
    assert 9*b*b<Q(21,4)
    mixed_hi=min(Q(3,4)*upper,(Q(3,4)-b*b)*X*b**7+Q(3,4)*W*u*u)
    return {"check_count":len(checks),"max_error":max(checks),
            "early_D_lower":float(diag),"Pv_two_D_relative_lower":float(2*diag/W),
            "u_upper":float(u),"z2_norm_sq_upper":float(upper),"Pz2_norm_sq_upper":float(b*upper),
            "ordinary_wall_d1_abs_upper":float(ordinary),
            "full_field_d1_abs_upper":float((field[0]-Q(1,4))*upper),
            "time_plus_field_d1_abs":[float(mixed_lo),float(mixed_hi)],
            "time_alone_d1_lower_per_norm":float(time0),
            "time_plus_field_d1_relative_margin_lower":float(time0-Q(1,4)),
            "full_field_ratio_caps_d1_to_d9":list(map(float,field)),"full_field_alone_excluded_from":start}


if __name__=="__main__":
    report=json.loads((HERE/"results.json").read_text())
    assert report["sha256"]==digest(DATA)
    print(json.dumps({str(L):check(x,L,report["boxes"][str(L)]) for L,x in zip((4,6),read())},indent=2))
