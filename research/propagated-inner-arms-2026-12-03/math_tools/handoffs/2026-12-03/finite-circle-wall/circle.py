"""Exact tests of nested endpoint pairs on one even circle. Python standard library only."""
from fractions import Fraction as F
from itertools import product
from math import comb, isqrt
from pathlib import Path
import json

HERE=Path(__file__).resolve().parent
OLD=HERE.parent
ONE=F(1)
SIGNS=(-1,1)
PAIRS=list(product(SIGNS,repeat=2))


def down(x,d=12):
    return (x*10**d//1)/10**d


def up(x,d=12):
    return -((-x*10**d)//1)/10**d


def sqrt_upper(x,d=12):
    assert x>=0
    n=isqrt((x*10**(2*d))//1)
    return F(n+(n*n<x*10**(2*d)),10**d)


def kernel(q,x,y):
    # Density with respect to the uniform probability on {-1,1}.
    return 1+q*x*y


def kpair(q):
    return [kernel(q,*p) for p in PAIRS]


def avg(values):
    return sum(values,F(0))/4


def sq(a):
    return avg(x*x for x in a)


def pair_const(r,r1,r2):
    # r is the worst Birkhoff coefficient on each of the two short collars.
    raw=((1-r*r)/(1+r*r))**2
    separation=((1-r1)/(1+r1)*(1-r2)/(1+r2))**2
    return raw,separation*(1-r*r)


def binary_circle(n,s,q0,q1,p,probe):
    # The transition at each time edge has a hidden flag, independently weighted
    # before closing the circle. The wall reveals every flag. This includes
    # the case p=0 with an empty wall. P is the mean unconditioned transfer.
    assert n>2*s>0 and 0<=q0<=q1<1 and 0<=p<1
    q=(1-p)*q0+p*q1
    kk=kpair(q**n)
    ll=kpair(q**(n-2*s))
    jj=kpair(q**(n+2*s))
    total=1+q**(2*n)
    assert sq(kk)==avg(l*j for l,j in zip(ll,jj))==total
    if probe=="flat_vector":
        f=[1/k for k in kk]
    elif probe=="insert":
        h=n//2
        f=[(q**h*x+q**(n-h)*y)/k for (x,y),k in zip(PAIRS,kk)]
    elif probe=="product":
        f=[F(x*y) for x,y in PAIRS]
    else:
        f=[F(4*x-y+2*x*y,7) for x,y in PAIRS]
    psi=[x*k for x,k in zip(f,kk)]
    inner=sq(psi)/total
    outer=[F(0)]*4
    joint=[]
    # A bad collar has at least one bad flag among its s edges.
    pe=1-(1-p)**s
    for i,(x,y) in enumerate(PAIRS):
        for j,(u,v) in enumerate(PAIRS):
            r=kernel(q**s,x,u)*kernel(q**s,y,v)
            good=(1-pe)**2*kernel(q0**s,x,u)*kernel(q0**s,y,v)
            assert r>=good
            outer[j]+=psi[i]*r/4
            scale=kk[i]*ll[j]/(16*total)
            joint.append((i,j,r*scale,(r-good)*scale))
    assert sum(z[2] for z in joint)==1
    b=[t/j for t,j in zip(outer,jj)]
    clip=[t/max(l,j) for t,l,j in zip(outer,ll,jj)]
    for a in range(4):
        assert sum(w*f[i] for i,j,w,_ in joint if j==a)==b[a]*jj[a]*ll[a]/(4*total)
    exact=inner-avg(l*j*z*z for l,j,z in zip(ll,jj,b))/total
    assert exact==sum(w*(f[i]-b[j])**2 for i,j,w,_ in joint)
    if probe=="insert":
        assert b==[(q**(n//2+s)*x+q**(n-n//2+s)*y)/j for (x,y),j in zip(PAIRS,jj)]
    # Given all flags, the inner pair only depends on their counts on each n-arc.
    def flags():
        for k in range(n+1):
            wt=comb(n,k)*p**k*(1-p)**(n-k)
            if wt:
                yield wt,kpair(q0**(n-k)*q1**k)
    B=inner
    wallmass=F(0)
    for (w1,h1),(w2,h2) in product(flags(),repeat=2):
        weight=[x*y for x,y in zip(h1,h2)]
        wallmass+=w1*w2*avg(weight)/total
        B-=w1*w2*avg(x*y for x,y in zip(f,weight))**2/(avg(weight)*total)
    assert wallmass==1 and B>=0
    strong=q1 if p else q0
    c=max(pair_const(q0**s,strong**n,strong**(n-2*s)))
    bmass=sum(r*f[i]**2 for i,j,w,r in joint)
    assert c*(B-bmass)<=exact
    clipped=sum(w*(f[i]-clip[j])**2 for i,j,w,_ in joint)
    bad_cross=sum(r*f[i]*clip[j] for i,j,w,r in joint)
    assert abs(bad_cross)<=2*pe*inner
    kinetic=inner-sq(outer)/total
    signed=avg(t*t*(j-l)/max(j,l) for t,j,l in zip(outer,jj,ll))/total
    thermal=sq([x-y for x,y in zip(jj,ll)])/total
    m4=avg(k*k*v**4 for k,v in zip(kk,f))/total
    assert signed<=0 or signed**2<=thermal*m4
    assert 0<=exact<=clipped==kinetic+signed
    assert c*B<=clipped+2*bad_cross<=clipped+4*pe*inner
    assert thermal==((1+q**(2*n-4*s))-2*total+(1+q**(2*n+4*s)))/total
    if not p and probe=="flat_vector":
        assert kinetic==0 and B==q**(2*n)/total**2>0
        assert signed>0 and exact>0
    return dict(pair_variance=str(B),same_circle_loss=str(exact),kinetic=str(kinetic),
                thermal_signed=str(signed),clipped_loss=str(clipped),
                bad_cross=str(bad_cross),op_bad=str(pe),circle_bad=str(sum(t[3] for t in joint)),
                pair_factor=str(c),norm2=str(inner))


def q_two(beta):
    # Z(2*beta) = sum beta^(2j)/(j!(j+1)!). Rational geometric tail.
    term=tot=ONE
    for j in range(1,29):
        term*=beta**2/(j*(j+1))
        tot+=term
    t=beta**2/(29*30)
    z=tot+term*t/(1-t)
    q=(z-1)/(z+1)
    return F(-((-q*10**12)//1),10**12)


def sum_bound(p):
    # p>1/2. First Tr_exc P^r <1, then invert p <=(1+w^2)/(1+w)^2.
    assert p>F(1,2)
    left,right=0,10**12
    while right-left>1:
        h=(left+right)//2
        u=F(h,10**12)
        if 1+u*u<=p*(1+u)**2:right=h
        else:left=h
    return F(right,10**12)


def heat_power_upper(w,m,r):
    # w^(m/(2r)), upward to 36 decimal places
    scale=10**36
    lo,hi=0,scale
    t=w**m
    while hi-lo>1:
        mid=(lo+hi)//2
        if F(mid,scale)**(2*r)>=t:hi=mid
        else:lo=mid
    return F(hi,scale)


def boxes():
    data=json.loads((OLD/"column-wall-confirm/two-arm-report.json").read_text())["wall_screen"]
    design=json.loads((OLD/"z2-color-paths/wall-design.json").read_text(),parse_float=F)
    assert design["time_period"]==288 and design["beta"]==F("2.299188")
    rows={}
    for beta in ("2.299188","2.510363"):
        q=q_two(F(beta))
        tab={}
        for n in ([112,144] if beta=="2.299188" else [144]):
            entries=[]
            for s in (2,4,6,8,16):
                raw,long=pair_const(q**(s//2),q**(n//2),q**(n//2-s))
                assert long>raw
                row=dict(s=s,elementary=down(raw),long_arc=down(long))
                if beta=="2.299188":
                    heat={}
                    for L,r in [("4",8),("6",6)]:
                        if n==112 and L!="4":continue
                        w=sum_bound(F(data[L]["purity_lower"]))
                        assert 2*n-4*s>=r
                        bound=heat_power_upper(w,2*n-4*s,r)
                        heat[L]=dict(short_steps=r,excited_sum_upper=str(w),
                                     delta_upper_exact=str(bound),delta_upper_rounded=up(bound,28))
                    row["heat"]=heat
                entries.append(row)
            tab[str(n*2)]=entries
        rows[beta]=dict(q2_upper=str(q),circles=tab)
    return rows


def report():
    count=0
    sample={}
    for n in [3,4,6,9,12]:
        for s in range(1,(n+1)//2):
            for q0,q1,p in [(F(1,4),F(19,20),F(1,101)),(F(1,3),F(2,3),F(1,5)),
                            (F(3,4),F(3,4),F(0)),(F(1,2),F(1,2),F(0))]:
                for probe in ("flat_vector","insert","product","mixed"):
                    row=binary_circle(n,s,q0,q1,p,probe)
                    if n==4 and s==1 and ((q0==F(3,4) and probe=="flat_vector") or
                        (p==F(1,101) and probe=="insert")):sample[probe]=row
                    count+=1
    return dict(exact_circles=count,examples=sample,boxes=boxes())


if __name__=="__main__":
    print(json.dumps(report(),indent=2))
