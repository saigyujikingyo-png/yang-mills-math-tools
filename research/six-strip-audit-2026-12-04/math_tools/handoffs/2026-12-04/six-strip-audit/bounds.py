"""Exact outward arithmetic and a translation-invariant, reversible zero-response model."""
from fractions import Fraction as F
from math import isqrt

def root(x,upper=False):
    if x<0: raise ValueError(x)
    grid=10**24
    v=isqrt(x.numerator*grid**2//x.denominator)
    return F(v+int(upper and x*grid**2!=v*v),grid)

def controls():
    # A real product Markov chain. On every spin a single time step has centered eigenvalue 1/2.
    L=6
    a,b,u,v,edge=F(9,160),F(1,50),F(7,8),F(13,15),F(7,160)
    def basis(i):return tuple(F(i==j) for j in range(3*L+1))
    def dot(x,y):return sum((p*q for p,q in zip(x,y)),F(0))
    def mix(*pairs):return tuple(sum(c*z[j] for c,z in pairs) for j in range(3*L+1))
    # The last six spatial basis vectors are the orthonormal Walsh words X_i Y_i Y_(i+1).
    def h(z):return mix((u,basis(L+z%L)),(edge,basis((z-1)%L)),(edge,basis(z%L)))
    def q(z):return mix((a,basis(L+z%L)),(a,basis(L+(z+1)%L)),(b,basis((z-1)%L)),
                        (b,basis((z+1)%L)),(v,basis(2*L+z%L)))
    w=mix((F(43,51200),basis(3*L)))
    assert F(43,51200)==(F(1,512)-F(11,256)+F(1,8))/100
    rows={}
    for z in range(L):
        for name,i,alpha in (("far",1,F(1,16)),("near",0,F(1,4))):
            p,qm=q(z+i),q(z-1-i)
            old=h(z)
            dz=mix((1,p),(-alpha,old))
            dm=mix((1,qm),(-alpha,old))
            obs=dict(H=dot(w,old),C=dot(w,mix((1,p),(-F(1,2),old))),
                     G=dot(old,old),K=dot(old,p),B=dot(p,p),U=dot(dz,dm))
            if name in rows:assert rows[name]==obs
            rows[name]=obs
    S=(1+F(1,64))**13-1
    assert S<F(".256") and F(".00000070")<dot(w,w)<F(".000004")
    # The mother only contains W, so for separately updated spin paths every addition of X,Y
    # at the central time leaves its conditional expectation given both complete end slices fixed.
    assert rows["near"]["K"]-rows["far"]["K"]>F(".048")
    return rows,dot(w,w),S

def exact_four():
    A,H,C=map(F,("0.0000002752611",".0000914789",".000037199"))
    G,B,U=map(F,(".676028",".559260",".002378918"))
    alpha=F(1,16)
    S=F(".420")**24
    e=16*8**2*S
    d=U+e
    r=(C+(F(1,2)-alpha)*H)/root(A,True)
    # Proposed small y contradicts r <= sqrt(d)*sqrt(1-y^2)+sqrt(B)*y.
    target=F(".01746446")
    assert target < B/(B+d)
    assert r>root(d*(1-target),True)+root(B*target,True)
    khigh=alpha*G+root(G*U,True)
    response=(F(3,2)*H+C)/root(A,True)-64*root(S,True)
    assert response>0 and response**2>(B+G+2*khigh)*F(".07802876")
    assert response**2>(B+G+2*F(".038731"))*F(".08321463")
    # Additional h-Gram endpoints are rounded outwards from the 24 spatial chains.
    glo,blo,klo,khi=map(F,(".66780912",".55387268",".03467754",".03873029"))
    c0=C+(F(1,2)-khi/glo)*H
    ap=A-H**2/G
    bl= blo-khi**2/glo
    bu= B-klo**2/G
    de= U-(alpha*glo-khi)**2/G+e
    assert klo>0 and alpha*glo>khi and c0>0 and bl>de
    amplitude=(c0*root(bl-de)-root(de*(ap*bu-c0*c0),True))/bu
    assert amplitude>0 and amplitude**2/A>F(".0180538")
    assert (H/root(A,True)-32*root(S,True))**2/G>F(".0444750")
    return {"net_same_event":".01746446","sum_same_event":".07802876",
            "net_with_extra_spatial_endpoints":".0180538","sum_with_extra_spatial_endpoints":".08321463"}

def six_bounds(archive):
    row=archive["layouts"]
    glo,ghi=F(".7634790"),F(".7849813")
    blo=F(".7469130")
    hmax=F(12)
    e=16*hmax*hmax*F(".256")**32
    out={}
    for key,khi,ucap,alpha,goal in (("far",".00545225",".015098755",F(1,16),".9828655"),
                                   ("near",".05539694",".046424002",F(1,4),".9646477")):
        rr=row[key]["rows"]
        assert F.from_float(rr["G"]["low"])>=glo and F.from_float(rr["G"]["high"])<=ghi
        assert F.from_float(rr["K"]["high"])<=F(khi) and F.from_float(rr["B"]["low"])>=blo
        assert F.from_float(rr["U"]["high"])<=F(ucap)
        cost=F(ucap)+2*alpha*F(khi)-alpha*alpha*glo+e
        out[key]=1-cost/blo
        assert out[key]>F(goal)
    assert F.from_float(row["near"]["rows"]["K"]["low"])>F(".04337933")
    difference=(F(".04337933")-F(".00545225"))**2/ghi
    assert difference>F(".00183248")
    # Precision for a future direct measurement after conditioning on the old plane and both ends.
    norm_cap,reader_cap,contact=map(F,("0.000003998680",".7661644",".00001751"))
    assert F.from_float(archive["source_vacuum_cap"])<norm_cap
    assert all(F.from_float(rr["rows"]["B"]["high"])<reader_cap for rr in row.values())
    assert contact**2>norm_cap*reader_cap/F(10000)
    model,mass,trace=controls()
    for key in model:
        for obs,val in model[key].items():
            rr=row[key]["rows"][obs]
            assert (rr["low"] is None or val>=F.from_float(rr["low"])) and val<=F.from_float(rr["high"])
    assert mass<F.from_float(archive["source_vacuum_cap"])
    return {"reader_remaining":{k:float(v) for k,v in out.items()},
            "projected_near_far_difference_squared_lower":float(difference),
            "contact_sufficient_for_one_in_ten_thousand":str(contact),
            "control":{"norm":str(mass),"S6":str(trace),
                       "rows":{k:{n:str(x) for n,x in r.items()} for k,r in model.items()}}}

def angle_checks():
    # Pythagorean rational parametrizations realize the sharp angular bound.
    n=0
    for j in range(1,18):
        for k in range(1,18):
            t,s=F(j,20),F(k,20)
            a,b=(1-t*t)/(1+t*t),2*t/(1+t*t)
            c,d=(1-s*s)/(1+s*s),2*s/(1+s*s)
            for sign in (-1,1):
                contact=abs(a*c+sign*b*d)
                hy=abs(sign*a*d-b*c)
                assert contact*contact+hy*hy==1
                assert max(F(0),contact*d-hy*c)<=b
                if sign==1 and a*d>=b*c:
                    assert contact*d-hy*c==b
                n+=1
    return n
