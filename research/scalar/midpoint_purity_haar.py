"""Polynomial Haar certificates for the original isotropic 4^3 Wilson integrals."""
from fractions import Fraction as F
from functools import cache
import json
from math import factorial


BETA=F("2.299188")
V=64
SPATIAL_DEGREE=32
STAR_DEGREE=28
CUT=F(5,9)
ETA=2*CUT**5/(1+CUT**10)/64


@cache
def spatial_partial(z):
    return sum(z**k/factorial(k) for k in range(SPATIAL_DEGREE+1))


@cache
def star_partial(z,b):
    return sum(z**k/(factorial(k)*factorial(k+b)) for k in range(STAR_DEGREE+1))


@cache
def relative_errors():
    d,m=SPATIAL_DEGREE,STAR_DEGREE
    z=2*BETA
    spatial=z**(d+1)/factorial(d+1)/(1-z/(d+2))/spatial_partial(z)
    z=(6*BETA)**2/4
    def star(b):
        first=z**(m+1)/(factorial(m+1)*factorial(m+1+b))
        ratio=z/((m+2)*(m+2+b))
        return first/(1-ratio)/star_partial(z,b)
    return spatial,star(1),star(2)


def dot(x,y):
    return sum(a*b for a,b in zip(x,y,strict=True))


def star_factor(staples):
    """Denominator and normalized mean of the eliminated temporal link."""
    if len(staples)!=6 or any(dot(p,p)!=1 for p in staples):
        raise ValueError("a Wilson time link needs its six oriented unit staples")
    axis=tuple(BETA*sum(coord) for coord in zip(*staples,strict=True))
    z=dot(axis,axis)/4
    weight=star_partial(z,1)
    ratio=star_partial(z,2)/(2*weight)
    return weight,tuple(ratio*a for a in axis)


def weight_ratio(n):
    s,a,_=relative_errors()
    budget=n*(3*V*s+(V//2)*a)
    assert 0<=budget<1
    return 1/(1-budget)


def midpoint_error():
    _,a,b=relative_errors()
    delta=F(4,3)*max(a,b)
    ob=F(8,3)
    absolute=V*(1+ETA)*ob**2
    changed=V*(1+ETA)*(2*ob*delta+delta**2)
    return changed+absolute*(weight_ratio(12)-1)


def quat_mul(q,r):
    a,b,c,d=q
    x,y,z,w=r
    return (a*x-b*y-c*z-d*w,a*y+b*x+c*w-d*z,
            a*z-b*w+c*x+d*y,a*w+b*z-c*y+d*x)


def time_face(q,s,qnext,r):
    return dot(quat_mul(q,s),quat_mul(r,qnext))


def audit_layer():
    """Verify the 192 oriented temporal face coefficients on one rational layer."""
    basis=tuple(tuple(F(i==j) for j in range(4)) for i in range(4))
    rotations=basis+((F(3,5),F(4,5),F(0),F(0)),(F(1,2),)*4,(F(0),F(0),F(3,5),F(-4,5)))
    def link(t,s,i):
        return rotations[((s+1)**2+17*s*i+3*i+11*t+5*t*s)%len(rotations)]
    def even(s):
        return sum((s//4**k)%4 for k in range(3))%2==0
    stars={s:[] for s in range(V) if even(s)}
    for s in range(V):
        for k in range(3):
            step=4**k
            n=s+step*(-3 if (s//step)%4==3 else 1)
            q=link(0,s,0)
            qnext=link(0,n,0)
            new,old=link(1,s,k+1),link(0,s,k+1)
            if even(s):
                target,original=s,q
                v=tuple(time_face(b,new,qnext,old) for b in basis)
            else:
                target,original=n,qnext
                v=tuple(time_face(q,new,b,old) for b in basis)
            assert dot(original,v)==time_face(q,new,qnext,old) and dot(v,v)==1
            stars[target].append(v)
    for v in stars.values():
        weight,mean=star_factor(v)
        assert weight>=1 and dot(mean,mean)<=(1+relative_errors()[1])**2
        # Multiplying every staple by the same endpoint rotation preserves the
        # positive weight and rotates the conditional mean with that endpoint.
        rotation=rotations[4]
        rotated=star_factor([quat_mul(rotation,h) for h in v])
        assert rotated==(weight,quat_mul(rotation,mean))
    return len(stars)


def haar_monomial(powers):
    """Normalized integral of one quaternion monomial on the unit 3-sphere."""
    if len(powers)!=4 or any(k<0 for k in powers):
        raise ValueError("need four nonnegative exponents")
    if any(k%2 for k in powers):
        return F(0)
    result=F(1)
    for k in powers:
        for odd in range(1,k,2):
            result*=odd
    for j in range(sum(powers)//2):
        result/=4+2*j
    return result


def summary():
    stars=audit_layer()
    sp,den,num=relative_errors()
    margin=midpoint_error()
    seed=F(65,121)
    seed_cost=seed*(weight_ratio(8)**2-1)
    assert haar_monomial((4,0,0,0))==F(1,8)
    assert sum(haar_monomial(tuple(2*(i==j) for j in range(4))) for i in range(4))==1
    return {"beta":str(BETA),"spatial_degree":SPATIAL_DEGREE,"star_degree":STAR_DEGREE,
            "spatial_local_relative":str(sp),"temporal_star_relative":str(den),
            "temporal_first_moment_relative":str(num),"same_source_midpoint_ratio_target":str(ETA),
            "midpoint_additive_error_upper":str(margin),"short_seed_extra_budget":str(seed_cost),
            "upper_midpoint_margin_1e-10":bool(margin<F(1,10**10)),
            "upper_purity_margin_1e-12":bool(seed_cost<F(1,10**12)),
            "geometry":[{"period":n,"exactly_eliminated_time_links":n*stars,
                         "links_after_gauge_tree":n*(4*V-stars)-n*V+1} for n in (8,12,16)]}


if __name__=="__main__":
    print(json.dumps(summary(),indent=2))
