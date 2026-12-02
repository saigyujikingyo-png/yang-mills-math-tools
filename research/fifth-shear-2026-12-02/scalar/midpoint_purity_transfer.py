"""Finite-volume Wilson midpoint, ordinary purity and same-shear overlap bounds."""
from fractions import Fraction as F
from functools import cache
import json
from math import isqrt

from columns.certificate import bessel, exp_upper
from .ir_fifth_transfer import four_cycles


V = 64
EDGES = 3*V
BETA_T = F("2.299188")
CUT = F(5,9)
GRID = 10**72


def down(q):
    return F((q*GRID).__floor__(),GRID)


def up(q):
    return -down(-q)


def sqrt_bounds(q):
    v=isqrt((q*GRID**2).__floor__())
    lo=F(v,GRID)
    return lo, lo if lo*lo==q else F(v+1,GRID)


def flat_face_moments():
    """Exclude any mod-two relation of at most four distinct spatial faces."""
    def shift(s,k):
        stride=4**k
        return s+stride*(-3 if (s//stride)%4==3 else 1)
    def bit(s,k):
        return 1 << (3*s+k)
    faces=[]
    for s in range(V):
        for i in range(3):
            for j in range(i+1,3):
                faces.append(bit(s,i)^bit(s,j)^bit(shift(s,i),j)^bit(shift(s,j),i))
    pairs={a^b for i,a in enumerate(faces) for b in faces[:i]}
    assert len(set(faces))==EDGES and len(pairs)==EDGES*(EDGES-1)//2
    assert not set(faces).intersection(pairs)
    # E[p^2]=1/4, E[p^4]=1/8, sum of the shear coefficients is zero.
    return F(EDGES,4), F(EDGES-1,4)


@cache
def electric(n):
    i1lo,i1hi=bessel(1,BETA_T)
    coefficients={}
    u=F(0)
    cutoff=6
    for j in range(1,cutoff+1):
        lo,hi=bessel(j+1,BETA_T)
        coefficients[j]=(down(lo/i1hi),up(hi/i1lo))
        term=(j+1)**2*coefficients[j][1]**n
        u+=term
    ratio=F((cutoff+2)**2,(cutoff+1)**2)*(BETA_T/(2*(cutoff+2)))**n
    u=up(u+term*ratio/(1-ratio))
    h=u/4
    assert 5*h<1
    trace=up(exp_upper(EDGES*u)*(four_cycles()*h**4+F(V,10)*(5*h)**6/(1-5*h)))
    return *coefficients[1],coefficients[2][1],trace


def purity_from_odds(r):
    return (1+r*r)/(1+r)**2


def cooling(p, power):
    """Outward bound, sharp before rounding, for power >= 2 and p>1/2."""
    if not F(1,2)<p<=1 or power<2:
        raise ValueError("need short-circle purity > 1/2 and power >= 2")
    delta=sqrt_bounds(2*p-1)[0]
    r=up((1-delta)/(1+delta))
    return down(purity_from_odds(r**power))


def adaptive_purity(lam):
    _,_,_,trace=electric(24)
    e=exp_upper(EDGES*lam)
    tail=up(e**24*trace)
    return tail,down(1/(1+tail)**2)


def coupled(lam):
    rlo,r,r2,trace=electric(10)
    xlo,x=down(rlo**4),up(r**4)
    y=up(max(r**6,r2**4))
    sd,sphi=map(lambda v:sqrt_bounds(v)[1],flat_face_moments())
    mlo,mhi=sqrt_bounds(F(1,6*V))
    g0lo=down((1+xlo)*mlo/2)
    e=exp_upper(EDGES*lam)
    eh=exp_upper(EDGES*lam/2)
    tau=up(e*x)
    if tau>=1:
        raise ValueError("finite-rank comparison no longer controls the vacuum")
    electric_norm=up(F(8,3*V)*r**3)
    scalar_to_shear=up(F(4,3)*x+electric_norm)
    b0=up(mhi/2+scalar_to_shear)
    gamma=up(lam*e*sd/(1-tau))
    source=down((g0lo-scalar_to_shear*gamma)/(e*sqrt_bounds(1+gamma**2)[1]))
    if source<=0:
        raise ValueError("no positive source normalization")
    excited=up((e*b0)**2 * e**10 * trace / source**2)
    midpoint=up(2*tau**5+excited)
    q6=2*CUT**5/(1+CUT**10)
    tail,purity=adaptive_purity(lam)
    separation=down(xlo-e*y)
    if separation<=0:
        raise ValueError("top shear representation has not been isolated")
    trial_rotation=up(lam*eh*sphi/2)
    projection=up(x*(eh+1)*trial_rotation/separation)
    direction=up(trial_rotation+eh*scalar_to_shear*gamma/g0lo)
    sin=up(projection+direction)
    return {"beta_s":lam,"kinetic_trace10":trace,"kinetic_trace24":electric(24)[3],
            "second_shear_eigen_upper_at_axis":y,"shear_insertion_norm_at_axis":b0,
            "excited_transfer_upper":tau,"source_norm_lower":source,"scalar_vector_odds":gamma,
            "excited_contribution_upper":excited,"midpoint_ratio_upper":midpoint,
            "slow_upper_from_midpoint":up(midpoint/q6),"slow_upper_from_excited":excited if tau<CUT else F(1),
            "thermal_odds24_upper":tail,"purity24_lower":purity,"trial_projection_error":projection,
            "source_direction_error":direction,"overlap_all_times_lower":down(max(F(0),1-sin**2))}


def strings(m):
    return {k:str(v) for k,v in m.items()}


if __name__=="__main__":
    rows=[strings(coupled(lam)) for lam in (F(0), F(1,300), F(1,256), F(1,200))]
    extra={str(v):str(adaptive_purity(v)[1]) for v in (F(1,100),F(1,80),F(1,75))}
    print(json.dumps({"fixed_space":[4,4,4],"beta_t":str(BETA_T),"coupled":rows,
                      "purity_only":extra,"u24_from_65_over_121":str(cooling(F(65,121),3))},indent=2))
