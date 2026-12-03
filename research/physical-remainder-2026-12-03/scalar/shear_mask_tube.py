"""Four-step bounds for a whole-column field mask and transfer from a shorter wave."""
from fractions import Fraction as Q
from math import prod
import json

from .shear_column_field import UNIT,haar
from .shear_remainder_envelope import root_bracket
from .shear_physical_refresh import HERE


def prepaid(beta):
    """The lower bound on the cross-ratio contraction parameter uses p=1/5 at b=4 beta."""
    h=haar(4*beta*beta)[1]
    upper=Q(h-UNIT,h+UNIT)
    a=haar(beta*beta*Q(84,5))[0]
    b=haar(beta*beta*Q(324,25))[1]
    lower=Q(a-b,a+b)
    assert 0<lower<upper<1 and upper**4<Q(1,2)
    assert 4*upper**7 < lower*(1+upper**4)**2
    rate=Q(".837") if beta==Q("2.299188") else Q(".961")
    # For t=max(q+,q-), the required hit probability is no larger than
    # (1-sqrt(lower*t))*(1+upper^2*t^2)/(1-upper^2*t^2).
    segments=2048
    slack=Q(1)
    for i in range(segments):
        l=lower+(upper-lower)*i/segments
        r=lower+(upper-lower)*(i+1)/segments
        v=(upper*r)**2
        z=1-rate*(1-v)/(1+v)
        assert z>=0 and z*z<lower*l
        slack=min(slack,lower*l-z*z)
    return {"q0_upper":float(upper),"q4beta_lower":float(lower),
            "u4_squared_upper":float(upper**4),"four_retained":float((1-upper**4)/(1+upper**4)),
            "uniform_upper_mask":str(rate),"intervals":segments,"squared_slack_min":float(slack)}


def angle(a,b,c,lo,hi):
    """If 0<=D<=Q and D(g) is in [lo,hi], enclose D(f). Q(f),Q(g),Q(f,g) = a,b,c."""
    a,b,c,lo,hi=map(Q,(a,b,c,lo,hi))
    assert a>=0 and b>=0 and c*c<=a*b and lo<=hi
    lo,hi=max(Q(0),lo),min(b,hi)
    assert lo<=hi
    if a*b==0:
        return Q(0),a
    det=a*b-c*c
    def low(z):
        # a*( |rho| sqrt(z/b) - sqrt(1-rho^2) sqrt(1-z/b) )_+^2
        l=root_bracket(c*c*z/(a*b*b),2)[0]
        r=root_bracket(det*(b-z)/(a*b*b),2)[1]
        return a*max(Q(0),l-r)**2
    return low(lo),a-low(b-hi)


def mixed(a,b,c,r):
    """Alternative with one measured cross response r=D(f,g). No D(g) measurement needed."""
    a,b,c,r=map(Q,(a,b,c,r))
    assert a>=0 and b>=0 and c*c<=a*b and (2*r-c)**2<=a*b
    if a*b==0:
        return Q(0),a
    # b x^2 - (a b + 2 c r - c^2) x + a r^2 <= 0.
    z=a*b+2*c*r-c*c
    delta=z*z-4*b*a*r*r
    assert delta==(a*b-c*c)*(a*b-(2*r-c)**2)
    margin=root_bracket(delta/(a*b)**2,2)[1]*a*b
    return max(Q(0),(z-margin)/(2*b)),min(a,(z+margin)/(2*b))


def controls():
    cases=0
    for a in (Q(0),Q(1,5),Q(3,5),Q(1)):
        for b in (Q(0),Q(1,7),Q(2,3),Q(1)):
            for k in range(-3,4):
                for j in range(-3,4):
                    f=(Q(1),Q(k,2))
                    g=(Q(j,3),Q(1))
                    d=lambda x,y:a*x[0]*y[0]+b*x[1]*y[1]
                    q=lambda x,y:x[0]*y[0]+x[1]*y[1]
                    geom=(q(f,f),q(g,g),q(f,g))
                    L,U=angle(*geom,d(g,g),d(g,g))
                    l,u=mixed(*geom,d(f,g))
                    assert L<=d(f,f)<=U and l<=d(f,f)<=u
                    cases+=1
    # Check every non-empty component. This includes mixed signs on different edges.
    masks=0
    for beta,q0,lower,p in ((Q("2.299188"),Q(".75971"),Q(".4456"),Q(".837")),
                           (Q("2.510363"),Q(".81619"),Q(".48658"),Q(".961"))):
        q=[lower,(lower+q0)/2,q0]
        for length in range(1,8):
            for shift in range(3):
                pos=[q[(k+shift)%3] for k in range(length)]
                neg=[q[(2*k+1)%3] for k in range(length)]
                c=[(1-(q0*max(u,v))**2)/(1+(q0*max(u,v))**2) for u,v in zip(pos,neg)]
                assert 2*prod(1-p*z for z in c)<=prod(pos)+prod(neg)
                masks+=1
    return {"two_form_comparisons":cases,"multiple_column_examples":masks}


def propagation():
    model=json.loads((HERE/"blind.json").read_text())
    out={}
    for L,slow in (("4",Q(".76")),("6",Q(".68"))):
        raw=model[L]
        w,c,s=map(Q,(raw["W0"],raw["cost"],raw["saving"]))
        rho=c/(Q(".2402907280")*(c+s))
        hit=(1/(rho-Q(1,25))+1/(rho+Q(1,25)))/2
        t=(Q(".1"),slow)
        m=[w*Q(99,100),w/100]
        u=sum(a*x**8*(1-x**4) for a,x in zip(m,t))/sum(a*(1-x**4)**2 for a,x in zip(m,t))
        z=[x**8-u*(1-x**4) for x in t]
        f=[x*b for x,b in zip(t,z)]
        N=sum(a*b*b for a,b in zip(m,z))
        inner=lambda F,G:sum(a*b*h*(1-x*x) for a,b,h,x in zip(m,F,G,t))
        rows={}
        for k in (1,3,5):
            g=[x**k for x in t]
            geom=inner(f,f),inner(g,g),inner(f,g)
            vals={}
            for mode,n in (("hidden",1),("released",2)):
                D=lambda F,G:hit*sum(m[i]*F[i]*G[i] for i in range(n))
                d=D(g,g)
                A,B=angle(*geom,d,d)
                l,h=mixed(*geom,D(f,g))
                assert A<=D(f,f)<=B and l<=D(f,f)<=h
                if k>=3:
                    if n==1:assert 2*max(B,h)/N<Q(1,4)
                    else:assert 2*min(A,l)/N>Q(1,4)
                vals[mode]={"short_wave_D":float(d),
                            "via_short_D":[float(2*v/N) for v in (A,B)],
                            "via_cross":[float(2*v/N) for v in (l,h)]}
            rows[k]={"rho_squared":float(geom[2]**2/(geom[0]*geom[1])),**vals}
        out[L]=rows
    return out


if __name__=="__main__":
    print(json.dumps({"couplings":{s:prepaid(Q(s)) for s in ("2.299188","2.510363")},
                      "checks":controls(),"same_wave":propagation()},indent=2))
