"""Bound the unseen compressed heat operator from a same-sector purity and two traces.

All user inputs are exact rationals. The two trace inputs include the normalized vacuum.
No dependence on NumPy, scipy, simulation, or fitting.
"""
from argparse import ArgumentParser
from fractions import Fraction as F
import json
from pathlib import Path

HERE=Path(__file__).resolve().parent
OLD=HERE.parent/"slow-bridge-transfer"
CUT=F(24599,34560)
NEED=F(47,64)


def lower(x):
    return int(x*10**12)/10**12


def upper(x):
    return -((-x*10**12)//1)/10**12


def envelope(s,c,minimum,g=2):
    """Exact maximum over the relaxed spectrum, including any other states."""
    if not (s>=1 and c>=1 and 0<=minimum<=1 and g>=1 and int(g)==g):
        raise ValueError("require s,c>=1, minimum in [0,1], integer multiplicity g>=1")
    trials=[]
    for x in (minimum,F(1)):
        d=s+g*x
        e=c+g*x*x
        k=max(0,(d-2*e)//1)
        for n in (k,k+1):
            trials.append(((e+n)/(d+n)**2,x,n))
    return max(trials)


def certificate(p,s,c,minimum,g=2):
    if not 0<p<=1:raise ValueError("purity lower must be in (0,1]")
    value,x,n=envelope(s,c,minimum,g)
    # The conditional comparison is strict even if the worst relaxed spectrum
    # would require extra vacuum states in a true model.
    return dict(purity_lower=str(p),s_lower=str(s),c_upper=str(c),heat_minimum=str(minimum),
                multiplicity=g,excluded=p>value,worst_x=str(x),other_ones=n,
                purity_ceiling=str(value),ceiling_out=upper(value),
                claim="Only a strict pass excludes an omitted eigenvalue at or above heat_minimum.")


def binary(s,c,p,g=2):
    """Conservative ceiling on the compressed HEAT operator, not its fractional power."""
    if p<=envelope(s,c,F(1),g)[0]:return F(1)
    if p>envelope(s,c,F(0),g)[0]:return F(0)
    lo,hi=0,10**12
    while hi-lo>1:
        mid=(hi+lo)//2
        if p>envelope(s,c,F(mid,10**12),g)[0]:hi=mid
        else:lo=mid
    return F(hi,10**12)


def model(a,b):
    # Two independent copies of the three-color uniform refresh chain.
    # Retain the two standard-representation coordinates on the first factor.
    s=1+2*a
    c=1+2*a*a
    p=c*(1+2*b*b)/(s*(1+2*b))**2
    return s,c,p


def short_to_physical(u,k):
    """S=T^(3/4), u bounds Q S Q, k bounds the squared off-diagonal norm."""
    if not (0<=u<=1 and k>=0):raise ValueError("require 0<=u<=1, k>=0")
    cube=min(u**3,u*u*(u*u+k))
    return dict(heat_upper=str(u),squared_leakage=str(k),physical_cubed_upper=str(cube),
                time_suffices=cube<=CUT**3,full_loss_suffices=cube<=NEED**3)


def report():
    s,c,p=model(F(7,10),F(1,10))
    out=certificate(p,s,c,CUT)
    assert p==F(187,768) and p<F(1,3)
    assert out["excluded"] and F(out["purity_ceiling"])==F(199,968)
    assert binary(s,c,p)<CUT and binary(s,c,p)>=F(1,10)
    assert not certificate(p,F(1),F(1),CUT)["excluded"]
    # Joint retained row: A_c=3/4, A_f=7/10 and K=0 per component.
    assert F(7,10)-F(3,4)**2<=F(3,16)
    # Choosing b=9/10 makes the omitted component slow.
    s1,c1,p1=model(F(7,10),F(9,10))
    assert (s1,c1)==(s,c)
    assert not certificate(p1,s1,c1,CUT)["excluded"]

    # Positive Markov counterexample. The quarter-step spectrum of a circulant
    # on Z_5 is (1,v,v,w,w) with v>w. Nonzero kernel entries are proportional
    # to 1-(v+w)/2 +/- sqrt(5)*(v-w)/2.
    v,w=F(19,20),F(9,10)
    assert 2-v-w>0 and (2-v-w)**2>5*(v-w)**2
    a,b=v**4,w**4
    m=(a+b)/2
    K=(a-b)**2/4
    p2=(1+2*a*a+2*b*b)/(1+2*a+2*b)**2
    d0=1+2*m
    e0=1+2*m*m
    good=certificate(p2,d0,e0+4*K,NEED)
    bad=certificate(p2,d0,e0,NEED)
    assert m>NEED and bad["excluded"] and not good["excluded"]
    # A half-half rotation of independent sign modes P=0,2/3 saturates the
    # noncommuting S=P^3 -> T=P^4 estimate. The naive u^(4/3) is too small.
    u=F(4,27)
    physical=F(8,81)
    cubic=short_to_physical(u,u*u)
    assert F(cubic["physical_cubed_upper"])==physical**3>u**4
    # With no retained words the cutoff 4/5 in the short heat operator is enough.
    assert F(4,5)**4<F(3,4)**3
    assert envelope(F(1),F(1),F(4,5))[0]==F(57,169)
    assert binary(s,c,p)<F(3,10)
    assert F(7,10)<F(3,4) and F(7,10)<F(4,5)
    # An extremizer with another unobserved eigenvalue near one. Retained
    # seventy independent directions of eigenvalue 1/10, no leakage. The bound
    # must optimize the remaining integer count, not discard every state.
    d,e=F(8),F(17,10)
    z=F(1,3)
    worst,x,k=envelope(d,e,z)
    assert k>0 and worst>max((e+2*y*y)/(d+2*y)**2 for y in (z,F(1)))
    count=0
    for D in [F(1),F(11,4),F(10),F(99)]:
        for E in [F(1),F(11,7),F(6)]:
            for g in [1,2,3]:
                for m0 in [F(0),F(1,5),F(3,4),F(1)]:
                    target=envelope(D,E,m0,g)[0]
                    for y in (m0,(m0+1)/2,F(1)):
                        for n in (0,1,2,3,8,9,10,50,95,96,97,98,99,100):
                            for t in (F(0),F(2,5),F(1)):
                                assert (E+g*y*y+n+t*t)/(D+g*y+n+t)**2<=target
                                count+=1
    heat={}
    neutral=json.loads((OLD/"neutral.json").read_text())
    transfer=json.loads((OLD/"transfer.json").read_text())
    for L in ["3","6"]:
        p0=F(neutral[L]["neutral_lower_billionths"],10**9)
        cap=binary(F(1),F(1),p0)
        assert cap==F(transfer["bounds"]["neutral_matched"][L]["short_ratio_upper"])
        heat[L]=dict(short_upper=str(cap),empty_retained=certificate(p0,F(1),F(1),CUT),
                     operational="S=T^(3/4). Here the empty space commutes with T. For a noncommuting projection do not raise the bound to 4/3.")
    return dict(positive=out,positive_heat_cap=str(binary(s,c,p)),true_omitted="1/10",
                noncommuting_power=cubic,short_sufficient_purity_strict="57/169",
                same_retained_slow=certificate(p1,s1,c1,CUT),
                rotation=dict(true_omitted=str(m),K_per_component=str(K),correct=good,
                              deleting_cross_term_gives_false_pass=bad),
                integer_tail=dict(s=str(d),c=str(e),minimum=str(z),maximizer=str(x),
                                  ones=k,ceiling=str(worst)),
                exact_comparisons=count,old_neutral_32=heat)


if __name__=="__main__":
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--bound",nargs=4,metavar=("PURITY","S_LOWER","C_UPPER","HEAT_MIN"),type=F)
    parser.add_argument("--multiplicity",default=2,type=int)
    parser.add_argument("--three-quarters",type=F,metavar="K_UPPER",
                        help="For S=T^(3/4), propagate the cap with an upper bound on the squared leakage norm.")
    parser.add_argument("--verify",action="store_true")
    args=parser.parse_args()
    if args.bound:
        if args.verify:parser.error("choose --bound or --verify")
        out=certificate(*args.bound,g=args.multiplicity)
        p,s,c,_=args.bound
        u=binary(s,c,p,args.multiplicity)
        out["heat_cap"]=str(u)
        if args.three_quarters is not None:out["physical"]=short_to_physical(u,args.three_quarters)
    else:
        if args.three_quarters is not None:parser.error("--three-quarters requires --bound")
        out=report()
    if args.verify:
        assert out==json.loads((HERE/"report.json").read_text())
        print("Pass:",out["exact_comparisons"],"rational comparisons, protected and omitted modes, two archived heat caps.")
    else:
        print(json.dumps(out,indent=2))
