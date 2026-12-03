"""Certified O(4) vertex integration for the finite SU(2) Wilson transfer."""
from decimal import Decimal
from fractions import Fraction as F
from itertools import combinations
import json
from pathlib import Path

from scalar.mixed_paired_fractional_scale import Interval,integer_certificate


SCALE=2**70


def ceil(x):
    return -(-x.numerator//x.denominator)


def series(x,derivative=False,terms=16):
    # C(x) = 2 I_1(sqrt x)/sqrt x.  C' has initial coefficient 1/8.
    term=F(1,8) if derivative else F(1)
    total=term
    offset=3 if derivative else 2
    for i in range(terms):
        term*=x/(4*(i+1)*(i+offset))
        total+=term
    ratio=x/(4*(terms+1)*(terms+offset))
    if ratio>=1:raise ValueError("increase the positive-series cutoff")
    return total,total+term*ratio/(1-ratio)


def rounding_upper(x):
    return ceil(x*SCALE)


def reduce_spins(count,bonds):
    # On a ferromagnetic O(4) graph the Haar partition is increasing in each coupling.
    # Upper rounding therefore preserves the inequality even when individual dot products are negative.
    coupling=[[0]*count for _ in range(count)]
    for i,j,v in bonds:
        assert i!=j and v>=0
        coupling[i][j]+=rounding_upper(v)
        coupling[j][i]=coupling[i][j]
    active=set(range(count))
    factor=SCALE
    while len(active)>1:
        i=min(active,key=lambda j:(sum(coupling[j][k]**2 for k in active),j))
        neighbors=[(j,coupling[i][j]) for j in sorted(active) if coupling[i][j]]
        x=F(sum(w*w for _,w in neighbors),SCALE**2)
        cl,cu=series(x)
        _,du=series(x,True)
        tangent=rounding_upper(2*du/cl)
        factor=ceil(F(factor*rounding_upper(cu),SCALE))
        active.remove(i)
        for (j,w),(k,u) in combinations(neighbors,2):
            extra=-(-(tangent*w*u)//(SCALE**2))
            coupling[j][k]+=extra
            coupling[k][j]=coupling[j][k]
    return F(factor,SCALE)


def cubic(side,beta):
    v=side**3
    bonds=[]
    for i in range(v):
        for d in (1,side,side**2):
            j=i+d*(1 if i//d%side!=side-1 else 1-side)
            bonds.append((i,j,beta))
    return v,bonds


def decimal_bounds(q,places=14):
    z=q*10**places
    den=Decimal(10**places)
    return [str(Decimal(z.numerator//z.denominator)/den),str(Decimal(ceil(z))/den)]


def finite_seed(beta):
    size,bonds=cubic(4,beta)
    c0,_=series(beta*beta)
    normalized=reduce_spins(size,bonds)/c0**len(bonds)
    tail=normalized-1
    assert 0<tail<1
    # Given sum of excited one-step odds <= tail < 1, a single excited state minimizes p(2).
    p=(1+tail**4)/(1+tail**2)**2
    low=decimal_bounds(p)[0]
    return dict(beta=str(beta),reference_space=4,reference_time=2,
                electric_excited_one_step_upper=decimal_bounds(tail)[1],
                certified_purity_lower=low)


def flat_obstruction(side,beta):
    assert side>=4 and side%2==0
    _,c1=series(beta*beta)
    d0,_=series(beta*beta,True)
    ratio=2*beta*d0/c1
    return (1+4*ratio**4)**(side**3//2)


def verify():
    b=F(2,5)
    c0,c1=series(b*b)
    tree=reduce_spins(4,[(0,1,b),(1,2,b),(2,3,b)])
    assert c0**3<=tree<=c1**3+F(1,10**15)
    actual,actual_hi=series(4*b*b)
    parallel=reduce_spins(2,[(0,1,b),(0,1,b)])
    assert actual<=parallel<=actual_hi+F(1,10**15)
    four=reduce_spins(4,[(0,1,b),(1,2,b),(2,3,b),(3,0,b)])/c0**4
    d0,_=series(b*b,True)
    assert four>=1+4*(2*b*d0/c1)**4
    results=[]
    for beta in (F(7,20),F(19,50),F(2,5),F(81,200),F(41,100)):
        result=finite_seed(beta)
        if Decimal(result["certified_purity_lower"])>Decimal(".955"):
            try:
                _,mass=integer_certificate(2,Interval(result["certified_purity_lower"]),40)
            except AssertionError:
                pass
            else:
                result["large_space_a_gap_lower"]=str((mass/2).low)
        results.append(result)
    assert "large_space_a_gap_lower" in results[2]
    dst=Path(__file__).with_suffix(".json")
    dst.write_text(json.dumps(results,indent=2)+"\n")
    for row in results:print(row)
    for b in (F(2299188,10**6),F(2510363,10**6)):
        plain=flat_obstruction(6,b)
        print("L=6",str(b),"flat diagonal at least",plain.numerator//plain.denominator)


if __name__=="__main__":verify()
