"""Exact finite-volume Wilson floors. No statistical input in a floor."""
from fractions import Fraction as F
from itertools import product, combinations
from math import ceil,factorial
from pathlib import Path
import sys,json
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]
sys.path.insert(0,str(ROOT))
from scalar.shear_omitted_floor import cap

def show(q,n=9):
    """Decimal interval, endpoints rounded outwards from the exact fraction."""
    assert q>0
    i=0
    while q<1:q*=10;i-=1
    while q>=10:q/=10;i+=1
    a=(q*10**n).__floor__()
    def fmt(j):return "%d.%0*d"%(j//10**n,n,j%(10**n))
    return f"[{fmt(a)}, {fmt(a+1)}]e{i}"

def loops(L):
    def go(x,i,k=1):return tuple((a+k*(j==i))%L for j,a in enumerate(x))
    def box(x,u,v,m=1):
        z=x;es=[]
        for i,k in ((u,m),(v,1),(u,-m),(v,-1)):
            for _ in range(abs(k)):
                w=go(z,i,1 if k>0 else -1)
                es.append((z if k>0 else w,i));z=w
        assert x==z and len(set(es))==len(es)
        return frozenset(es)
    V=L**3
    pts=list(product(range(L),repeat=3))
    single=set();rect=set()
    pair=[set() for _ in range(4)]
    for i in range(3):
        j,k=(i+1)%3,(i+2)%3
        for x in pts:
            w=box(x,j,k)
            single.add(w)
            for a,b in ((j,k),(k,j)):rect.add(box(x,a,b,2))
            for v in product((-1,0,1),repeat=3):
                a,b=abs(v[i]),abs(v[j])+abs(v[k])
                if (a,b) not in ((1,0),(0,2),(1,1),(1,2)):continue
                u=tuple((s+d)%L for s,d in zip(x,v))
                w1=box(u,j,k)
                assert not w&w1
                pair[((1,0),(0,2),(1,1),(1,2)).index((a,b))].add(w|w1)
    assert len(single)==3*V and len(rect)==6*V
    assert len(set.union(*pair))==33*V and [len(g) for g in pair]==[3*V,6*V,12*V,12*V]
    # Disjoint private x-links in the temperature witness.
    anchors=[x for x in pts if (x[1]+x[2])%L in range(0,L-1,2)]
    assert len(anchors)==L*L*(L//2)
    chosen={(x,0) for x in anchors}
    for x in anchors:
        assert (go(x,1),0) not in chosen and (go(x,2),0) not in chosen
        assert chosen&box(x,0,2)=={(x,0)}
    # At most 21 touched faces at a chosen plaquette in the 4D graph.
    x=(0,0,0);p=box(x,0,2)
    return {"plaquettes":len(single),"rectangles":len(rect),"double_supports":[len(v) for v in pair],
            "private":len(anchors),"incident_4D_cap":1+sum(5 for _ in p)}

def constants(b):
    c=3/((4+6*b)*(3+12*b))
    a=4/b+b/6;d=F(2)/(3*b)
    C=a+3*b*d
    assert a-d*(b*b+F(9,4))>=-C and 4*c<1<C
    return c,C

def floor_list(L,b,n):
    V=L**3
    geom=loops(L)
    count=geom["private"]
    c,C=constants(b)
    outside=[(c*(count-i)/(count*C**4))**n for i in range(1,count)]
    bare=(4**6*c**8/((33*V)**2*C**8))**n
    low=(4**5*c**6/((9*V)**2*C**6))**n
    assert outside[-1]>low>bare
    # Six consecutive high-spin doublets. High bound uses one real Wilson link.
    def high(J):
        return 6*(3*V)**2*3**ceil(42*b)*((3*b)**J/factorial(J))**2
    J=ceil(3*b)+1
    while high(J)>low/4:J+=1
    assert high(J)<=low/4<high(J-1)
    mixed=low/5
    assert F(9,40)*low>mixed
    return geom,c,C,outside,bare,low,mixed,J,high(J)

def caps(floors):
    # For the empty dictionary using only spectator floors, both target copies
    # lie at zero momentum, wholly orthogonal to the listed forced modes.
    u=F(4,5);p=F(57,169)
    r=cap(1,1,u,2,[u]*2+floors)
    assert r['old']==p and r['repeated']<p and r['endpoint']==u and r['other_ones']==0
    expected=(1+2*u**2+sum(x*x for x in floors))/(1+2*u+sum(floors))**2
    assert expected==r['repeated']
    return {"lower_sum":show(sum(floors)),"improvement_at_4_over_5":show(p-expected),
            "same_cap_to_10dp":int(expected*10**10)==int(p*10**10)}

def record(L,b,n):
    geom,c,C,outside,bare,low,mixed,J,h=floor_list(L,b,n)
    return dict(L=L,beta=str(b),steps=n,supports=geom,c=str(c),loop_C=str(C),
                independent_count=len(outside),outside_1=show(outside[0]),outside_3=show(outside[2]),
                outside_last=show(outside[-1]),outside_3_exact=str(outside[2]),
                zero_momentum_4_floors_after_d4=show(bare),
                normalized_low_S=show(low),first_high_index=J,last_high_index=J+5,
                high_S_cap=show(h),forced_K_minus_tA_rank4_t=show(mixed),
                cap_using_only_outside=caps(outside))

def report():
    return [record(L,b,L) for L,b in ((3,F("2.299188")),(6,F("2.510363")))]

if __name__=="__main__":print(json.dumps(report(),indent=2,sort_keys=True))
