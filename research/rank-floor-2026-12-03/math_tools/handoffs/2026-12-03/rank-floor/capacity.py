"""Exact rank preflight, disjoint symmetry floors, and one cyclic permutation seam."""
from fractions import Fraction as Q
from itertools import product
from math import floor
import json


def rat(x):
    if isinstance(x,float):
        raise TypeError("use integers or rational strings")
    return Q(x)


def protected(s,c,u,g=2,other=(),same=()):
    """Pure upper bound under g equal target eigenvalues >= u. No rounding."""
    s,c,u=map(rat,(s,c,u))
    if s<1 or c<1 or not 0<u<=1 or not isinstance(g,int) or g<1:
        raise ValueError("invalid upper-bound inputs")
    # Only the target sector can lose its first g mandatory weights.
    same=sorted(map(rat,same),reverse=True)
    other=list(map(rat,other))
    if any(not 0<=x<=1 for x in same+other):
        raise ValueError("inconsistent thermal weight")
    tail=sorted(same[g:]+other,reverse=True)
    out=[]
    for z in (u,Q(1)):
        D,E=s+g*z,c+g*z*z
        total,energy=D+sum(tail),E+sum(x*x for x in tail)
        for i,x in enumerate(tail):
            out.append((energy/total**2,z,i))
            total+=1-x
            energy+=1-x*x
        j=max(len(tail),floor(D-2*E))
        out.extend(((E+k)/(D+k)**2,z,k) for k in (j,j+1))
    return max(out)[0]


def preflight(rank,u="4/5",g=2,bits=72):
    """Necessary lower bound on the tested cap. Sharp minimax for g=1,2."""
    u=rat(u)
    if not 0<u<=1 or g not in (1,2) or not isinstance(rank,int) or rank<0:
        raise ValueError("bad rank or target")
    def f(z,t):
        return (1+g*z*z+rank*t*t)/(1+g*z+rank*t)**2
    a=(1+g*u*u)/(1+g*u)
    low=1/(rank+(1+g*u)**2/(1+g*u*u))
    assert f(u,a)==low and 2*a>=1
    if f(1,a)<=low:
        return low,low
    left,right=a,Q(1)
    for _ in range(bits):
        t=(left+right)/2
        if f(u,t)<f(1,t):
            left=t
        else:
            right=t
    return max(f(u,left),f(1,right)),min(f(1,left),f(u,right))


def outside_preflight(rank,extra,u="4/5",g=2):
    """A necessary threshold only when the augmented trial list is admissible."""
    extra=tuple(map(rat,extra))
    u=rat(u)
    if min(extra,default=0)<0 or max(extra,default=0)>1 or not 0<u<=1 or rank<0 or g<1:
        raise ValueError("inadmissible capacity data")
    D=1+g*u+sum(extra)
    B=1+g*u*u+sum(x*x for x in extra)
    return 1/(rank+D*D/B)


def first_possible(p0,u="4/5",g=2):
    p=rat(p0)
    if not 0<p<=1:
        raise ValueError("purity outside (0,1]")
    # First rank whose minimum is strictly below p. Endpoints are conservative.
    j=max(0,floor(1/p)-1-g)
    while True:
        lo,hi=preflight(j,u,g)
        if hi<p:
            return j
        if lo<p:
            raise ArithmeticError("increase the precision for this equality case")
        j+=1


def cycle_cap(ratio_lower,u="4/5"):
    """Necessary upper bound on purity if an E doublet has eigenvalue >=u."""
    r,u=rat(ratio_lower),rat(u)
    if not 0<=r<=1 or not 0<u<=1:
        raise ValueError("bad cyclic trace ratio or short-time threshold")
    w=2*(1-r)/3
    if w==0:
        return Q(0)
    m=w/(2*u)
    k=floor((1-w)/m)
    edge=w*w/2+k*m*m+(1-w-k*m)**2
    j=k+1
    knot=(2*u*u+j)/(2*u+j)**2
    return max(edge,knot)


def seam_cap(label_lower,u="4/5"):
    """Combined nonidentity frequency in the equal-prior I,C,C^{-1} ensemble."""
    b=rat(label_lower)
    if not 0<=b<=Q(2,3):
        raise ValueError("inconsistent nonidentity frequency")
    return cycle_cap(b/(2*(1-b)),u)


def gram_scalar(a_lo,a_hi,h_lo,h_hi):
    """Rigorous, conservative bounds from one *joint* Gram event and G0=1."""
    al,ah,hl,hh=map(rat,(a_lo,a_hi,h_lo,h_hi))
    if not (0<=al<=ah<=1 and 0<=hl<=hh<=1 and max(al*al,hl)<=min(hh,ah)):
        raise ValueError("inconsistent moments")
    if ah==0:
        return dict(full=Q(0),omitted=Q(0))
    return dict(full=max(al,hl/ah),omitted=max(Q(0),hl/ah-ah))


def controls():
    u=Q(4,5)
    rows=[]
    for rank in range(13):
        lo,hi=preflight(rank)
        assert hi-lo<Q(1,10**19)
        assert lo>=Q(57,169+57*rank)
        if rank<=5:
            assert lo==hi==Q(57,169+57*rank)
        rows.append([rank,int(lo*10**12),-int((-hi*10**12).__floor__())])
    # A genuine positive reversible chain, on 3 x 2 x 2 states.
    r,b,h,w=Q(1,10),Q(1,2),Q(1,5),Q(2,5)
    a=b*(w+(1-w)*h)
    k=w*(1-w)*b*b*(1-h)**2
    ell=k/a
    s,c=1+a,1+a*a+2*k
    p=(1+2*r*r)/(1+2*r)**2*(1+b*b)/(1+b)**2*(1+h*h)/(1+h)**2
    states=list(product(range(3),(-1,1),(-1,1)))
    P=[[((1-r)/3+r*(i==j))*((1-b)/2+b*(d==e))*((1-h)/2+h*(z==t))
        for j,e,t in states] for i,d,z in states]
    assert min(map(min,P))>0 and all(sum(row)==1 for row in P)
    assert sum(x*x for row in P for x in row)==p*sum(P[i][i] for i in range(12))**2
    # Coefficients of the two orthonormal sign eigenvectors squared are w and 1-w.
    for vec,lam in (([d for i,d,z in states],b),([d*z for i,d,z in states],b*h)):
        assert all(sum(x*y for x,y in zip(row,vec))==lam*v for row,v in zip(P,vec))
    old=protected(s,c,u,same=[ell])
    fixed=protected(s,c,u,other=[ell])
    full=protected(1,1,u,other=[a+ell])
    assert old==Q(551,1859)>p>fixed==Q(53509,196249)
    assert full<p and a+ell==(a*a+k)/a
    repeat=protected(1,1,u,other=[u])
    assert repeat<Q(57,169)==protected(1,1,u)
    # 1/10, alpha=2/5 only enters the finite example. These data are synthetic.
    assert protected(1,1,u,other=[Q(9,50)])<Q(3,10)
    assert protected(1,1,u,other=[Q(179,1000)])>Q(3,10)
    assert cycle_cap(Q(1,4))==Q(33,128)
    assert cycle_cap(Q(7,50))<Q(3,10)<cycle_cap(Q(13,100))
    assert seam_cap(Q(7,32))==cycle_cap(Q(7,50)) and seam_cap(Q(1,3))==Q(33,128)
    assert outside_preflight(3,[])==Q(57,340)
    assert outside_preflight(3,[Q(1,10**15)]*1000)>Q(3,25)
    assert (Q(13,5)+Q(887,1000))**2 < Q(57,25)*(Q(25,3)-3)
    # Trace of the actual three-cycle on the same strictly positive 12-state model.
    rot=sum(P[i][states.index(((x+1)%3,d,v))] for i,(x,d,v) in enumerate(states))
    zall=sum(P[i][i] for i in range(12))
    assert rot/zall==(1-r)/(1+2*r) and Q(2,3)*(1-rot/zall)==2*r/(1+2*r)
    assert p>cycle_cap(rot/zall)
    assert gram_scalar(a,a,a*a+k,a*a+k)==dict(full=a+ell,omitted=ell)
    # Verify interval optimization against normalized thermal weights.
    seen=0
    for levels in product(range(1,11),repeat=3):
        src=Q(levels[0],10)
        if src<u:
            continue
        for m in (1,2,3):
            e=[src]*2+[Q(levels[1],10)]*(2*m)
            rest=[Q(1),Q(levels[2],10)]
            t=sum(e+rest)
            q=1-Q(3,2)*sum(e)/t
            if q<0:
                continue
            actual=sum(x*x for x in e+rest)/t**2
            assert actual<=cycle_cap(q)<=Q(57,169)
            seen+=1
    # Compare the protected-list bound with finite enumerations.
    count=0
    for z,x,y,v in product((Q(i,10) for i in range(11)),repeat=4):
        if z<u or x<Q(1,5) or v<Q(1,10):
            continue
        for g in (1,2):
            num=c+g*z*z+x*x+y*y+v*v
            den=(s+g*z+x+y+v)**2
            assert num/den<=protected(s,c,u,g,other=(Q(1,5),),same=(u,)*g+(Q(1,10),))
            count+=1
    return dict(rank_min_brackets_trillionths=rows,
        first_possible={str(q):first_possible(q) for q in ("3/10","1/5","3/20","3/25","1/10","1/20")},
        exact_example=dict(A=a,K=k,forced_omitted=ell,p=p,unlabelled=old,
                           disjoint_omitted=fixed,disjoint_full=full,full_floor=a+ell),
        false_reuse=repeat,sign_at_18_percent=protected(1,1,u,other=[Q(9,50)]),
        cycle={str(t):cycle_cap(t) for t in (0,"13/100","7/50","1/4","1/3","1/2")},
        cycle_tests=seen,protected_tests=count,model_cyclic_ratio=rot/zall,
        model_seam_gate=cycle_cap(rot/zall))


def serial(obj):
    if isinstance(obj,Q):
        return str(obj)
    raise TypeError(type(obj))


if __name__=="__main__":
    print(json.dumps(controls(),default=serial,indent=2))
