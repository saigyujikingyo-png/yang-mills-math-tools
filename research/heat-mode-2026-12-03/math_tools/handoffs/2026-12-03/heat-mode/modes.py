"""An exact mode certificate for the original cyclic curl on the six-site torus."""
from fractions import Fraction as F
from itertools import combinations_with_replacement, combinations, product
from math import comb, prod, factorial, ceil, floor
from functools import lru_cache
import json

P,Q=F(12,25),F(7,20)
def factor(q,active):
    return (1+q+q*q)/(1-q*q) if active else (1-q)/(1+q)

def lambdas(t):
    return tuple(sum(t)-z for z in t)

def multipliers(t):
    return tuple(prod(factor(P if i==j else Q,v in (1,3)) for j,v in enumerate(t))
                 for i in range(3))

D1=multipliers((1,1,0))[0]
D6=multipliers((3,3,3))[0]
D8=multipliers((4,4,4))[0]
A=(D1,D6,D8)
Y=(F(1),F(1,6),F(1,8))
cap=F(3,8)
design=F(9,20)


def dot(a,b):
    return sum(x*y for x,y in zip(a,b,strict=True))


def bary(y,d):
    a,b=Y[0]-Y[2],Y[1]-Y[2]
    c,e=A[0]-A[2],A[1]-A[2]
    delta=a*e-b*c
    p=((y-Y[2])*e-b*(d-A[2]))/delta
    r=(a*(d-A[2])-c*(y-Y[2]))/delta
    w=(p,r,1-p-r)
    assert dot(w,Y)==y and dot(w,A)==d
    return w


W=bary(design,F(1))
# Upper plane in Q/H, with signed boosts from the two frozen contrasts.
B=tuple(u-v for u,v in zip(bary(design+1,F(1)),W))
C=tuple(u-v for u,v in zip(bary(design,F(0)),W))


def expr(co,x):
    return co[0]+co[1]*x**5+co[2]*x**7


@lru_cache(None)
def bern(co):
    """Bernstein coefficients of (a+b x^5+c x^7) on [0,3/8]."""
    return tuple(co[0]+co[1]*cap**5*F(comb(j,5),21)+co[2]*cap**7*int(j==7)
                 for j in range(8))


def defect(l,d):
    if not l:
        # That curl component is identically zero.
        return (F(0),)*8
    w=bary(F(1,l),d)
    assert w==tuple(W[i]+B[i]*(F(1,l)-design)-C[i]*(d-1) for i in range(3))
    return tuple(b-cap**(l-1)*F(comb(j,l-1),comb(7,l-1)) for j,b in enumerate(bern(w)))


def compressed(r):
    # On u_0+u_1+u_2=0. The same block controls complex coordinates.
    a,b,c=r
    return (a+c,b+c,a*b+a*c+b*c)


def full_certificate():
    assert min(W)>0 and min(bern(B))>0 and min(bern(C))>0
    assert min(bern(W))>0
    degenerate=negative=blocks=0
    negative_orbits=set()
    all_orbits={}
    grid=(0,1,3,4,3,1)
    for t in product(grid,repeat=3):
        l=lambdas(t)
        d=multipliers(t)
        cols=[defect(x,y) for x,y in zip(l,d)]
        v=list(zip(*cols))
        for j,r in enumerate(v):
            blocks+=1
            assert min(compressed(r))>=0,(t,j,r)
            if compressed(r)[2]==0:
                degenerate+=1
            if min(r)<0:
                negative+=1
                negative_orbits.add(tuple(sorted(t)))
        key=tuple(sorted(t))
        all_orbits[key]=all_orbits.get(key,0)+1
    assert sum(all_orbits.values())==216
    # Each contact can be realized in the cyclic difference subspace.
    for t,a,z in [((1,1,0),(1,1,0),1),((3,3,3),(0,0,1),6),((4,4,4),(0,0,1),8)]:
        f=[a[(i+2)%3]-a[(i+1)%3] for i in range(3)]
        assert sum(f)==0 and sum(map(abs,f))>0
        assert all(t[i] or not a[i] for i in range(3))
        for i,w in enumerate(f):
            if w:
                assert lambdas(t)[i]==z and multipliers(t)[i]==A[(1,6,8).index(z)]
                assert not any(defect(z,multipliers(t)[i]))
    assert negative_orbits=={(1,4,4),(3,4,4)}
    return dict(momentum=216,orbits=len(all_orbits),bernstein_blocks=blocks,
                singular_blocks=degenerate,blocks_with_negative_component=negative,
                negative_orbits=sorted(negative_orbits),d=list(map(str,A)),
                mixture=list(map(str,W)),inverse_coeff=list(map(str,B)),
                corner_coeff=list(map(str,C)))


def exp_minus_two():
    # Independent of the positive exponential series used by the upstream report.
    terms=[F((-2)**i,factorial(i)) for i in range(39)]
    lo,hi=sum(terms[:-1]),sum(terms)
    assert 0<lo<hi<cap and hi-lo<F(1,10**30)
    return lo,hi


def bound(w,lo,hi):
    # Outward evaluation of x*(w0+w1*x^5+w2*x^7).
    low=high=0
    for z,j in zip(w,[1,6,8]):
        low+=z*(lo if z>=0 else hi)**j
        high+=z*(hi if z>=0 else lo)**j
    return low,high


def heat():
    lo,hi=exp_minus_two()
    u,v=bound(W,lo,hi)
    b0,b1=bound(B,lo,hi)
    c0,c1=bound(C,lo,hi)
    assert 0<b0<=b1 and 0<c0<=c1 and 0<u<=v<F(49969735,10**9)<F(1,20)
    # Old scalar secant, checked separately with the exact transverse multiplicities.
    old=(13*hi+22*hi**8)/35
    slope=8*(lo-hi**8)/7
    assert old<F(50267462,10**9)
    table=[]
    eig=(0,1,3,4,3,1)
    for l in range(1,9):
        weight=(F(8,l)-1)/7
        cost=weight*lo+(1-weight)*lo**8-hi**l
        assert l in (1,8) or cost>0
        table.append(dict(lam=l,multiplicity=sum(i+j==l for i,j in product(eig,repeat=2)),
                          secant_gap_low_e12=0 if l in (1,8) else floor(cost*10**12)))
    assert sum(r['multiplicity'] for r in table)==35
    # The unrestricted scalar plane fails at these two triples. Sum-zero fixes it.
    for r in (1,3):
        t=(r,4,4)
        loss=[]
        for i,(l,d) in enumerate(zip(lambdas(t),multipliers(t))):
            w=bary(F(1,l),d)
            L,U=bound(w,lo,hi)
            loss.append((L-hi**l,U-lo**l))
        assert loss[0][1]<0 and loss[1]==loss[2] and loss[1][0]+2*loss[0][0]>0
    # Failure of the x<=3/8 certificate if indiscriminately extended to x=2/5.
    x=F(2,5)
    assert expr(bary(F(1,2),D6),x)<x
    # L=8, one fundamental transverse frequency, lambda=2-sqrt(2).
    # Bound the true value from below and the extrapolated chord from above.
    assert F(141,100)**2<2<F(142,100)**2
    true_low=sum((-F(118,100))**j/factorial(j) for j in range(6))
    chord_high=(F(8)/F(58,100)-1)*hi/7
    assert true_low>F(3,10)>F(1,4)>chord_high
    assert v<old
    return dict(secant=table,old_upper_e12=ceil(old*10**12),slope_lower_e12=floor(slope*10**12),
                ratio_lo_e14=floor(u*10**14),ratio_hi_e14=ceil(v*10**14),
                inverse_lo_e14=floor(b0*10**14),D_lo_e14=floor(c0*10**14))


if __name__=='__main__':
    print(json.dumps(dict(certificate=full_certificate(),heat=heat()),indent=2))
