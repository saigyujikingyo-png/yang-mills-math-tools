"""Heat-distributed displacements with an exact six-box certificate and continuum readout."""
from math import comb, prod, ceil, floor
from fractions import Fraction as F
from itertools import product
from modes import P,Q,D6,D8,design,exp_minus_two,lambdas,multipliers,compressed

import json

def A(q):
    return (1+q*q)/(1-q*q)

def B(q):
    return 2*q/(1-q*q)

def one(q,y):
    return A(q)-B(q)*y


def at_limit(y):
    return one(P,y)*one(Q,y)*one(Q,y**3)


def invert(eta,scale=10**12):
    if not D8<eta<A(P)*A(Q)**2:
        raise ValueError('use a threshold strictly between the zero and high-mass limits')
    i,j=0,scale
    while j-i>1:
        z=(i+j)//2
        if at_limit(F(z,scale))>=eta:
            i=z
        else:
            j=z
    l,r=F(i,scale),F(j,scale)
    assert at_limit(l)>=eta>at_limit(r)
    return dict(y=[str(l),str(r)],heat_upper_e10=ceil(r**4*10**10),
                gap_lower_e10=floor((r**-2-1)/4*10**10))


def product_polys(a,b):
    y=[F(0)]*(len(a)+len(b)-1)
    for i,u in enumerate(a):
        for j,v in enumerate(b):
            y[i+j]+=u*v
    return y


def multipoly(t,i):
    y=[F(1)]
    for j,k in enumerate(t):
        q=P if i==j else Q
        row=[A(q)]+[F(0)]*k
        row[k]-=B(q)
        y=product_polys(y,row)
    return y+[F(0)]*(13-len(y))


def bn(p):
    # z in [0,1/2]. Polynomial is linear in the Bernstein control values.
    return [sum(p[k]*F(comb(i,k),comb(12,k)*2**k) for k in range(i+1))
            for i in range(13)]


def evaluate(poly,lo,hi):
    def bound(x,y):
        return sum(t*(x if t>=0 else y)**i for i,t in enumerate(poly))
    return bound(lo,hi),bound(hi,lo)


def anchors():
    h1=multipoly((0,0,1),0)
    h3=multipoly((0,0,3),0)
    h2=multipoly((1,1,1),0)
    d=multipliers((0,0,1))[0]
    # plane = K + p(D-1) + s(.45-G)
    s=[F(3,2)*(b-a) for a,b in zip(h1,h3)]
    p=[(b-a-c/2)/(D6-d) for a,b,c in zip(h1,h2,s)]
    k=[a-b*(d-1)-c*(design-1) for a,b,c in zip(h1,p,s)]
    w2=(1-d)/(D6-d)
    w1=F(3,2)*(design-F(1,3)-w2/6)
    w3=1-w1-w2
    assert min(w1,w2,w3)>0 and w1+w2/2+w3/3==design
    assert (w1+w3)*d+w2*D6==1
    assert k==[w1*a+w2*b+w3*c for a,b,c in zip(h1,h2,h3)]
    return k,p,s,[w1,w2,w3]


def six():
    K,p,s,w=anchors()
    assert min(bn(K))>0 and min(bn(p))>0 and min(bn(s))>=0
    tests=zero=0
    for t in product((0,1,3,4),repeat=3):
        for i,(l,d) in enumerate(zip(lambdas(t),multipliers(t))):
            if not l:
                continue
            defect=[u-k-r*(d-1)-z*(design-F(1,l)) for u,k,r,z in zip(multipoly(t,i),K,p,s)]
            assert min(bn(defect))>=0,(t,i,bn(defect))
            zero+=int(not any(defect))
            tests+=1
    x,y=exp_minus_two()
    k,kh=evaluate(K,x,y)
    a,ah=evaluate(p,x,y)
    b,bh=evaluate(s,x,y)
    assert k>F('.4226983607') and k-F(3,5)*ah>0
    assert kh-F(2,5)-F(3,5)*a<0
    h,a4,dh,g=map(F,['.0003433247956','.0008898176422','.0006833357675','.00004535016528'])
    hs=F(5,3)*(a4-dh)
    assert hs>h
    residual=(k-F(2,5))*hs+a*dh+b*g
    absolute=(k-F(3,5)*a)*h+a*a4+b*g
    assert residual>F('.00020919552') and absolute>F('.00034664967')
    return dict(triples=tests,contacts=zero,weights=list(map(str,w)),
                K_low_e14=floor(k*10**14),p_low_e14=floor(a*10**14),s_low_e14=floor(b*10**14),
                absolute_low_e14=floor(absolute*10**14),Dbar_minus_04_low_e14=floor(residual*10**14))


def all_boxes():
    a,b=4*P/(1-P)**2,4*Q/(1-Q)**2
    V=(1+a)*(1+b)**2-1
    I=(1+a/2)*(1+b/2)**2-1
    count=0
    for z in product([0,1],repeat=3):
        losses=[sum(z)-z[i] for i in range(3)]
        for scale,upper in [(F(1),V),(F(1,2),I)]:
            gain=[prod(1+scale*(a if i==j else b)*u for j,u in enumerate(z))-1
                  for i in range(3)]
            target=[F(k,2)*V if scale==1 else I*int(k>0) for k in losses]
            low=[b*k if scale==1 else b*int(k>0)/2 for k in losses]
            for residual in [[y-x for x,y in zip(gain,target)],[x-y for x,y in zip(gain,low)]]:
                assert min(compressed(residual))>=0
                count+=1
    return dict(vertex_checks=count,constant=str(D8),fixed_lag=str(D8*V),
                shared_hi=str(D8*V/2),independent_hi=str(D8*I),both_low=str(D8*b/2),
                independent_upper=float(D8*I),shared_upper=float(D8*V/2),
                simultaneous_lower=float(D8*b/2))


if __name__=='__main__':
    print(json.dumps(dict(all_boxes=all_boxes(),finite=six(),continuum=invert(F(2,5))),indent=2))
