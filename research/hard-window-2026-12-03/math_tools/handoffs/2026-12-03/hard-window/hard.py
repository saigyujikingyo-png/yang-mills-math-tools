"""Gauss-projected finite controls. The sign model is an audit, not an SU(2) sample."""
from fractions import Fraction as Q
from itertools import product, combinations
from math import prod
from functools import lru_cache
import json
g=tuple(product((-1,1),repeat=4))
spins=[j for j in range(16) if j.bit_count()%2==0]
b=(Q(1,3),Q(1,2),Q(1,4),Q(2,5))
def ch(x,j):return prod(x[i] for i in range(4) if j>>i&1)
def c(t,j):return ch(t,j)
def F(x):return x[0]*x[1]-2*x[1]*x[3]+x[0]*x[2]+Q(1,3)
def one(x):return Q(1)
def pair(x,y):return tuple(i*j for i,j in zip(x,y))
def K(t,x):return sum(prod(1+u*t[i]*x[i] for i in range(4)) for u in (-1,1))/2
mass=sum(c(b,j)**4 for j in spins)
@lru_cache(None)
def contracted(f):
    # opposing arc length 3, independent sign integration performed before taking the product
    opp=tuple(x**3 for x in b)
    return {z:K(opp,z)*sum(f(x)*f(pair(x,z)) for x in g)/(len(g)**2*mass) for z in g}
@lru_cache(None)
def w(f):
    fft={j:sum(f(x)*ch(x,j) for x in g)/len(g) for j in spins}
    return {i:c(b,i)*sum(c(b,j)**3*fft[i^j]**2 for j in spins)/mass for i in spins}
def eval2(f,t):
    a=sum(m*K(t,z) for z,m in contracted(f).items())
    h=sum(w(f)[j]*c(t,j)/c(b,j) for j in spins)
    assert a==h>=0
    return a
def normalized():
    assert sum(w(one).values())==1 and min(contracted(F).values())<0
    total=hard=0;wrong=0;dif=0;sample=None
    for ij in combinations(range(4),2):
        for low in product((Q(0),Q(1,2)),repeat=2):
            t=list(b)
            for i,u in zip(ij,low):t[i]*=u
            x,y=eval2(one,t),eval2(F,t)
            assert 0<x<=1 and y<=sum(w(F).values())
            hard+=1
            for e in sorted(set(range(4))-set(ij)):
                v=t[:];v[e]=2*b[e]/(1+b[e]**2)
                factor=(1+v[e])/(1+b[e])
                p,q=eval2(one,v),eval2(F,v)
                assert p<=x*factor and q<=x*factor*max(F(z)**2 for z in g)
                assert all(K(v,z)<=factor*K(t,z) for z in g)
                # Randomize a soft edge, then compare the two orderings of normalization.
                v[e]=b[e]/2
                a,h=eval2(one,v),eval2(F,v)
                m=Q(1,3)
                after=((1-m)*y+m*h)/((1-m)*x+m*a)
                before=(1-m)*y/x+m*h/a
                wrong+=int(before!=after)
                v[e]=(1-m)*b[e]+m*v[e]
                assert eval2(F,v)/eval2(one,v)==after
                if before!=after and sample is None:
                    sample=dict(hard_mass=str(x),raw_source=str(y),tilt_mass=str(p),right=str(after),wrong=str(before))
                # The common time sign cannot be integrated once per edge.
                for z in g:
                    if K(t,z)/K(b,z)!=prod(K(tuple(t[i] if i==j else b[i] for i in range(4)),z)/K(b,z) for j in ij):dif+=1
                total+=1
    return dict(hard_cases=hard,soft_cases=total,pairings=2*hard+6*total,wrong_ratio=wrong,
                wrong_shared_sign=dif,example=sample)

def rare():
    checks=0
    for n in range(1,49):
        p=Q(1,2**n)
        assert 1-p+p*Q(3,2)**n < 2
        assert p*n**2/p==n**2
        checks+=1
    # For a single rare spin copied to every translate, the joint estimate with b per copy fails.
    n=12;p=Q(1,2**n)
    assert p> (2*p)**2
    return dict(rare_examples=checks,unweighted_exp_bound=2,conditional_second_last=48**2,
                same_event_joint_over_product=2**n)

def coloring():
    # Compact and widely separated supports share a bound by the number of differences.
    checks=0;peak=0
    for n in [19,37,101,211]:
        for support in [(0,1),(0,1,2,6),(0,4,n//2,n//2+1),(0,n-2,n//2)]:
            seen=[];cols=[]
            for u in range(n):
                v={(u+i)%n for i in support}
                taboo={color for color,x in zip(cols,seen) if x&v}
                k=0
                while k in taboo:k+=1
                assert k<len(support)**2
                cols.append(k);seen.append(v)
            assert all(cols[i]!=cols[j] or not seen[i]&seen[j] for i in range(n) for j in range(i))
            checks+=n;peak=max(peak,max(cols)+1)
    return dict(vertices=checks,colors=peak)
if __name__=='__main__':print(json.dumps(dict(projected=normalized(),rare=rare(),color=coloring()),indent=2))
