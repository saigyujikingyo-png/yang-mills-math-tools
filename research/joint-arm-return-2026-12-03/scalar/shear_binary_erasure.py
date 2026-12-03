"""Exact binary and conditional-cost controls for the improved two-arm comparison."""
from fractions import Fraction as Q
from itertools import product
import json


def lift(H,K,p):
    """Decompose the binary experiment into an erasure and a saturated arm."""
    R=H**2
    D=K**2
    y=D*p/(1+(D-1)*p)
    delta=y-p
    t=delta/(H-1)
    if delta==0:
        return Q(1),p,p,p,'constant'
    if min(p,1-y)>=t:
        erase=1-delta-2*t
        a,b=1/(1+H),H/(1+H)
        w=(p-t)/erase if erase else Q(0)
        branch='balanced'
    elif p<t:
        a=p
        b=R*p/(1+(R-1)*p)
        erase=(R-D)/((R-1)*(1+(D-1)*p))
        w=p
        branch='left'
    else:
        b=y
        a=1-R*(1-y)/(1+(R-1)*(1-y))
        erase=(R-D)/((R-1)*(1+(D-1)*(1-y)))
        w=y
        branch='right'
    assert 0<=w<=1 and 0<=a<b<=1
    assert erase*w+(1-erase)*a==p and erase*w+(1-erase)*b==y
    assert b*(1-a)==R*a*(1-b)
    assert 1-(K-1)*(H+1)/((K+1)*(H-1))<=erase<=1
    return erase,w,a,b,branch


def retained(pi,x,y):
    """Posterior variance divided by the prior variance for two binary observations."""
    total=Q(0)
    for j,k in product((0,1),repeat=2):
        a,b=[(x[t] if j else 1-x[t])*(y[t] if k else 1-y[t]) for t in (0,1)]
        total+=a*b/((1-pi)*a+pi*b)
    return total


def test():
    single=paired=merged=0
    labels=set()
    for H in map(Q,(2,3,4,5)):
        u=(H-1)/(H+1)
        r=u**2
        c=(1-r)/(1+r)
        h=1-c
        b=c*r
        legs=[]
        for j in range(5):
            K=1+(H-1)*j/4
            v=(K-1)/(K+1)
            for p in (Q(1,100),1/(1+K),Q(1,3),Q(4,5),Q(99,100)):
                er,w,a,d,label=lift(H,K,p)
                labels.add(label)
                assert er>=1-v/u
                legs.append(((p,K*K*p/(1+(K*K-1)*p)),1-v/u))
                single+=1
        for (x,s),(y,t),pi in product(legs,legs,(Q(1,9),Q(1,2),Q(3,5))):
            assert retained(pi,x,y)>=c+b*(s+t)+2*r*r*s*t/(1+r)
            paired+=1
        for i in range(17):
            for j in range(17-i):
                x,y=Q(i,8),Q(j,8)
                assert h-b*(x+y)-(h-b*x)*(h-b*y)>=c*r**2
                assert (h-b*x)*(h-b*y)<=(h-b*(x+y)/2)**2
                merged+=1
        x=(1/(1+H),H/(1+H))
        assert retained(Q(1,2),x,x)==c
    assert labels=={'balanced','left','right','constant'}
    return dict(single=single,posterior=paired,merge=merged,branches=sorted(labels))


def circle():
    """Exact six-site periodic binary chain. Condition on central, left and right cuts."""
    rho=Q(2,3)
    records={}
    norm=Q(0)
    for x in product((-1,1),repeat=6):
        p=Q(1)
        for i in range(6):
            p*=(1+rho*x[i]*x[(i+1)%6])/2
        norm+=p
        # The score has zero conditional expectation at fixed neighbours.
        a=x[0]
        m=-rho*x[-1]/(1+rho**2)
        n=-rho*x[1]/(1+rho**2)
        key=x[0],x[4],x[2]
        w,u,v,cost=records.get(key,(Q(0),)*4)
        records[key]=w+p,u+p*m,v+p*n,cost+p*(a+m+n)**2
    triples=[(w/norm,x,y,z,m/w,n/w,cost/w) for (x,y,z),(w,m,n,cost) in records.items()]
    raw=sum(p*cost for p,x,y,z,m,n,cost in triples)
    paired=sum(p*(x+m+n)**2 for p,x,y,z,m,n,cost in triples)
    noise=sum(p*(m-n)**2 for p,x,y,z,m,n,cost in triples)
    projected=outer=Q(0)
    for root in (-1,1):
        rows=[row for row in triples if row[1]==root]
        mass=sum(row[0] for row in rows)
        mean=sum(p*m for p,x,y,z,m,n,cost in rows)/mass
        assert mean==sum(p*n for p,x,y,z,m,n,cost in rows)/mass
        projected+=mass*(root+2*mean)**2
        outer+=sum(p*(m-mean)*(n-mean) for p,x,y,z,m,n,cost in rows)
    assert norm==1+rho**6 and raw>paired and outer>0 and paired==projected+noise+4*outer
    for y,z in product((-1,1),repeat=2):
        assert sum(p*(x+m+n) for p,x,i,j,m,n,cost in triples if (i,j)==(y,z))==0
    return dict(raw=str(raw),triple=str(paired),projected=str(projected),
                noise=str(noise),missing_outer=str(4*outer))


if __name__=='__main__':
    print(json.dumps(dict(binary=test(),finite_circle=circle()),indent=2))
