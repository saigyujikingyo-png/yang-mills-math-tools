"""Rational arithmetic for the monotone-mixture barrier and seam bounds."""
from fractions import Fraction as F
import json
from star import check
from proof import add,sub,dot,sq,mul,step,comp


def groups(n,i):
    return [(s,s^(1<<i)) for s in range(1<<n) if not (s>>i)&1]


def part(x,g):
    return tuple(x[s] for s in g)


def trial(n,seed):
    u=tuple(F(1+(i*i+5*seed*i+seed**2)%31) for i in range(2**n))
    v=tuple(reversed(u))
    D=sq(u)
    assert D==sq(v) and D>=dot(u,v)>0
    prev=u
    fs=u
    checks=0
    delta=F(0)
    for j,i in enumerate(list(range(n))+list(reversed(range(n)))):
        w=add(u,mul(F(1+j,n),v))
        assert all(0<=a<=b<=c for a,b,c in zip(fs,prev,w))
        new=[None]*len(u)
        for g in groups(n,i):
            b=part(w,g)
            a=part(u,g)
            z=part(v,g)
            f=part(fs,g)
            t=step(b,F(seed%3,4),f)
            assert 4*dot(z,sub(t,f))**2<=sq(a)*sq(z)
            delta+=dot(z,sub(t,f))
            for h,x in zip(g,t):
                new[h]=x
            # The balanced single-direction test, before normalization.
            c=add(a,z)
            cost=sq(comp(c,sub(z,a)))
            assert cost*sq(c)==4*(sq(a)*sq(z)-dot(a,z)**2)
            assert cost**2<=4*sq(a)*sq(z)
            checks+=1
        fs=tuple(new)
        prev=w
    assert dot(v,fs)==dot(v,u)+delta
    assert 0<=dot(v,fs)<=D
    return checks


def cut(n,seed):
    states=list(range(1<<n))
    weights=[F(1+(t*t+7*t*seed+2*seed)%19) for t in states]
    p=[r/sum(weights) for r in weights]
    obs=[F((seed*t+7*seed+t*t)%17) for t in states]
    g=[v-dot(p,obs) for v in obs]
    V=dot(p,[v*v for v in g])
    assert V>0
    phi=[]
    caps=[]
    for k in range(n+1):
        f=[]
        c=F(0)
        mask=(1<<k)-1
        for x in states:
            left=[y for y in states if not (y^x)&mask]
            right=[y for y in states if not (y^x) & ~mask]
            a=sum(p[y] for y in left)
            b=sum(p[y] for y in right)
            c=max(c,a*b/p[x])
            f.append(b*sum(p[y]*g[y] for y in left)/p[x])
        assert dot(p,f)==0 and dot(p,[a*a for a in f])<=V*c
        phi.append(f)
        caps.append(c)
    assert phi[-1]==g and all(a==0 for a in phi[0])
    total=F(0)
    for i in range(n):
        h=sub(phi[i+1],phi[i])
        for x,y in groups(n,i):
            assert p[x]*h[x]+p[y]*h[y]==0
        total+=n*dot(p,[a*a for a in h])
    assert V<=total<=4*n*n*V*max(caps)
    return total/V


def run():
    barrier=[]
    target=F(1,2**28)
    for i,row in enumerate(check()["rows"]):
        bound=F(row["bound_864"])
        a=2*(target/bound-1)
        minimum=a.numerator//a.denominator+1
        assert (1+F(minimum-1,2))*bound<=target
        assert (1+F(minimum,2))*bound>target
        assert minimum>10**((11,14,16)[i])
        barrier.append([row["beta_min"],str(bound),minimum])
    N=n=1024
    r=F(24,25)
    low=F(1)-F(2*N,49*n)
    up=r**N+F(n*N,2)*r**(N-1)
    assert up<F(4,10**13) and low==F(47,49)
    # The local product uses the same n*N single-coordinate projections.
    x,y=(F(3,5),F(4,5)),(F(4,5),F(3,5))
    current=x
    for j in range(1,n+1):
        b=add(mul(F(n-j,n),x),mul(F(j,n),y))
        assert min(sq(b),sq(current))>=F(49,50)
        assert dot(current,b)**2>=sq(current)*sq(b)*(1-F(2,49*n*n))**2
        current=b
    count=sum(trial(n,j) for n in (2,3,4) for j in range(1,9))
    vals=[cut(n,j) for n in (2,3,4) for j in range(1,9)]
    return dict(ward_rows=barrier,product_steps=n*N,monotone_upper_grid_1e18=1+int(up*10**18),
                local_lower=str(low),retained_pairs=count,cut_tables=len(vals),
                cut_ratio_grid_1e9=[int(min(vals)*10**9),1+int(max(vals)*10**9)])


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    print(json.dumps(run(),indent=2))
