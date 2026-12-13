"""Exact Z2 cylinder. Bit one is a negative face. No Monte Carlo."""
from collections import Counter,defaultdict,deque
from fractions import Fraction as F
from itertools import product
from math import comb
from functools import lru_cache
import json

SCALE=10**12
BITS=(0,1)


def count(x):
    return bin(x).count("1")


def interval(x):
    return [x.numerator*SCALE//x.denominator,-((-x.numerator*SCALE)//x.denominator)]


@lru_cache(None)
def graph(w,l):
    edges=[]
    n=w*l
    for t in range(l):
        for x in range(w):
            edges.append((w*t+x,w*t+(x-1)%w))
            if t:
                edges.append((w*t+x,w*(t-1)+x))
    assert len(edges)==w*(2*l-1)
    adj=defaultdict(list)
    change=[]
    for e,(a,b) in enumerate(edges):
        assert a!=b
        adj[a].append((b,e))
        adj[b].append((a,e))
        change.append((1<<a)^(1<<b))
    routes={0:()}
    todo=deque([0])
    while todo:
        a=todo.popleft()
        for b,e in adj[a]:
            if b not in routes:
                routes[b]=(e,)+routes[a]
                todo.append(b)
    assert len(routes)==n
    for j,seq in routes.items():
        delta=0
        for e in seq:
            delta^=change[e]
        assert delta==(1<<j)^1
        assert len(seq)==j//w+min(j%w,w-j%w)
    return routes,change


def links(w,l):
    paths,change=graph(w,l)
    n,m=w*l,len(change)
    faces=[0]*(1<<m)
    for x in range(1,1<<m):
        a=x&(-x)
        faces[x]=faces[x^a]^change[a.bit_length()-1]
    assert len(set(faces))==2**(n-1)
    assert set(Counter(faces).values())=={2**(m-n+1)}
    tests=0
    for j in range(1,n):
        mask=sum(1<<e for e in paths[j])
        for x,f in enumerate(faces):
            assert faces[x^mask]==f^(1<<j)^1
            assert (x^mask)^mask==x
            tests+=1
    return tests


def laws(n,tau,lam,root):
    # lam = exp(2 beta), root = exp(2 gamma), tau = parity bit.
    m=n-1
    r=(lam-1)/(lam+1)
    y=(-1)**tau*r**m
    p=root*(1+y)/(root*(1+y)+1-y)
    mu={x:lam**(m-count(x>>1))*(root if not x&1 else 1)
        for x in range(1<<n) if count(x)%2==tau}
    Z=sum(mu.values())
    mu={x:p0/Z for x,p0 in mu.items()}
    assert sum(a for x,a in mu.items() if x%2==0)==p
    signs=(p,1-p)
    given={x:t/signs[x%2] for x,t in mu.items()}
    return mu,signs,given


def pair(n,tau,lam):
    m=n-1
    bins=[]
    for bit in BITS:
        masses=[(j,comb(m,j)*lam**(m-j)) for j in range(bit,m+1,2)]
        Z=sum(x for _,x in masses)
        left=F(0)
        intervals=[]
        for k,b in masses:
            intervals.append((k,left,left+b/Z))
            left+=b/Z
        assert left==1
        bins.append(intervals)
    answer=[]
    for (k,u,v),(l,x,y) in product(*bins):
        b=min(v,y)-max(u,x)
        if b<=0:
            continue
        assert abs(k-l)==1
        more=max(k,l)
        bit=tau^(more%2)
        for mask in range(1<<m):
            if count(mask)!=more:
                continue
            a=(mask<<1)|bit
            for j in range(1,n):
                if a&(1<<j):
                    answer.append((a,a^(1<<j)^1,j,b/(more*comb(m,more))))
    margs=Counter()
    dist=Counter()
    for a,b,j,mass in answer:
        margs[a]+=mass
        margs[b]+=mass
        dist[j]+=mass
    _,_,given=laws(n,tau,lam,lam)
    assert margs==given and set(dist.values())=={F(1,m)}
    return answer


def flow(w,l,tau,lam,root,pairs):
    paths,change=graph(w,l)
    n=w*l
    m=n-1
    mu,signs,_=laws(n,tau,lam,root)
    V=signs[0]*signs[1]
    pieces=[Counter() for _ in change]
    usages=Counter()
    for a,b,j,mass in pairs:
        amount=mass*V*(1 if a&1 else -1)
        x=a
        for e in paths[j]:
            usages[e]+=mass
            pieces[e][x]-=amount
            x^=change[e]
            pieces[e][x]+=amount
            if x!=b:
                assert mu[x]>=mu[a]
        assert x==b
    for x,t in mu.items():
        val=sum(z[x] for z in pieces)
        assert val==t*(int(not x&1)-signs[0])
    dmax=max(map(len,paths.values()))
    avg=F(sum(map(len,paths.values())),m)
    assert sum(usages.values())==avg
    cost=F(0)
    tree=F(0)
    for e,z in enumerate(pieces):
        for x,d in list(z.items()):
            assert z[x^change[e]]==-d
        val=sum(t*t/mu[x] for x,t in z.items())
        c=usages[e]
        assert val<=2*m*V*c*c
        cost+=len(change)*val
        if c:
            tree+=val*avg/c
    assert cost<=2*m*len(change)*dmax*V and tree<=2*m*avg*avg*V
    return cost/V,tree/V


def exchange(w,l,tau,lam,pairs):
    paths,_=graph(w,l)
    n=w*l
    mu,p,given=laws(n,tau,lam,lam)
    nu,q,both=laws(n,tau,lam,1/lam)
    assert given==both
    # Construct forward and reverse kernels from each conditional pair.
    cond=defaultdict(dict)
    for x,y,j,mass in pairs:
        assert y not in cond[x] and x not in cond[y]
        cond[x][y]=mass/given[x]
        cond[y][x]=mass/given[y]
    def kernel(x,p,q):
        b=x&1
        same=min(F(1),q[b]/p[b])
        table={x:same}
        for y,r in cond[x].items():
            table[y]=(1-same)*r
        assert sum(table.values())==1
        return table
    total=length=F(0)
    for x,mass in mu.items():
        for y,v in kernel(x,p,q).items():
            value=mass*v
            assert value==nu[y]*kernel(y,q,p)[x]
            if x!=y:
                j=(x^y).bit_length()-1
                assert x^y==(1<<j)^1
                length+=value*len(paths[j])
            total+=value
    assert total==1
    mean=F(sum(map(len,paths.values())),n-1)
    assert length==abs(p[0]-q[0])*mean
    return length


def circles(w,s,L,d,lam):
    assert s%2==0 and d>=1 and L>=2*d
    h=s//2
    r=(lam-1)/(lam+1)
    def T(t,a,b):
        return (1+(-1)**(a^b)*r**(w*t))/2
    def weight(x,y,z,u,v):
        return T(h,x,y)**2*T(d,z,u)*T(d,z,v)*T(L-2*d,v,u)/((1+r**(w*s))*(1+r**(w*L)))
    A=changed=total=F(0)
    for x,y,z,u,v in product(BITS,repeat=5):
        a=weight(x,y,z,u,v)
        b=weight(z,y,x,u,v)
        total+=a
        if x==z:
            gain=a
        else:
            gain=(T(h,x,y)*T(h,z,y)*(1-r**(2*w*d))/4*T(L-2*d,v,u)
                  /((1+r**(w*s))*(1+r**(w*L))))
            changed+=gain
        assert a*b==gain*gain
        A+=gain
    assert total==1 and A==F(1,2)+changed
    top=(1+r**(w*(L+s)))/((1+r**(w*s))*(1+r**(w*L)))
    assert F(1,2)<A<=top
    if L==2*d:
        assert A==top
    # Four arms with no transport. Two copies of each equal length.
    ratio=(1-r*r)**2/((1-r**(2*w*h))*(1-r**(2*w*d)))
    assert 0<ratio<1
    return dict(width=w,s=s,L=L,d=d,exp2beta=int(lam),A=interval(A),
                unequal=interval(changed),frozen_unequal=interval(changed*ratio),
                frozen_share_unequal=interval(ratio))


def run():
    records=[]
    trials=0
    flips=0
    for w,l in ((2,2),(3,2),(2,4)):
        flips+=links(w,l)
        for tau in BITS:
            for L in (1,2,16,10**9):
                lam=F(L)
                joint=pair(w*l,tau,lam)
                avg=exchange(w,l,tau,lam,joint)
                for x in (lam,F(1),1/lam):
                    a,b=flow(w,l,tau,lam,x,joint)
                    trials+=1
                    if L==16 and x==lam:
                        records.append(dict(width=w,length=l,negative_boundary=tau,
                           expected_flips=interval(avg),uniform_cost=interval(a),tree_cost=interval(b)))
    tables=[circles(2,4,8,4,F(16)),circles(2,4,16,4,F(16)),
            circles(2,4,16,8,F(16)),circles(2,4,16,4,F(10**3))]
    assert tables[1]["A"][1]<tables[2]["A"][0]
    return dict(scale=SCALE,flip_tests=flips,flow_tests=trials,
                exchange_tests=trials//3,samples=records,two_circles=tables)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    print(json.dumps(run(),indent=2))
