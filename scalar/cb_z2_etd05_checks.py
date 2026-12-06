"""Finite exact controls for the CB-Z2 envelope, closed surface counting and Haar gate.
No physical-scale RG or continuum certification.
"""
from fractions import Fraction as F
from itertools import product,combinations
from math import prod
import random

def rank(rows):
    piv={}
    for x in rows:
        while x:
            k=x.bit_length()-1
            if k not in piv:piv[k]=x;break
            x^=piv[k]
    return len(piv)

def law(rows,z,ps):
    n=len(rows);w=[]
    for mask in range(1<<n):
        inds=[i for i in range(n) if mask>>i&1];a=[rows[i] for i in inds];r=rank(a)
        compatible=z is None or rank([rows[i]|(z[i]<<6) for i in inds])==r
        w.append(prod(ps[i] if mask>>i&1 else 1-ps[i] for i in range(n))*F(int(compatible),1<<r))
    Z=sum(w);return [x/Z for x in w]

def rank_tests():
    # Every increasing event on four bits, not just joint inclusion events.
    m=4;subs=range(1<<m)
    ups=[tuple(i for i in subs if mask>>i&1) for mask in range(1<<(1<<m)) if all(not(mask>>i&1) or all(mask>>j&1 for j in subs if i&j==i) for i in subs)]
    assert len(ups)==168
    rng=random.Random(20261206);count=0;checks=0
    for _ in range(64):
        D=[rng.randrange(1<<4) for _ in range(m)];t=[rng.randrange(2) for _ in D];C=[d|(v<<4) for d,v in zip(D,t)];z=[rng.randrange(2) for _ in D]
        ps=[F(rng.randrange(1,9),10) for _ in D];hi=[p+(1-p)*F(rng.randrange(0,9),10) for p in ps]
        a=law(C,z,ps);b=law(C,None,ps);c=law(C,None,hi)
        for U in ups:
            assert sum(a[i] for i in U)<=sum(b[i] for i in U)<=sum(c[i] for i in U);checks+=1
        det=[i for i in subs if rank([C[j] for j in range(m) if i>>j&1])>rank([D[j] for j in range(m) if i>>j&1])]
        # Direct partition functions for arbitrary sign z and all x,m.
        def part(v,zz):
            return sum(prod(1 if ((D[i]&x).bit_count()%2)^v*t[i]==zz[i] else 1-ps[i] for i in range(m)) for x in range(16))/16
        Z=[part(v,z) for v in (0,1)];Z0=[part(v,[0]*m) for v in (0,1)]
        assert abs(Z[0]-Z[1])/sum(Z)<=sum(a[i] for i in det)<=sum(b[i] for i in det)
        assert (Z0[0]-Z0[1])/sum(Z0)==sum(b[i] for i in det);count+=1
    print('all-upset domination comparisons',checks,'signed partition / unfrustrated detector identities',count)

def topology_shift_tests():
    # Model an exact cocycle offset z = D x0 + C twist0 and arbitrary amplitudes.
    rng=random.Random(52);n=5;R=9;k=3;checks=0
    for _ in range(128):
        D=[rng.randrange(1<<n) for _ in range(R)];T=[rng.randrange(1<<k) for _ in D]
        p=[F(rng.randrange(1,9),10) for _ in D];x0=rng.randrange(1<<n);t0=rng.randrange(1<<k)
        z=[((d&x0).bit_count()+(t&t0).bit_count())%2 for d,t in zip(D,T)]
        def Z(t,offset):
            return sum(prod(1 if (((D[i]&x).bit_count()+(T[i]&t).bit_count())%2)==offset[i] else 1-p[i] for i in range(R)) for x in range(1<<n))/F(1<<n)
        for t in range(1<<k):
            assert Z(t,z)==Z(t^t0,[0]*R);checks+=1
    print('exact full-twist cocycle shifts',checks)

def lattice(N):
    d=len(N);sites=list(product(*(range(n) for n in N)))
    def plus(x,j):y=list(x);y[j]=(y[j]+1)%N[j];return tuple(y)
    edge={(x,i):j for j,(x,i) in enumerate(product(sites,range(d)))}
    faces=[];bd=[];idx={}
    for x in sites:
        for i,j in combinations(range(d),2):
            idx[x,i,j]=len(faces);faces.append((x,i,j));ee={edge[x,i],edge[plus(x,i),j],edge[plus(x,j),i],edge[x,j]};assert len(ee)==4;bd.append(ee)
    inc=[set() for _ in edge]
    for i,ee in enumerate(bd):
        for e in ee:inc[e].add(i)
    cubes=[]
    for x in sites:
        for i,j,k in combinations(range(d),3):cubes.append({idx[x,i,j],idx[plus(x,k),i,j],idx[x,i,k],idx[plus(x,j),i,k],idx[x,j,k],idx[plus(x,i),j,k]})
    return faces,bd,inc,cubes

def components(S,bd,inc):
    remain=set(S)
    while remain:
        a=min(remain);Q=[a];remain.remove(a);C={a}
        while Q:
            f=Q.pop()
            for e in bd[f]:
                for g in inc[e]&remain:remain.remove(g);C.add(g);Q.append(g)
        yield C

def encode(C,bd,inc):
    root=min(C);seen={root};edges=set(bd[root]);done=set();choices=[]
    while edges-done:
        e=min(edges-done);done.add(e);seen_at=len(inc[e]&seen);new=(inc[e]&C)-seen
        assert seen_at>=1 and (seen_at+len(new))%2==0
        assert len(new)<=6-seen_at
        choices.append((e,tuple(sorted(new))));seen|=new
        for f in new:edges|=bd[f]
    assert seen==C and len(done)<=2*len(C) and sum(len(s) for _,s in choices)==len(C)-1
    # Decode without the target C; order is a deterministic function of discovered faces.
    known={root};pending=set(bd[root]);processed=set()
    for e,new in choices:
        assert e==min(pending-processed) and set(new)<=inc[e]-known
        processed.add(e);known.update(new)
        for f in new:pending|=bd[f]
    assert known==C and pending==processed

def surface_tests():
    rng=random.Random(31);checks=0
    for N in ((2,2,2,2),(2,3,4,2),(3,3,3,3)):
        fs,bd,inc,cubes=lattice(N);assert max(map(len,inc))<=6
        planes=[{f for f,(x,i,j) in enumerate(fs) if (i,j)==(2,3) and x[:2]==(a,b)} for a,b in product(range(N[0]),range(N[1]))]
        for _ in range(256):
            C=set()
            for S in rng.sample(cubes+planes,rng.randrange(1,min(30,len(cubes))+1)):C^=S
            for D in components(C,bd,inc):
                assert all(len(inc[e]&D)%2==0 for e in set.union(*(bd[f] for f in D)))
                encode(D,bd,inc);checks+=1
    print('closed connected components, exact queue encoding/decoding',checks)

def exp_bounds(x,n=60):
    t=s=F(1)
    for i in range(1,n+1):t*=x/i;s+=t
    r=x/(n+1);assert 0<=r<1
    return s,s+t*r/(1-r)

def certificate():
    x=F(6,25);M=max(5*x+10*x**3+x**5,1+6*x*x+x**4);C=F(759,100);assert M*M/x<C
    beta=F(49,1000);p=F(7,6)*beta
    _,e2=exp_bounds(4*beta+beta*beta/3);_,e4=exp_bounds(2*beta+2*beta*beta/3);_,e6=exp_bounds(beta*beta)
    assert beta*beta/2*e2<=p**2 and beta**4*e4<=p**4 and F(5,2)*beta**6*e6<=p**6
    r=C*p;assert r<1
    b=32*x*r**16/(1-r);assert b<F(1,40000)
    print('queue M',float(M),'base',float(M*M/x),'rational 4^3x8 beta',float(beta),'b upper',float(b),'p upper',float(b/(1+b)))
if __name__=='__main__':
    rank_tests();topology_shift_tests();surface_tests();certificate()
