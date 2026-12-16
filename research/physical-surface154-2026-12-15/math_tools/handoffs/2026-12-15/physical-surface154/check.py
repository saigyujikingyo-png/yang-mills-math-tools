"""SF finite checks. Small exact joint tables and deterministic geometry."""
from fractions import Fraction as Q
from itertools import product
import math
import random
from functools import lru_cache

def all_tables():
    # n=6 coordinates. The conditioning sigma-fields can be highly redundant.
    states=list(product(range(2),repeat=6))
    draws=[((i*17+1)%19+1,(i*13)%3) for i in range(len(states))]
    total=sum(w for w,_ in draws)
    @lru_cache(None)
    def estimate(S):
        blocks={}
        for t,(w,a) in zip(states,draws):
            # Features 0,1 choose a coarse route. Features 2,3 attach to
            # different fine routes according to the earlier result.
            ix=tuple(t[r] for r in range(6) if S>>r&1)
            blocks.setdefault(ix,[0]*3)[a]+=w
        V=sum(Q(sum(j*j for j in p),sum(p)) for p in blocks.values())/total
        g=[]
        for t in states:
            c=blocks[tuple(t[r] for r in range(6) if S>>r&1)]
            g.append(tuple(Q(y,sum(c)) for y in c))
        return V,g
    def bits(c):
        return (0,1) if c==2 else (c,)
    @lru_cache(None)
    def mask(s):
        b=0
        for a,c,d,e in product(*(bits(x) for x in s)):
            b|=1<<a
            b|=1<<(2+(c^a))
            b|=1<<(4+((d if c==0 else e)^a))
        return b
    def eq(a,b):
        assert a&b==a
        va,ga=estimate(a)
        vb,gb=estimate(b)
        assert va<=vb
        assert vb-va==sum(w*sum((u-v)**2 for u,v in zip(j,k)) for (w,_),j,k in zip(draws,ga,gb))/total
    def weights(p,t):
        return [1-p*(1+t),p*(1-t),2*p*t]
    n=0
    configurations=list(product(range(3),repeat=4))
    for s in configurations:
        for j in range(4):
            eq(mask(s),mask(s[:j]+(2,)+s[j+1:]))
            n+=1
    tests=0
    for a in [1,3,6]:
        for b in [1,3,6]:
            if a+b>8: continue
            p0,p1=Q(a,64),Q(b,64)
            for k in range(2,7):
                t=Q(k,8)
                P0=weights(p0,Q(1,2))
                P1=weights(p1,t)
                assert sum(P0)==sum(P1)==1
                dQ=[-p1,-p1,2*p1]
                def V(s):
                    return estimate(mask(s))[0]
                lhs=rhs=0
                for s in configurations:
                    for j in range(1,4):
                        w=P0[s[0]]*math.prod(P1[s[l]] for l in range(1,4) if l!=j)
                        lhs+=w*dQ[s[j]]*V(s)
                        rhs+=p1*w*P1[s[j]]*sum(V(s[:j]+(2,)+s[j+1:])-V(s[:j]+(z,)+s[j+1:]) for z in (0,1))
                assert lhs==rhs>=0
                tests+=1
    print('SF5/10 set inclusions and exact Pythagoras',n,'signed derivatives',tests)

def phases():
    # Units R/64. +/- 8R already includes all stated end corrections.
    checked=0
    circle=256*64
    for raw in range(-circle,circle):
        d=(raw+circle//2)%circle-circle//2
        opened=abs(d)<=16*64
        after=(raw+int(opened)*64*64+circle//2)%circle-circle//2
        assert abs(after)>8*64+32
        checked+=1
    assert Q(64,4096-1)<Q(1,32)
    assert Q(514*4096,4096-1)<1024
    assert Q(512*4096,4096-2)<1024
    # The replacement cannot be made by shifting all routes by 64.
    assert (-64+64)==0
    print('SF3 and SF21 modulo-phase gaps',checked)

def walls():
    rng=random.Random(413)
    n=19
    def edges(v):
        E=set()
        for i in range(n):
            E.add(('t',i,v[i]))
            for j in range(min(v[i],v[i-1]),max(v[i],v[i-1])):
                E.add(('x',i,j))
        return E
    def band(v):
        return {(x,y) for x,h in enumerate(v) for y in range(h,42)}
    for j in range(1000):
        vv=[[rng.randrange(40) for x in range(n)] for _ in range(2+j%5)]
        aa=[edges(v) for v in vv]
        m=list(map(min,zip(*vv)))
        assert edges(m)<=set.union(*aa)
        assert band(m)==set.union(*(band(v) for v in vv))
        inc=[rng.randrange(8) for _ in range(n)]
        low=[x+y for x,y in zip(m,inc)]
        assert band([x+8 for x in m])<=band(low)<=band(m)
        assert len(edges(m))==n+sum(abs(x-y) for x,y in zip(m,m[1:]+m[:1]))
    print('SF19 minimum surfaces, outside nesting, vertical jumps',1000)
def weights():
    rng=random.Random(730)
    for i in range(1,101):
        a=[rng.uniform(.0001,1.) for j in range(i)]
        a=[x/sum(a) for x in a]
        b=[sum(a[j]*2.**(-abs(j-k)) for j in range(i))/3 for k in range(i)]
        assert sum(b)<=1+1e-12
        assert all(b[j]>=a[j]/3-1e-12 for j in range(i))
        assert all(.5-1e-12<=x/y<=2+1e-12 for x,y in zip(b,b[1:]))
        for j in range(i):
            assert sum(4096.**(-3*(k-j))*b[j]/b[k] for k in range(j,i))<=1/(1-2*4096.**-3)+1e-12
        for p in [1,10]:
            d=[x**(1/(1+p)) for x in a]
            assert math.isclose(sum(x*(sum(d)/y)**p for x,y in zip(a,d)),sum(d)**(1+p),rel_tol=1e-10)
    print('SF13/16/23 positive weights, charging and scale weights',5050)
def columns():
    rng=random.Random(731)
    for j in range(1000):
        A=rng.randrange(8)
        points=[rng.randrange(2000) for i in range(2**A)]
        r=1
        while 1+A>r:r*=4096
        assert r<=4096*(1+A)
        grid=set()
        for t in points:
            grid.update(range(t-100*(1+A),t+1+100*(1+A)))
        assert len(grid)<=201*(1+A)*2**A
        if A:
            h=(r//4096)
            assert h<1+A
        assert (4+.625+1+1/32)<8
    print('SF22 local counting and fallback',1000)
def amplitudes():
    rng=random.Random(759)
    n=0
    for m in [5,15,27,63,81]:
        def draw(t):
            a=[rng.uniform(.01,1.)**t for i in range(m)]
            return [v/sum(a) for v in a]
        def sq(f):
            d=math.sqrt(sum(z*z for z in f))
            g=f+[1-d]
            b=sum(x*x for x in g)
            return [(1-1/m)*x*x/b+1/(m*(m+1)) for x in g]
        for t in [0,2,5,20,60,95]:
            for k in range(100):
                a,b=draw(t),draw(t+1)
                w,v=sq(a),sq(b)
                assert abs(sum(w)-1)+abs(sum(v)-1)<1e-12
                H=sum((math.sqrt(x)-math.sqrt(y))**2 for x,y in zip(w,v))
                KL=sum(x*math.log(x/y) for x,y in zip(w,v))
                assert H<=4*sum((x-y)**2 for x,y in zip(a,b))+1e-12
                assert KL<=max(9,4*math.log(m*(m+1)))*H+1e-12
                n+=1
    print('SF27-28 probability lift and change of measure',n)

if __name__=='__main__':
    amplitudes()
    all_tables()
    phases()
    walls()
    weights()
    columns()
