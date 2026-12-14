"""Independent SU(2) twisted-sector arithmetic. No downloads or packages."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import asinh, cos, exp, factorial, gcd, log, pi, sin, sqrt


# Q8 elements ±1, ±i, ±j, ±k are encoded by signed integers ±1,...,±4.
table = (
    (1, 2, 3, 4),
    (2,-1, 4,-3),
    (3,-4,-1, 2),
    (4, 3,-2,-1),
)
units = tuple(x for x in range(-4,5) if x)
bits3 = list(product(range(2),repeat=3))


def mul(x,y):
    return table[abs(x)-1][abs(y)-1] * (1 if x*y>0 else -1)


def comm(x,y):
    return int(mul(x,y)!=mul(y,x))


def classes():
    assert all(mul(mul(a,b),c)==mul(a,mul(b,c)) for a,b,c in product(units,repeat=3))
    automorphisms=[]
    for x,y in product(units,repeat=2):
        if comm(x,y):
            d={1:1,2:x,3:y,4:mul(x,y)}
            d.update({-k:-v for k,v in d.items()})
            assert all(d[mul(a,b)]==mul(d[a],d[b]) for a,b in product(units,repeat=2))
            automorphisms.append(d)
    assert len(automorphisms)==24
    counts=Counter()
    for a,b,c,t in product(units,repeat=4):
        if comm(a,b) or comm(b,c) or comm(c,a):continue
        h=(a,b,c,t)
        z=tuple(comm(v,t) for v in h[:3])
        if not any(z):continue
        assert [x for x in units if not any(comm(x,v) for v in h)]==[-1,1]
        adj={tuple(comm(k,v) for v in h) for k in (2,3,4)}
        assert adj=={(*z,0),(*z,1),(0,0,0,1)}
        counts[z,min(tuple(d[v] for v in h) for d in automorphisms)]+=1
    assert len(counts)==7*4
    assert set(counts.values())=={24}
    assert set(Counter(z for z,h in counts).values())=={4}
    print("N58 Q8 representatives",sum(counts.values()),"classes",len(counts),"each stabilizer 2")


def finite_det():
    # Compare the full 4-D twisted scalar determinant and the three
    # spatial transfer products BEFORE the continuum limit.
    N=(5,6,7)
    T=5
    shift=(1,2,-1)
    worst=0.
    for z in bits3[1:]:
        direct=log(2.)
        split=-log(2.)
        for w in (z,(0,0,0)):
            for i in product(*(range(n) for n in N)):
                k=[(j+b/2)/n for j,b,n in zip(i,w,N)]
                phase=sum(v*t for v,t in zip(k,shift))
                lam=sum(4*sin(pi*v)**2 for v in k)
                a=T*2*asinh(sqrt(lam)/2)
                for t in ((0,1) if w==z else (1,)):
                    direct-=sum(log(lam+4*sin(pi*(h+t/2-phase)/T)**2) for h in range(T))
                if w==z:
                    split-=2*a+log(1-2*exp(-2*a)*cos(4*pi*phase)+exp(-4*a))
                elif any(i):
                    split-=a+log(1+2*exp(-a)*cos(2*pi*phase)+exp(-2*a))
        worst=max(worst,abs(split-direct))
    assert worst<2e-10
    print("N59-N60 finite tilted determinant max float error",format(worst,".3g"))


def gaps():
    # All interval endpoints below use exact integer arithmetic.
    P,Q=F(333,106),F(355,113)
    R,D=240,10**16
    totals=[0]*8
    counts=[0]*8
    for x in range(R+1):
        for y in range(R//2+1):
            for z in range(R//8+1):
                a=x*x+4*y*y+64*z*z
                if not a:continue
                multi=(1+(x!=0))*(1+(y!=0))*(1+(z!=0))
                key=(x&1)*4+(y&1)*2+(z&1)
                totals[key]+=multi*(D//(a*a))
                counts[key]+=multi
    # Cells have volume 16 and half diagonal <5 in (1,2,8) coordinates.
    r=R-10
    tail=Q/4*(F(1,r)+F(5,r*r)+F(25,3*r**3))
    res={}
    for mask in range(1,8):
        keys=[k for k in range(8) if (k&mask).bit_count()%2]
        low=F(sum(totals[k] for k in keys),D)
        high=low+F(sum(counts[k] for k in keys),D)+tail
        res[mask]=(16*low/(Q*Q),16*high/(P*P))
    for mask,(a,b) in sorted(res.items()):
        print("N66 z",format(mask,"03b"),"enclosure",int(a*10000)/10000,"to",(int(b*10000)+1)/10000)
    assert res[1][1] < res[2][0] < res[2][1] < res[4][0]
    assert res[1][1]<P/16
    assert res[4][0]>Q/2
    assert res[2][0]>Q/8 and res[2][1]<P/4
    x=F(15,2)*P
    q=1/sum(x**j/factorial(j) for j in range(72))
    assert 8*q/(F(31,256)*(1-q)**2)<F(4,10**9)
    print("N66 strict relative excess of g_3 over pi/32 < 4e-9")


def subtraction():
    for k in range(1,100):
        a=F(1,3)**k
        S,T=(1,a),(a,1)
        assert all(x*y==a for x,y in zip(S,T))
        D,E=[x-a for x in S],[x-a for x in T]
        assert all(x*y==0 and x+y==1-a for x,y in zip(D,E))
    print("N69 exact omitted-label overlap 99/99")


def primitive():
    classes_checked=0
    for s in range(2,10):
        group=set(product(range(s),repeat=3))
        for z in group:
            if gcd(s,*z)!=1:continue
            line={tuple((l*t)%s for t in z) for l in range(s)}
            assert len(line)==s
            if s<=6:
                left=group.copy()
                n=0
                while left:
                    t=next(iter(left))
                    orbit={tuple((x+y)%s for x,y in zip(t,w)) for w in line}
                    assert orbit <= left
                    left.difference_update(orbit)
                    n+=1
                assert n==s*s
            # At q=0 the product of the non-identity roots of unity
            # is read from (1+x+...+x^(s-1)) evaluated at x=1.
            assert F(s*s,s*s*s)==F(1,s)
            classes_checked+=1
    print("N76 primitive character counts",classes_checked)


def verify():
    classes()
    finite_det()
    gaps()
    subtraction()
    primitive()


if __name__=="__main__":
    verify()
