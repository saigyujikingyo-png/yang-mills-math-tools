"""Finite flux graph over Z/4, Fourier sign and Lagrangian checks."""
from itertools import product, combinations, permutations
from fractions import Fraction as F
from collections import deque
from math import gcd


def graph():
    c=4
    pairs=list(combinations(range(4),2))
    axes=range(4)
    signs=[(a,b) for a in axes for b in axes if a!=b]
    def shear(w,a,b):
        def entry(i,j):
            return w[pairs.index((i,j))] if i<j else -w[pairs.index((j,i))] if j<i else 0
        return tuple((v+(entry(b,j) if i==a else entry(i,b) if j==a else 0))%c
                      for v,(i,j) in zip(w,pairs))
    vertices=set(product(range(c),repeat=6))
    def steps(w):
        for a in axes:
            band={w}
            for b in axes:
                if b==a: continue
                for _ in range(c-1):
                    band.update(shear(u,a,b) for u in tuple(band))
            yield from band
    direct={w:list(steps(w)) for w in vertices}
    maximum=0
    reps=[]
    while vertices:
        root=min(vertices)
        distances={root:0}
        pending=deque([root])
        while pending:
            w=pending.popleft()
            for v in direct[w]:
                if v not in distances:
                    distances[v]=distances[w]+1
                    pending.append(v)
        vertices.difference_update(distances)
        radius=max(distances.values())
        reps.append((root,len(distances),radius))
        maximum=max(maximum,2*radius)
    print("all row shear orbits, radii",reps)
    # use just one representative and inverse shears. The total variation
    # error on each one-step comparison is symmetric.
    print("diameter upper",maximum)
    return maximum


def rank_two(c, kind="cyclic"):
    group=list(range(c))
    zero=0
    if kind=="cyclic":
        mod=c
        plus=lambda x,y:(x+y)%c
        minus=lambda x:(-x)%c
        value=lambda a,y:a*y%c
    elif kind=="bits":
        assert c==4
        mod=2
        plus=lambda x,y:x^y
        minus=lambda x:x
        value=lambda a,y: (a&y).bit_count()%2
    else:
        raise ValueError(kind)
    D=list(product(group,repeat=2))
    def mul(u,v):
        return (plus(u[0],v[0]),plus(u[1],v[1]))
    def bracket(u,v):
        return (value(u[1],v[0])-value(v[1],u[0]))%mod
    def subgroup(*els):
        H={(0,0)}
        for el in els:
            h0=list(H)
            for u in h0:
                while (u:=mul(u,el)) not in H:
                    H.add(u)
        return frozenset(H)
    lines={subgroup(u,v) for u in D for v in D if not bracket(u,v)}
    lag=[G for G in lines if len(G)==c]
    for G in lines:
        perp=frozenset(u for u in D if all(bracket(u,v)==0 for v in G))
        assert len(G)*len(perp)==c*c
        assert G<=perp and ((G==perp)==(len(G)==c))
    if kind=="cyclic":
        assert len(lag)==sum(i for i in range(1,c+1) if c%i==0)
        for a in range(1,c+1):
            if c%a: continue
            V=frozenset((u,v) for u,v in D if u%(c//a)==0 and v%a==0)
            assert V in lag
            counts={len(V&G) for G in lag}
            r=gcd(a,c//a)
            assert min(counts)==r and all(b%r==0 for b in counts)
            for H in lag:
                if len(H&V)!=r: continue
                B={p[0] for p in H}
                if not all(value(v,x)==0 for u,v in H for x in B):
                    continue
                assert gcd(len(B),c//len(B))==1
                assert any(len(H&W)==1 for W in lag)
            if c==4 and a==2:
                assert sorted(len(V&G) for G in lag)==[2]*6+[4]
    else:
        assert len(lag)==15
    if c<=4:
        # One direct sign check for (34). Work with a sparse input and
        # character exponents, no floating Fourier phases.
        for b,d,B,Dc in product(D,repeat=4):
            a,z=b
            u,w=d
            x,y=B
            h,k=Dc
            # u=(a,z)=(e3,chi2'), v=(u,w)=(-e2,chi3').
            r=(value(y,u)-value(k,a)+value(z,h)-value(w,x))%mod
            assert r==(bracket(B,d)-bracket(Dc,b))%mod
    print(kind,c,len(lines),"isotropic",len(lag),"maximal")
    return lag


def transfer():
    # Changing a nonzero torus by a transvection, reducing to the triangle.
    e=lambda i: frozenset((0,j) for j in range(1,i+1))
    def shear(G,a,b):
        E=set(G)
        for u,v in G:
            if b in (u,v) and a not in (u,v):
                p=tuple(sorted((a,u+v-b)))
                E.symmetric_difference_update({p})
        return frozenset(E)
    def full(i,j):
        return frozenset(combinations(range(4),2))-{(i,j)}
    assert shear(e(1),2,1)==e(2)
    assert shear(e(2),3,1)==e(3)
    assert shear(e(3),1,0)==full(2,3)
    assert shear(full(2,3),2,1)==full(0,2)
    assert shear(full(0,2),0,2)==frozenset(combinations(range(1,4),2))
    for q in (4,8,12,16):
        for p in permutations((1,2)):
            odd=int(p[0]==2)
            for a,b in product((-1,1),repeat=2):
                if not odd and a==b==1: continue
                det=(-1)**odd*a*b
                for X in product(range(1,q,2),repeat=3):
                    target=(det*X[0]%q,det*a*X[p[0]]%q,det*b*X[p[1]]%q)
                    assert target!=X
    print("5 graph edges and 7 signed operations on all odd lifts passed")


def budget(d):
    m=50000
    error=F(314,100)*(m//4-2)/37**2
    def exp_lower(x):
        y=z=F(1)
        for j in range(1,200):
            y*=x/j
            z+=y
        return z
    assert 4095*2*64*81*30000<exp_lower(error)
    assert F(17,2)*F(17,18)**(m//4-1)<F(1,30000)
    assert 1+F(8+63*38,30000)<F(9,8)
    assert F(1,2)*(30000-24)>44*64+1
    print("coarse ordinary two-time selection passed")
    delta=F(1,400000)
    m=5120
    assert d<=8
    x=F(314,100)*(m//2-2)/F(1902,100)**2
    assert 8*2*8*F(851,100)**2<delta*exp_lower(x)
    assert F(17,2)*F(17,18)**(m//2-1)<delta
    assert F(215,100)/((m//2-1)*(1-F(1,m)))<F(1,851)
    assert F(17,2)<exp_lower(F(215,100))
    def log_bound(y):
        h=(y-1)/(y+1)
        p=2*sum(h**(2*i+1)/(2*i+1) for i in range(20))
        return p,p+2*h**41/(1-h*h)
    l,h=log_bound(F(2))
    u,v=log_bound(F(5,4))
    assert F(5075,1000)<7*l+u<7*h+v<F(5076,1000)
    r=F(1,160)
    assert (1+2402*delta)**2*(1+r*r)<(1+r)**2
    k2=(1+r)/(1-r)*(1+r*r+F(5076,1000)*r)
    assert 2*F(5075,1000)-6*k2>F(38,10)
    print("quantized seed: m=5120 and T gap > 3.8")


if __name__=="__main__":
    d=graph()
    transfer()
    for c in (1,2,3,4,6,8,9,10,12,16):
        rank_two(c)
    rank_two(4,"bits")
    budget(d)
