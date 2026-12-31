"""Exact finite checks for path-front overlap, endpoint charge and angular shifts."""
from fractions import Fraction as F
from collections import Counter
from itertools import combinations, product
from random import Random
from math import comb, isqrt
import numpy as np

stats = Counter()
rng = Random(287225)


def mul(x,y):
    a,b,c,d=x
    v,r,s,t=y
    return (a*v-b*r-c*s-d*t,a*r+b*v+c*t-d*s,
            a*s+c*v+d*r-b*t,a*t+d*v+b*s-c*r)


def inv(q):
    return q[0], -q[1], -q[2], -q[3]


one=(F(1),F(0),F(0),F(0))


def unit():
    u,v,w,t=[rng.randrange(-2,3) for _ in range(4)]
    d=u*u+v*v+w*w+t*t
    if not d:
        return one
    q=(F(u*u+v*v-w*w-t*t,d),F(2*(u*w+v*t),d),
       F(2*(u*t-v*w),d),F(0))
    q=tuple(rng.sample(q,4))
    assert mul(q,inv(q))==one
    return q


def tilt(seq,z):
    pref=one
    gear=one
    curr=one
    dest=[]
    for x in seq:
        dest.append(mul(mul(inv(pref),z),mul(pref,x)))
        pref=mul(pref,x)
        gear=mul(gear,z)
        curr=mul(curr,dest[-1])
        assert curr==mul(gear,pref)
        stats["LD2 prefixes"]+=1
    return dest


def test_tilt():
    for n in range(1,17):
        for _ in range(10):
            seq=[unit() for _ in range(n)]
            z=unit()
            plus=tilt(seq,z)
            minus=tilt(seq,inv(z))
            for x,xp,xm in zip(seq,plus,minus):
                assert tuple(a+b for a,b in zip(xp,xm))==tuple(2*z[0]*a for a in x)
                stats["LD2 shifts"]+=1
    for n in (1,2,3,4):
        for _ in range(8):
            q=[unit() for _ in range(4)]
            z=[unit() if j<n else one for j in range(4)]
            def score(choice):
                h=one
                for e,g,s in zip(q,z,choice):
                    r=g if s>0 else inv(g)
                    h=mul(h,mul(r,e))
                return h[0]
            delta=0
            for i in range(4):
                for j in range(i+1,4):
                    e=F(0)
                    for signs in product([-1,1],repeat=4):
                        e+=signs[i]*signs[j]*score(signs)
                    delta+=abs(e/16)
                    stats["B2 mixed faces"]+=1
            assert delta<=3*sum(1-g[0] for g in z)


def test_coloring():
    # Moving axes of different boxes can be parallel and cofacial.
    for n in (4,6,8):
        def shift(v,i):
            w=list(v)
            w[i]=(w[i]+1)%n
            return tuple(w)
        for v in product(range(n),repeat=4):
            def color(o):
                return (o % 2 == 0) == (sum(v[1:]) % 2 == 0)
            for j in (1,2,3):
                u=shift(v,j)
                assert color(v[0]) != ((u[0]%2==0)==(sum(u[1:])%2==0))
                stats["O2 private masks"]+=1
    for size in (4,6,8):
        # Integer weighted fractional coloring for arbitrary axis-aligned boxes.
        for _ in range(100):
            boxes=[]
            for j in range(size):
                x=tuple(rng.randrange(7) for _ in range(4))
                r=tuple(rng.randrange(1,7) for _ in range(4))
                boxes.append((x,r,rng.randrange(1,7)))
            def meets(a,b):
                return all(x<=y+s and y<=x+r for x,r,y,s in zip(a[0],a[1],b[0],b[1]))
            m=max(sum(b[2] for b in boxes if meets(a,b)) for a in boxes)
            assigned=[]
            for j,a in enumerate(boxes):
                free=set(range(m))
                for b,t in zip(boxes[:j],assigned):
                    if meets(a,b):
                        free-=t
                assert len(free)>=a[2]
                assigned.append(set(sorted(free)[:a[2]]))
            for i,j in combinations(range(size),2):
                assert not (meets(boxes[i],boxes[j]) and assigned[i]&assigned[j])
            assert sum(map(len,assigned))==sum(a[2] for a in boxes)
            stats["P3 fractional schedules"]+=1
    for s in (1,2,4,8,16):
        for r in range(1,s+1):
            w=2**(isqrt(r).bit_length()-1)
            assert w*w<=r<4*w*w
            assert (2*s+1)*(2*w-1)**2*(2*r+1)<=36*s*r*r
            stats["P4 support"]+=1


def test_transfer():
    # Two commuting averages for rotations of qutrit labels, exact arithmetic.
    def avg_at(idx):
        eye=np.eye(3,dtype=object)
        av=np.full((3,3),F(1,3),dtype=object)
        return np.kron(av if idx==0 else eye,av if idx==1 else eye)
    A,B=avg_at(0),avg_at(1)
    P=A@B
    assert np.array_equal(P,B@A)
    for w in range(1,7):
        mat=np.asarray([[int(i==j)*w+int(i//3==j//3)+1 for i in range(9)]
                        for j in range(9)],dtype=object)
        assert np.array_equal(mat@A,A@mat) and np.array_equal(mat@B,B@mat)
        for n in range(4,13):
            tn=np.linalg.matrix_power(mat,n)
            bulk=np.trace(P@tn)
            ratio=np.trace(A@tn)/bulk
            for x in range(3):
                ip=np.asarray([3*(i//3)+(i+x)%3 for i in range(9)])
                value=np.trace((A@tn)[ip])/bulk
                if x==0:
                    assert value==ratio>=1
                else:
                    assert value>=0
            assert np.trace(tn)>=np.trace(A@tn)
            assert sum(np.trace((A@tn)[[3*(i//3)+(i+x)%3 for i in range(9)]])
                       for x in range(3))==3*bulk
            stats["O4 projection"]+=1


def test_product():
    # Exact cofacial terms and mixture. Conditional rows are not independent.
    for m in (2,3,4):
        states=list(product((-1,1),repeat=m))
        for _ in range(90):
            w=[F(rng.randint(2,19)) for s in states]
            p=[a/sum(w) for a in w]
            H={}
            total=F(1)
            for t in range(m):
                new={}
                maximum=F(0)
                for x in states:
                    key=x[:t]
                    joint=sum(a for y,a in zip(states,p) if y[:t+1]==x[:t+1])
                    old=H[key] if key else F(1)
                    new[x[:t+1]]=joint
                    maximum=max(maximum,joint/old)
                total*=maximum
                H=new
            assert max(p)<=total
            for k in range(1,2**m):
                # Success using k centers in the Hamming space.
                assert sum(sorted(p,reverse=True)[:k])<=k*total
                stats["B6 cover"]+=1
    for h in range(2,11):
        a=2**h
        val=sum(F(comb(h,i),a) for i in range(h+1))
        assert val==1
    for n in range(4,101,4):
        # Norm of the constant input on the inner half.
        rows=np.convolve(np.ones(2*n),np.ones(n))
        assert min(rows[n-1:2*n])==n
        assert np.sum(rows*rows)/(2*n)>=n**2/2
        stats["P6 dense"]+=1


if __name__=="__main__":
    test_tilt()
    test_coloring()
    test_transfer()
    test_product()
    print(dict(stats))
