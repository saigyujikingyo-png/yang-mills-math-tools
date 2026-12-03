"""Incidence from complete periodic plaquette lists and exact quaternion jets."""
from itertools import combinations,permutations,product
from collections import defaultdict,Counter
from fractions import Fraction as F
from functools import reduce
from random import Random
import json

def incidence(L):
    def follow(start,steps):
        p=list(start)
        edges=[]
        for t in steps:
            u=tuple(p)
            a=abs(t)-1
            p[a]=(p[a]+(1 if t>0 else -1))%L[a]
            edges.append(tuple(sorted((u,tuple(p)))))
        return edges,tuple(p)
    faces=defaultdict(set)
    for z in product(*(range(w) for w in L)):
        for a,b in combinations(range(1,5),2):
            cyc,last=follow(z,[a,b,-a,-b])
            assert last==z and len(set(cyc))==4
            for e in cyc:faces[e].add((z,a,b))
    assert all(len(x)==6 for x in faces.values())
    def allfaces(E):
        return set().union(*(faces[e] for e in E))
    def profile(E):
        return Counter(tuple(i for i,e in enumerate(E) if f in faces[e]) for f in allfaces(E))
    origin=tuple(n-1 for n in L)
    checks=0
    for p in permutations((1,2,3,4)):
        for a,b,c in product((-1,1),repeat=3):
            i,j,k=(a*p[0],b*p[1],c*p[2])
            V,end=follow(origin,(j,k,-j,-i,-k,i))
            R,_=follow(origin,(j,-i,-j,i))
            assert end==origin and len(set(V))==6
            P=profile(V)
            assert P==Counter({(0,):4,(1,):5,(2,):4,(3,):4,(4,):5,(5,):4,
                               (0,1,2):1,(3,4,5):1,(2,3):1,(0,5):1})
            assert profile(R)==Counter({(i,):5 for i in range(4)})+Counter({(0,1,2,3):1})
            assert profile([V[-1],V[0]])==Counter({(0,):5,(1,):5,(0,1):1})
            # C D^{-1}. C uses only the two unmarked links in the root face.
            _,J=follow(origin,[j])
            skew,last=follow(J,(-i,-j,k,i,j,-k))
            assert last==J and skew[:2]==R[1:3] and skew[2:]==V[1:5][::-1]
            assert len(set(skew))==6 and set(skew).isdisjoint({V[0],V[5]})
            for group in [skew[::2],skew[1::2]]:
                assert len(allfaces(group))==18
            # Two distinct transverse plaquettes attached to opposite edges.
            X,_=follow(origin,(j,k,-j,-k))
            _,new0=follow(origin,(-i,))
            Y,_=follow(new0,(j,k,-j,-k))
            assert set(X).isdisjoint(Y) and allfaces(X)&allfaces(Y)
            pos,_=follow(origin,(j,k,-j))
            neg,_=follow(origin,(-j,k,j))
            assert not allfaces(pos)&allfaces(neg)
            assert len(allfaces(pos))==16
            same=tuple(sorted([abs(j),abs(k)]))
            assert sum(t[1:]==same for t in allfaces(pos))==4
            checks+=1
    return checks

def mul(x,y):
    a,b,c,d=x;w,h,k,z=y
    return (a*w-b*h-c*k-d*z,a*h+b*w+c*z-d*k,a*k-b*z+c*w+d*h,a*z+b*k-c*h+d*w)
def bar(x):return (x[0],-x[1],-x[2],-x[3])
def dot(x,y):return sum(u*v for u,v in zip(x,y))
def scale(s,x):return tuple(s*t for t in x)
def add(*x):return tuple(map(sum,zip(*x)))
def prod(*p):return reduce(mul,p)
one,i,j,k=tuple(tuple(F(a==b) for a in range(4)) for b in range(4))
def exact():
    rng=Random(9023849)
    def unit():
        d,e,f,g=(rng.randrange(-3,4) for _ in range(4))
        if not any((d,e,f,g)):return one
        q=d*d+e*e+f*f+g*g
        return scale(F(1,q),(d*d-e*e-f*f-g*g,2*d*e,2*d*f,2*d*g))
    diff=0
    for t in range(161):
        u,w,C,D=(one,one,one,i) if t==0 else (unit(),unit(),unit(),unit())
        V=prod(u,D,w)
        R=prod(u,C,w)
        alpha=dot(C,D)
        assert prod(R,bar(V))[0]==alpha
        M=[]
        for e in (i,j,k):
            # Differentiate the first and last links in their own frames.
            before=prod(u,D)
            du=mul(e,u)
            dw=prod(bar(before),e,before,w)
            neg=2*R[0]-2*prod(du,C,dw)[0]
            assert abs(neg)<=4
            M.append(-prod(du,C,dw)[0])
            if neg!=4*R[0]:diff+=1
            if t==0 and e==j:assert neg==0 and 4*R[0]==4
        assert sum(M)==4*alpha*V[0]-R[0]
        line=add(scale(4*alpha,D),scale(-1,C))
        assert dot(line,line)==1+8*alpha**2
        assert prod(w,u,line)[0]==sum(M)
        x,y,xp,yp=unit(),unit(),unit(),unit()
        assert dot(mul(bar(x),y),mul(bar(xp),yp))==dot(mul(x,bar(xp)),mul(y,bar(yp)))
    return dict(roots=161,jets=483,failed_contiguous_substitutions=diff,example=[0,4])
def run():
    return dict(boxes={str(L):incidence(L) for L in ((4,4,4,4),(4,6,8,10),(6,4,6,4))},exact=exact())
if __name__=='__main__':print(json.dumps(run(),indent=2))
