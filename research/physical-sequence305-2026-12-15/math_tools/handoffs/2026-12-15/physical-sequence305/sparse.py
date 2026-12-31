"""Exact tests with an arbitrary number of synchronized stretches."""
from itertools import product
from random import Random
from fractions import Fraction as F

def shift():
    rng=Random(3052026)
    count=0
    for n in (1,2,3,7,12,23,51,107):
        for b,A in product((1,2,3,4,5,7), (1,2,3,5)):
            u=A*b
            for repeat in range(8):
                x=[rng.choice((1,0,0,0,0,-1)) for _ in range(n)]
                d=sum(abs(y) for y in x)
                q=F(3,4)
                total=[0]*n
                for c in range(1,n):
                    for i,s in enumerate(x):
                        if s:
                            j=(i-c if i>=c else c-1-i)//b
                            total[j]+=1
                assert all(a<=2*b*d for a in total)
                cost=sum(a*q**i for i,a in enumerate(total))
                assert cost/u<=2*d/(A*(1-q))
                for _ in range(5):
                    i,j=sorted(rng.choices(range(n),k=2))
                    assert sum(any(i<c<=j for c in range(t,n,u))
                               for t in range(u))==min(j-i,u)
                count+=1
    return count

def toll():
    count=0
    # Equal length spacing and the two boundary buffers of SP5
    for w in range(4,16):
        for n in range(1,6*w+1):
            load=[0]*n
            lost=[0]*n
            tot=[[0]*n for _ in range(n)]
            for i in range(w+2):
                block=[-1]*n
                for c in range(i,n,w+2):
                    if c<2 or c+w>n-2:
                        continue
                    for a in range(c,c+w):
                        block[a]=c
                        load[a]+=F(1,min(1+a-c,c+w-a)**2)
                for a,b in enumerate(block):
                    lost[a]+=b<0
                    if b>=0:
                        for j in range(a+1,n):
                            tot[a][j]+=block[j]!=b
            for j in range(n):
                assert load[j]<4
                if min(j+1,n-j)>=w+2:
                    assert lost[j]==2
                    for a in range(w+1,j):
                        assert tot[a][j]<=j-a+4
                    count+=1
    return count

def windows():
    cnt=0
    for n in range(1,8):
        for x in product((-1,0,1), repeat=n):
            t=sum(y*y for y in x)
            p=[0]
            s=[0]
            for y in x:
                p.append(p[-1]+y)
                s.append(s[-1]+y*y)
            for l in range(1,n+1):
                a=b=0
                for j in range(1-l,n):
                    start=max(0,j)
                    end=min(n,j+l)
                    a+=(p[end]-p[start])**2
                    b+=s[end]-s[start]
                assert a<=l*b and b==l*t
                cnt+=1
    return cnt

if __name__=="__main__":
    print("shift, weighted endpoints, sparse windows",shift(),toll(),windows())
