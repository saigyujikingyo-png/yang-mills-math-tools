"""Independently check short-band inequalities and stationary code laws."""
from fractions import Fraction as F
from itertools import product
from math import comb, log, sqrt, exp
from pathlib import Path
import runpy
from collections import Counter

def row_constants():
    code=runpy.run_path(str(Path(__file__).resolve().parents[1] /
                           "physical-alternating304" / "moments.py"))
    r,g,den=code["build"](24)
    two,axis,red=code["two"],code["axis"],code["reduce"]
    def walk(c):
        # evaluating a four dimensional polynomial on A3+2
        return [sum(comb(j,i)*(c[j] << (j-i)) for j in range(i,len(c)))
                for i in range(len(c))]
    def kernel(u,y,one):
        h=red(walk(u) if one else u,[(axis(j,y) if one else two(j,y))
                                     for j in range(len(u))])
        return F(sum(h[i]*two(i) for i in range(len(h))),den)
    for one in (False,True):
        # 4D multiplier qx+qy against the first harmonic.
        # In dimension three after py=0 subtract the two transverse directions.
        p=red(walk(g) if one else g,[(axis(j,1) if one else two(j,1))
                                   for j in range(len(g))])
        c=F(4*sum(p[i]*(two(i)-two(i,1)) for i in range(len(g))),den)
        e=(F(2,3) if one else F(1,2))*kernel(r,0,one)
        if one:
            assert F(123,1000)<c-e<c+e<F(1,8)
        else:
            assert F(137,2000)<c-e
        print("H1" if one else "a1",float(c),"+/-",float(e))
    lower=F(137,2000)**2-(F(1,8)-F(137,2000))**2/4
    upper=2*(F(1,6)-F(123,1000))**2
    assert lower>F(389,100000)>F(382,100000)>upper

def clusters():
    count=0
    for n in range(4,13):
        for row in product((-1,1),repeat=n):
            t=[row[j]!=row[j-1] for j in range(n)]
            for b in range(2, min(n//2,5)+1):
                p=sum(t)
                heads=[i for i,x in enumerate(t) if x and
                       not any(t[i-j] for j in range(1,b))]
                q=len(heads)
                s=sum(not any(t[(i+j)%n] for j in range(1,b)) for i in heads)
                assert p-s>=2*(q-s)
                for l in range(1,b+1):
                    assert sum(row[i]!=row[i-l] for i in range(n))>=l*s
                count+=1
    return count

def types():
    count=0
    for n in range(1,6):
        # one side fixed. Sort its letters. Count all joint frequency tables.
        from math import factorial,prod
        for row in product(range(3),repeat=n):
            if tuple(sorted(row))!=row:
                continue
            goal=Counter(row)
            freq=Counter(tuple(sorted(zip(row,x))) for x in product(range(3),repeat=n)
                         if Counter(x)==goal)
            for f,number in freq.items():
                assert (number*prod(factorial(c) for c in Counter(f).values())==
                        prod(factorial(c) for c in goal.values()))
                count+=1
    return count

def triangle():
    # Exercise the cubic pressure coefficient directly on nonperiodic independent signs.
    count=0
    for n in range(1,12):
        w=[0]+[1<<(n-1-i) for i in range(1,n)]
        v=[sum(w[j-i]*x[i]*x[j] for j in range(n) for i in range(j))
           for x in product((-1,1),repeat=n)]
        assert sum(v)==0
        assert sum(c*c for c in v)==len(v)*sum((n-i)*w[i]**2 for i in range(n))
        rhs=sum((n-i-j)*w[i]*w[j]*w[i+j]
                for i in range(1,n) for j in range(1,n-i))
        assert sum(c**3 for c in v)==6*len(v)*rhs
        count+=len(v)
    return count

def markov_test():
    # A stationary process with three lags. This is NOT the Wilson field.
    import numpy as np
    past=list(product((-1,1),repeat=3))
    w=np.array([.9,.3,.1])
    A2=w@w
    A3=w[0]**2*w[1]+2*w[0]*w[1]*w[2]
    errors=[]
    for a in [.1,.01,.001,.0001]:
        m=a*(np.array(past)@w)
        K=np.zeros((8,8))
        for j,b in enumerate(past):
            for sign in (1,-1):
                K[j,past.index((sign,*b[:2]))]=(1+sign*m[j])/2
        p=np.linalg.solve(np.eye(8)-K.T+np.ones((8,8)),np.ones(8))
        assert all(p>0) and max(abs(p@K-p))<1e-13
        h=p@((1+m)*np.log1p(m)+(1-m)*np.log1p(-m))/2
        energy=2*p@(m*m)/a
        diff=abs((energy-2*sqrt(2*A2*h))/h-4*A3/A2)
        errors.append(diff)
    print("three lag test",errors)
    assert errors[-1]<.001 and all(x>5*y for x,y in zip(errors,errors[1:]))

if __name__=="__main__":
    row_constants()
    print("turns, histograms and pressure checks",clusters(),types(),triangle())
    markov_test()
