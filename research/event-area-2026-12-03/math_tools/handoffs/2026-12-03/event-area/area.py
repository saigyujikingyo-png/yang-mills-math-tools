"""Exact polynomial and Bernstein certificates. Real finite-shift sanity tests."""
from fractions import Fraction as F
from math import comb, factorial
from itertools import product
import json
import numpy as np

def add(a,b):
    return [(a[i] if i<len(a) else 0)+(b[i] if i<len(b) else 0)
            for i in range(max(len(a),len(b)))]
def mul(a,b):
    c=[F(0)]*(len(a)+len(b)-1)
    for i,v in enumerate(a):
        for j,w in enumerate(b):c[i+j]+=v*w
    return c
def scale(a,b):return [F(b)*x for x in a]
def val(a,x):return sum(t*x**i for i,t in enumerate(a))
def coeffs():
    p=add([F(-1,2),F(1,2)],scale(mul([1,-2,1],[168,132,-14,263]),F(1,1000)))
    up=[i*z for i,z in enumerate(p)]
    a=scale([-668,-372,-702,1413,-2367],F(1,1000))
    b=scale([1332,444,994,-1967,2893],F(1,1000))
    assert mul(a,[1,-1])==add([-1],add(scale(p,-1),scale(up,2)))
    assert mul(b,[1,-1])==add([1],add(scale(p,-1),scale(up,-2)))
    assert sum(p)==0 and sum(up)==F(1,2)
    w=add([16],scale(mul([1,-1],add([0]+mul(a,a),mul(b,b))),-9))
    n=len(w)-1;assert n==10
    table=[]
    for j in range(3):
        # u=(j+x)/3 on 0<=x<=1.
        c=[sum(w[i]*F(comb(i,k)*j**(i-k),3**i) for i in range(k,n+1))
           for k in range(n+1)]
        beta=[sum(c[l]*F(comb(k,l),comb(n,l)) for l in range(k+1)) for k in range(n+1)]
        table.append(beta)
        for m in range(n+1):
            x=F(m,n)
            assert val(w,(x+j)/3)==sum(comb(n,l)*beta[l]*x**l*(1-x)**(n-l) for l in range(n+1))
    assert min(map(min,table))==F(3035003,136687500)
    return table
def cases():
    # Rational finite measure check of (1) without assuming spatial smoothness.
    count=0
    for n in range(2,8):
        for seq in product((-2,0,1),repeat=n):
            d=sum(x*x for x in seq)
            if not d:continue
            c=[sum(x*seq[(i+j)%n] for i,x in enumerate(seq)) for j in range(n)]
            for k in range(1,n):
                twov=sum(abs(x*x-seq[(i+k)%n]**2) for i,x in enumerate(seq))
                for j in range(1,n):
                    gap=d-c[j]
                    assert 54*(c[k-j]-c[(k+j)%n])**2<=128*gap*(3*twov+2*gap)
                    count+=1
    return count
def examples():
    out=[]
    for d in (F(1,1000),F(1,100),F(1,10),F(1,2),F(1),F(2),F(4),F(10)):
        vals=[]
        for j in range(1,33):
            u=j*j*d
            if u>12:continue
            r=sum(u**k/factorial(k) for k in range(81))
            upper=r+u**81/factorial(81)/(1-u/82)
            vals.append((F(9,16)*j*d/upper,j))
        f,j=max(vals)
        low=int(f*10**12)
        out.append(dict(d=str(d),multiple=j,floor_times_1e12=low))
        if d==1:assert low>206900000000
    return out
def large():
    rng=np.random.default_rng(355017)
    count=0
    for n in (9,10,13,29):
        for _ in range(20):
            x=rng.normal(size=(4,9,n))
            x=x/np.linalg.norm(x)
            c=np.array([(x*np.roll(x,j,axis=2)).sum() for j in range(n)])
            v=np.array([abs(x*x-np.roll(x*x,j,axis=2)).sum()/2 for j in range(n)])
            for k in range(1,n):
                for j in range(1,n):
                    assert (c[k-j]-c[(k+j)%n])**2<128/9*(1-c[j])*(v[k]+(1-c[j])/3)+1e-12
                    count+=1
    return count
if __name__=='__main__':
    b=coeffs()
    print(json.dumps(dict(bernstein=[[str(x) for x in row] for row in b],
      minimum=str(min(map(min,b))),integer_pairs=cases(),real_pairs=large(),
      lower_examples=examples()),sort_keys=True,indent=2))
