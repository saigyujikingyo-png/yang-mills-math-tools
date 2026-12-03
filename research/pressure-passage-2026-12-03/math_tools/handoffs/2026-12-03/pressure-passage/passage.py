"""Outward rational checks of band crossing, cooling and the two-axis budget."""
from fractions import Fraction as F
from math import isqrt
from itertools import product
import json

def logq(x):
    assert x>=1
    def core(q):
        t=(q-1)/(q+1)
        lo=2*sum(t**(2*i+1)/(2*i+1) for i in range(32))
        return lo,lo+2*t**65/(65*(1-t*t))
    n=0
    while x>=2:n+=1;x/=2
    a,b=core(F(2));c,d=core(x)
    return n*a+c,n*b+d
def root(x):
    assert x>=0
    scale=10**36
    t=isqrt((x.numerator*scale**2)//x.denominator)
    return F(t,scale),F(t+1,scale)
def theta(r):return (1+r*r)/(1+r)**2
def cost(p,q):
    # Squared sine of arccos(p^(1/4)) - arccos(q^(1/4)), p<q.
    a,b=root(p);c,d=root(q)
    x=root((1-b)*c)[0]-root(b*(1-c))[1]
    y=root((1-a)*d)[1]-root(a*(1-d))[0]
    assert 0<x<=y
    return x*x,y*y
def test(r,rho,c,N,g,k,R,floor):
    a,b=logq(1/rho);s,t=logq(1+rho)
    upper=3*(1+rho)*((1+rho**2)*t+rho**2*b)/(rho*(1-rho))
    assert 0<r<rho<F(1,8) and upper<c
    assert logq(rho/r)[0]>=c/N
    assert logq(1/r)[0]-c*(1+F(1,N))>g
    assert logq(F(R))[1]<c+g*2**k
    p=theta(r);q=theta(F(1,R))
    lo,hi=cost(p,q)
    assert lo>F(floor) and hi-lo<F(1,10**20)
    return dict(r=str(r),rho=str(rho),c=str(c),N=N,g=str(g),k=k,R=R,cost_floor=floor,
                true_cap=float(lo),cold=float(q),hot=float(p),k3_upper=float(upper))
def sequence():
    ans=[]
    main=(F(1,40),F(1,39),F(7,2),256,F(7,40))
    for k,R,f in [(1,46,'.0001048'),(3,134,'.0048659'),(5,8700,'.0209078'),(6,2000000,'.0238690')]:
        ans.append(test(*main,k,R,f))
    new=(F(153,5000),F(3061,100000),F(697,200),100000,F(17,10000))
    ans.append(test(*new,14,10**12,'.02923'))
    assert new[2]+2**7*new[-1]>logq(F(40))[1]
    return ans
def combinatorial():
    # Finite exact tests with backwards moves and the no-hit convention K=size.
    count=0;longest=0
    for size in range(1,9):
        for K in product(range(size+1),repeat=4):
            path=(0,)+K
            for k in (1,3,5,14):
                jumps=[max(0,b-a-k) for a,b in zip(path,path[1:])]
                assert sum(jumps)>=K[-1]-4*k and 4*max(jumps)>=K[-1]-4*k
                for a,b,d in zip(path,path[1:],jumps):
                    assert len([i for i in range(size) if i>=a+k and i<b])==d
                longest=max(longest,max(jumps))
                count+=1
    return dict(paths_stride=count,max_block=longest)
def box():
    one=F('0.003968')
    loss=F('0.00198597')
    assert 2*loss-loss**2<one
    assert 2*F('0.00198598')-F('0.00198598')**2>one
    checks=[]
    for val in [0,'0.0005','0.001','0.002','0.004','0.008','0.01']:
        e=F(val);margin=one+F('.89')*(2*e-F(5,4)*e**2)
        d=F(int((1-root(1-margin)[1])*10**8),10**8)
        assert 2*d-d*d-F('.89')*(2*e-F(5,4)*e**2)<=one
        checks.append([float(e),float(d)])
    return checks
def run():
    return dict(cooling=sequence(),ordered=combinatorial(),box=box(),verified_pressure_excess=None)
if __name__=='__main__':print(json.dumps(run(),indent=2))
