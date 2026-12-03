"""Certified real-time quadrature for the reduced overlap exp(-alpha phi) I.
Supply {"alpha2":"1","rows":[["1","1","1"],["5/4","1/120","1/100"]]}.
Each row is [t, lower, upper] for D(R*t) in one common normalization.
"""
from fractions import Fraction as Q
import argparse,json
from math import factorial,prod
from pathlib import Path

def bounds_at(w,A):
    if not (0<=w<1 and A>=0 and A*w<4):raise ValueError('need w < 1 and alpha^2*w < 4')
    s=term=Q(1)
    for n in range(2000):
        term*=-(Q(n*n)+A/4)*w/(n+1)**2
        s+=term
        if n%2==0 and abs(term)<Q(1,10**13):
            return s,s-term
    raise ValueError('use a smaller grid endpoint or more quadrature terms')

def quant(x,up=False):
    m=10**12
    return Q(-((-x*m)//1) if up else (x*m)//1,m)

def interval(A,rows):
    if A<0 or len(rows)<2 or rows[0][0]!=1:raise ValueError('need nonnegative alpha^2 and two rows from t=1')
    if any(l<0 or l>u for _,l,u in rows):raise ValueError('invalid nonnegative interval')
    if any(rows[j][1]>rows[i][2] for j in range(len(rows)) for i in range(j)):raise ValueError('no decreasing data')
    weights=[Q(0)]*len(rows)
    err=rows[-1][2]
    for j,((a,lo,hi),(b,nlo,nhi)) in enumerate(zip(rows,rows[1:])):
        if not 1<=a<b:raise ValueError('grid must be increasing')
        w=(a*a+b*b)/2-1
        low,high=bounds_at(w,A)
        val=quant((low+high)/2)
        eps=quant(max(val-low,high-val)+A*(b*b-a*a)/8,True)
        weights[j]+=val
        weights[j+1]-=val
        err+=eps*(hi-nlo)
    lower=sum(min(c*l,c*u) for c,(_,l,u) in zip(weights,rows))-err
    upper=sum(max(c*l,c*u) for c,(_,l,u) in zip(weights,rows))+err
    return quant(max(-rows[0][2],lower)),quant(min(rows[0][2],upper),True)

def truth(n,alpha):
    def arc(k,l):return sum(Q((-1)**i,(2*i+1)*k**(2*i+1)) for i in range(l))
    a=(16*arc(5,14)-4*arc(239,15))*alpha/2
    b=(16*arc(5,15)-4*arc(239,14))*alpha/2
    a=quant(a)
    b=quant(b,True)
    assert 0<a<b<4
    # sinh(z)/z is increasing, the remaining series ratio is <1/2.
    s=lambda t:sum(t**(2*j)/factorial(2*j+1) for j in range(16))
    v=prod(1+Q(alpha**2,4*j*j) for j in range(1,n))
    return quant(v/(s(b)+2*b**32/factorial(33))),quant(v/s(a),True)

def tests():
    examples=[]
    for n in (3,11):
        for alpha in (1,2):
            t=[1+Q(3*i,8*64) for i in range(65)]
            rows=[(x,quant(x**(-2*n)),quant(x**(-2*n),True)) for x in t]
            low,high=interval(Q(alpha**2),rows)
            l,h=truth(n,alpha)
            assert low<=l<=h<=high
            examples.append(dict(n=n,alpha=alpha,lower=str(low),upper=str(high),
                truth=[str(l),str(h)],lower_times_1e8=int(low*10**8),upper_times_1e8=-((-high*10**8)//1)))
    return dict(grid_intervals=64,real_rows=65,reduced=True,cases=examples)

def rat(v):
    if isinstance(v,float):raise ValueError('use rational strings or integers, not JSON floating numbers')
    return Q(v)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input',type=Path)
    a=p.parse_args()
    if a.input:
        x=json.loads(a.input.read_text())
        lo,hi=interval(rat(x['alpha2']),[tuple(map(rat,row)) for row in x['rows']])
        out=dict(reduced=True,lower=str(lo),upper=str(hi))
    else:out=tests()
    print(json.dumps(out,sort_keys=True))
