"""Recompute the decisive validation bounds with rational interval arithmetic."""
from fractions import Fraction as F
from math import isqrt
import numpy as np
from analysis import HERE
import analysis as numeric

def interval(x,rad,numerical):
    n=len(x);mu=sum(x)/n;var=sum((a-mu)**2 for a in x)/(n*(n-1))
    sc=10**20
    se=F(isqrt(var.numerator*sc**2//var.denominator)+1,sc)
    delta=rad*se+numerical+F(1,10**14)
    return (mu-delta,mu+delta)

def check():
    data=np.load(HERE/"final.npz",allow_pickle=False)["frames"][:,:,:,45:66].mean(2)
    out=[]
    for (side,per,rate),ar in zip([(4,8,F(43,100)),(6,6,F(27,100))],data):
        row=[[F.from_float(a) for a in r] for r in ar]
        def line(terms,rad=F(4)):
            coeff=[F(0)]*21
            for j,k,w in terms:coeff[3*j+k]+=w
            v=[sum(c*x for c,x in zip(coeff,r)) for r in row]
            pad=sum(abs(c)*(F(1,10**9)+16*side**3*rate**((288-j//3)//per))
                    for j,c in enumerate(coeff))
            return interval(v,rad,pad)
        def loss(j,k,w):return [(j,k,w),(j+2,k,-w)]
        s,t=F(7,5),F(1,20)
        a=line(loss(1,0,1));b=line(loss(2,0,1)+loss(1,0,-t))
        c=line(loss(1,1,1)+loss(1,0,-s))
        d=line(loss(2,1,1)+loss(1,1,-t)+loss(2,0,-s)+loss(1,0,s*t))
        g=line(loss(0,0,1));h=line(loss(0,1,1)+loss(0,0,-s))
        k=line(loss(0,2,1)+loss(0,1,-2*s)+loss(0,0,s*s))
        w=line([(2,0,1)]);x=line([(3,0,1),(2,0,-t)])
        y=line([(4,0,1),(3,0,-2*t),(2,0,t*t)])
        add,sub,mul=numeric.add,numeric.sub,numeric.times
        def form(p,q,r,s):
            return sub(add(mul(k,mul(p,r)),mul(g,mul(q,s))),
                       mul(h,add(mul(p,s),mul(q,r))))
        cap=sub(add(mul(y,form(a,c,a,c)),mul(w,form(b,d,b,d))),
                mul((2,2),mul(x,form(a,c,b,d))))[1]
        determinant=sub(mul(a,d),mul(b,c))
        assert determinant[0]>0 and cap>0
        floor=determinant[0]**2/cap
        h3=line(loss(3,1,1),F(2685,1000))[0]
        assert floor>F(1284 if side==4 else 1937,10**6)
        assert h3>F(3369 if side==4 else 2678,10**8)
        out.append(dict(side=side,capture=float(floor),h3_lower=float(h3)))
    return out

def thermal():
    from itertools import product
    count=0
    for n in (2,4,6,10):
        for nt in (2*n,3*n,4*n):
            a=F(3,5);b=F(1,3)
            p=[F(1),a,b];z=sum(x**nt for x in p);pur=sum(x**(2*nt) for x in p)/z**2
            for g in [((0,2,1),(2,3,3),(1,3,0)),((0,3,-2),(3,-1,1),(-2,1,0))]:
                w=sum(x**n*g[0][i]**2 for i,x in enumerate(p))
                hot=sum((x**(nt-n)*y**n)*g[i][j]**2 for (i,x),(j,y) in product(enumerate(p),repeat=2))/z
                assert w<=hot/pur and (nt!=2*n or w<=hot/(2*pur))
                count+=1
    return count
if __name__=="__main__":
    import json
    print(json.dumps(dict(physical_period_pairs=thermal(),bounds=check()),indent=2))
