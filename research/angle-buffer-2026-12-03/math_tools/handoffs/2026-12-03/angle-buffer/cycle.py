"""Exact finite periodic checks. No empirical laws, no grid approximation to a rotation."""
from fractions import Fraction as F
from itertools import product
from collections import defaultdict
import json
import argparse


def geo(q,p):
    return [(1-p)*(p**i+p**(q-i))/((1+p)*(1-p**q)) for i in range(q)]


def envelope(q,k):
    if not (q>=5 and k>=2):raise ValueError("q>=5, width>=2")
    p=1-F(1,k)
    a=(1-p)**2/(2*p)
    g=geo(q,p)
    b=[sum(g[j]*g[(i-j)%q] for j in range(q)) for i in range(q)]
    assert sum(b)==sum(g)==1
    assert g[0]>=F(1,2*k-1) and b[0]>=g[0]/2
    for w,source in ((g,[int(j==0) for j in range(q)]),(b,g)):
        for i in range(q):
            lap=(w[i-1]+w[(i+1)%q])/2-w[i]
            assert lap==a*(w[i]-source[i])
            assert lap<=a*w[i]
            if w is b:assert abs(lap)<=a*w[i]
    d=[F((7*i+1)**2,3*i+2) for i in range(q)]
    c=sum(w*((d[i-1]+d[(i+1)%q])/2-d[i]) for i,w in enumerate(b))
    assert c==a*sum((x-y)*z for x,y,z in zip(b,g,d))
    for h in range(q//2+1):
        centered=sum(g[i%q] for i in set(j%q for j in range(-h,h+1)))
        assert centered==sum(sorted(g,reverse=True)[:min(q,2*h+1)])
    return dict(q=q,width=k,a=str(a),center=float(b[0]),single_center=float(g[0]),
                weights=[float(t) for t in b])


def bridge(p):
    paths=list(product([-1,1],repeat=8))
    law={}
    for x in paths:
        w=F(1)
        for i in range(8):w*=p if x[i-1]==x[i] else 1-p
        law[x]=w
    z=sum(law.values())
    def e(a,b):return sum(law[x]*a[x]*b[x] for x in paths)/z
    def cond(a,inds):
        s,t=defaultdict(F),defaultdict(F)
        key=lambda x:tuple(x[i] for i in inds)
        for x in paths:
            s[key(x)]+=a[x]*law[x]
            t[key(x)]+=law[x]
        return {x:s[key(x)]/t[key(x)] for x in paths}
    y={x:x[1]-F(x[2],16) for x in paths}
    y0=cond(y,[0,4])
    yr=cond(y,[-1,3])
    b=e(y0,y0)
    h=e(yr,yr)
    assert b==e(y,{x:y[tuple(x[-i] for i in range(8))] for x in paths})
    assert h==e(y,{x:y[tuple(x[(-2-i)%8] for i in range(8))] for x in paths})
    old=cond(y,[-4,-3,-2,-1])
    assert e(old,old)<=min(b,h)
    assert cond(y0,[-4,-3,-2,-1])==old==cond(yr,[-4,-3,-2,-1])
    checks=0
    for mask in range(1,16):
        w={x:F(sum(x[-i]*(2*i-5) for i in range(1,5) if mask&(1<<(i-1))),5)
             +x[-4]*x[-2]*x[-1] for x in paths}
        wc=cond(w,[0,4])
        l=e(y,w)
        assert e(y0,w)==e(yr,w)==e(y0,wc)==l
        ko=e(w,w)
        k0=e(wc,wc)
        assert e(w,{x:w[tuple(x[-i] for i in range(8))] for x in paths})==k0
        for k in [1,2,3,8,16,512,2048]:
            kk=k0+(ko-k0)/k
            assert l*l/kk<=min(b,k*b*h/(b+(k-1)*h))
            checks+=1
    return checks,b,h,e(old,old)


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--q',type=int)
    parser.add_argument('--width',type=int,default=8)
    args=parser.parse_args()
    if args.q:return envelope(args.q,args.width)
    count=0
    for q,k in product(range(5,40),[2,3,6,11,30]):
        envelope(q,k)
        count+=q
    data=[bridge(p) for p in (F(3,5),F(2,3),F(3,4),F(5,6))]
    assert all(b>h for _,b,h,_ in data)
    return dict(centers=count,cycle_count=175,bridge_checks=sum(x[0] for x in data),
                raw_triples=[[str(b),str(h),str(o)] for _,b,h,o in data],
                example=envelope(16,4))


if __name__=='__main__':print(json.dumps(main(),indent=2))
