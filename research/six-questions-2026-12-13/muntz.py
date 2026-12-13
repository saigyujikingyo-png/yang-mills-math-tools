"""Real-rational audit of MOMENT, KERNEL and RATIONAL. All reported bounds directed.
The arrays never use measured inverse Gram matrices.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import factorial, prod, isqrt, lcm, comb
from pathlib import Path
import argparse
import json
from spectrum import require, rat, outward, root
from poles import Bounds, ceiling

@lru_cache(maxsize=16)
def operator(bits):return Bounds(bits)

def ep(x,bits=168):
    a=operator(bits)
    x=F(x)*a.s
    y,z=a.ex(x.__floor__(),x.__ceil__())
    return F(y,a.s),F(z,a.s)

def pair(x,y):return x[0]-y[1],x[1]-y[0]

def scale(p,x):
    a,b=p[0]*x,p[1]*x
    return min(a,b),max(a,b)

def inv(H):
    n=len(H)
    a=[list(map(F,line))+[F(int(j==i)) for j in range(n)] for i,line in enumerate(H)]
    for i in range(n):
        v=a[i][i]
        require(v>0,"SPD pivot")
        a[i]=[x/v for x in a[i]]
        for k in range(n):
            if k==i:continue
            w=a[k][i]
            a[k]=[x-w*y for x,y in zip(a[k],a[i])]
    return [row[n:] for row in a]

def tail(r,z,p):
    # exp(rz) * Gamma upper integral
    return sum(F(factorial(p),factorial(p-k))*r**(p-k)/z**(k+1) for k in range(p+1))

def exact_inverse(t,r,p):
    if p==0:
        d=[2*x*prod((x+y)/(x-y) for y in t if x!=y) for x in t]
        return [[d[i]*d[j]/(x+y) for j,y in enumerate(t)] for i,x in enumerate(t)]
    return inv([[tail(r,x+y,p) for x in t] for y in t])

def finite(times,b,*,l=None,power=0,steps=64,bits=208,direction_upper=None):
    """Enclose the optimal layer multiplier for E^power times a nondecreasing density."""
    t=list(map(rat,times));n=len(t)
    l=min(t) if l is None and t else rat(l)
    b=rat(b)
    require(0<n<=20 and len(set(t))==n and 0<l<=min(t),"nodes")
    require(0<b<=100 and max(t)<=100,"finite-input range")
    p=power
    require(type(p)==int and p in (0,3) and type(steps)==int and 1<=steps<=8192,"parameters")
    require(type(bits)==int and 120<=bits<=3000,"precision")
    low=up=F(0)
    def exp_tail(r):
        return scale(ep(-2*l*r,bits),tail(r,2*l,p))
    right=exp_tail(b)
    last=None
    for j in range(steps+1):
        r=b*j/steps
        H=exact_inverse(t,r,p)
        # Terms with identical times share an exponent interval.
        z={}
        for i,a in enumerate(t):
            for h,d in enumerate(t):
                z[a+d]=z.get(a+d,F(0))+H[i][h]
        rows=[scale(ep(r*y,bits),v) for y,v in z.items()]
        kl,kh=[sum(row[k] for row in rows) for k in (0,1)]
        require(kl>0,"more bits required")
        il,ih=pair(exp_tail(r),right)
        low=max(low,max(il,0)*kl)
        if last is not None:
            up=max(up,kh*last)
        last=ih
    require(0<low<=up,"outward extrema")
    result=dict(b=b,l=l,n=n,power=p,intervals=steps,optimal_lower=low,
                sufficient_multiplier=up)
    x=2*sum(t)*b
    if x<=1:
        r=F(isqrt(isqrt(int(x**19 * 10**144)))+1,10**36)
        if x==1:r=F(1)
        require(x**19<=r**4,"fourth root")
        result['shear_only_multiplier']=min(r,up)
    if direction_upper is not None:
        d=rat(direction_upper)
        require(d>=0,"negative reading")
        result['weight_upper']=min(1,d*up)
        if x<=1:result['shear_only_weight_upper']=min(1,d*r,d*up)
    return result

def hilbert(n):
    require(type(n)==int and 1<=n<=1024,"order range")
    return [(-1)**(n-i)*factorial(3*n+i)//(factorial(2*n+i)*factorial(i-1)*factorial(n-i)) for i in range(1,n+1)]

def square(d):
    z=[0]*(2*len(d)+1)
    for i,x in enumerate(d,1):
        z[2*i]+=x*x
        for j in range(1,i):z[i+j]+=2*x*d[j-1]
    return z

def step_test(n):
    """C(t)=exp(-t)/t, nodes 1+i/n, m=1. Return 8 pi exp(-4W) K_n(-1)."""
    a=operator(10*n+208)
    u=a.s
    sq=square(hilbert(n))
    co=[]
    for i,v in enumerate(sq):
        require(v%(2*n+i)==0,"generalized Hilbert matrix")
        co.append(v//(2*n+i))
    p=a.ex(u//n,ceiling(u,n))
    lo=hi=0
    for x in reversed(co):
        lo,hi=min(lo*p[0],lo*p[1])//u+x*u,ceiling(max(hi*p[0],hi*p[1]),u)+x*u
    require(lo>0,"precision")
    w=isqrt((3*n+1)*u*u)
    r=a.mul((lo,hi),a.ex(2*u-4*(w+1),2*u-4*w))
    r=a.mul(r,a.pi)
    a0,a1=[F(8*x,n*u) for x in r]
    require(F(1,10)<a0<=a1<3 and a1-a0<F(1,10**27),"normalization")
    return dict(n=n,A=3*n+1,ratio_lo=a0,ratio_hi=a1)

def row(n,b=0,j=4,poles=None):
    """Rational time row for U_n, with equal times merged before charging errors."""
    b=rat(b)
    require(type(n)==int and 1<=n<=1024 and type(j)==int and 0<=j<=20 and b>=0,"row")
    c=list(map(rat,poles)) if poles is not None else list(range(2,2*j+3))
    require(len(c)==len(set(c))==2*j+1 and min(c)>0,"poles")
    w=isqrt(3*n+1)
    v=1+b/n
    a=[F(d*(n+i)**(2*j),prod(n+i+y*w*n for y in c))*v**(n+i) for i,d in enumerate(hilbert(n),1)]
    den=lcm(*(x.denominator for x in a))
    z=square([int(x*den) for x in a])
    vals=[(F(2*n+i,n),F(w*x,den**2)) for i,x in enumerate(z) if i>=2]
    return vals

def evaluate(row,p):
    a=sum(c/t**p for t,c in row)
    require(a>0,"nonpositive quadratic")
    return a

def flat_check(n):
    t=[1+F(i,n) for i in range(1,n+1)]
    w=isqrt(3*n+1)
    a=evaluate(row(n,0,0),1)
    b=prod((2*w-x)/(2*w+x) for x in t)
    require(a==(1-b*b)/4,"Blaschke")
    return a

def limits(poles):
    return -sum(F(1,d**15)*prod(F(d*d,d*d-e*e) for e in poles if e!=d) for d in poles)/(2*factorial(7))

def bump(n):
    u=evaluate(row(n),8)
    cols=row(n,1)
    y=evaluate(cols,8)
    k=sum(abs(a) for _,a in cols)
    require(y<=k and len(cols)==2*n-1,"condition")
    exp=0
    q=y/k
    while q<1:q*=10;exp+=1
    return dict(n=n,no_shift_over_limit=u/limits(range(2,11)),
                b_one=y,step_error_under_10_to_neg=exp+1,coefficient_sum_over_10_to_exp=k/10**exp)

def audit():
    # K(0)=2S and the mixed Cauchy inverse, checked without a spacing cutoff.
    for q in [2,13,10**20,10**52]:
        for n in (1,2,3,5):
            t=[1+F(i,q) for i in range(n)]
            H=exact_inverse(t,0,0)
            require(H==inv([[1/(x+y) for x in t] for y in t]),"Cauchy")
            require(sum(map(sum,H))==2*sum(t),"K0")
    A=[]
    for q in (0,3):
        for b in ("1/9","1/2","1"):
            A.append(finite(["1","3/2","2"],b,power=q,steps=48,direction_upper="1/200"))
    exact=finite(["1"],"1/4",steps=128)
    v=ep(F(-1,2))
    require(exact['optimal_lower']<=1-v[0]<=exact['sufficient_multiplier'],"single")
    for i in range(1,200):
        y=F(i,11)
        left=4*(1+y)*(45+90*y+20*y*y)-15*y*(45+30*y+4*y*y)
        right=(20*y+58)*(y-F(17,10))**2+F(22,5)*y+F(619,50)
        require(left==right and right>0,"angular")
    for n in (1,2,3,5,10,21,85):
        flat_check(n)
    shape=[step_test(n) for n in (2,5,12,21,48,85,128,256)]
    R=shape[-1]
    require(R['ratio_lo']>F(9,10) and R['ratio_hi']<F(11,10),"large order")
    return dict(angular_checks=199,cauchy_checks=16,layer_cases=A,
                pole_identities=7,step_threshold=shape,
                massless_t8_limit=str(limits(range(2,11))),
                massless_t8=[bump(n) for n in (2,5,12,21,48,85,128)],
                note="C(t)=1/t fractions and C(t)=exp(-t)/t normalization, no production measurement.")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    m=p.add_mutually_exclusive_group()
    m.add_argument("--layer",type=Path,help="JSON finite(times,b,l,power,steps,bits,direction_upper)")
    m.add_argument("--order",type=int,help="rational row, times in [2,4], at most 128")
    p.add_argument("--power",type=int,default=4,help="j for rational row")
    p.add_argument("--candidate",default="1")
    args=p.parse_args()
    if args.order is not None:
        require(1<=args.order<=128,"output order")
        v=row(args.order,args.candidate,args.power)
        r=dict(columns=[[str(x),str(y)] for x,y in v],absolute_charge=str(sum(abs(y) for _,y in v)))
    elif args.layer:r=outward(finite(**json.loads(args.layer.read_text())))
    else:r=outward(audit())
    print(json.dumps(r,sort_keys=True,indent=2))
