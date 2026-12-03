"""Exact Hankel pencils for point derivatives of a 4D free massless scalar.
q is a^2. m=0 requests the old two-distance test."""
from fractions import Fraction as Q
from math import factorial as fac,lcm
from argparse import ArgumentParser
import json

def stencil(q,m):
    assert q>1 and m>=0
    p=[Q(1)]
    if not m:return [Q(1),Q(-1)]
    for i in range(m):
        t=q**(-i)
        for _ in range(2):
            p=[v-t*u for u,v in zip([Q(0)]+p,p+[Q(0)])]
    return p
def factor(q,m,n):
    if not m:return 1-q**(-n)
    f=Q(1)
    for i in range(m):f*=(1-q**(-n-i))**2
    return f
def pd(c,k):
    """Bareiss on integer Hankel rows. An initial nonpositive pivot rules out PD."""
    a=[c[i:i+k] for i in range(k)]
    prev=1
    for i in range(k):
        v=a[i][i]
        if v<=0:return False
        for j in range(i+1,k):
            for r in range(i+1,k):
                x=a[j][r]*v-a[j][i]*a[i][r]
                a[j][r],rem=divmod(x,prev)
                assert rem==0
        prev=v
    return True
def bracket(k,l,q,m,bits=38):
    assert k>=1 and l>=0 and q>1 and m>=0
    A=[fac(i+l)**2 for i in range(2*k-1)]
    R=[a*factor(q,m,i+l+1) for i,a in enumerate(A)]
    B=lcm(*(v.denominator for v in R))
    R=[int(v*B) for v in R]
    A=[v*B for v in A]
    def above(t):
        return pd([r*t.denominator-a*t.numerator for r,a in zip(R,A)],k)
    lo,hi=Q(0),Q(1)
    assert above(lo) and not above(hi)
    for _ in range(bits):
        x=(lo+hi)/2
        if above(x):lo=x
        else:hi=x
    assert above(lo) and not above(hi)
    return lo,hi
def show(v):
    lo,hi=v
    return dict(lower=str(lo),upper=str(hi),display=round(float((lo+hi)/2),11))
def analytic(q,m):
    p=stencil(q,m)
    out=dict(coefficients=list(map(str,p)),l1=str(sum(map(abs,p))))
    if m:
        c=Q(1)
        for i in range(1,m+1):c*=(q**i-1)/(2*i)
        assert sum(map(abs,p))>=1
        out.update(cap=str(c*c),tail_upper=str(2*q**(-m)/(1-1/q)))
    return out
def run():
    ap=ArgumentParser()
    ap.add_argument('--q',type=Q,default=Q(4))
    ap.add_argument('--m',type=int)
    ap.add_argument('--k',type=int,default=3)
    ap.add_argument('--l',type=int,default=0)
    args=ap.parse_args()
    if args.m is not None:
        return dict(**analytic(args.q,args.m),**show(bracket(args.k,args.l,args.q,args.m)))
    q=Q(4); tables={}; count=0
    for ll in (0,3):
        for k in (1,2,4,8,12):
            rows={}
            last=Q(1)
            for m in (0,1,2,4):
                pair=bracket(k,ll,q,m)
                assert pair[0]<=last
                last=pair[1]; rows[m]=show(pair)
                count+=1
            tables[f'l={ll},k={k}']=rows
    n=0
    for a in [Q(2),Q(3),Q(4),Q(9,4)]:
        for m in range(1,9):
            co=stencil(a,m)
            if a==4:assert sum(map(abs,co))<8
            for j in range(m):
                assert sum(v*a**(i*j) for i,v in enumerate(co))==0
                assert sum(i*v*a**(i*j) for i,v in enumerate(co))==0
                n+=1
            for k in range(1,8):
                assert sum(v*a**(-i*k) for i,v in enumerate(co))==factor(a,m,k)
    short={l:show(bracket(12,l,Q(2),2)) for l in (0,3)}
    assert Q(short[0]['upper'])<Q('0.035937')
    assert Q(short[3]['lower'])>Q('0.478031')
    assert Q(9,4)*(1-Q(8,1000))*Q(2,3)>Q('1.48')
    return dict(q=4,five_distance_q2_k12=short,stencils={m:analytic(q,m) for m in (1,2,4,8)},cases=count,
                vanishing_pairs=n,free_massless=tables)
if __name__=='__main__':print(json.dumps(run(),indent=2))
