"""Exact sufficient tests. User-supplied budgets must be proved upper bounds."""
import argparse
from fractions import Fraction as R
import json
import math

THETA=R(1601,1681)
STAR=R(8700**2+1,8701**2)
TARGET=R(50000,841)

def frac(x):
    if isinstance(x,float):
        raise TypeError("Supply certified endpoints as exact decimal strings or fractions")
    return R(x)

def crossing(budgets):
    total=R(0)
    for index,item in enumerate(budgets):
        if item in ('inf',None):
            continue
        b=frac(item)
        if b<0:raise ValueError("negative energy budget")
        if not b or total+1/b>=TARGET:
            return dict(prefix_last=index,H_upper=str(R(13,2)+index),
                        min_physical_box=4<<index,
                        conditional_gap=str(R(7,80)/(1<<index)))
        total+=1/b
    return dict(prefix_last=None,reciprocal_sum=str(total),target=str(TARGET))

def coefficients(h):
    # q = 1 + sum_i h_i (T_i - 1); T_i T_j = (T_{i+j} + T_{|i-j|})/2.
    z=list(map(frac,h))
    q=[1-sum(z,R(0))]+z
    out=[R(0)]*(2*len(z)+1)
    for i,a in enumerate(q):
        for j,b in enumerate(q):
            out[i+j]+=a*b/2
            out[abs(i-j)]+=a*b/2
    assert sum(out)==1
    return out

def linear(h,c,e):
    a=coefficients(h)
    if len(c)!=len(a) or len(e)!=len(a):raise ValueError("need 2d+1 values and errors")
    radius=list(map(frac,e))
    if min(radius)<0:raise ValueError("invalid error radius")
    v=sum(k*frac(x) for k,x in zip(a,c))
    r=sum(abs(k)*x for k,x in zip(a,radius))
    return dict(coefficients=list(map(str,a)),point=str(v),error=str(r),upper=str(v+r),
                inconsistent=v+r<0)

def cos_bound(x,k):
    assert 0<=x<=1
    return sum((-1)**i*x**(2*i)/math.factorial(2*i) for i in range(k+1))

def orbit(d):
    d=frac(d)
    if not 0<=d<=1:raise ValueError("d must be zero or a proved [0,1] lower bound")
    return max(d,2*d-R(5,4)*d*d)

def net(length,d):
    L=frac(length)
    if L<0:raise ValueError("angular length must be nonnegative")
    # On the relevant interval use a lower Taylor truncation for cos.
    # For larger inputs the conservative upper bound of one suffices.
    c=cos_bound(L/2,9) if L<=2 else R(0)
    u=1-c**4-R(89,100)*orbit(d)
    return dict(net_upper=str(u),upper_display=float(u),sufficient=u<=R(3968,10**6))

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    sub=p.add_subparsers(dest='mode',required=True)
    sub.add_parser('prefix').add_argument('budgets',nargs='+')
    r=sub.add_parser('row')
    r.add_argument('--h',required=True,help='comma-separated coefficients')
    r.add_argument('--c',required=True,help='C0,...,C2d')
    r.add_argument('--errors',required=True,help='simultaneous nonnegative radii')
    r=sub.add_parser('box')
    r.add_argument('length')
    r.add_argument('d')
    a=p.parse_args()
    if a.mode=='prefix': obj=crossing(a.budgets)
    elif a.mode=='row': obj=linear(a.h.split(','),a.c.split(','),a.errors.split(','))
    else: obj=net(a.length,a.d)
    print(json.dumps(obj,indent=2))
