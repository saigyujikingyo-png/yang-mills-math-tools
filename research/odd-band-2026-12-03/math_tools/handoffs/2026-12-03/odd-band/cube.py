"""Reflection bounds, actual cyclic displacements and a rational shell enclosure."""
from fractions import Fraction as F
from math import factorial, comb, prod, ceil
from itertools import product
from functools import lru_cache
import json
import argparse
from slab import forward, cap

PROFILES = {
    'eight': (1,F(12,25),F(7,20),F(1,4)),
    'budget': (2,F(9,40),F(17,125),F(1,4)),
    'second': (2,F(1,4),F(5,32),F(33,125)),
    'fourth': (4,F(3,20),F(1,10),F(7,25)),
}


def profile(name):
    l,q,p,x=PROFILES[name]
    return l,(q,p,p),x


def single(d):
    ell=len(d)-1
    return {i:sum(u*v for u,v in zip(d,d[abs(i):])) for i in range(-ell,ell+1)}


@lru_cache(None)
def factors(name):
    l,qs,x=profile(name)
    return prod(cap(2,q,l)[0] for q in qs)


@lru_cache(None)
def stencil(name):
    l,qs,x=profile(name)
    axes=[single(forward(q,l)) for q in qs]
    return {k:factors(name)*prod(a[i] for a,i in zip(axes,k)) for k in product(*axes)}


def combine(name,R,L):
    """Site displacements on the original torus. No rotational identification."""
    if len(L)!=3 or any(x%2 or x<2*R for x in L) or R%2 or R<=0:
        raise ValueError('need even R and three even lengths >= 2R')
    out={}
    for k,v in stencil(name).items():
        key=tuple((R*i)%n for i,n in zip(k,L))
        out[key]=out.get(key,0)+v
    return {k:v for k,v in out.items() if v}


def shells(name):
    groups={}
    for (i,j,k),v in stencil(name).items():
        t=(i*i+j*j+k*k,j*j+k*k)
        groups[t]=groups.get(t,0)+v
    return groups


def wrap(name,M):
    l,qs,_=profile(name)
    if l==1:
        return prod((1+q**m)/(1-q**m) for q,m in zip(qs,M))
    return prod(cap(m,q,l)[1] for m,q in zip(M,qs))/factors(name)


def certificate(name,n=40):
    l,qs,x=profile(name)
    groups=shells(name)
    # (1-bxu) exp(-axu), with 0<=u<=1. Combine only for the continuum limit.
    powers=[sum(groups.values())]
    for i in range(1,n+1):
        powers.append(sum(v*((-a*x)**i-i*b*x*(-a*x)**(i-1)) for (a,b),v in groups.items())/factorial(i))
    coeffs=[sum(powers[i]*F(comb(j,i),comb(n,i)) for i in range(j+1)) for j in range(n+1)]
    error=sum(abs(v)*(1+b*x)*(a*x)**(n+1)/factorial(n+1)
              +abs(v)*b*x*(a*x)**n/factorial(n) for (a,b),v in groups.items())
    ub=max(coeffs)+error
    assert 0<ub<F(2,5)
    M=next(m for m in range(2,40) if wrap(name,(m,)*3)*ub<F(2,5))
    W=wrap(name,(M,)*3)
    raw=stencil(name)
    assert sum(raw.values())==prod((1-q)**(2*l) for q in qs)*factors(name)
    assert sum(map(abs,raw.values()))==prod((1+q)**(2*l) for q in qs)*factors(name)
    return dict(profile=name,powers=l,qs=list(map(str,qs)),corners=(l+1)**3,
                raw=len(raw),shell_groups=len(groups),absolute=float(sum(map(abs,raw.values()))),
                B=float(factors(name)),threshold=str(x),order=n,
                bernstein_up_e12=ceil(max(coeffs)*10**12),error_up_e12=ceil(error*10**12),
                with_tail_e12=ceil(ub*10**12),M=M,with_wrap_e12=ceil(W*ub*10**12),
                aliases=[[R,len(s),float(sum(map(abs,s.values())))]
                         for R in [4,6] for s in [combine(name,R,(12,)*3)]])


def test():
    old,budget,second,fourth=[certificate(name) for name in PROFILES]
    assert sum(map(abs,stencil('eight').values()))==F(26973,2197)
    assert budget['absolute']<8.91<second['absolute']<old['absolute']<fourth['absolute']
    assert [o['raw'] for o in [old,second,fourth]]==[27,125,729]
    return [old,budget,second,fourth]


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--profile',choices=PROFILES)
    parser.add_argument('--geometry',nargs=4,type=int,metavar=('R','LX','LY','LZ'))
    args=parser.parse_args()
    if args.profile:
        if args.geometry:
            R,*L=args.geometry
            data=combine(args.profile,R,L)
            M=[n//R for n in L]
            output=dict(wrap=wrap(args.profile,M),sites=[[*k,str(v)] for k,v in sorted(data.items())])
        else:
            output=dict(shifts=[[*k,str(v)] for k,v in stencil(args.profile).items()])
    else:
        output=test()
    print(json.dumps(output,indent=2,default=str))
