"""Exact two-window matrix cap. Input d starts at step 1. No floating point."""
from fractions import Fraction as Q
from itertools import product
import json
import sys
from rational import matrix, tr, mul, sc, add, psd, sq


def diag(a, b):
    return [[a, Q(0)], [Q(0), b]]


def det(a):
    return a[0][0]*a[1][1]-a[1][0]*a[0][1]


def rows(m, l, r):
    if (not all(type(i) is int for i in (m,l,r)) or l<1 or r<0 or r+2*l>m):
        raise ValueError('invalid windows')
    return [[Q(max(0,min(l,r+k*l-j+1)),l) for k in (1,2)] for j in range(1,m+1)]


def gram(d, w):
    return mul(tr(w),[ [t*v for v in row] for t,row in zip(d,w,strict=True)])


def exp_upper(t, n=48):
    if not 0<=t<n+2:
        raise ValueError('need a longer Taylor series')
    a=s=Q(1)
    for j in range(1,n+1):
        a*=t/j
        s+=a
    return s+(a*t/(n+1))/(1-t/(n+2))


def factor(x, lag):
    if x<1 or type(lag) is not int or lag<1:
        raise ValueError('require x >= exp(2*b*beta), positive integer lag')
    y=((x-1)/(x+1))**lag
    return (2*x-1)*lag*(1+y*y)/(1-y)**2


def ceil(t):
    return -(-t.numerator//t.denominator)


def read(data):
    d=list(map(Q,data['d']))
    if min(d)<0:
        raise ValueError('negative loss')
    l,r=data['length'],data.get('offset',0)
    w=rows(len(d),l,r)
    D=gram(d,w)
    T=[sum(d[b+1:b+l],Q(0)) for b in (r,r+l)]
    assert psd(D)
    rank=2 if det(D) else int(any(D[i][i] for i in range(2)))
    out=dict(D=D,T=T,rank=rank,det=det(D))
    a=list(map(Q,data.get('direction',[1,-1])))
    if len(a)!=2 or not any(a):
        raise ValueError('choose a nonzero two-direction vector')
    norm=sq(D,a)
    out['norm']=norm
    q=Q(data.get('target','1/4'))
    if not 0<q<=1:
        raise ValueError('target out of range')
    if 'Bsum' in data:
        tot=Q(data['Bsum'])
        if tot<0:
            raise ValueError('negative budget')
        out['trace_cap']=tot/l
        out['excluded_by_trace']=tot/l<q*(D[0][0]+D[1][1])
    if 'x' in data:
        x=Q(data['x'])
        lag=data['lag']
        if 2*lag>l:
            raise ValueError('need length >= 2 lag')
        # Round the scalar upward before the matrix tests.
        c=Q(ceil(factor(x,lag)*10**8),10**8*l*l)
        B=sc(c,diag(*T))
        out.update(cap=B,coefficient=c)
        A=add(B,D,-q)
        out['common_target_impossible']=not psd(A)
        if rank==2:
            out['every_direction_excluded']=det(A)>0 and A[0][0]<0
        elif rank==1:
            v=next(v for v in D if any(v))
            out['every_direction_excluded']=sq(A,v)<0
        else:
            out['every_direction_excluded']=None
        out['direction_cap']=min(Q(1),sq(B,a)/norm) if norm else None
    return out


def audit():
    prod=[]
    for beta,x,lag,n in [(Q('2.299188'),100,75,25960),(Q('2.510363'),152,114,60083)]:
        assert exp_upper(2*beta)<x
        f=factor(Q(x),lag)
        assert n-1<f<n
        prod.append(dict(beta=beta,x=x,lag=lag,ceiling=n))
    counts=[0]*3
    for l,r in product(range(1,5),range(3)):
        m=r+2*l+1
        w=rows(m,l,r)
        dw=add(w[1:]+[[0,0]],w,-1)
        assert mul(tr(dw),dw)==diag(Q(1,l),Q(1,l))
        for pattern in range(1<<m):
            d=[Q((pattern>>i)&1) for i in range(m)]
            D=gram(d,w)
            u=sum(d[:r+(l+1)//2])
            v=sum(d[r+l:r+l+(l+1)//2])
            assert det(D)>=u*v/16 and D[0][1]>=D[0][0]
            for k in range(2):
                for h in range(k+1):
                    z=sum(sum(d[:min(i,j)]) for i in range(r+k*l+1,r+(k+1)*l+1)
                          for j in range(r+h*l+1,r+(h+1)*l+1))
                    assert z==D[k][h]*l*l
            counts[2 if det(D) else int(bool(D[1][1]))]+=1
    covers=0
    for l in range(2,81):
        for L in range(1,l//2+1):
            pts=[0]*l
            gaps=[0]*(l-1)
            for j in range(l-L):
                pts[j]+=1
                pts[j+L]+=1
                for t in range(j,j+L):
                    gaps[t]+=1
            assert min(pts)>=1 and max(gaps)<=L
            covers+=1
    return dict(production=prod,exact_profiles_by_rank=counts,coverages=covers,
                flat=read(dict(d=[1]*80,length=40,x=2,lag=2)),
                null=read(dict(d=[1]+[0]*11,length=6,x=2,lag=2)))


if __name__=='__main__':
    answer=read(json.load(sys.stdin)) if sys.argv[1:]==['row'] else audit()
    print(json.dumps(answer,sort_keys=True,default=str,indent=2))
