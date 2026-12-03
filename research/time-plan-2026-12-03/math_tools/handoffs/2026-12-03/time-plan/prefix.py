"""Signed one-sided prefix certificates, with joint rational intervals."""
from fractions import Fraction as Q
from math import comb
import json
import sys


def span(z):
    lo,hi = map(Q,z) if isinstance(z,(list,tuple)) else (Q(z),Q(z))
    if not 0<=lo<=hi:
        raise ValueError('require nonnegative simultaneous moment intervals')
    return lo,hi


def fit(z,u):
    lo=hi=Q(0)
    for (a,b),v in zip(z,u,strict=True):
        lo+=min(a*v,b*v)
        hi+=max(a*v,b*v)
    return lo,hi


def certify(c,n,u):
    k=len(u)
    if not (n>k and c[0][0]>0):
        raise ValueError('n must exceed prefix length and c0 needs a positive lower bound')
    end=[c[n-i] for i in range(1,k+1)]
    a,b=fit(end,u)
    lo,hi=c[n][0]-b,c[n][1]-a
    for i in range(1,k+1):
        p,q=fit([c[abs(i-j)] for j in range(1,k+1)],u)
        mult=c[n-i][1]/c[0][0]
        lo-=mult*max(0,c[i][1]-p)
        hi+=mult*max(0,q-c[i][0])
    return max(Q(0),lo),min(c[n][1],hi)


def rec(c,n):
    """Durbin-Levinson, full solution with every nested prefix retained."""
    u=[]
    ans=[(u,c[n])]
    for k in range(1,n):
        denom=c[0]-sum(u[i-1]*c[i] for i in range(1,k))
        assert denom>0
        coef=(c[k]-sum(u[i-1]*c[k-i] for i in range(1,k)))/denom
        u=[x-coef*y for x,y in zip(u,u[::-1])]+[coef]
        assert min(u)>=0 and sum(u)<=1
        assert all(sum(u[j-1]*c[abs(i-j)] for j in range(1,k+1))==c[i] for i in range(1,k+1))
        ans.append((u,c[n]-sum(u[i-1]*c[n-i] for i in range(1,k+1))))
    return ans


def test():
    total=0
    x=Q(4,5)
    runs=[]
    for t in range(4):
        for n in (1,2,4,8,12,18,26):
            laws=[lambda j: (int(j==0)+x**j)/2, lambda j: x**j,
                  lambda j: Q(1,comb(j+6,6)),lambda j: (x**j+Q(1,4)**j+Q(3,5)**j)/3]
            c=[laws[t](j) for j in range(n+1)]
            table=rec(c,n)
            exact={i:(v,v) for i,v in enumerate(c)}
            box={i:(v*Q(999,1000),v*Q(1001,1000)) for i,v in enumerate(c)}
            for k,(u,f) in enumerate(table):
                assert 0<=table[-1][1]<=f<=(c[n] if not k else table[k-1][1])
                assert certify(exact,n,u)==(f,f)
                trials=[[v+Q((-1)**i,47) for i,v in enumerate(u)], [Q(1,8)]*k, u]
                for trial in trials:
                    for d in (exact,box):
                        l,h=certify(d,n,trial)
                        assert l<=f<=h and table[-1][1]<=h
                        total+=1
                if t==1 and k:
                    assert f==0
                if t==0:
                    m,M=Q(5,9),5
                    a=Q(3,10)*Q(1,2)**k
                    h=n-k-1
                    assert m*m/M*a*c[h]<=f<=M*M*a
                    assert f<=M*a*x**h*(h+Q(5,3))
                    if not h:
                        assert m*m*a<=f
                    if k in (0,n//2,n-1) and n in (8,18,26):
                        runs.append(dict(n=n,k=k,partial=str(f)))
    return dict(interval_and_signed=total, isolated_half_read=runs, B='4/5', b='1/2',
                half_read_limit_squared='2/5', pure_atom_after_first=0)


if __name__ == '__main__':
    if sys.argv[1:]==['row']:
        data=json.load(sys.stdin,parse_float=Q)
        n=int(data['n'])
        u=list(map(Q,data['u']))
        c={int(i):span(z) for i,z in data['moments'].items()}
        l,h=certify(c,n,u)
        if l>h:
            raise ValueError('inconsistent intervals under the moment hypotheses')
        report=dict(n=n,k=len(u),prefix_lower=str(l),prefix_upper=str(h),full_upper=str(h),
                    full_lower=str(l) if len(u)==n-1 else '0')
    elif len(sys.argv)==1:
        report=test()
    else:
        raise SystemExit('usage: prefix.py [row]')
    print(json.dumps(report,indent=2,sort_keys=True))
