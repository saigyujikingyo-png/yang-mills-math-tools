"""From actual space-gradient trials to a fixed-time energy matrix, with rational inputs."""
import json
import sys
from fractions import Fraction as Q
from rational import tr, mul, sc, add, block, solve, project, matrix, require, psd


def plus(p,q,r=1):
    n=max(len(p),len(q))
    return [a+r*b for a,b in zip(p+[0]*(n-len(p)),q+[0]*(n-len(q)))]


def product(p,q):
    v=[Q(0)]*(len(p)+len(q)-1)
    for i,x in enumerate(p):
        for j,y in enumerate(q):
            v[i+j]+=x*y
    return v


def one_minus(p):
    assert not sum(p)
    out=[]
    s=Q(0)
    for x in p[:-1]:
        s+=x
        out.append(s)
    return out


def fejer(m):
    if not isinstance(m,int) or m<1:
        raise ValueError('need m positive')
    a,b=[Q(1)],[Q(-1),Q(2)]
    for _ in range(m-1):
        a,b=b,plus(product([-2,4],b),a,-1)
    f=one_minus(plus([1],b,-1))
    f=[x/(2*m*m) for x in f]
    l=one_minus([Q(1)]+[-x for x in f])
    assert sum(f)==1 and len(l)==m
    return f,l


def val(p,t):
    y=Q(0)
    for x in reversed(p):
        y=y*t+x
    return y


def backward(m):
    f,_=fejer(m)
    # R(x) = F(1-x). Use Horner, then cancel the constant term.
    v=[Q(0)]
    for c in reversed(f):
        v=plus([c],product(v,[1,-1]))
    assert v[0]==1 and v[-1]==0
    return [-y for y in v[1:-1]] or [Q(0)]


def eye(n):
    return [[Q(i==j) for j in range(n)] for i in range(n)]


def form(A,P):
    return mul(tr(P),mul(A,P))


def fmt(A):
    return [[str(x) for x in row] for row in A]


def smallest(A,H,bits):
    if not psd(A) or not any(map(any,A)):
        raise ValueError('zero or indefinite source')
    require(A,H)
    if not psd(H):
        raise ValueError('negative capture')
    lo,hi=Q(0),Q(1)
    if H==A:
        return [Q(1),Q(1)]
    for _ in range(bits):
        z=(lo+hi)/2
        if psd(add(H,A,-z)):
            lo=z
        else:
            hi=z
    return [lo,hi]


def sumcost(K,J,m,b,l):
    f,h=fejer(m)
    coeff=[Q(1)]*l+h
    n=sc(0,K[0])
    for q,g in zip(coeff,K,strict=True):
        n=add(n,g,q)
    require(n,K[0])
    return n,add(n,J,Q(1,m*m*b*b)),coeff


def row(s):
    A,E=matrix(s['A']),matrix(s['E'])
    K=[matrix(k) for k in s['K']]
    b,l=s.get('b',1),s.get('skip',0)
    m=len(K)-l
    bits=s.get('bits',32)
    if not (type(b)==type(l)==type(bits)==int and b>=1 and l>=0 and 1<=m<=128 and 1<=bits<=160):
        raise ValueError('incompatible step, degree or precision')
    J=matrix(s['J'])
    if not psd(J):
        raise ValueError('bad primitive cost')
    if not psd(block(K[0],E,A)):
        raise ValueError('inconsistent unprojected Gram')
    for z in K:
        if not psd(z):
            raise ValueError('time moment is not positive')
    for left,right in zip(K,K[1:]):
        require(left,right)
    n=len(K[0])
    if 'mix' in s and 'old' in s:
        raise ValueError('choose one trial transformation')
    M=matrix(s.get('mix',eye(n)))
    if 'old' in s:
        r=s['old']
        if type(r)!=int or not 0<r<n:
            raise ValueError('bad old column count')
        c=[z[:r] for z in K[0][:r]]
        u=[z[r:] for z in K[0][:r]]
        M=sc(-1,solve(c,u))+eye(n-r)
        assert not any(map(any,mul(K[0][:r],M)))
    if len(M)!=n:
        raise ValueError('bad trial transformation')
    S=matrix(s.get('S',eye(len(A))))
    A=form(A,S)
    E=mul(tr(M),mul(E,S))
    K=[form(z,M) for z in K]
    J=form(J,M)
    lo,hi,coeff=sumcost(K,J,m,b,l)
    space=project(K[0],E)
    paid=project(hi,E)
    require(space,paid)
    require(A,space)
    if 'loss' in s:
        L=form(matrix(s['loss']),S)
        require(A,L)
        require(L,paid)
    out=dict(m=m,b=b,skip=l,coeff=list(map(str,coeff)),coefficient_l1=str(sum(map(abs,coeff))),
             numerator=fmt(E),denominator=fmt(A),inverse_lo=fmt(lo),inverse_hi=fmt(hi),
             space=fmt(space),energy=fmt(paid),
             space_min=list(map(str,smallest(A,space,bits))),
             energy_min=list(map(str,smallest(A,paid,bits))))
    if 'eta' in s:
        out['paid']=psd(add(paid,A,-Q(s['eta'])))
    return out


def test():
    cases=0
    rows=[]
    for m in list(range(1,17))+[24,32]:
        f,l=fejer(m)
        a=backward(m)
        assert sum(l)==Q(m*m+2,3)
        assert a[0]==Q(m*m-1,3)
        for j in range(65):
            x=Q(j,64)
            assert 0<=val(f,x)<=1
            assert 0<=(1-x)*val(f,x)<=Q(1,m*m)
            assert 0<=val(a,x)<=Q(m*m-1,3)
            assert 1-x*val(a,x)==val(f,1-x)
            for b in (1,2,3,6):
                t=x**b
                assert (1-t)**2*x>=b*b*t*(1-x)**2
                if 0<x<1:
                    u=min(4,(1-x)**2/x)
                    for skip in (0,1,3):
                        r=u*t**skip*(1/(1-t)-val(l,t))
                        assert 0<=r<=t**skip/(b*m)**2
                        cases+=1
        rows.append([m,str(sum(map(abs,l))),str(Q(1,m*m))])
    return dict(cone_checks=cases,prices=rows,columns=['m','absolute coefficient sum','b=1 error multiplier'])


if __name__=='__main__':
    print(json.dumps(row(json.load(sys.stdin)) if sys.argv[1:]==['row'] else test(),
                     indent=2,sort_keys=True))
