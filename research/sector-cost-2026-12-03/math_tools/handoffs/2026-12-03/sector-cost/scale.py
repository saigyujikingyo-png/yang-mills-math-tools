"""Real scalar sector pricing. Only rational input, exact certificates, no fitting."""
import json
import sys
from fractions import Fraction as Q
from rational import matrix, sc, add, mul, tr, block, sq, solve, project, psd, require


def eye(n):
    return [[Q(i==j) for j in range(n)] for i in range(n)]


def clean(data):
    A,E=matrix(data['A']),matrix(data['E'])
    if not psd(A):
        raise ValueError('invalid source Gram')
    solve(A,eye(len(A)))
    if 'C' in data:
        C,U,R,J=[matrix(data[s]) for s in ['C','U','R','J']]
        N=project(C,U)
        K=add(J,project(C,R),-1)
        E=add(E,mul(tr(U),solve(C,R)),-1)
    else:
        N,K=matrix(data['N']),matrix(data['K'])
    if not psd(N) or not psd(block(add(A,N,-1),E,K)):
        raise ValueError('invalid joint response on the old complement')
    H=sc(Q(1,2),add(E,tr(E)))
    return A,N,E,K,H


def neg(a):
    """Exact witness to failure of a symmetric PSD test. None means PSD."""
    if not a:
        return None
    d=a[0][0]
    if d<0:
        return [Q(1)]+[Q(0)]*(len(a)-1)
    u=a[0][1:]
    if not d and any(u):
        i=next(i for i,x in enumerate(u,1) if x)
        v=[Q(0)]*len(a)
        v[i]=1
        v[0]=-(a[i][i]+1)/(2*a[0][i])
        return v
    b=[r[1:] for r in a[1:]]
    if d:
        b=add(b,mul(tr([u]),[u]),-1/d)
    w=neg(b)
    if w is None:
        return None
    return [(-sum(x*y for x,y in zip(w,u))/d if d else Q(0))]+w


def pencil(A,M,bits):
    lo,hi=Q(-1),Q(2)
    while not psd(add(M,A,-lo)):
        lo*=2
    while not (v:=neg(add(M,A,-hi))):
        hi*=2
    while hi-lo>Q(1,2**bits):
        t=(hi+lo)/2
        w=neg(add(M,A,-t))
        if w:
            hi,v=t,w
        else:
            lo=t
    assert sq(M,v)<hi*sq(A,v)
    require(M,sc(lo,A))
    return lo,hi,v


def score(t,N,H,K):
    return add(add(N,H,2*t),K,-t*t)


def direction(v,A,N,H,K):
    z=sq(A,v)
    if z<=0:
        raise ValueError('zero denominator')
    n,h,k=(sq(a,v)/z for a in (N,H,K))
    assert k>=0 and (k or not h)
    return n,h,k


def maxquad(n,h,k):
    return n+h*h/k if k else n


def upper(rows,A,N,H,K):
    assert sum(w for w,v in rows)==1 and min(w for w,v in rows)>=0
    z=[Q(0)]*3
    for w,v in rows:
        z=[x+w*y for x,y in zip(z,direction(v,A,N,H,K))]
    return maxquad(*z)


def bracket(m,bits=22):
    A,N,E,K,H=m
    tol=Q(1,2**bits)
    l,r=Q(-1),Q(1)
    i=next((i for i,row in enumerate(K) if row[i]),None)
    if i is not None:
        while max(score(t,N,H,K)[i][i] for t in (l,r))>=0:
            l,r=2*l,2*r
    lo,hi,tbest=Q(0),Q(1),Q(0)
    pair={}
    cert=None
    for it in range(3*bits+20):
        t=(l+r)/2
        b,_,v=pencil(A,score(t,N,H,K),bits+4)
        if b>lo:
            lo,tbest=b,t
        n,h,k=direction(v,A,N,H,K)
        d=h-t*k
        proposals=[[(Q(1),v)]]
        if d:
            pair[d>0]=(d,v)
            if len(pair)==2:
                (d1,v1),(d2,v2)=pair[True],pair[False]
                proposals.append([(-d2/(d1-d2),v1),(d1/(d1-d2),v2)])
        for proposal in proposals:
            u=upper(proposal,A,N,H,K)
            if cert is None or u<hi:
                hi,cert=u,proposal
        if hi-lo<=tol:
            break
        if d>0:
            l=t
        elif d<0:
            r=t
        else:
            raise ArithmeticError('inconsistent flat witness')
    require(score(tbest,N,H,K),sc(lo,A))
    assert 0<=lo<=hi<=1 and upper(cert,A,N,H,K)==hi
    return lo,hi,tbest,cert,it+1


def row(data):
    m=clean(data)
    A,N,E,K,H=m
    bits=int(data.get('bits',24))
    if not 4<=bits<=128:
        raise ValueError('bits outside [4,128]')
    lo,hi,t,w,count=bracket(m,bits)
    out=dict(lo=str(lo),hi=str(hi),t=str(t),iterations=count,
             attained=hi-lo<=Q(1,2**bits),
             upper=[dict(weight=str(x),p=list(map(str,v))) for x,v in w])
    if 'p' in data:
        v=list(map(Q,data['p']))
        n,h,k=direction(v,A,N,H,K)
        cross=mul(tr(E),tr([v]))
        full=project(K,cross)[0][0]/sq(A,v)
        assert maxquad(n,h,k)<=n+full<=1
        out.update(old=str(n),response=str(h),cost=str(k),single=str(maxquad(n,h,k)),
                   free_table=str(n+full))
    if 'eta' in data:
        eta,mu=Q(data['eta']),Q(data['mu'])
        if mu<0:
            raise ValueError('negative penalty')
        C=matrix(data['cost']) if 'cost' in data else K
        if not psd(C):
            raise ValueError('invalid charge')
        b,_,_=pencil(A,add(sc(mu,N),C,-1),bits)
        out['restricted_cost_upper']=str(eta*mu-b)
        out['strictly_feasible']=neg(add(N,A,-eta)) is not None
    return out


def test():
    I=eye(2)
    zero=sc(0,I)
    D=matrix([[1,0],[0,0]])
    raw=dict(A=I,N=[[0,0],[0,'3/16']],E=[['1/2',0],[0,'1/8']],K=I)
    lo,hi,t,m,it=bracket(clean(raw))
    assert lo<=Q(3,16)<=hi and hi-lo<Q(1,10**6)
    blind=dict(A=I,N=D,E=[[0,0],[1,0]],K=D)
    r=row(dict(blind,p=[0,1]))
    assert r['lo']==r['hi']==r['single']=='0' and r['free_table']=='1'
    for i in range(-8,9):
        for j in range(-8,9):
            if i:
                n,h,k=direction([i,j],I,D,matrix([[0,'1/2'],['1/2',0]]),D)
                assert maxquad(n,h,k)==1
    # Singular duplicate old columns, nonzero cross to subtract.
    joint=dict(A=I,C=[[1,1],[1,1]],U=[[1,0],[1,0]],R=[[1,1],[1,1]],
               E=[[1,1],[1,0]],J=[[2,1],[1,1]])
    assert clean(joint)==clean(blind)
    assert row(dict(joint,p=[1,1]))['single']=='1'
    assert row(dict(A=I,N=zero,E=zero,K=zero))['hi']=='0'
    for bad in [dict(blind,E=I),dict(joint,R=I),dict(blind,A=D)]:
        try:
            clean(bad)
        except ValueError:
            pass
        else:
            raise AssertionError('inconsistent input accepted')
    # A restriction that substantially changes the active costs.
    val=row(dict(blind,eta='1/8',mu=15,cost=[[16,0],[0,1]]))
    assert Q(23,8)<=Q(val['restricted_cost_upper'])<=Q(23,8)+Q(1,2**24)
    # Check the singular pivot with off-diagonal response.
    from itertools import product
    count=0
    for a,b,c in product(range(-5,6),repeat=3):
        x=matrix([[a,b],[b,c]])
        v=neg(x)
        assert (v is None)==psd(x)
        assert v is None or sq(x,v)<0
        count+=1
    return dict(upstream_lo=str(lo),upstream_hi=str(hi),mixed_support=len(m),
                positive_cost_only=1,with_kernel=0,full_table=1,restricted_cost='23/8',
                pivots=count,rejections=3,paired_directions=272)


if __name__=='__main__':
    print(json.dumps(row(json.load(sys.stdin)) if sys.argv[1:]==['row'] else test(),
                     sort_keys=True,indent=2))
