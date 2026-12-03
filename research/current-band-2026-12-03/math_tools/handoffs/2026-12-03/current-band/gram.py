"""Exact common-direction Gram pricing on rational data. No BLAS, no random input."""
from fractions import Fraction as Q
from itertools import product
import json
import sys


def matrix(x):
    v=[list(map(Q,r)) for r in x]
    if not v or not v[0] or len({len(r) for r in v})!=1:
        raise ValueError('empty or ragged matrix')
    return v


def tr(a):
    return list(map(list,zip(*a,strict=True)))


def sc(c,a):
    return [[c*x for x in row] for row in a]


def add(a,b,t=1):
    return [[x+t*y for x,y in zip(r,s,strict=True)] for r,s in zip(a,b,strict=True)]


def mul(a,b):
    cols=tr(b)
    return [[sum(x*y for x,y in zip(r,c,strict=True)) for c in cols] for r in a]


def block(a,b,c):
    return [r+s for r,s in zip(a,b,strict=True)]+[r+s for r,s in zip(tr(b),c,strict=True)]


def psd(a):
    if a!=tr(a):
        return False
    while a:
        x=a[0][0]
        if x<0 or (x==0 and any(a[0])):
            return False
        a=[row[1:] if x==0 else [y-row[0]*z/x for y,z in zip(row[1:],a[0][1:])] for row in a[1:]]
    return True


def solve(a,b):
    """Return one solution. Refuse any response on null directions."""
    n=len(a)
    k=len(b[0])
    t=[x+y for x,y in zip(a,b,strict=True)]
    piv=[]
    for j in range(n):
        h=len(piv)
        i=next((i for i in range(h,n) if t[i][j]),None)
        if i is None:
            continue
        t[h],t[i]=t[i],t[h]
        t[h]=[z/t[h][j] for z in t[h]]
        for l in range(n):
            if l!=h:
                s=t[l][j]
                t[l]=[x-s*y for x,y in zip(t[l],t[h])]
        piv.append(j)
    if any(any(r) for r in t[len(piv):]):
        raise ValueError('response outside cost range')
    x=[[Q(0)]*k for _ in range(n)]
    for i,j in enumerate(piv):
        x[j]=t[i][n:]
    if mul(a,x)!=b:
        raise ValueError('bad solve')
    return x


def project(a,b):
    if not psd(a):
        raise ValueError('indefinite cost')
    return mul(tr(b),solve(a,b))


def sq(a,v):
    return mul([v],mul(a,tr([v])))[0][0]


def require(a,b):
    if not psd(add(a,b,-1)):
        raise ValueError('inconsistent Gram ordering')


def price(data):
    H,L,I,A,B,C=map(lambda k:matrix(data[k]),('H','L','ID','A','B','C'))
    R=list(map(matrix,data['R']))
    a=list(map(Q,data['a']))
    if len(R)<2 or not psd(L) or not psd(B):
        raise ValueError('missing layers or invalid costs')
    require(H,L)
    require(A,B)
    require(I,sc(2,A))
    Ig=add(I,B,-1)
    require(Ig,C)
    costs={'D':I,'g':Ig,'joint':block(Ig,A,B),'reflected':block(C,A,B)}
    out={}
    for name,cost in costs.items():
        tab=sc(0,H)
        for x,y in zip(R,R[1:]):
            tab=add(tab,project(cost,x if name in ('D','g') else x+y))
        out[name]=tab
    for x,y in [('g','D'),('joint','g'),('reflected','joint')]:
        require(out[x],out[y])
    require(L,out['reflected'])
    norm=sq(H,a)
    loss=sq(L,a)
    if norm<=0:
        raise ValueError('zero or negative norm')
    vals={k:str(sq(v,a)/norm) for k,v in out.items()}
    vals['true']=str(loss/norm)
    return out,dict(normalized=vals,relative_to_loss={k:str(sq(v,a)/loss) for k,v in out.items()} if loss else None,
                    H_direction=str(norm),layers=len(R)-1)


def weakest(L,H):
    """For two independent columns give a rational near-minimizer and enclosing values."""
    lo=Q(0)
    hi=Q(1)
    for _ in range(55):
        mid=(lo+hi)/2
        if psd(add(L,H,-mid)):
            lo=mid
        else:
            hi=mid
    G=add(L,H,-hi)
    a=[Q(1),Q(0)] if G[0][0]<0 else [Q(0),Q(1)] if G[1][1]<0 else [G[0][1],-G[0][0]]
    assert sq(H,a)>0 and lo<=sq(L,a)/sq(H,a)<=hi
    return a,lo,hi


def model():
    # Three independent persistent signs. The state has 8 elements.
    states=list(product((-1,1),repeat=3))
    eig=[Q(1,2),Q(2,3),Q(4,5)]
    from math import prod
    P=[[prod((1+r*x*y)/2 for r,x,y in zip(eig,a,b)) for b in states] for a in states]
    P2=mul(P,P)
    h=[[x+y+Q(1,2)*z,x*y+y*z+x*z] for x,y,z in states]
    v=[[Q(x+2*y+3*z+x*y+x*z-2*y*z+x*y*z)] for x,y,z in states]
    def power(v,n):
        for _ in range(n):
            v=mul(P,v)
        return v
    def inner(a,b):
        return sc(Q(1,8),mul(tr(a),b))
    def diff(a):
        return add(a,mul(P2,a),-1)
    k=solve(P,h)
    G=[]
    for i in range(8):
        V=solve(P,[list(map(lambda x:x*p,row)) for row,p in zip(h,P2[i])])
        G.append([[v/P[i][j] for v in row] for j,row in enumerate(V)])
    for i,j,l in product(range(8),range(8),range(2)):
        assert sum(P[i][x]*P[x][j]*(G[i][x][l]-h[j][l]) for x in range(8))==0
    for x,l in product(range(8),range(2)):
        assert sum(P[x][i]*G[i][x][l] for i in range(8))==k[x][l]
    B=inner(h,diff(h))
    A=inner(k,diff(h))
    C=inner(k,diff(k))
    ID=add([[sum(P[i][x]*G[i][x][a]*G[i][x][b]/8 for i,x in product(range(8),repeat=2))
             for b in range(2)] for a in range(2)],inner(h,h),-1)
    cross=[[sum(P[i][x]*P[x][j]*G[i][x][a]*G[j][x][b]/8 for i,x,j in product(range(8),repeat=3))
            for b in range(2)] for a in range(2)]
    assert add(cross,inner(h,h),-1)==C
    def D(i,x,j,u):
        return G[i][x][u]-h[j][u]
    # Enumerate all length-4 paths and check the adjacent sign.
    adj=[[sum(P[i][x]*P[x][j]*P[j][z]*D(i,x,j,a)*D(x,j,z,b)/8
              for i,x,j,z in product(range(8),repeat=4)) for b in range(2)] for a in range(2)]
    assert adj==sc(-1,A)
    result=[]
    for m in [1,2,4,7]:
        for n in [1,4,12]:
            Z=tr([tr(power(v,r))[0] for r in (n,n+1)])
            H=inner(Z,Z)
            W=power(Z,m)
            L=add(H,inner(W,W),-1)
            R=[inner(k,diff(power(Z,j))) for j in range(m+1)]
            a,lo,hi=weakest(L,H)
            data=dict(H=H,L=L,ID=ID,A=A,B=B,C=C,R=R,a=a)
            out,record=price(data)
            # A legal time tube with one positive-time center, only t=0 responds.
            t_count=m+1
            tube=[[ID[i%2][j%2] if i//2==j//2 else -A[i%2][j%2] if abs(i//2-j//2)==1 else Q(0)
                   for j in range(2*t_count)] for i in range(2*t_count)]
            rhs=[R[0][i%2] if i//2==m-1 else [Q(0)]*2 for i in range(2*t_count)]
            tube_proj=project(tube,rhs)
            require(out['joint'],tube_proj)
            require(tube_proj,project(ID,R[0]))
            U=matrix([[1,0,1],[0,1,-1]])
            redundant={z:(mul(tr(U),mul(b,U)) if z in ('ID','A','B','C') else
                          [mul(tr(U),r) for r in b] if z=='R' else b) for z,b in data.items()}
            assert price(redundant)==(out,record)
            for mask in ('true','D','g','joint','reflected'):
                assert Q(record['normalized'][mask])>=0
            result.append(dict(n=n,m=m,weak_bracket=[str(lo),str(hi)],a=list(map(str,a)),
                               normalized=record['normalized'],tube=str(sq(tube_proj,a)/sq(H,a))))
    try:
        project(matrix([[1,1],[1,1]]),matrix([[1],[0]]))
    except ValueError:
        pass
    else:
        raise AssertionError('null direction regression')
    return dict(path_count=4096,centering=128,table_count=len(result),reports=result,
                inconsistent_null_rejected=True)


if __name__=='__main__':
    if sys.argv[1:]==['row']:
        data=json.load(sys.stdin,parse_float=Q)
        r=price(data)[1]
    elif len(sys.argv)==1:
        r=model()
    else:
        raise SystemExit('usage: gram.py [row]')
    print(json.dumps(r,sort_keys=True,indent=2))
