"""Four-color max-min over the two singleton lists, with same-color reserves."""
from interpolate import F,theta
from mag import UNIT,scale
from project import bound as profiles
from cover import graph_rows
from matching import grid_checks
from functools import lru_cache
from math import comb


SIZE=32


@lru_cache(None)
def tables(b):
    B,R,spare,X=profiles(b)
    J=[]
    for U,V in [(B,B),(B,R),(R,R)]:
        row=[max(U[i]*V[k-i] for i in range(k+1)) for k in range(41)]
        assert row==sorted(row,reverse=True)
        J.append(row)
    return J


@lru_cache(None)
def jumps(b,u,v,bad,floor):
    J=tables(b)[bad]
    O=profiles(b)[0][1]
    prev=-1
    out=[]
    for i in range(max(u,v)+1):
        x,y=max(u-i,0),max(v-i,0)
        cost=J[(max(x+y,floor)+3)//4]
        if not bad and (min(x,y)>=3 or min(x,y)>=2 and max(x,y)>=5):
            cost=min(cost,O**2)
        assert cost>=prev
        if cost>prev:
            out.append((i,i*(i-1)//2,i*(i-1)*(i-2)//6,cost))
            prev=cost
    return out


def clique():
    A=grid_checks()
    # A five-clique would contain a triangle and two more adjacent common neighbors.
    for i,v in A.items():
        for j in v:
            if j<=i:continue
            for k in v&A[j]:
                if k<=j:continue
                rest=v&A[j]&A[k]
                assert all(not (rest&A[h]) for h in rest)


@lru_cache(None)
def scheme(b):
    good,bad,spare,x=profiles(b)
    some=(good[0],)+bad[1:]
    return good[:SIZE+1],some[:SIZE+1],bad[:SIZE+1]


@lru_cache(None)
def minimax(b,j,k):
    U,V=(scheme(b)[i] for i in (j,k))
    top=tuple(tuple(u*v for v in V) for u in U)
    def double(pts):
        return tuple(tuple(max(min(pts[i][h],pts[a-i][r-h])
                               for i in range(a+1) for h in range(r+1))
                           for r in range(SIZE+1)) for a in range(SIZE+1))
    out=double(double(top))
    assert all(row==tuple(sorted(row,reverse=True)) for row in out)
    assert all(all(out[i][j]>=out[i+1][j] for i in range(SIZE)) for j in range(SIZE+1))
    return out


def at(b,j,k,x,y):
    return minimax(b,j,k)[x][y] if j<=k else minimax(b,k,j)[y][x]


@lru_cache(None)
def reserved(b,kind):
    G,A,L=scheme(b)
    U=scheme(b)[kind]
    d=theta(2,4*b)
    assert 0<d<1
    phi=[(1+3*d**i)/4 for i in range(SIZE+1)]
    values=[]
    for s in range(SIZE+1):
        row=[]
        for x in range(s+1):
            r=s-x
            val=U[x]
            if r and x==1:val=min(val,G[1])
            if r:
                second=scale((F(L[x],UNIT) if x else F(1))*phi[r])
                val=min(val,second)
            if x:val=min(val,row[-1])
            row.append(val)
        values.append(row)
    def double(tab):
        # f(s,x) when two disjoint groups have s singletons in all and x unmatched.
        return [[max(tab[i+h][i]*tab[s-i-h][x-i] for i in range(x+1) for h in range(s-x+1))
                 for x in range(s+1)] for s in range(SIZE+1)]
    table=double(double(values))
    assert all(row==sorted(row,reverse=True) for row in table)
    return table


def ceil4(n):
    from math import isqrt
    u=isqrt(isqrt(n))
    return u+(u**4<n)


@lru_cache(None)
def records(n):
    assert n<=SIZE
    out=[]
    for r,s,u,p,d,h in graph_rows(n):
        odd=max(4-s,r%2)
        if 3*odd>r:continue
        h=min(h,n-(r+odd)//2)
        d=max(d,n-h+(r>0))
        kind=0 if n<10 or s>=14 else 1 if s>=5 else 2
        if n>=10 and not r%2 and 6<=s<=12:
            # If all repeated labels are even, the singletons are a closed binary cycle.
            # An isolated singleton then forces ten of them and two repeated vertices.
            if s!=10 or d<2:out.append((r,s,s,0,d,h,0))
            if s==10:out.append((r,s,u,p,max(2,d),h,kind))
            elif r>=6:out.append((r,s,u,p,d+1,h-1,kind))
        else:
            out.append((r,s,u,p,d,h,kind))
    return out


@lru_cache(None)
def segments(b,s,u,p,k,t,v,q,l,floor):
    # s,t count all singletons, u,v exclude possible isolates.
    old=jumps(b,u,v,p+q,max(0,floor-(s-u)-(t-v)))
    new=[]
    A=reserved(b,k)[s]
    B=reserved(b,l)[t]
    prev=-1
    i0=0
    for i in range(max(s,t)+1):
        while i0+1<len(old) and old[i0+1][0]<=i:i0+=1
        x,y=max(0,s-i),max(0,t-i)
        best=min(old[i0][3],at(b,2*p,2*q,max(0,u-i),max(0,v-i)),
                 at(b,k,l,x,y),ceil4(A[x]*B[y]))
        assert best>=prev
        if best>prev:
            new.append((i,comb(i,2),comb(i,3),best))
            prev=best
    return new
