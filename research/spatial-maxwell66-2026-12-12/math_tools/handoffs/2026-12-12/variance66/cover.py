"""Exact inequalities for the positive envelope certificates."""
from functools import lru_cache
from math import comb
from mag import profiles,UNIT,F,end
from budgets import N,RATES,DEN,index

CUTS=((10,1),(24,5),(36,9),(48,13),(60,17))
POWER=10**22
SCALE=UNIT**2


@lru_cache(None)
def powers(b):
    _,gamma,e=end(b)
    X=[e**r*POWER for r in range(4*N+1)]
    inp=[(x.numerator+x.denominator-1)//x.denominator for x in X]
    gain=[[int((q/gamma)**d*POWER) for q in RATES] for d in range(4*N+1)]
    return inp,gain


@lru_cache(None)
def graph_rows(n):
    singles={4:[4],6:[6],8:[6,8]}.get(n,[n]+list(range(1,n-1)))
    rows=[]
    for s in singles:
        r=n-s
        low=max(n-64,(r+1)//2+(r>0))
        # One or two discarded singletons can have no independent partner.
        loss=(2 if s==6 else 1 if 7<=s<=13 else 0) if n>=10 else 0
        bad=int(n>=10 and s<=5)
        rows.append((r,s,s-loss,bad,low,n-(r+1)//2))
    return tuple(rows)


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


def pair_cases(b,n,m):
    for r,s,u,p,d,h in graph_rows(n):
        for z,t,v,q,w,g in graph_rows(m):
            cut=max([0]+[f for k,f in CUTS if max(s,t)>=k])
            floor=max(0,cut-(s-u)-(t-v))
            yield r+z,r*z,d+w,min(h,g),jumps(b,u,v,p+q,floor)


@lru_cache(None)
def face_cases(b,n):
    B,R,spare,X=profiles(b)
    rows=[]
    for r,s,u,p,d,h in graph_rows(n):
        for j in range(min(h,4)+1):
            prev=-1
            for z in range(min(28,h-j)+1):
                top=[]
                for k in range(5-j):
                    den=comb(4-j,k)
                    lost=(den-comb(max(2-j,0),k))*z//den
                    at=(max(u-j-lost,0)+3)//4
                    top.append(X[k]*(R if p else B)[at])
                cost=min(top)
                assert cost>=prev
                if cost>prev:
                    rows.append((r,j,z,d,cost))
                    prev=cost
    return rows


def coefficients(b,witness,columns):
    assert len(witness)==columns*len(RATES)+1 and all(type(w) is int and w>=0 for w in witness)
    extra,mult=powers(b)
    out=[]
    for values in mult:
        row=[sum(values[j]*witness[k*len(RATES)+j] for j in range(len(RATES))) for k in range(columns)]
        row.append(witness[-1]*values[-1])
        out.append(row)
    return extra,out


def confirm_pair(b,n,m,w):
    extra,A=coefficients(b,w,6)
    tested=0
    for r,z,d,limit,lst in pair_cases(b,n,m):
        a,c,l,u,v,s,t=A[d]
        a+=r*u+z*s
        c+=r*v
        mul=extra[r]
        for i,j,k,cost in lst:
            if i>limit:break
            assert a+i*c+j*l+k*t>=cost*mul,(n,m,r,z,i,d)
            tested+=1
    return tested


def confirm_face(b,n,w):
    extra,A=coefficients(b,w,9)
    rows=face_cases(b,n)
    for r,j,z,d,cost in rows:
        v=(1,j,z,j*(j-1)//2,j*z,z*(z-1)//2,r,j*r,z*r,j*(j-1)*(j-2)//6)
        assert sum(a*b1 for a,b1 in zip(v,A[d]))>=cost*extra[r],(n,r,j,z,d)
    return len(rows)


def total(b,rows,cert):
    both,mixed=rows
    C=D=p=q=0
    assert len(cert)==len(both)+len(mixed)
    for n,m in index():
        w=cert[n,m]
        p+=confirm_pair(b,n,m,w)
        C+=(1 if n==m else 2)*sum(x*y for x,y in zip(w,both[n,m]))
    for n,v in mixed.items():
        w=cert[n,0]
        q+=confirm_face(b,n,w)
        D+=sum(x*y for x,y in zip(w,v))
    return F(C,DEN**2*SCALE),2*768*end(b)[0]**4*F(D,DEN*SCALE),p,q

