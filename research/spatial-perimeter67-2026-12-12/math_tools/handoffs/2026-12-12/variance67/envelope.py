"""Statewise nonnegative witness on compatible one-layer label pairs."""
from colors import SIZE,records,segments,profiles
from interpolate import F,end
from four import evaluate
from repeats import repeated
from budgets import DEN,RATES,MASKS,ceiling,costs
from visits import exact,penalty
from cover import SCALE,POWER,powers
from functools import lru_cache
from math import comb


CUTS=((10,1),)
TILTS=(F(1,4),F(1,16))
MIXED=((2,1),(3,0),(2,2),(3,1),(4,0))


def choose(n,k):
    return 0 if n<k else comb(n,k)


def paircount(r,k):
    x=1
    for j in range(k):x*=max(0,r-3*j)
    return x


@lru_cache(None)
def close_cost(i,d,t):
    if i<4:return 0
    k=comb(i,4)
    cap=F(12*(i+3*d),i*(i-1))
    a=min(6,int(cap))
    v=t**a
    if a<6:v*=1-(cap-a)*(1-t)
    return int(POWER*k*F(3,2)**d*v)


@lru_cache(None)
def close_lower(i,d,t):
    if i<4:return 0
    j=2*SIZE
    assert d<=j
    return min(close_cost(i,z,t) for z in range(d,j+1))


def columns(z,mult):
    return tuple(a*c for a in z for c in mult)


def pair_cases(b,n,m):
    top0,T=powers(b)
    for r,s,u,p,d,h,k in records(n):
        for z,t,v,q,w,g,l in records(m):
            floor=max([0]+[f for j,f in CUTS if max(s,t)>=j])
            top=min(h,g)
            if r+z==0 and n+m-2*top<4:
                assert n>=10 and floor>0
                top=(n+m-4)//2
            a=d+w
            left=top0[r+z]
            repeat=[]
            for order in (2,3):
                f=paircount(r,order)*T[d][-1]
                f1=paircount(z,order)*T[w][-1]
                repeat.append((f+f1,f*z+f1*r,paircount(r,order)*paircount(z,order)*T[a][-1]))
            for i,j,h3,c in segments(b,s,u,p,k,t,v,q,l,floor):
                if i>top:break
                extra=max(0,i-s)+max(0,i-t)
                one=i+extra
                two=j+max(0,i-1)*extra
                three=h3+choose(i-1,2)*extra
                four=choose(i,4)+choose(i-1,3)*extra
                col=columns((1,one,two,r+z,one*(r+z),r*z),T[a])
                col+=(three*T[a][-1],four*T[a][-1])
                col+=tuple(close_lower(i,a,x) for x in TILTS)
                for y,yz,yy in repeat:
                    col+=(y,one*y,yz,yy)
                yield c*left,col


def face_cases(b,n):
    top0,T=powers(b)
    B,R,spare,X=profiles(b)
    for r,s,u,p,d,h,kind in records(n):
        for j in range(min(h,4)+1):
            prev=-1
            for z in range(min(28,h-j)+1):
                top=[]
                for k in range(5-j):
                    den=comb(4-j,k)
                    lost=(den-comb(max(2-j,0),k))*z//den
                    at=(max(u-j-lost,0)+3)//4
                    alt=(max(s-j-lost,0)+3)//4
                    y=(R if p else B)[at]
                    if alt==0 and s>=5:y=min(y,B[0])
                    top.append(X[k]*min(y,R[alt]))
                cost=min(top)
                assert cost>=prev
                if cost>prev:
                    col=columns((1,j,z,choose(j,2),j*z,choose(z,2),r,j*r,z*r),T[d])
                    col+=tuple(choose(j,k)*choose(z,l)*T[d][-1] for k,l in MIXED)
                    for k in (2,3):
                        y=paircount(r,k)*T[d][-1]
                        col+=(y,j*y,z*y)
                    yield cost*top0[r],col
                    prev=cost


def cases(b,n,m):
    return pair_cases(b,n,m) if m else face_cases(b,n)


def active(b,cut):
    assert 10<cut<=SIZE+2 and cut%2==0 and RATES[0]==F(2,3)
    both,mixed=costs(b)
    W,A=evaluate(SIZE)
    rep=repeated(SIZE)
    t=end(b)[0]
    out={}
    for (n,m),obj in both.items():
        if n>=cut:continue
        row=obj[:]
        for angle in (1,)+TILTS:
            v=sum((angle**k)*X[n//2][m//2] for k,X in enumerate(W))
            row.append(ceiling(v*t**(n+m))*DEN)
        out[n,m]=row+[0]*8
    for n,obj in mixed.items():
        if n>=cut:continue
        row=obj[:-1]
        for mark in MIXED:
            row.append(ceiling(A[mark][n//2]*t**n))
        out[n,0]=row
    for h in MASKS:
        mult=comb(3,h.bit_count())
        D=exact(h)
        table={}
        for n in range(4+2*(h==0),cut,2):
            i=n//2
            M=ceiling(penalty(D[0][i],n,RATES[0])*t**n)
            J=ceiling(max(penalty(D[q][i],n,RATES[0]) for q in (1,2,3))*t**n/64)
            U=tuple(ceiling(seq[i]*t**n) for seq in rep[h])
            table[n]=M,J,U
        for (n,m),row in out.items():
            if m and m in table:
                Ma,Ha,Ua=table[n]
                Mb,Hb,Ub=table[m]
                for k in (1,2):
                    add=(Ua[k]*Mb+Ub[k]*Ma,n*Ua[k]*Hb+m*Ub[k]*Ha,
                         Ua[k]*Ub[0]+Ub[k]*Ua[0],Ua[k]*Ub[k])
                    for j,y in enumerate(add):
                        row[-8+4*(k-1)+j]+=mult*y
            elif not m and not h:
                for k in (1,2):
                    u=table[n][-1][k]
                    hit=(u*n+191)//192
                    row.extend([u,4*hit,28*hit])
    return out


def verify(b,n,m,w):
    assert len(w)==(36 if m else 47)
    assert all(type(x) is int and x>=0 for x in w)
    nz=[(j,x) for j,x in enumerate(w) if x]
    k=0
    for lhs,col in cases(b,n,m):
        assert len(col)==len(w)
        assert lhs<=sum(col[j]*a for j,a in nz),(n,m,k)
        k+=1
    assert k>0
    return k


def total(b,rows,cert):
    C=D=p=q=0
    assert cert.keys()==rows.keys()
    for (n,m),r in rows.items():
        w=cert[n,m]
        assert len(w)==len(r)
        k=verify(b,n,m,w)
        cost=sum(x*y for x,y in zip(w,r))
        if m:
            C+=(1 if n==m else 2)*cost
            p+=k
        else:
            D+=cost
            q+=k
    return F(C,DEN**2*SCALE),2*768*end(b)[0]**4*F(D,DEN*SCALE),p,q
