"""Exact bridge labels and the finite-window bias. All table tests use rational arithmetic."""
from fractions import Fraction as F
from itertools import product


def zero(n):
    return [[F(0) for _ in range(n)] for _ in range(n)]


def mul(T,U):
    return [[sum(a*b for a,b in zip(x,y,strict=True)) for y in zip(*U)] for x in T]


def transition(weights,stay):
    pi=[p/sum(weights) for p in weights]
    return [[stay*(i==j)+(1-stay)*q for j,q in enumerate(pi)] for i in range(len(pi))]


def min_overlap(weights,P,n):
    """Stationary finite path with two labels. First state positive, second negative."""
    u,v=map(F,weights)
    tot=u+v
    table={(1,0):u,(0,1):v}
    for i in range(n-1):
        out={}
        for (c,s),p in table.items():
            for j,k in enumerate(P[s]):
                h=(c+(j==0),j)
                out[h]=out.get(h,0)+p*k
        table=out
    s=sum(p*min(c,n-c) for (c,j),p in table.items())/n
    var=sum(p*(F(c,n)-u/tot)**2 for (c,j),p in table.items())/tot
    assert (u-s)*(v-s)<=tot**2*var
    assert 0<=s<=min(u,v)
    return s,var*tot**2/(u*v)


def paired(T):
    idx=list(product(range(len(T)),repeat=2))
    W=[[F(T[a][c]*T[b][d]) for c,d in idx] for a,b in idx]
    return W,[idx.index(x[::-1]) for x in idx]


def op(W,perm,f):
    return [[f(a,row[perm[j]]) for j,a in enumerate(row)] for row in W]


def diff(X,Y):
    return [[a-b for a,b in zip(x,y)] for x,y in zip(X,Y)]


def assess(W,perm,s,kappa):
    tally=Z=long=short=total=0
    for i,row in enumerate(W):
        for j,w in enumerate(row):
            v=row[perm[j]]
            assert (s[i][j]==s[i][perm[j]]==s[perm[i]][j] and 0<=s[i][j]<=min(w,v))
            a,b=w-s[i][j],v-s[i][j]
            short+=a*a
            long+=a*b
            Z+=w*w
            total+=w*v
            tally+=kappa[i][j]*w*v
    assert Z-total==short-long
    assert long<=tally
    return total/Z,1-short/Z,long/total


def assignment(T,stay):
    W,p=paired(T)
    memo={}
    def fn(x,y,n):
        if x>y:
            return fn(y,x,n)
        if (x,y,n) not in memo:
            t=transition([x,y],stay)
            memo[x,y,n]=min_overlap([x,y],t,n)
        return memo[x,y,n]
    a,b=[],[]
    for n in [1,2,4,8,16,32,64]:
        s=op(W,p,lambda x,y:fn(x,y,n)[0])
        k=op(W,p,lambda x,y:fn(x,y,n)[1])
        true,floor,l=assess(W,p,s,k)
        assert floor<=true
        if a:
            assert floor>=a[-1]
        a.append(floor)
        b.append(l)
    exact=op(W,p,min)
    assert assess(W,p,exact,zero(len(W)))[1]==true
    return dict(truth=str(true),lower=list(map(float,a)),relative_bias=list(map(float,b)))


def multiscale(T,depth=5):
    W,p=paired(T)
    B=W
    rows=[]
    for j in range(depth):
        if j:
            W,B=mul(W,W),mul(B,B)
        # Rematch only the paths left over by successes in the children.
        prev=diff(W,B)
        eye=op(W,p,lambda x,y:1)
        t0,v0,_=assess(W,p,prev,eye)
        H=op(B,p,lambda x,y:2*x*y/(3*(x+y)) if x+y else 0)
        B=diff(B,H)
        t1,v1,_=assess(W,p,diff(W,B),eye)
        assert t0==t1 and v1>=v0
        rows.append([float(t0),float(v0),float(v1)])
    return rows


def bad_pivot():
    # A stationary deterministic 5-cycle, labels ++---. Using a fixed first site
    # with this 4-window falsely assigns more common mass than the smaller label.
    labels=[1,1,0,0,0]
    n=4
    def m(i):
        return sum(labels[(i+j)%len(labels)] for j in range(n))
    def credit(c):
        return min(F(1),F(n-c,c))
    u=sum(credit(m(i)) for i,x in enumerate(labels) if x)
    v=sum(credit(n-m(i)) for i,x in enumerate(labels) if not x)
    assert u==2 and v==F(7,3)
    true=sum(F(min(m(i),n-m(i)),n) for i in range(len(labels)))
    return dict(period=labels,length=n,wrong=[str(u),str(v)],balanced=str(true))


def verify():
    T=[[5,1],[1,3]]
    return dict(iid=assignment(T,F(0)),slow=assignment(T,F(19,20)),
                stuck=assignment(T,F(1)),layers=multiscale(T),control=bad_pivot())


if __name__=='__main__':
    print(verify())
