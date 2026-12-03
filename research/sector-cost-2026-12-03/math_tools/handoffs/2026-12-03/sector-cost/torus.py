"""Exact Gaussian square torus. Condition the actual pair of walls, no synthetic denominator."""
from fractions import Fraction as Q
import json
from rational import tr, psd, solve, sc, add, sq, require, project
from scale import clean, direction, bracket, maxquad, pencil, upper


def identity(n):
    return [[Q(i==j) for i in range(n)] for j in range(n)]


def square(n,kappa):
    # Period 2n. Solve the precision inverse at the origin in dihedral coordinates.
    keys=[(i,j) for i in range(n+1) for j in range(i,n+1)]
    at={z:k for k,z in enumerate(keys)}
    def site(t,x):
        return at[tuple(sorted(min(i%(2*n),(-i)%(2*n)) for i in (t,x)))]
    op=sc(Q(kappa),identity(len(keys)))
    neigh=[(1,0),(-1,0),(0,1),(0,-1)]
    for i,(t,x) in enumerate(keys):
        for a,b in neigh:
            op[i][site(t+a,x+b)]-=1
    u=solve(op,[[Q(i==0)] for i in range(len(keys))])
    def C(t,x):
        return u[site(t,x)][0]
    for t in range(2*n):
        for x in range(2*n):
            assert kappa*C(t,x)-sum(C(t+a,x+b) for a,b in neigh)==int(t==x==0)
    return C


def columns(a,ind):
    return [[r[i] for i in ind] for r in a]


def mm(A,B):
    return [[sum(x*y for x,y in zip(r,c,strict=True) if x and y)
             for c in tr(B)] for r in A]


def quad(V,K):
    return mm(tr(V),mm(K,V))


def display(x):
    return str((x*10**12).__floor__())


def control(n,kappa,kmax):
    C=square(n,kappa)
    O=[(t,x) for t in [0,n] for x in range(1,n)]
    A=[(t,-x) for t in [0,n] for x in range(n+1)]
    R=[[2*(C(t-u,x-y)-C(t-u,x+y)) for u,y in O] for t,x in O]
    RK=[[C(t-u,x-y)-C(t-u,x+y) for u,y in O] for t,x in A]
    V=[[C(t-u,x-y) for u,y in A] for t,x in A]
    S0=project(V,RK)
    require(sc(Q(1,2),R),S0)
    E=identity(len(O))
    S=solve(R,S0)
    K=add(R,S0,-1)
    # columns P_j are the actual pair of conditional means at times 0..kmax
    Z=[[2*(C(t-i,x-1)-C(t-i,x+1)) for i in range(kmax+1)] for t,x in O]
    P=solve(R,Z)
    def v(i):
        return 2*(C(i,0)-C(i,2))
    assert quad(P,R)==[[v(i+j) for i in range(kmax+1)] for j in range(kmax+1)]
    W=solve(add(E,S,-1),E)
    assert mm(K,W)==R
    result={}
    for k in range(2,kmax+1):
        times=list(range(1,k+1))
        H=columns(P,range(k-1))
        M=columns(P,times)
        L=sc(Q(1,2),columns(E,[O.index((0,j+1)) for j in times]))
        X=mm(W,H)
        Y=mm(W,L)
        def bil(U,V):
            return mm(tr(U),mm(K,V))
        a=quad(M,R)
        raw=dict(A=a,C=bil(X,X),U=bil(X,M),R=bil(X,Y),
                 E=bil(M,Y),J=bil(Y,Y))
        m=clean(raw)
        A0,N,Jcross,Jcost,Hc=m
        cross=raw['U']
        assert cross==mm(tr(H),mm(R,M))
        assert raw['E']==mm(tr(M),mm(R,L))
        p=[r[0] for r in solve([r[:-1] for r in cross],[[-r[-1]] for r in cross])]+[Q(1)]
        assert sq(N,p)==0
        o,h,c=direction(p,A0,N,Hc,Jcost)
        d0=sq(raw['J'],p)/sq(a,p)
        j0=sq(quad(L,R),p)/sq(a,p)
        assert c<=d0 and j0<=d0<=2*j0
        b=mm(tr(Jcross),tr([p]))
        free=project(Jcost,b)[0][0]/sq(a,p)
        ind=max((r[0]**2/Jcost[j][j]/sq(a,p) for j,r in enumerate(b) if Jcost[j][j]),default=0)
        z=maxquad(o,h,c)
        assert 0<=z<=free<=1 and ind<=free
        lo,hi,scale,weights,steps=bracket(m,24)
        assert hi-lo<=Q(1,2**24) and lo<=z
        # Price at the same blind direction, and on the full sphere.
        lcost,ucost,_=pencil(a,sc(-1,Jcost),16)
        assert c<=-lcost
        result[k]=dict(locked=[display(lo),str(-(-hi*10**12).__floor__())],
                       old_kernel=display(z),one=display(ind),all_new=display(free),
                       raw_cost=display(j0),corrected_cost=display(d0),net_cost=display(c),
                       max_net_cost_upper=str(-(lcost*10**12).__floor__()),
                       scale=str(scale),steps=steps,upper_directions=len(weights))
    return result


def test():
    return dict(units='10^-12 rounded down except upper endpoints. Scale is rational.',
                controls={str(k):control(8,Q(k),4) for k in (Q(17,4),5)},
                walls=[0,8],old='full negative half plus exactly corrected prefix',wilson=False)


if __name__=='__main__':
    print(json.dumps(test(),sort_keys=True,indent=2))
