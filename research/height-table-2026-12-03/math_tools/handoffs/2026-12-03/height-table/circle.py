"""Exact Gaussian square torus. Condition the actual pair of walls, no synthetic denominator."""
from fractions import Fraction as Q
import json
from rational import tr, psd, solve, sc, add, sq, require, project
from price import direction, residual, build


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
    for k in range(1,kmax+1):
        times=list(range(1,k+1))
        H=columns(P,range(k-1))
        M=columns(P,times)
        L=sc(Q(1,2),columns(E,[O.index((0,j+1)) for j in times]))
        A0,B0,G0,J0,N,radial,Q2=build(C,times)
        assert quad(M,R)==A0 and quad(L,R)==G0
        assert mm(tr(M),mm(R,L))==J0
        # This is the blind vector of the exactly corrected old prefix, not of Z_0.
        cross=mm(tr(H),mm(R,M)) if k>1 else []
        p=([r[0] for r in solve([r[:-1] for r in cross],[[-r[-1]] for r in cross])]
           if k>1 else [])+[Q(1)]
        target=mm(M,tr([p]))
        if k>1:
            assert all(x==[Q(0)] for x in mm(tr(H),mm(R,target)))
        gram=direction(C,times,p,axial=False,disk=False)
        norm=gram['W']
        i0=sq(N,p)
        j0=gram['raw_pair']
        assert psd(N) and psd(Q2)
        assert 2*j0==sq(radial,p)+sq(Q2,p)
        checked=8*i0*j0>=norm**2
        price={}
        for name,T in [('one',E),('two',add(E,S)),('exact',W)]:
            J=mm(W,H) if k>1 else H
            Y=mm(T,L)
            X=[r+s for r,s in zip(J,Y,strict=True)]
            cost=quad(X,K)
            u=tr(mm(tr(X),mm(K,target)))[0]
            z=residual(cost,u,k-1,norm)
            assert z['old']==0
            price[name]=dict(best=display(z['single']),all=display(z['all_new']),
                             pos=z['position']+1)
        factor=k*sum(x*x for x in p)*C(0,0)
        assert 0<i0<=factor
        result[k]=dict(I_over_coeff=display(i0/factor),
                       bound_L3=display(norm**3/(64*i0**2*gram['raw_cost'])) if checked else None,
                       bound_coeff=display(norm**3/(64*factor**2*gram['raw_cost'])) if checked else None,
                       vacuum_order=psd(add(A0,B0,-1)),radial_psd=psd(radial),disk_row=checked,
                       raw=display(gram['raw_fraction']),cost=price,
                       raw_all=display(gram['raw_all']),W_over_coeff=display(norm/factor))
    return result


def test():
    return dict(unit='floor of 10^12 times each fraction; pos is a word index',
                controls={str(k):control(8,Q(k),5) for k in (Q(17,4),5)},
                unshifted_prior_columns='exactly corrected',production=False)


if __name__=='__main__':
    print(json.dumps(test(),sort_keys=True,indent=2))
