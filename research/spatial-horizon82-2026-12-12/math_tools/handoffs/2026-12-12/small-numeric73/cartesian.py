"""Cartesian Wick check, independent of the angular-polynomial reduction."""
from math import prod
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache

from moments import derivatives, inner
from sphere import add, mul
from signed import operator, SCALE
import isotropic
import quartic


ONE = {(0,)*9:1}
ZETA = F(7,2)


def variable(i):
    return {tuple(int(j==i) for j in range(9)):1}


def derivative(P,i):
    out = {}
    for k,a in P.items():
        if k[i]:
            v=list(k)
            v[i]-=1
            out[tuple(v)] = a*k[i]
    return out


def covder(P,i):
    return add((1,derivative(P,i)),(-F(1,2),mul(variable(i),P)))


def hom(P,col):
    return {k:a*sum(k[3*col:3*col+3]) for k,a in P.items()}


def A(i,j):
    return add(*((1,mul(variable(3*i+r),variable(3*j+r))) for r in range(3)))


@lru_cache(None)
def wick(k):
    return prod(prod(range(1,j,2)) for j in k)


def by_parity(P):
    G = defaultdict(list)
    for k,a in P.items():
        G[tuple(i%2 for i in k)].append((k,a))
    return G


def norm(P,Q):
    A,B = by_parity(P),by_parity(Q)
    return sum(a*b*wick(tuple(i+j for i,j in zip(k,t))) for parity in A.keys()&B.keys()
               for k,a in A[parity] for t,b in B[parity])


def direct(P,q,virial):
    size = norm(P,P)
    D = []
    for i in range(3):
        D.append(add((1,hom(P,i)),(-F(1,2),mul(A(i,i),P))))
    energy = sum(norm(v,v) for v in D)
    if virial:
        generators = add(*((1,mul(A(i,i),add((1,D[i]),(F(5,2),P)))) for i in range(3)))
        gradients = [covder(P,i) for i in range(9)]
        laplace = add(*((1,covder(p,i)) for i,p in enumerate(gradients)))
        h = add((-ZETA/2,laplace),(1/(2*ZETA**2),mul(q,P)))
        X = sum(norm(g,mul(A(i//3,i//3),g)) for i,g in enumerate(gradients))
        Y = sum(norm(P,mul(mul(A(i,i),hom(q,i)),P)) for i in range(3))/(2*ZETA**3)
        # General commutator, without assuming the trial is an eigenstate.
        lhs = 2*norm(h,generators)/ZETA
        rhs = X+2*energy-Y-F(45,2)*size
        assert lhs == rhs and rhs != 0
    return size, F(energy,size)


def main():
    x0,x1,x2 = [A(i,i) for i in range(3)]
    s = add((1,x0),(1,x1),(1,x2))
    def cofi(i,j):
        return add((1,mul(A(i,i),A(j,j))),(-1,mul(A(i,j),A(i,j))))
    c0,c1,c2 = cofi(1,2),cofi(0,2),cofi(0,1)
    q = add((1,c0),(1,c1),(1,c2))
    id_scalar = {(0,0,0,0):1,(1,0,0,0):1,(0,1,0,0):-1}
    scalar = add((1,ONE),(1,s),(-1,q))
    size,value = direct(scalar,q,True)
    assert size == inner(id_scalar,id_scalar)
    assert value == F(inner(id_scalar,isotropic.operator(id_scalar)),SCALE*size)
    fourth = add(*((1,mul(k,k)) for k in (x0,x1,x2)))
    E = add((1,x0),(-1,x1))
    T = add((2,A(0,1)))
    CE = add((1,c0),(-1,c1))
    CT = add((2,mul(A(0,2),A(1,2))),(-2,mul(A(0,1),x2)))
    for j,(a,b,c,d,e) in enumerate([(1,0,0,0,0),(2,-1,3,0,0),(1,2,-1,-1,1)]):
        w = {k:u for k,u in [((0,0,0,1),a),((1,0,0,1),b),((0,0,0,2),c),
                               ((0,1,0,1),d),((1,0,0,2),e)] if u}
        P = add((a,ONE),(b,s),(d,q))
        R = add((c,ONE),(e,s))
        N = inner(w,w)
        dE,dT = derivatives(w,N)
        uE,uT = quartic.moments(w,N)
        for U,V,expect,M in [(E,CE,dE,uE),(T,CT,dT,uT)]:
            f = add((1,mul(P,U)),(1,mul(R,V)))
            size,value = direct(f,q,j<=1)
            assert 15*size == 2*N and value == expect
            assert norm(f,mul(fourth,f))/(ZETA**2*size) == M
        assert F(inner(w,isotropic.operator(w)),SCALE*N) == (2*dE+3*dT)/5
        assert F(inner(w,quartic.operator(w)),49*SCALE*N) == uE-uT
        assert F(inner(w,operator(w)),SCALE*N) == (dT-dE)/2
    print("Cartesian Wick, non-eigenstate virial and equal component norms passed")


if __name__ == "__main__":
    main()
