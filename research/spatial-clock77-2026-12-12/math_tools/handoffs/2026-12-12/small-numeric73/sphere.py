"""Exact angular averages as polynomials in the three elementary invariants."""
from itertools import combinations, combinations_with_replacement
from math import prod
from functools import lru_cache


ONE = {(0,)*6: 1}
DEN = 9*4*945
PAIRS = list(combinations(range(3),2))
TAGS = list(combinations_with_replacement(range(8),2))


def var(i):
    return {tuple(int(j == i) for j in range(6)): 1}


def add(*args):
    out = {}
    for a, P in args:
        for k,c in P.items():
            out[k] = out.get(k,0)+a*c
    return {k:c for k,c in out.items() if c}


def mul(P,Q):
    out = {}
    for k,a in P.items():
        for j,b in Q.items():
            v = tuple(r+s for r,s in zip(k,j))
            out[v] = out.get(v,0)+a*b
    return {k:c for k,c in out.items() if c}


def dot(A,B):
    return add(*((1,mul(a,b)) for a,b in zip(A,B)))


def vector_sum(V):
    return add(*((1,p) for p in V))


def groups():
    # Each object stores 3*B. The off-diagonal entries suppress a factor u_i u_j.
    x = [var(i) for i in range(3)]
    t = [var(i) for i in range(3,6)]
    c = [mul(x[(i+1)%3],x[(i+2)%3]) for i in range(3)]
    mats = []
    for factor in (ONE,dot(x,t),dot(c,t)):
        for vec in (x,c):
            tr = vector_sum(vec)
            diag = [mul(factor,add((3,a),(-1,tr))) for a in vec]
            mats.append((diag,[{}]*3))
    for vec in (x,c):
        m = dot(vec,t)
        diag = [add((6,mul(a,b)),(-2,m)) for a,b in zip(vec,t)]
        off = [add((3,vec[i]),(3,vec[j])) for i,j in PAIRS]
        mats.append((diag,off))
    objects = []
    for diag,off in mats:
        assert not vector_sum(diag)
        h = list(diag)
        for (i,j),b in zip(PAIRS,off):
            h[i] = add((1,h[i]),(1,mul(b,t[j])))
            h[j] = add((1,h[j]),(1,mul(b,t[i])))
        g = dot(t,h)
        objects.append((diag,off,h,g))
    return objects


def odd_prod(k):
    return prod(range(1,2*k,2))


def integrate(P):
    # 945 times the S^2 average in t_i = u_i^2.
    out = {}
    for k,v in P.items():
        t = k[3:]
        n = sum(t)
        assert n <= 4
        a = (945//odd_prod(n+1))*prod(odd_prod(u) for u in t)
        out[k[:3]] = out.get(k[:3],0)+a*v
    return {k:v for k,v in out.items() if v}


def basic():
    x = [var(i) for i in range(3)]
    return vector_sum(x),vector_sum([mul(x[i],x[j]) for i,j in PAIRS]),mul(x[0],mul(x[1],x[2]))


def elementary(P):
    out = {}
    while P:
        i,j,k = max(P)
        assert i>=j>=k
        powers = i-j,j-k,k
        a = P[i,j,k]
        out[powers] = a
        T = ONE
        for n,f in zip(powers,basic()):
            for _ in range(n):
                T = mul(T,f)
        terms = {t[:3]:c for t,c in T.items()}
        assert max(terms) == (i,j,k) and terms[i,j,k] == 1
        P = add((1,P),(-a,terms))
    return out


@lru_cache(None)
def kernels():
    t = [var(i) for i in range(3,6)]
    mats = groups()
    weights = [mul(t[i],t[j]) for i,j in PAIRS]
    result = {}
    for p,q in TAGS:
        a,b,h,g = mats[p]
        A,B,H,G = mats[q]
        trace = add((1,dot(a,A)),(2,dot(weights,[mul(u,v) for u,v in zip(b,B)])))
        h2 = dot(t,[mul(u,v) for u,v in zip(h,H)])
        g2 = mul(g,G)
        diag = add((2,trace),(-4,h2),(7,g2))
        off = add((2,trace),(4,h2),(-7,g2))
        result[p,q] = elementary(integrate(diag)), elementary(integrate(off))
    return result


if __name__ == "__main__":
    for key,(E,T) in kernels().items():
        print(key,E,T)
