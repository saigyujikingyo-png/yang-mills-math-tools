"""Compare the primitive transfer of section 3 with direct rotated traces."""
from itertools import product
from math import gcd
import numpy as np


def primitive(X, B, gap, k, tau):
    g = gcd(X,B)
    x, y = X//g, B//g
    t = next(i for i in range(y) if (x*i-1) % y == 0)
    u = (x*t-1)//y
    rows = list(product(range(2), repeat=g))

    def rotate(row, delta):
        return tuple(row[(c-delta) % g] for c in range(g))

    def transfer(parity):
        states = [s for s in product(rows, repeat=x+y) if sum(map(sum,s))%2==parity]
        ids = {s:j for j,s in enumerate(states)}
        W = np.zeros((len(states),len(states)), dtype=object)
        perm = []
        for i,s in enumerate(states):
            perm.append(ids[tuple(rotate(v, -u) for v in s)])
            for top in rows:
                left = tuple(v^h^j for v,h,j in zip(s[0],s[x],top))
                vv = s[1:x] + (rotate(top,-u),)
                hh = s[x+1:] + (rotate(left,-t),)
                a = y*sum(map(sum,vv))+k*x*sum(map(sum,hh))
                W[ids[vv+hh],i] += tau**a
        # Left multiply by J^u by permuting output rows.
        L = np.linalg.matrix_power(W,x)[perm,:]
        return np.trace(np.linalg.matrix_power(L,gap))

    # tau is an integer here.  All finite trace identities are polynomial.
    z = tau**(x*y)
    vertices = list(product(range(2),repeat=gap))
    mat = np.zeros((len(vertices),len(vertices)), dtype=object)
    for i,a in enumerate(vertices):
        for j,b in enumerate(vertices):
            for start in [0,1]:
                h = start
                n = 0
                for u0,v0 in zip(a,b):
                    h ^= u0^v0
                    n += h
                if h==start:
                    mat[i,j] += z**(k*sum(a)+n)
    mat = np.linalg.matrix_power(mat,X)
    delta = B % gap
    expected = sum(mat[j,vertices.index(a[delta:]+a[:delta])] for j,a in enumerate(vertices))
    assert transfer(0)+transfer(1) == expected
    print(f"X={X} B={B} height={gap} k={k} g={g} x={x} y={y} verified")


if __name__ == "__main__":
    for case in [(4,2,6,3),(4,3,5,1),(6,3,4,2),(5,2,3,1)]:
        primitive(*case, tau=2)
