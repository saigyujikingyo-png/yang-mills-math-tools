"""Reproduce the integer examples from section 8 of the wall audit."""
from itertools import product
from math import prod
A = ((1, 2), (5, 3))
B = ((2, 3), (7, 4))
for k in (2, 3, 4):
    def ring(v, offset=1):
        return prod(A[v[2*j]][v[2*j+1]] *
                    B[v[2*j+1]][v[2*((j+offset)%k)]] for j in range(k))
    total = 0
    for v in product(range(2), repeat=2*k):
        def f(y, x):
            return ring((v[0], y, x, *v[3:]))
        for y, x, b, a in product(range(2), repeat=4):
            assert f(y,x)*f(b,a)*B[y][a]*B[b][x] == f(y,a)*f(b,x)*B[y][x]*B[b][a]
        total += ring(v, 0)
    assert total == sum(A[x][y]*B[y][x] for y,x in product(range(2), repeat=2))**k
    print(k, total)
A = B = ((3,0),(0,1))
k = 2
vlist = list(product(range(2), repeat=4))
assert sum(map(ring,vlist)) == 82
assert sum(ring(v,0) for v in vlist if ring(v)) == 82
assert sum(ring(v,0) for v in vlist) == 100
R,T,L,s = 48,24,16,8
def shift(p, j, period):
    return ((p[0]+j*T)%R,(p[1]+j*s)%period)
assert shift((0,0),2,L)==(0,0) and shift((0,0),2,R)==(0,16)
def project(t,u):
    return (t%T,(u-(t//T)*s)%L)
for p in product(range(R),repeat=2):
    assert project(*p)==project(*shift(p,1,R))
    assert len({shift(p,j,R) for j in range(6)})==6
    assert project(*project(*p))==project(*p)
print("support 82 < 100, cover 3 x 2 = 6")
