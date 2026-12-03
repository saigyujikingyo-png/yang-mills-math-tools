"""Exact finite audits. No claim of a simulation of the 4D theory."""
from fractions import Fraction as Q
from itertools import product
import json
from pathlib import Path
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]


def hierarchy():
    for i in range(1, 49):
        L = (4*(i+1)*(i+2)).bit_length()
        rho = 1-Q(1, 2**L)
        B = b = Q(2)
        for j in range(i):
            B = min(2+B, (2*i+1+B)/2)
            b = min(2+rho*b, (2*i+1+b)/2)
        assert B == (Q(5, 2) if i == 1 else 2*i+Q(1, 4))
        assert 0 <= B-rho*b <= (1-rho)*(i+1)*(i+2) < Q(1, 4)
        assert 3+rho*b > 2*i+3
        assert ((i+2)*(i-1)) % 2 == 0
    good = []
    for h in range(2, 7):
        count = 0
        for p, q, a, b, c, d in product(range(h), repeat=6):
            if p == q or a == b or c == d:
                continue
            ends = set()
            for sign in (-1, 1):
                v = [8*h*y+4*sign*x for y, x in zip((p,p,q,q),(a,b,c,d))]
                assert min(t-s for s,t in zip(sorted(v), sorted(v)[1:])) >= 4
                ends.update((v.index(min(v)), v.index(max(v))))
            assert len(ends) == 4
            count += 1
        assert count == (h*(h-1))**3
        good.append(count)
    return good


def triangle():
    cases = 0
    for N in range(8, 129, 4):
        for t in range(4,N,4):
            S = [t//2]
            while S[-1] < N:
                S.append(2*S[-1])
            for u in range(t,2*N-t+1):
                assert min(u-t,2*N-t-u) <= 3*sum(max(0,s-abs(u-2*s)) for s in S)
            cases += 1
    for eig in ((1,), (1,1,1), (1,Q(9,10),Q(1,4)), (1,Q(3,4),Q(3,4),Q(1,100))):
        z = [sum(Q(x)**k for x in eig) for k in range(66)]
        e = [a*c/b**2 for a,b,c in zip(z,z[1:],z[2:])]
        for a,b,c in zip(e,e[1:],e[2:]):
            assert a >= 1 and (1-1/b)**2 <= (a-1)*(c-1)
        for N in (8,12,16,24,32):
            for t in range(4,N,4):
                X = Q(1)
                for u in range(t+1,2*N-t):
                    X *= e[u-1]**min(u-t,2*N-t-u)
                assert X == z[t]*z[2*N-t]/z[N]**2
                assert 1 <= X <= z[t]**2/z[2*t]
    assert Q(352,1023) < Q(1,2)
    return cases


def mul(*ms):
    a = ms[0]
    for b in ms[1:]:
        a = [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]
    return a


def trace(a):
    return sum(row[i] for i,row in enumerate(a))


def diag(xs):
    return [[Q(x) if i == j else Q(0) for j in range(len(xs))] for i,x in enumerate(xs)]


def two_circles():
    tests = 0
    minimum = Q(1)
    for dim in (2,3,4):
        for g in (1,4,11):
            # Strictly positive symmetric kernel, including inhomogeneous variants.
            T = [[Q(1+(i+g)*(j+g)+(i==j)*g*g*5) for j in range(dim)] for i in range(dim)]
            power = [diag([1]*dim)]
            for _ in range(32):
                power.append(mul(power[-1], T))
            z = list(map(trace, power))
            for l,r in ((2,3),(2,6),(3,13),(4,4),(4,12),(5,11)):
                terms = [(u,v) for row,other in zip(power[l],power[r]) for u,v in zip(row,other)]
                J = D = Q(0)
                for (u,v),(p,q) in product(terms,repeat=2):
                    W = ((v*p-u*q)/(v*p+u*q))**2
                    J += (1-W)*u*u*q*q
                    D += W*u*v*p*q
                J /= z[2*l]*z[2*r]
                D /= z[l+r]**2
                X = z[2*l]*z[2*r]/z[l+r]**2
                assert X*J == 1+D and 1 <= X*J < 2 and 0 < J <= 1
                minimum = min(minimum, J)
                tests += 1
            # U,V,V,U matrix ordering of the simultaneous-product extrapolation.
            U = diag([(-1)**j*(j+1) for j in range(dim)])
            V = diag([j-1 for j in range(dim)])
            for s in range(1,8):
                a,b = power[s],power[8-s]
                ru,rv = mul(U,b,U,a),mul(V,b,V,a)
                val = trace(mul(U,a,V,b,V,a,U,b))
                assert val == trace(mul(ru,rv))
                assert 0 <= val and val**2 <= trace(mul(ru,ru))*trace(mul(rv,rv))
    return [tests,float(minimum)]


def local_labels():
    # Two unintegrated seams, arbitrary positive kernels, no commutation assumed.
    cases = 0
    for scale in (1,3,8):
        t = [[2,1],[1,scale+1]]
        t2 = mul(t,t)
        for n in range(4,9):
            p = (n-2)//2
            q = n-2-p
            Z = lambda j: trace(mul(*([t]*j)))
            a = d = Q(0)
            terms = []
            for x,y,z,w in product(range(2), repeat=4):
                h = mul(*([t]*p))[y][z]*mul(*([t]*q))[w][x]
                terms.append((h*t[x][y]*t[z][w],Q(t2[x][y],t[x][y]),Q(t2[z][w],t[z][w])))
            for (h,u,v),(k,b,c) in product(terms,repeat=2):
                W = (u-b)*(v-c)/((u+b)*(v+c))
                a += h*k*u*v*W
                d += h*k*u*c*W
            a /= Z(n)*Z(n+2)
            d /= Z(n+1)**2
            X = Q(Z(n)*Z(n+2),Z(n+1)**2)
            rho = (X-1)/(X+1)
            assert d <= rho <= a < 1 and X == (1+d)/(1-a)
            cases += 1
    return cases


def data():
    return dict(good_layouts=hierarchy(), triangle_cases=triangle(), circle_tests=two_circles(),
                seam_tests=local_labels(), stages=48, leaves=[4**((i-1)*(i+2)//2) for i in range(1,6)])


if __name__ == "__main__":
    print(json.dumps(data(),indent=2))
