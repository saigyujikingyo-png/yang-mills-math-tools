"""Exact finite checks for Contact, Sign and Offset. Run python3 -IB check.py."""
from fractions import Fraction as F
from itertools import permutations, product, combinations
from math import comb, prod
from pathlib import Path
import re


def determinant(A):
    return sum((-1) ** sum(x > y for i, x in enumerate(p) for y in p[i+1:])
               * prod(row[j] for row, j in zip(A, p))
               for p in permutations(range(len(A))))


def transpose(A):
    return tuple(zip(*A))


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def apply(A, x):
    return tuple(dot(row, x) for row in A)


def matrix_prod(A, B):
    return transpose(tuple(apply(A, c) for c in transpose(B)))


def combination(weights, matrices):
    return tuple(tuple(dot(weights, terms) for terms in zip(*rows))
                 for rows in zip(*matrices))


def minor(A, ids):
    return tuple(tuple(A[i][j] for j in ids) for i in ids)


def positive(A):
    return all(determinant(minor(A, ids)) >= 0
               for k in range(1, len(A)+1)
               for ids in combinations(range(len(A)), k))


def check_shapes():
    count = 0
    for Y, x, y, theta, omega in product([F(143,7), F(41), F(79,2)],
                                          [F(9,10), F(1), F(11,10)],
                                          [F(3,4), F(9,10), F(1), F(5,4)],
                                          [F(i,7) for i in range(7)],
                                          [F(i,5) for i in range(5)]):
        E, B = (x,theta*Y,0,omega), (0,Y,0,0)
        G, Z = (0,0,y,0), (0,0,0,1)
        W, L = (0,Y/2,y,0), (0,0,2*y,0)
        assert determinant([E,B,G,Z]) == x*Y*y
        assert determinant([E,B,W,Z]) == x*Y*y
        assert determinant([E,W,L,Z]) == x*Y*y
        assert tuple(2*a-b for a,b in zip(W,L)) == B
        assert 2*y >= 1
        count += 1
    return count


def check_power():
    basic, tail, whole = 0, 0, 0
    for R,n in product(range(2,11),range(1,6)):
        h = 10**150
        p = (R-1)*n
        q = {n+i:F((-1)**i*comb(p,i)*R**(p-i),(R-1)**p) for i in range(p+1)}
        L = 4*n*R
        def Q(z):
            return (z*((R-z)/(R-1))**(R-1))**n
        def poly(z):
            return sum(c*z**i for i,c in q.items())
        assert sum(q.values()) == 1
        assert sum(map(abs,q.values())) < 8**n
        for r in [F(1,100),F(1,250),F(1,1024)]:
            assert sum(abs(c)*r**i for i,c in q.items()) <= F(1,32)**n
            basic += 1
        for i in range(1,73):
            z = F(i*R,72)
            assert 0 <= Q(z) == poly(z) <= 1
            for sign in [-1,1]:
                assert 1-sign*Q(z) >= 0
            basic += 1
        for z in [R+F(1,4),F(2*R),F(7*R)]:
            assert abs(poly(z))*z**(-L) <= 8**n*F(1,R)**(L//4)*z**(-L//2)
            tail += 1
        points = (F(2,3),F(1),F(5,4),F(R),F(2*R))
        for signs in product([-1,1],repeat=len(points)):
            # z=exp(-xi/L). An arbitrary huge constant h is a positive zero mode.
            def D(k):
                return h + sum(z**(-k) for z in points)
            def twisted(k):
                return h + sum(s*z**(-k) for z,s in zip(points,signs))
            E = D(L)-sum(c*twisted(L-i) for i,c in q.items())
            weights = [z**(-L)*(1-s*Q(z)) for z,s in zip(points,signs)]
            assert E == sum(weights)
            assert E >= -8**n*F(1,R)**(L//4)*points[-1]**(-L//2)
            assert sum(z**(-L//2) for z in points if z>R) <= D(L//4)-2*D(L//2)+D(3*L//4)
            shifted = [sum(w*z**k for z,w in zip(points[:-1],weights[:-1]))
                       for k in range(3)]
            assert shifted[0]*shifted[2] >= shifted[1]**2
            whole += 1
    return basic,tail,whole


def check_deficits():
    count = 0
    unit = tuple(tuple(int(i==j) for i in range(3)) for j in range(3))
    for alpha, beta, a in product([F(1),F(3,2),F(2)], [F(1,4),F(1,2),F(1)], [F(1,5),F(1,31)]):
        V = tuple(tuple(alpha*(i==j)+beta for i in range(3)) for j in range(3))
        inv = tuple(tuple(F(i==j)/alpha-beta/(alpha*(alpha+3*beta)) for i in range(3))
                    for j in range(3))
        assert matrix_prod(V,inv)==unit
        mats = [tuple(tuple(4*a*x*y for x in v) for y in v) for v in V]
        S = combination((1,1,1),mats)
        assert positive(combination((1,-4*a),[S,unit]))
        for i,j in permutations(range(3),2):
            assert positive(mats[i])
            assert apply(mats[i],inv[j])==(0,0,0)
            assert dot(inv[i],apply(S,inv[j])) == 0
            assert matrix_prod(mats[i],mats[j]) != matrix_prod(mats[j],mats[i])
            assert dot(inv[i],apply(mats[i],inv[i])) >= 4*a*dot(inv[i],inv[i])
            assert determinant(combination((1,1),[mats[i],mats[j]])) == 0
            assert any(determinant(minor(combination((1,1),[mats[i],mats[j]]),pair)) > 0
                       for pair in combinations(range(3),2))
        for z in product(range(-2,3),repeat=3):
            assert determinant(combination(z,mats)) == determinant(S)*prod(z)
            count += 1
    return count


def check_pressure():
    count = 0
    for den in range(2,70):
        for num in range(1,den):
            s = F(num,den)
            bound = max(s**-2,4/s-3)
            ratio = min(s*s,s/(4-3*s))
            assert ratio*bound == 1 and ratio <= s*s <= s*s*(2-s*s)
            assert (ratio < s*s) == (s > F(1,3))
            assert 1+3*(1-s) >= 1+(1-s)/3
            count += 1
    return count


def check_offset():
    count = 0
    for N,k in product(range(2,32),range(2,25)):
        z = F(1,k)  # z=exp(tau*a_* w/3), w negative
        total = z**-9+2*z**3+N/z
        cold = z**-9+z**3
        assert 0 < z**9*(2*cold-total) == 1-N*z**8 < 1
        assert 2*2 < 3+N
        count += 1
    return count


def check_docs():
    count = 0
    for p in Path(__file__).resolve().parent.glob('*.md'):
        s = p.read_text()
        for link in re.findall(r'\]\(([^)]+)\)', s):
            assert (p.parent/link).is_file(), link
            count += 1
        assert s.count(r'\(')==s.count(r'\)')
        assert s.count(r'\[')==s.count(r'\]')
    return count


if __name__ == "__main__":
    print("cuts",check_shapes())
    print("polynomial, tail, signed trace",*check_power())
    print("noncommuting triple",check_deficits())
    print("pressure",check_pressure())
    print("tilted endpoint",check_offset())
    print("local links",check_docs())
