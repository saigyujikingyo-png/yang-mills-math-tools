"""Independent exact checks of SEVEN (4), WINDOW (2) and the signed paired determinant."""
from fractions import Fraction as Q
from itertools import combinations
from math import prod
import json


def det(a):
    if len(a)==1:
        return a[0][0]
    return sum((-1)**i*f*det([r[:i]+r[i+1:] for r in a[1:]]) for i,f in enumerate(a[0]))


def audit():
    tests = pairs = 0
    for size in range(3,9):
        points = [Q(i,size) for i in range(size)]
        mass = {x:Q(2*(i+1),size*(size+1)) for i,x in enumerate(points)}
        c = [sum(p*x**j for x,p in mass.items()) for j in range(64)]
        for n in range(2,17):
            rho = c[2*n+1]/c[2*n]
            a = rho*(c[n-1]-c[n+1])-(c[n]-c[n+2])
            b = sum(mass[x]*mass[y]*(x*y)**(n-1)*(x-y)*
                    (x**(n+1)*(1-y*y)-y**(n+1)*(1-x*x)) for y,x in combinations(points,2))
            assert b == a*c[2*n] and b>0
            pairs+=1
        for k in range(1,min(5,size-1)+1):
            last = None
            for n in range(k+1,k+9):
                M = [[c[n+i-j]-c[n+i+j] for i in range(k)] for j in range(1,k+1)]
                G = lambda r: [[c[2*r+i+j] for i in range(k)] for j in range(k)]
                signed = det(M)*(-1)**(k*(k-1)//2)
                gram = det(G(n))
                A = B = 0
                for nodes in combinations(points,k):
                    base = prod(mass[x] for x in nodes)*prod((x-y)**2 for x,y in combinations(nodes,2))
                    A += base*prod(x**(n-k)*(1-x*x) for x in nodes)*prod(1-x*y for x,y in combinations(nodes,2))
                    B += base*prod(x**(2*n) for x in nodes)
                assert signed==A>0 and gram==B>0
                h2 = det(G(n-k-1))/gram
                assert h2>=1 and (last is None or h2<=last)
                last=h2
                assert 0 < signed**2/(gram*k**k*h2**k) <= 1
                tests+=1
    return dict(paired_determinants=tests, seven_signs=pairs, column_range=[1,5], exact=True)


if __name__ == '__main__':
    print(json.dumps(audit(),indent=2,sort_keys=True))
