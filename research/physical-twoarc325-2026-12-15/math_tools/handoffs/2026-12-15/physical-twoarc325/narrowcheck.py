"""Finite arithmetic checks for Narrow.md. Python standard library only."""
from cmath import exp
from fractions import Fraction as F
from itertools import combinations, product
from math import ceil, factorial, gcd, isqrt, log, pi, prod


def columns():
    count = 0
    for d in range(2, 37):
        for p in range(1, d):
            if gcd(d, p) != 1:
                continue
            j = pow(p, -1, d)
            a = (1 - p*j)//d
            assert p*j+a*d == 1
            for x in (F(99,100), F(101,100)):
                y = F(5*d,2)
                for n in ((1, 2), (d+1, -3), (d-1, 0)):
                    E = (x, y*F(p,d), F(n[0],d), F(n[1],d))
                    G = (0, y, 0, 0)
                    C = tuple(d*u-p*v for u,v in zip(E,G))
                    A = tuple(j*u+a*v for u,v in zip(E,G))
                    assert C == (d*x, 0, *n)
                    assert A == (F(j,d)*C[0], y/d, F(j*n[0],d), F(j*n[1],d))
                    assert y*x == (y/d)*C[0]
                    for B in (4,7,17):
                        # Moving from either rectangle reaches the same side lengths.
                        for heating, spatial, order in ((d*x, y/d, B), (B*x, y/B, d)):
                            assert spatial/order == y/(d*B)
                            assert heating*order == d*B*x
                    count += 1
    return count


def elementary(weights, r):
    return sum((prod(subset) for subset in combinations(weights, r)), F())


def newton(weights, r):
    sums = [sum(w**j for w in weights) for j in range(1, r+1)]
    coeffs = [F(1)]
    for m in range(1, r+1):
        coeffs.append(sum((-1)**(j-1)*sums[j-1]*coeffs[m-j] for j in range(1,m+1))/m)
    return coeffs[-1]


def symmetric():
    count = 0
    for k in range(1,5):
        for S in (10, 100, 10**6):
            for head in product((F(1), F(1,2), F(1,4)), repeat=k):
                base = sorted((*head, F(1,S), F(1,2*S), F(1,3*S)), reverse=True)
                shifted = sorted((w*(1-F(j+1, S**6)) for j,w in enumerate(base)), reverse=True)
                upper = sum(base[k:]) * sum(base)**k
                for weights in (base, shifted):
                    e = newton(weights, k+1)
                    assert prod(weights[:k+1]) <= e == elementary(weights, k+1) <= upper
                    count += 1
    return count


def powers():
    count = 0
    for k in range(1,6):
        for m in (4,7,17):
            for lead in product((F(), F(1,3), F(1)), repeat=k):
                other = [(w+F(i,1000))/(1+F(i,1000)) for i,w in enumerate(lead,1)]
                x = [w**m for w in lead]
                y = [w**m for w in other]
                error = max(abs(newton(x,j)-newton(y,j)) for j in range(1,k+1))
                for s in (F(1,101), F(1), F(1000)):
                    a,b = (prod(1+s*w for w in values) for values in (x,y))
                    assert max(a,b)/min(a,b) <= 1+error*sum(s**j for j in range(1,k+1))
                    assert 1+error*sum(s**j for j in range(1,k+1)) <= prod(
                        1+error*s**j for j in range(1,k+1))
                    count += 1
    return count


def congruences():
    bound = 3
    moduli = common_good = double_bad = 0
    for d in range(20, 1601):
        r0 = isqrt(d)//3
        bad = {}
        for r in range(1, r0+1):
            g = gcd(r, d)
            count = 0
            for t in range(-bound, bound+1):
                if t == 0 or t%g:
                    continue
                p0 = ((t//g) * pow(r//g, -1, d//g))%(d//g)
                for p in range(p0,d,d//g):
                    assert (r*p-t)%d == 0
                    count += 1
                    if gcd(p,d) == 1:
                        bad[p] = (r,t)
            assert count <= 2*bound
        assert len(bad) <= 2*bound*r0
        if d <= 150:
            brute = {p for p in range(d) if gcd(p,d)==1 and
                     any(0 < min(p*r%d, -p*r%d) <= bound for r in range(1,r0+1))}
            assert set(bad) == brute
        good_exists = False
        joint = 0
        for p in range(1,d):
            if gcd(p,d) != 1:
                continue
            j = pow(p,-1,d)
            if p not in bad and j not in bad:
                good_exists = True
            elif p in bad and j in bad:
                r,t = bad[p]
                s,u = bad[j]
                assert (r*s-t*u)%d == 0
                assert r*s == t*u and max(r,s) <= bound**2
                joint += 1
        if d >= 900:
            assert good_exists
        assert joint <= 2*bound**3
        common_good += good_exists
        double_bad += joint
        moduli += 1
    return moduli,common_good,double_bad


def approximant(z, maximum):
    # Last continued-fraction convergent with denominator <= maximum.
    a,b,c,d = 0,1,1,0
    v,w = z.numerator,z.denominator
    while w:
        t, rem = divmod(v,w)
        if b+t*d > maximum:
            break
        a,b,c,d = c,d,a+t*c,b+t*d
        v,w = w,rem
    result = F(c,d)
    assert 0 < result.denominator <= maximum
    assert abs(result-z) <= F(1, maximum*result.denominator)
    return result


def interpolation():
    tested = nodes = 0
    for m in (10**9, 10**12, 10**15):
        d = m*m+1
        Y = 2*d
        R = 2000
        h = F(R, Y*isqrt(Y))
        r0 = isqrt(d)//3
        n = ceil(log(Y))
        # p=m, inverse=-m. For r<=r0 the least residue has absolute value m*r.
        assert m*r0 < d//2 and m > 1000 and pow(m,-1,d)==d-m
        for p,y in ((m,Y),(d-m,d)):
            A = F(p,d)
            M = y//16
            r1 = max(r0, ceil(16*n/(M*h)))
            assert F(1,r0*M) <= h/10 and F(d,M)+d*r0*h <= 1000
            assert 4*h*r1*r1 < 1
            for sign in (-1,1):
                points = []
                for i in range(n):
                    target = A + sign*h*(F(1,2)+F(2*i+1,4*n))
                    z = approximant(target,M)
                    if z.denominator <= r1:
                        break
                    assert abs(z-target) <= h/(16*n)
                    points.append(z)
                if len(points)==n:
                    break
            assert len(points)==n
            assert all(4<=z.denominator<=M and abs(z-A)<=2*h for z in points)
            assert min(abs(z-w) for z,w in zip(points,points[1:])) >= h/(4*n)
            weights = [prod((A-w)/(z-w) for w in points if w!=z) for z in points]
            assert sum(map(abs,weights)) <= F((16*n)**(n-1), factorial(n-1)) <= 100**n
            for order in (0,1,2,3):
                assert sum(k*(z-A)**order for z,k in zip(points,weights)) == (order==0)
            nodes += len(points)
            tested += 1
    return tested,nodes


def inversion():
    count = 0
    for d in range(3,12):
        plane = list(product(range(d), repeat=2))
        roots = [exp(2j*pi*h/d) for h in range(d)]
        weights = [(0,0,0,3.0),(1,0,0,0.5),(-1,1,1,0.25),
                   (2,1-d,-1,0.125),(1,-1,2,0.375),(0,d+1,1,0.125)]
        M = sum(a for k,s,t,a in weights if k or s or t)
        H = sum(a for _,_,_,a in weights)
        for p in range(1,d):
            if gcd(d,p)!=1:
                continue
            j = pow(p,-1,d)
            vals = {(n,m):sum(a*roots[(j*(k+s*n+t*m))%d] for k,s,t,a in weights)
                    for n,m in plane}
            coefficients = {}
            for u,v in plane:
                z = sum(vals[n,m]*roots[(-u*n-v*m)%d] for n,m in plane)/d**2
                direct = sum(a*roots[(j*k)%d] for k,s,t,a in weights if
                             (j*s-u)%d == (j*t-v)%d == 0)
                assert abs(z-direct) < 1e-12
                coefficients[u,v] = z
            assert sum(abs(z-H*((u,v)==(0,0))) for (u,v),z in coefficients.items()) <= 2*M+1e-10
            # Common scalar in nonzero-frequency inversion.
            assert abs(sum(abs(sum(roots[-h*r%d] for h in range(1,d))/d)
                           for r in range(d))-2*(1-1/d)) < 1e-12
            count += 1
    return count


if __name__ == "__main__":
    print("column identities", columns())
    print("Newton products", symmetric())
    print("fractional power comparisons", powers())
    print("moduli, simultaneous-good witnesses, double exceptions", congruences())
    print("interpolation panels, rational nodes", interpolation())
    print("two-dimensional discrete inversions", inversion())

