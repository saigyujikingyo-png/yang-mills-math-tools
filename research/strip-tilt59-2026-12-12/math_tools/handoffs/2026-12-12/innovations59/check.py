#!/usr/bin/env python3
"""Offline finite checks for DIAGONAL, FOLD and TESTS. No file output."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import permutations, product
from math import comb, factorial, log, prod

def matrix_product(a, b):
    columns = list(zip(*b))
    return [[sum(x*y for x, y in zip(row, col)) for col in columns] for row in a]

def multiply(*factors):
    value = factors[0]
    for factor in factors[1:]:
        value = matrix_product(value, factor)
    return value

def transpose(a):
    return [list(row) for row in zip(*a)]

def trace(a):
    return sum(a[i][i] for i in range(len(a)))

def spin_rows(n):
    return list(product((-1, 1), repeat=n))

def shifted_trace(a, rows, k):
    return sum(a[i][rows.index(row[k:] + row[:k])] for i, row in enumerate(rows))

def s3_plaquette():
    group = list(permutations(range(3)))
    def times(*terms):
        z = (0, 1, 2)
        for term in terms:
            z = tuple(z[i] for i in term)
        return z
    def inv(g):
        return tuple(g.index(i) for i in range(3))
    def tr(g):
        return sum(i == v for i, v in enumerate(g))
    checked = 0
    for a, b, c, d in product(group, repeat=4):
        # lower x,y links and upper y,x links in plaquette order
        face = times(a, c, inv(d), inv(b))
        incoming, outgoing = times(inv(a), b), times(c, inv(d))
        assert tr(face) == tr(times(inv(incoming), outgoing))
        checked += 1
    print("noncommuting S3 plaquettes", checked)

def wilson_z2():
    # N x N x 1 x 1 periodic Wilson toy. Each inactive-direction link
    # is a site loop. The action factors into a 2D gauge model and two
    # Ising fields. Counts use unnormalized Haar and face weights 5,3.
    n = 4
    rows = spin_rows(n)
    def w(s):
        return 4+s
    def within(s):
        return prod(w(s[i]*s[(i+1)%n]) for i in range(n))
    def xy(a, b):
        return sum(prod(w(t[i]*b[i]*t[(i+1)%n]*a[i]) for i in range(n))
                   for t in rows)
    def vec(paths):
        # <phi(c),phi(d)> = 4 + c d
        return [prod(2 if q == -1 else c for q, c in zip(mask, paths))
                for mask in rows]
    gauge_x = [[xy(a, b) for b in rows] for a in rows]
    spin_x = [[within(a)*prod(w(u*v) for u,v in zip(a,b)) for b in rows]
              for a in rows]
    spin = [[prod(w(a[i]*b[i])*w(a[i]*b[(i+1)%n]) for i in range(n))
             for b in rows] for a in rows]
    gauge = [[0]*len(rows) for _ in rows]
    for a, b in product(rows, repeat=2):
        c = vec([a[i]*b[i] for i in range(n)])
        d = vec([a[i]*b[(i+1)%n] for i in range(n)])
        for i,j in product(range(len(rows)), repeat=2):
            gauge[i][j] += d[i]*c[j]
    z_square = z_diamond = 1
    for a, t, power in ((spin_x, spin, 2), (gauge_x, gauge, 1)):
        square = trace(multiply(a, a, a, a))
        diag = multiply(t, transpose(t), t, transpose(t))
        twisted = shifted_trace(diag, rows, n//2)
        assert square == twisted
        assert trace(diag) >= twisted
        assert trace(diag) <= trace(multiply(a, a))**2
        z_square *= square**power
        z_diamond *= trace(diag)**power
    assert z_diamond > z_square
    scaled = lambda sgn: [[F(x) * F(2)**(sgn*b[0]) for x,b in zip(row,rows)]
                          for row in spin]
    tilted = multiply(scaled(1), transpose(spin), scaled(-1), transpose(spin))
    z_anti = shifted_trace(tilted, rows, n//2)
    z_spin = trace(multiply(spin, transpose(spin), spin, transpose(spin)))
    assert trace(multiply(spin_x,spin_x,spin_x,spin_x)) < z_anti
    assert z_anti <= F(17,8)*z_spin
    def mask(sign):
        return [[F(x)*(F(7,5) if sign*b[0] > 0 else F(1,5))
                 for x, b in zip(row, rows)] for row in spin]
    js = multiply(mask(1), transpose(spin), mask(-1), transpose(spin))
    mask_ratio = F(shifted_trace(js, rows, n//2), z_spin)
    assert 0 < mask_ratio <= 1
    print("Z2 normalized half-band / untwisted", mask_ratio)
    print("Z2 exact diamond/square", F(z_diamond,z_square))
    print("Z2 spin tilted/untwisted", F(z_anti,z_spin))

def kl(table, reference):
    return sum(float(p)*log(float(p/reference[key])) for key,p in table.items() if p)

def fold():
    # Original 12-step Ising circle, Y a noisy global bit. All projections
    # and all folded conditional products use exact rational probabilities.
    n = 12
    law = {}
    denom = 0
    for row in spin_rows(n):
        weight = 2**sum(x == y for x, y in zip(row,row[1:]+row[:1]))
        denom += 4*weight
        score = sum(row[:6])
        sign = (1 if score > 0 else -1) if score else row[0]
        for y in (-1,1):
            law[row,y] = weight*(2+y*sign)
    law = {k:F(v,denom) for k,v in law.items()}
    assert sum(law.values()) == 1
    iy = sum(float(p)*log((2+y*((1 if sum(x[:6]) > 0 else -1)
             if sum(x[:6]) else x[0]))/2) for (x,y),p in law.items())
    info_sum, folded_sum = 0.0, 0.0
    for j in range(3):
        e, ey, ea, eya, eab = (defaultdict(F) for _ in range(5))
        for (row, y), prob in law.items():
            wall = (row[j], row[j+6])
            a,b = row[j+1], row[j-1]
            e[wall] += prob
            ey[wall,y] += prob
            ea[wall,a] += prob
            eya[wall,y,a] += prob
            eab[wall,a,b] += prob
        reference = {(d,y,a):ey[d,y]*ea[d,a]/e[d] for d,y,a in eya}
        info = kl(eya, reference)
        joined = {}
        for d,a,b in eab:
            assert eab[d,a,b] == ea[d,a]*ea[d,b]/e[d]
            joined[d,a,b] = sum(eya[d,y,a]*eya[d,y,b]/ey[d,y] for y in (-1,1))
        pred = sum((eya[d,y,1]-eya[d,y,-1])**2/ey[d,y] for d,y in ey)
        assert sum(a*b*p for (d,a,b),p in joined.items()) == pred
        assert sum(joined.values()) == 1
        cost = kl(joined, eab)
        assert -1e-12 <= cost <= info + 1e-12
        info_sum += info
        folded_sum += cost
    s3 = log(1 + (1/3)**3)
    assert info_sum <= iy+2*s3+1e-12
    print("conditional folding %.8f <= %.8f <= %.8f" %
          (folded_sum, info_sum, iy+2*s3))

def geometry():
    count = 0
    for r,d,k in product((92,124,164,244),(1,3,15,105),range(2,10)):
        n = r*d
        length = 2*k
        width = (2*k+4)*d
        p = n//(2*width)
        rem = n-2*p*width
        if p < 2:
            continue
        assert 0 <= rem <= n//2 and rem % 2 == 0
        assert r//(4*length) >= 1
        for j in range(p):
            b = (k%2)*d
            y = 2*width*j
            c = b+y+(k+2)*d
            assert (c-width)%2 == 0
            for sx,sy,arm in product((-1,1), repeat=3):
                xx = F(b+arm*k*d)+F(sx*d,2)
                yy = F(y)+F(sy*d,2)
                assert c-width < xx+yy < c
                assert 0 < c-yy-b < n//2
        count += 1
    print("fold and reflection geometries", count)

def negative_controls():
    hard = []
    for n in (4, 6, 8):
        values = spin_rows(n)
        count = sum(all(a[i+n//2]*a[i] == b[j+n//2]*b[j]
                        for i,j in product(range(n//2),repeat=2))
                    for a,b in product(values,repeat=2))
        ratio = F(count, 2**(2*n))
        assert ratio == F(1,2**(n-1))
        hard.append(str(ratio))
    print("flat signs diamond/square", ", ".join(hard))
    twists = []
    for n in (4,8,16,32):
        paths = Counter({0:1})
        for _ in range(n):
            updated = Counter()
            for i,c in paths.items():
                for step, weight in ((-1,1),(0,2),(1,1)):
                    updated[(i+step)%(2*n)] += weight*c
            paths = updated
        assert paths[n] == 2 and sum(paths.values()) == 4**n
        assert 2*n*paths[0] >= 4**n
        twists.append(F(paths[0],paths[n]))
    print("twisted walk untwisted/twisted", ", ".join(map(str,twists)))

def moment_ladders():
    # Large multiplicities are never expanded. The first ladder uses
    # h^M=N/M! at the only short moment at which the difference is nonzero.
    h0 = 10_000
    for m0 in (8, 16, 32, 64, 128):
        n = 2*m0
        k = h0*m0
        mult = h0**m0
        d = n*((26**m0+25**m0-1)//25**m0)
        js = range(m0+1)
        first = [(-1)**(m0-j)*comb(m0,j) for j in js]
        second = [(-1)**(m0-j)*comb(k,j)*comb(k-j-1,m0-j) for j in js]
        assert sum(first) == 0 and sum(second) == 1
        for m in range(2*m0+3):
            f = sum(first[j]*j**m for j in js)
            err = k**m-sum(second[j]*j**m for j in js)
            actual = sum(comb(2*m,q) for q in range(n,2*m+1,n))
            if m < m0:
                assert f == err == actual == 0
            elif m == m0:
                assert (f,err,actual) == (factorial(m0),0,1)
            else:
                assert f >= 0 and err > 0
                assert d*err >= n*mult*actual*m0**m
        def fourth(sign):
            return d*sum(max(0,-sign*second[j])*j**m0 for j in js)
        # Compare scaled moments in a common exact denominator.
        def correction(sign):
            return (F(mult*n*sum(max(0,sign*first[j])*j**m0 for j in js),
                      factorial(m0)) + F(fourth(sign),m0**m0)
                    + (d*mult if sign==1 else 0))
        b = (2*h0)**m0 + n*mult + correction(1)
        c = (2*h0)**m0 + 2*n*mult + correction(-1)
        a = (2*h0)**m0 + n*mult*comb(n,m0) + correction(-1)
        assert b == c and a > b and a <= (n*mult)**2
        assert b <= 8*n*mult*F(39,10)**m0
        print("coupled traces M=%3d Gamma/M=%.8f" %
              (m0,log(float(a/b))/m0))

if __name__ == "__main__":
    s3_plaquette()
    wilson_z2()
    fold()
    geometry()
    negative_controls()
    moment_ladders()
