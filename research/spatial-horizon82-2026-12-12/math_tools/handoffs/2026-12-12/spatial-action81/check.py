#!/usr/bin/env python3
"""Checks for the finite-action and integer return estimates. No network."""
from fractions import Fraction as F
from itertools import product, combinations_with_replacement
from math import pi, sin, sqrt, asinh, log, ceil, floor
import json
from pathlib import Path

def integer_return():
    # Translation group C2 x C2, one core, one exterior state per group element.
    E = range(8)
    G = range(4)
    neighbor = [[16, 6], [6, 8]]
    jump = [12, 4, 3, 1]
    W = [[neighbor[x // 4][y // 4] * jump[(x ^ y) % 4] + (x == y)
          for y in E] for x in E]
    def mm(M, N):
        return [[sum(m * n for m, n in zip(row, col)) for col in zip(*N)] for row in M]
    T = mm(W, W)
    power = [[[int(x == y) for y in E] for x in E]]
    for _ in range(6):
        power.append(mm(power[-1], T))
    gap = [[T[x][z] if z >= 4 else 0 for z in E] for x in E]
    first = [None, T]
    for _ in range(2, 7):
        first.append(mm(gap, first[-1]))
    rows = 0
    for n in range(2, 7):
        for eta in G:
            weights = [0] * (n + 1)
            total = missed = repeated = empty = 0
            for seq in product(E, repeat=n):
                full = seq + (seq[0] ^ eta,)
                u = 1
                for i, j in zip(full, full[1:]):
                    u *= T[i][j]
                total += u
                visits = [i for i, x in enumerate(seq) if x < 4]
                if not visits:
                    empty += u
                    continue
                label = []
                for i, j in zip(visits, visits[1:] + [visits[0] + n]):
                    s = seq[i] ^ seq[j % n] ^ (eta if j >= n else 0)
                    if s == eta:
                        weights[j-i] += u
                    if s:
                        label.append((j-i, s))
                check = 0
                for _, s in label:
                    check ^= s
                assert check == eta
                if len(label) >= 2:
                    repeated += u
                if len(label) == 1 and label[0][0] > n // 2:
                    missed += u
            assert total == sum(power[n][x][x ^ eta] for x in E)
            for k in range(1, n + 1):
                s = n * sum(first[k][x][x ^ eta] * power[n-k][x ^ eta][x ^ eta] for x in G)
                assert s == weights[k]
                rows += 1
            if eta:
                assert abs(sum(weights[:1+n//2])-total) <= empty + missed + n * repeated
    return rows

def affine():
    # In type A_{n-1}, J=z fundamental representative and w is cyclic shift z.
    tests = 0
    for n in range(2, 34):
        for z in range(1, n):
            shared = 0
            for x in range(n):
                for y in range(x):
                    seq = [int((y-j*z) % n < z) - int((x-j*z) % n < z) for j in range(n)]
                    shared += bool(seq[0] and seq[1])
                    u = [s for s in seq if s]
                    assert all(a == -b for a,b in zip(u, u[1:]+u[:1]))
                    assert sum(seq) == 0
                    tests += 1
            assert shared
    return tests

def dispersion(shape):
    m,n,l = shape
    def at(t):
        return 2 * sum(asinh(sqrt(sin((pi*i+t/2)/m)**2 + sin(pi*j/n)**2 + sin(pi*k/l)**2))
                       for i,j,k in product(range(m),range(n),range(l)))
    return [at(pi*j/24) - at(0) for j in range(49)]

def pulse():
    shapes = [(4,4,4),(5,4,7),(19,4,5),(4,12,13)]
    tests = 0
    for shape in shapes:
        ph = dispersion(shape)
        assert abs(ph[48]) < 1e-10 and max(abs(ph[48-i]-v) for i,v in enumerate(ph)) < 1e-10
        ph[0] = ph[48] = 0
        f = [sqrt(x) for x in ph]
        assert min(2*f[j]-f[j-1]-f[j+1] for j in range(1,48)) > 0
        assert min(4*ph[j]-ph[min(2*j,24)] for j in range(1,25)) > 0
        # Alternating lists of both signs, asymmetric tails and long overlap.
        for m in range(1,8):
            for ix in combinations_with_replacement(range(1,16),m):
                x = [3*k for k in ix]
                a = sum(f[x[j]]*(-1)**j for j in range(m))
                b = sum(x[j]*(-1)**j for j in range(m))
                assert a*a+ph[b%48] <= 2*sum(ph[k] for k in x)+1e-9
                tests += 1
    # (A12), conservative lower estimates entirely rational.
    assert F(66,2800)*F(7,4)-F(202,100)*F(33,32)*F(16,1000)>F(1,200)
    return tests

def pauli():
    # Non-toral SO(3) triple of diagonal rotations. The x-fixed direction moves in y.
    table = [(0,1,1),(1,0,1),(1,1,0)]
    out=[]
    for shape in [(4,4,4),(4,6,12),(14,7,4)]:
        def omega(u):
            return sum(2*asinh(sqrt(sum(sin(pi*(q+w/2)/m)**2 for q,w,m in zip(j,u,shape))))
                       for j in product(*(range(l) for l in shape)))
        for i in range(3):
            diff = sum(omega(u)-omega([a*(j==i) for j,a in enumerate(u)]) for u in table)
            assert diff>0
            out.append(diff*max(shape))
    return min(out)

def scales():
    tests=0
    for j in range(19,180):
        B=F(1,2**j)
        b=floor(2**(j//2)/8)
        k=0
        while b>1:
            n=ceil(B*b**3)
            if n>1:
                assert n<=F(b,32)
            b=n
            k+=1
        assert k < 2*log(2+j*log(2),2)+5
        tests+=1
    return tests

def main():
    src=Path(__file__).resolve().parent
    content='\n'.join(f.read_text() for f in sorted(src.glob('*.md')))
    assert all(content.count('\\tag{A'+str(i)+'}')==1 for i in range(1,34))
    print(json.dumps(dict(return_exact=integer_return(), affine=affine(), pulses=pulse(),
                          SO3_min_axis_margin=round(pauli(),8), scales=scales()),
                     sort_keys=True))
if __name__=='__main__':
    main()
