"""Finite checks for Sharp.md. Python 3 standard library, no file writes."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from math import prod, pi, sin
from cmath import exp

counts = Counter()


def verify(group, statement):
    if not statement:
        raise ArithmeticError(group, counts)
    counts[group] += 1


def columns():
    for q, t, h in product(range(2, 75), (F(1), F(11, 10), F(17, 5)), (-1, 0, 1)):
        y = t * q
        x = 1 + h / y
        a, b = 3 * q + 1, 1 - 2 * q
        e, f = (x, t, F(a, q), F(b, q)), (0, y, 0, 0)
        c = tuple(q * u - v for u, v in zip(e, f))
        verify('columns', c == (q*x, 0, a, b) and e[0] / c[0] == F(1, q)
               and x*y == t*c[0] and c[2:] == (a, b))
        for B in (2, 3, 11, 32):
            s = x*y/t
            long_column = B*t, B*(s/B) - s
            verify('anchor', long_column == (B*t, 0) and t/long_column[0] == F(1, B)
                   and (s/B)*long_column[0] == x*y)


def residue(mark, q):
    return tuple(x % q for x in mark)


def charts():
    for size, scale in product((2, 4, 11), (8, 37)):
        b = 4*size + 8
        rho = F(1, 4*b*scale)
        area = F(1000001, 3)
        for center in (1 + F(1, scale), F(size), size + rho):
            base = area/center - 1
            v = center - b*rho
            verify('start', v >= 1 and (center-2*rho)/(1+4*rho) >= v + rho)
            marks = [(i, 2*i, 1-i) for i in range(-4, 5)] + [(0,0,0), (1,2,0)]
            # Coincident roots and crossings. The three affine-log slopes are -1,0,1.
            table = [(p, F(10 + i % 2), m)
                     for i, p in enumerate(marks) for m in (-1, 0, 1)]
            times = [center + j*rho for j in range(-2, 3)]
            for q in (2, 3, 7, 29):
                rows = {}
                for t in times:
                    rows[t] = defaultdict(list)
                    for p, d, m in table:
                        rows[t][residue(p,q)].append(d*((area/t-1)/base)**m)
                    for values in rows[t].values():
                        values.sort()
                if q == 29:
                    for p in set(marks):
                        verify('true_row', len(rows[center][residue(p,q)]) == 3*marks.count(p))
                for s, t in product(times, repeat=2):
                    ratio = (area/s-1)/(area/t-1)
                    r = max(ratio, 1/ratio)
                    verify('ratio', r <= 1+2*abs(s-t))
                    for p, mid in rows[center].items():
                        for d0, d1, d2 in zip(mid, rows[s][p], rows[t][p]):
                            verify('sorted', d1/r <= d2 <= d1*r and t*d2 >= (v+rho)*d0
                                   and abs(t*d2-s*d1) <= 4*(size+2)*abs(t-s)*d0)


def aliases():
    for q in range(2, 78):
        k = (q-1)//2
        for src in ((0,0), (k,-k), (-k,-k), (q//2,1), (-q//2,0)):
            for shift in ((q,0), (-q,q), (0,-q)):
                dst = tuple(a+b for a,b in zip(src,shift))
                left = {src:F(3,5), dst:F(-1,8)}
                right = {src:F(-2,7), dst:F(3,5)-F(1,8)+F(2,7)}
                verify('residue', residue(src,q) == residue(dst,q)
                       and sum(left.values()) == sum(right.values()))
                tail = sum(abs(z[p]) for z in (left,right) for p in z if max(map(abs,p)) > k)
                verify('dealias', sum(abs(left[p]-right[p]) for p in left) <= 2*tail)
        if q % 2 == 0:
            verify('half', residue((q//2,0),q) == residue((-q//2,0),q) and q//2 > k)


def interpolation():
    for y, t, n in product((F(1009), F(104729, 3), F(3*10**8+7, 5)),
                           (F(1), F(7,6), F(2), F(37,8)), (4, 8, 16, 32)):
        nodes = [y/(y//t-i) for i in range(n)]
        verify('spacing', min(nodes) >= t and max(nodes)-t <= 2*n*t*t/y
               and min(b-a for a,b in zip(nodes, nodes[1:])) >= 1/y)
        weights = [prod((t-b)/(a-b) for b in nodes if b != a) for a in nodes]
        for j in range(n+1):
            remainder = t**j-sum(w*a**j for w,a in zip(weights, nodes))
            verify('interpolation', remainder == (0 if j < n else prod(t-a for a in nodes)))


def fourier():
    # Discrete Parseval with the cyclic first difference and exact spectral multiplier.
    for n in (17, 32, 73, 128):
        unit = [exp(2j*pi*k/n) for k in range(n)]
        def dft(v):
            return [sum(z*unit[-j*k%n] for j,z in enumerate(v))/n for k in range(n)]
        for w in (2, 4, 7):
            f = [max(0,1-min(j,n-j)/w)**2 for j in range(n)]
            h = dft(f)
            m = [1+4*w*w*sin(pi*j/n)**2 for j in range(n)]
            v = sum(z*z+w*w*(z-f[j-1])**2 for j,z in enumerate(f))/n
            verify('parseval', abs(sum(a*abs(b)**2 for a,b in zip(m,h))-v) < 1e-9
                   and sum(map(abs,h))**2 <= v*sum(1/a for a in m)+1e-9)
            for k in (0,1,-2,n+3,-3*n-4):
                c = exp(2j*pi*k/11)
                out = dft([z*(unit[j*k%n]-c) for j,z in enumerate(f)])
                for j,z in enumerate(out):
                    verify('shift', abs(z-h[(j-k)%n]+c*h[j]) < 1e-9)


if __name__ == '__main__':
    for test in (columns, charts, aliases, interpolation, fourier):
        test()
    print('Sharp478', dict(counts), 'total', sum(counts.values()))
