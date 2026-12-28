"""Offline finite tests for LAT. No sampling or cache writes."""
from fractions import Fraction as F
from itertools import product
import math
import os
from pathlib import Path
import re
import subprocess
import sys


HERE = Path(__file__).resolve().parent


def lean():
    core = HERE.parents[3] / 'VerifiedCore'
    release = (core / 'lean-toolchain').read_text().strip()
    assert release == 'leanprover/lean4:v4.32.0'
    libs = sorted((core / '.lake' / 'packages').glob('*/.lake/build/lib/lean'))
    if not libs:
        raise RuntimeError("Mathlib cache required for --lean")
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    path = HERE / 'Audit.lean'
    proc = subprocess.run(['elan', 'run', release, 'lean', '-j2',
                           '-DwarningAsError=true', str(path)],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, env=env)
    print(proc.stdout, end='')
    proc.check_returncode()
    found = re.findall(r"'Lattice249\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    found.extend((name, '') for name in re.findall(
        r"'Lattice249\.(\w+)' does not depend on any axioms", proc.stdout))
    names = re.findall(r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE)
    assert sorted(name for name, _ in found) == sorted(names)
    assert len(found) == 43 and len(set(names)) == len(names)
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in found)
    print("LAT Lean declarations", len(names))


# Nonabelian group C7 semidirect C3. Multiplication order is fixed throughout.
G = tuple(product(range(7), range(3)))
ID = (0, 0)


def multiply(x, y):
    return ((x[0] + 2**x[1]*y[0]) % 7, (x[1]+y[1]) % 3)


def inverse(x):
    return ((-2**((-x[1]) % 3)*x[0]) % 7, (-x[1]) % 3)


def between(x, h, y):
    return multiply(multiply(x, h), inverse(y))


def classes_and_cuts():
    assert all(multiply(x, inverse(x)) == multiply(inverse(x), x) == ID for x in G)
    for x, y, z in product(G, repeat=3):
        assert multiply(x, multiply(y, z)) == multiply(multiply(x, y), z)
    orbit = {h: frozenset(between(u, h, u) for u in G) for h in G}
    classes = set(orbit.values())
    assert sorted(map(len, classes)) == [1, 3, 3, 7, 7]
    assert [h for h in G if len(orbit[h]) == 1] == [ID]
    top = {orbit[h] for h in G if not h[1]}
    assert len(top) == 3 and orbit[(1, 0)] != orbit[(6, 0)]
    # One square cut along t. Its lower and upper edges both run along x.
    # Use the same four gauges for the two twists. Only the seam links change.
    trials = 0
    for a,b,c,d in product(G, repeat=4):
        bottom, upper = between(a, ID, b), between(c, ID, d)
        for h in ((1,0), (6,0)):
            left, right = between(a,h,c), between(b,h,d)
            assert multiply(left,upper) == multiply(bottom,right)
            assert multiply(left, between(c,ID,a)) in orbit[h]
            # The residual twists act identically on the light (C3) matter.
            assert left[1] == (a[1]-c[1]) % 3 and right[1] == (b[1]-d[1]) % 3
            trials += 1
    return len(G)**3, sorted(map(len, classes)), trials


def matmul(a, b):
    bt = tuple(zip(*b))
    return [[sum(x*y for x,y in zip(row,col)) for col in bt] for row in a]


def power(a, n):
    assert n >= 1
    p = a
    for _ in range(n-1):
        p = matmul(p, a)
    return p


def trace(a):
    return sum(row[i] for i,row in enumerate(a))


def bareiss_positive(a):
    # All leading principal minors of an integer symmetric matrix.
    n = len(a)
    b = [row[:] for row in a]
    assert all(b[i][j] == b[j][i] for i,j in product(range(n), repeat=2))
    old = 1
    for k in range(n):
        pivot = b[k][k]
        assert pivot > 0
        for i,j in product(range(k+1,n), repeat=2):
            v,r = divmod(pivot*b[i][j] - b[i][k]*b[k][j],old)
            assert not r
            b[i][j] = v
        old = pivot
    return n


def layer(m, soft):
    # Z/2 test. A has two scalar values, B a group-valued Higgs spin.
    # Each spin has a free gauge sign. Fix them all to zero, summing the
    # orbit weight against wall Haar exactly once. All edge weights times 4.
    words = tuple(product(range(2), repeat=m))
    walls = tuple(product(words, repeat=2))
    def edge(a,b,g):
        if a != b:
            return soft
        if a == 1:
            return 4*(1-g) + soft
        return 8-4*g + soft

    mag = [math.prod(edge(a[i],a[i-1],q[i-1]) for i in range(m)) for a,q in walls]
    def cross(u,v):
        a,q = u
        b,p = v
        return sum(math.prod(edge(a[i],b[i],g[i]) *
                 (soft if q[i-1]^p[i-1]^g[i-1]^g[i] else 8-soft)
                 for i in range(m)) for g in words)

    kernel = [[cross(u,v) for v in walls] for u in walls]
    if soft:
        assert min(mag) > 0 and min(map(min,kernel)) > 0
        bareiss_positive(kernel)
    # Right magnetic weight instead of two square roots. Same cyclic traces.
    mat = [[w*z for w,z in zip(row,mag)] for row in kernel]
    return mat, 4**(3*m)*2**m


def hard_sectors(m,n):
    # Independent ungauged twisted-spin traces and centralizer projection.
    words = tuple(product(range(2),repeat=m))
    total = F(1)
    for twist in (0,1):
        mag = [math.prod(1 if x[i]^x[i-1]^(twist if i == 0 else 0) else 2
                         for i in range(m)) for x in words]
        mat = [[math.prod(1 if s^t else 2 for s,t in zip(x,y))*z
                for y,z in zip(words,mag)] for x in words]
        p = power(mat,n)
        total += F(trace(p)+sum(row[-1-i] for i,row in enumerate(p)),2)
    return total


def axis_trials():
    values = []
    for soft in (0,1):
        a,b = layer(2,soft), layer(3,soft)
        for m,n,left,right in ((2,2,a,a),(2,3,a,b),(3,3,b,b)):
            z = F(trace(power(left[0],n)),left[1]**n)
            assert z == F(trace(power(right[0],m)),right[1]**m)
            if not soft:
                assert z == hard_sectors(m,n)
            values.append(str(z))
    return values


def pure_cuts():
    # A 2-by-1 open cylinder. Read the complement of a straight or bent
    # dual cut. Use the same labelled endpoints as for the open law.
    from collections import defaultdict
    trials = records = 0
    for p,q in ((3,1),(3,2)):
        group = tuple(product(range(p),range(q)))
        size = len(group)
        def mul(a,b):
            return ((a[0]+(-1)**a[1]*b[0]) % p,(a[1]+b[1]) % q)
        def inv(a):
            return ((-(-1)**a[1]*a[0]) % p, a[1])
        classes = {frozenset(mul(mul(a,b),inv(a)) for a in group) for b in group}
        for r in (2,5,17):
            # Each face weight scaled by r, epsilon=1/r.
            cuts = [(1,3,4,5),(0,2,4,5),(1,2,4),(0,3,5)]
            def fields():
                return [defaultdict(int) for _ in cuts]
            raw = fields()
            left = {h:fields() for h in classes}
            both = {h:fields() for h in classes}
            for row in product(group,repeat=6):
                a,b,c,d,u,v = row
                w = (1+(r-1)*size*(mul(a,v)==mul(u,c))) * (
                     1+(r-1)*size*(mul(b,u)==mul(v,d)))
                h = next(z for z in classes if mul(a,b) in z)
                closed = mul(c,d) in h
                for t,cut in enumerate(cuts):
                    key = tuple(row[i] for i in cut)
                    raw[t][key] += w
                    left[h][t][key] += w
                    if closed:
                        both[h][t][key] += w
                trials += 1
            for h in classes:
                z = F(len(h),size)+(1-F(len(h),size))*F(r-1,r)**2
                for full,one,two in zip(raw,left[h],both[h]):
                    a,b,c = map(lambda x:sum(x.values()),(full,one,two))
                    assert a == size**6*r**2 and b*size == a*len(h) and F(c,b)==z
                    assert all(one[u]*a == full[u]*b for u in full)
                    tv = F(sum(abs(two[u]*b-one[u]*c) for u in full),2*b*c)
                    assert (2*z*tv)**2 <= 1-z*z
                    records += len(full)
    return trials,records


def cosines(n):
    # 2*cos(2*pi*j/n), integer for the tested lengths only.
    return {1:[2], 2:[2,-2], 3:[2,-1,-1], 4:[2,0,-2,0],
            6:[2,1,-1,-2,-1,1]}[n]


def cycle(a,m):
    # 2*cosh(m*w) with a=2*cosh(w), using exact recurrences.
    c,d = F(2),a
    for _ in range(m):
        c,d = d,a*d-c
    return c


def determinant(m,n,k,twice_cos):
    return math.prod(cycle(4+F(1,k*k)-t,m)-twice_cos for t in cosines(n))


def determinants():
    trials = 0
    for m,n,k in product((1,2,3,4,6), (1,2,3,4,6), range(1,17)):
        regular = determinant(m,n,k,2)
        twisted = determinant(m,n,k,-1)
        assert 0 < regular == determinant(n,m,k,2) < twisted
        direct = math.prod(4+F(1,k*k)-p-q for p in cosines(m) for q in cosines(n))
        assert regular == direct
        trials += 1
    return trials


def inserted_trace():
    # U a cyclic shift on three letters, S=J+a(I-J), J the averaging matrix.
    # Test every sign pattern of a whole arc endpoint kernel.
    pairs = tuple(product(range(3), repeat=2))
    tested = failed_long = 0
    for a in (F(1,4),F(1,2),F(2,3)):
        values = [a**n for n in range(9)]
        for s in (2,4,6,8):
            d = 3*values[s]
            z = 1+2*values[s]
            for l in range(1,s):
                weights = [values[s-l] * (1+values[l]*(3*(i == j)-1))/3 *
                           ((i == j)-(j == (i+1) % 3)) for i,j in pairs]
                for signs in product((-1,1),repeat=9):
                    val = sum(w*b for w,b in zip(weights,signs))
                    if l*2 <= s:
                        assert val*val <= 2*d*z
                    elif val*val > 2*d*z:
                        failed_long += 1
                    tested += 1
                maximum = sum(map(abs,weights))
                assert maximum == (2+values[l])*values[s-l]
                if (a,s,l) == (F(1,4),4,3):
                    assert maximum**2 == F(16641,65536) > 2*d*z == F(1548,65536)
    assert failed_long
    return tested, failed_long


def omega(k,p,mu=1.):
    return 2*math.asinh(math.hypot(mu/k,2*math.sin(p/2))/2)


def modes(k,s,mu=1.,theta=0.):
    m = k*s
    return [omega(k,(2*math.pi*j+theta)/m,mu) for j in range(m)]


def pair_energy(k,s,theta=0.):
    # Two real scalar components. A conjugate pair of twists gives the same sum.
    return k*(math.fsum(modes(k,s,theta=theta))-s*math.fsum(modes(k,4))/4)


def rem(k,s,theta=0.):
    # Independent quadrature of the determinant remainder on [0,pi*k]
    # or on [0,infinity). Floating diagnostics only, no interval claim.
    limit = min(40.,math.pi*k) if k else 40.
    n = 8192
    def sample(u):
        rate = k*omega(k,u/k) if k else math.hypot(1,u)
        q = math.exp(-s*rate)
        return math.log1p(q*q-2*q*math.cos(theta))
    return limit*math.fsum(sample(limit*(j+.5)/n) for j in range(n))/(2*n*math.pi)


def crossing():
    theta = 2*math.pi/3
    result, errors = [], []
    for k in (2,4,8,16,32,64,128,256,0):
        offset = rem(k,4)
        energies = []
        for s in (3,4,5):
            for t in (0.,theta):
                by_integral = 2*(rem(k,s,t)-s*offset/4)
                if k:
                    by_modes = pair_energy(k,s,t)
                    errors.append(abs(by_integral-by_modes))
                    assert abs(by_integral-by_modes) < 2.e-9
                if t == 0:
                    energies.append(by_integral)
                else:
                    assert by_integral > energies[-1]
        assert energies[0] < 0 == energies[1] < energies[2]
        result.append((k,*(round(e,10) for e in energies)))
    # Thermal traces of a spectator with physical mass sqrt(k).
    tails = []
    for k in (4,16,64,256,1024):
        tail = math.expm1(-sum(math.log1p(-math.exp(-k*w))
                                for w in modes(k,4,math.sqrt(k))))
        tails.append(tail)
    assert all(a>b>0 for a,b in zip(tails,tails[1:]))
    return result,max(errors),tails


if __name__ == '__main__':
    print("LAT group triples, class sizes, oriented seams",classes_and_cuts())
    print("LAT exact t/x traces, hard then soft",axis_trials())
    print("LAT open pure histories, cut records",pure_cuts())
    print("LAT exact determinant cycles",determinants())
    print("LAT signed kernels, long failures",inserted_trace())
    print("LAT (k,E(3),E(4),E(5)), k=0 denotes integral limit, max error, heavy tails",
          crossing())
    if '--lean' in sys.argv:
        lean()
