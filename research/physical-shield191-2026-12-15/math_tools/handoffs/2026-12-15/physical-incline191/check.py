"""Finite FXI checks, one process, no production field samples or external data."""
import argparse
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, product
import math
import os
from pathlib import Path
from random import Random
import re
import subprocess

HERE = Path(__file__).resolve().parent


def lean():
    core = HERE.parents[3] / 'VerifiedCore'
    release = (core / 'lean-toolchain').read_text().strip()
    assert release == 'leanprover/lean4:v4.32.0'
    libs = sorted((core / '.lake' / 'packages').glob('*/.lake/build/lib/lean'))
    assert any('mathlib' in p.parts for p in libs)
    src = (HERE / 'Audit.lean').read_text()
    assert not re.search(r'\b(sorry|admit|axiom|unsafe|native_decide)\b', src)
    names = re.findall(r'^theorem (\w+)', src, re.M)
    assert len(names) == len(set(names)) and len(names) >= 30
    assert names == re.findall(r'^#print axioms (\w+)', src, re.M)
    proc = subprocess.run(['elan', 'run', release, 'lean', '-j1', '-DwarningAsError=true',
                           str(HERE / 'Audit.lean')],
                          env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
                          text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if proc.returncode:
        print(proc.stdout)
        proc.check_returncode()
    axs = re.findall(r"'Incline191\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    axs += [(n, '') for n in re.findall(
        r"'Incline191\.(\w+)' does not depend on any axioms", proc.stdout)]
    assert sorted(n for n, _ in axs) == sorted(names), proc.stdout
    for n, dep in axs:
        assert not dep or set(dep.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}, n
    print('Lean', len(names), release, 'one thread, warnings fatal, standard axioms only')


def geometry():
    shape = (14, 14, 4, 4)
    cells = tuple(product(*map(range, shape)))

    def step(z, d):
        return z[:d] + ((z[d]+1) % shape[d],) + z[d+1:]

    ends = {(z, d): (z, step(z, d)) for z in cells for d in range(4)}
    faces = [((z, d), (z, h), (step(z, d), h), (step(z, h), d))
             for z in cells for d, h in combinations(range(4), 2)]
    count = corner = 0
    for t0, x0 in ((0, 0), (10, 7), (13, 13)):
        for normal in (0, 1):
            coords = {z: (((z[0]-t0) % shape[0], (z[1]-x0) % shape[1])[::1-2*normal])
                      for z in cells}
            common = {e for e, (v, w) in ends.items()
                      if coords[v][1] in (0, 10) and coords[w][1] == coords[v][1]
                      and max(coords[v][0], coords[w][0]) <= 10}
            previous, cuts = set(), set()
            for j in (2, 3, 4, 5):
                lo, hi = 5-j, 5+j
                inner = {z for z, (u, v) in coords.items() if lo < u < hi and 0 < v < 10}
                closed = {z for z, (u, v) in coords.items() if lo <= u <= hi and 0 <= v <= 10}
                interior = {e for e, (v, w) in ends.items()
                            if v in closed and w in closed and (v in inner or w in inner)}
                rim = {e for e, (v, w) in ends.items()
                       if v in closed and w in closed and v not in inner and w not in inner}
                chosen = {e for e in rim if e[1] != normal
                          and coords[e[0]][0] in (lo, hi)}
                assert len(chosen & common) == 4*2*shape[2]*shape[3]
                corner += len(chosen & common)
                exclusive = chosen-common
                assert not cuts & exclusive and not common & interior
                assert rim == (common & rim) | exclusive
                assert previous <= interior
                assert cuts <= interior
                for face in faces:
                    if any(e in interior for e in face):
                        assert all(e in interior or e in rim for e in face)
                count += len(faces)
                cuts |= exclusive
                previous = interior
    print('4D crossing cuts', count, 'plaquettes,', corner, 'corners assigned once')


def normalize(v):
    return [F(a, sum(v)) for a in v]


def tables(rows, key):
    out = defaultdict(F)
    for u, prob in rows.items():
        out[key(*u)] += prob
    return out


def marginal(p, f):
    return tables(p, lambda c, b, y: f(c, b, y))


def bridges(rng, k):
    # Outer B_k to inner B_1, then Y. Conditioning on the entire common wall C.
    def kernel():
        return normalize([rng.randrange(1, 15)**2 for _ in range(2)])
    start = kernel()
    outer = [kernel() for _ in range(2)]
    steps = [[[kernel() for _ in range(2)] for _ in range(k)] for _ in range(2)]
    p = {}
    for c, y, b in product(range(2), range(2), product(range(2), repeat=k)):
        chain = (y,) + b
        p[c, b, y] = start[c]*outer[c][b[-1]]*math.prod(
            steps[c][j][b[j]][chain[j]] for j in range(k))
    assert sum(p.values()) == 1 and min(p.values()) > 0
    return p


def first_and_prefix(p, k):
    r = marginal(p, lambda c, b, y: y)
    pc = marginal(p, lambda c, b, y: c)
    cy = marginal(p, lambda c, b, y: (c, y))
    cb = [marginal(p, lambda c, b, y: (c, b[j])) for j in range(k)]
    cby = [marginal(p, lambda c, b, y: (c, b[j], y)) for j in range(k)]
    pre = [marginal(p, lambda c, b, y: (c, b[:j+1])) for j in range(k)]
    tail = [marginal(p, lambda c, b, y: (c, b[j:])) for j in range(k)]
    tail_y = [marginal(p, lambda c, b, y: (c, b[j:], y)) for j in range(k)]
    z = {}
    hit = 0
    for c, b, y in p:
        row = [cby[j][c, b[j], y]/cb[j][c, b[j]] for j in range(k)]
        assert p[c, b, y] == pre[-1][c, b]*row[0]
        for j in range(k):
            assert tail_y[j][c, b[j:], y] == row[j]*tail[j][c, b[j:]]
        for m in range(1, k+1):
            D = pre[m-1][c, b[:m]]/pc[c]/math.prod(cb[j][c, b[j]]/pc[c] for j in range(m))
            val = math.prod(u*pc[c]/cy[c, y] for u in row[1:m])/D
            key = (c, b[:m], y)
            assert val == z.setdefault(key, val)
            assert m != 1 or val == 1
    for (c, bb, y), val in z.items():
        m = len(bb)
        if m == k:
            continue
        assert sum(pre[m][c, bb+(x,)]*z[c, bb+(x,), y]
                   for x in range(2)) == pre[m-1][c, bb]*val
    for eps, L in product((F(1, 4), F(1, 2), F(3, 4)), (F(1), F(3, 2), F(2))):
        fail = gross = false_alarm = F(0)
        for (c, b, y), mass in p.items():
            ratios = [cby[j][c, b[j], y]/cb[j][c, b[j]]/r[y] for j in range(k)]
            if ratios[-1] > L:
                gross += tail[-1][c, b[-1:]]*r[y]/(2**(k-1))
                for j in reversed(range(k)):
                    if ratios[j] < eps*L:
                        fail += mass
                        hit += 1
                        break
            if max(z[c, b[:m], y] for m in range(1, k+1)) > 1/eps:
                false_alarm += mass
        assert gross*L <= 1 and fail <= eps*L*gross and false_alarm <= eps
    return len(z), hit


def random_code(p, k, rng):
    # The random encoder sees C only. Test the identity after arbitrary compression.
    E = [normalize([rng.randrange(1, 9), rng.randrange(1, 9)]) for c in range(2)]
    q = {(s, j, a): normalize([rng.randrange(0, 9), rng.randrange(1, 9)])
         for s, j, a in product(range(2), range(k), range(2))}
    P = {(s, c, b, y): t*E[c][s] for (c, b, y), t in p.items() for s in range(2)}
    ps = tables(P, lambda s, c, b, y: s)
    sy = tables(P, lambda s, c, b, y: (s, y))
    sby = tables(P, lambda s, c, b, y: (s, b, y))
    y0 = tables(P, lambda s, c, b, y: y)
    by = tables(P, lambda s, c, b, y: (b, y))
    sb = [tables(P, lambda s, c, b, y: (s, b[j])) for j in range(k)]
    b0 = [tables(P, lambda s, c, b, y: b[j]) for j in range(k)]
    balance = code = mean = F(0)
    for (s, c, b, y), t in P.items():
        rho = sy[s, y]/ps[s]
        ratios = [q[s, j, b[j]][y]/rho for j in range(k)]
        theta = [sum(sb[j][s, a]/ps[s]*q[s, j, a][y]/rho for a in range(2))
                 for j in range(k)]
        G = sby[s, b, y]/sy[s, y]/math.prod(sb[j][s, b[j]]/ps[s] for j in range(k))
        Z = by[b, y]/y0[y]/math.prod(b0[j][b[j]] for j in range(k))
        ib = math.prod(sb[j][s, b[j]]/b0[j][b[j]]/ps[s] for j in range(k))
        iy = sy[s, y]/y0[y]/ps[s]
        i = sby[s, b, y]/by[b, y]/ps[s]
        J = E[c][s]/ps[s]
        assert G == Z*i/iy/ib
        balance += t*math.prod((1+u)/(1+v) for u, v in zip(ratios, theta))/G
        code += t*i/J
        mean += t*sum(theta)/k
    assert balance == code == mean == 1
    return len(P)


def kernel_checks():
    rng = Random(191)
    prefixes = alarms = count = 0
    for k in range(2, 6):
        for _ in range(4):
            p = bridges(rng, k)
            n, a = first_and_prefix(p, k)
            prefixes += n
            alarms += a
            count += random_code(p, k, rng)
    assert alarms > 0
    print('Exact positive bridges', prefixes, 'prefixes,', alarms,
          'individual crossings,', count, 'random-code atoms')


def fxi_example():
    # Complete two by two grid, including every pad and every refresh, normalized by row.
    n, k, lam = 2, 2, F(3, 5)
    u = F(15, 16)
    full = tuple(product(range(n), repeat=k))
    order = ((0, 0), (0, 1), (1, 0), (1, 1))
    total = hits = 0
    for sign in (1, -1):
        cells = defaultdict(F)
        for d in product(range(n), repeat=5):
            p = (1+sign*lam*(-1)**d[-1])/n
            p *= math.prod((u*(d[j] == d[j-1])+(1-u)/n) for j in range(1, 5))
            for ha, hb in product(full, repeat=2):
                H = (ha, hb)
                V = tuple(tuple(H[a][b]^d[1+order.index((a, b))] for a in range(2))
                          for b in range(2))
                cells[H, V, d[0]] += p/n**4
                total += 1
        assert len(cells) == n**9 and min(cells.values()) > 0 and sum(cells.values()) == 1
        for rev in (False, True):
            rows = defaultdict(F)
            for (H, V, y), mass in cells.items():
                c, b = (V[-1], H) if rev else (H[-1], V)
                rows[c, b, y] += mass
            by = marginal(rows, lambda c, b, y: (b, y))
            cy = marginal(rows, lambda c, b, y: (c, y))
            cb = marginal(rows, lambda c, b, y: (c, b))
            for (c, b, y), p in rows.items():
                sigma = (1+sign*lam*u**4*(-1)**y)/n
                assert by[b, y] == sigma/n**4 and cy[c, y] == sigma/n**2
                r = 2 if rev else 3
                decoded = c[0]^b[0][-1]
                pred = u**r*(y == decoded)+(1-u**r)/n
                assert p == cb[c, b]*pred
                hits += 1
    print('Full positive pad table', total, 'states,', hits, 'two-way conditional densities')


def characters():
    count = 0
    for d in range(1, 7):
        n = 2**d
        lam = F(3, 4)
        chi = lambda j, v: (-1)**((j*(2) & v).bit_count()+(v & 1))
        signed = [sum(chi(j, y) for j in range(n//2)) for y in range(n)]
        assert sum(map(abs, signed)) == n
        # Each group element z occurs n times among the n^2 sums y+y'.
        tv = sum(abs(8*lam**2*signed[x^y]) for x, y in product(range(n), repeat=2))/n**2
        assert tv == 8*lam**2
        assert n*n*F(1, n)**2 == 1
        count += n**2
    for k, n in product((2, 4, 8, 16, 64), (4, 32, 1024)):
        u = 1-F(1, 4*k*k)
        assert u**(k*k) >= F(3, 4)
        log_n = math.log(n)
        for ell in range(k+1):
            # Exact message and remaining clipped losses on a no-refresh path.
            for side in (1, -1):
                sig = (1+side*F(1, 2)*u**(k*k))/n
                model = float(u**(k*k)+(1-u**(k*k))/n)
                loss = min(log_n, max(0, math.log(model/float(sig))))
                assert ell*log_n+(k-ell)*loss >= k*(log_n-math.log(2))-1e-10
    print('Walsh norms', count, 'cells, pad rate and clipped costs')


def full_messages():
    # A finite S can read the complete data, including Y. Some conditional cells vanish.
    xs = tuple(product(range(2), repeat=3))
    strict = atoms = 0
    for mask in range(256):
        encode = {v: (mask >> i) & 1 for i, v in enumerate(xs)}
        p = {(encode[v], *v): F(1, 8) for v in xs}
        ps = tables(p, lambda s, y, a, b: s)
        sy = tables(p, lambda s, y, a, b: (s, y))
        sb = [tables(p, lambda s, y, a, b: (s, (a, b)[j])) for j in range(2)]
        score = F(0)
        for (s, y, a, b), t in p.items():
            G = t/sy[s, y]/math.prod(sb[j][s, v]/ps[s] for j, v in enumerate((a, b)))
            leak = (2*sy[s, y]/ps[s])*math.prod(2*sb[j][s, v]/ps[s]
                                                for j, v in enumerate((a, b)))
            assert G*leak == 1/ps[s]
            for_j = F(1)
            for j, v in enumerate((a, b)):
                u = F(y == (v ^ s))*ps[s]/sy[s, y]
                theta = sb[j][s, y ^ s]/sy[s, y]
                for_j *= (1+u)/(1+theta)
            score += t*for_j/G
            atoms += 1
        assert 0 < score <= 1
        strict += (score < 1)
    assert strict > 0
    # Uniform 16 by 16 centres avoid both outer time slices and have positive gaps.
    centers = [(F(2*j+1, 32), F(2*l+1, 32)) for j, l in product(range(16), repeat=2)]
    assert sum(t < F(1, 8) for t, _ in centers) == 32
    assert sum(t > F(1, 8) for t, _ in centers) == 224
    assert min(abs(t-b) for t, _ in centers for b in (0, F(1, 8), 1)) == F(1, 32)
    print('All full one-bit encoders', atoms, 'atoms,', strict, 'strict cases, 256 rooms')


def scalar_checks():
    rng = Random(93191)
    for _ in range(5000):
        t = rng.uniform(1, 200)
        k = rng.randrange(2, 500)
        gamma = rng.uniform(.1, .95)
        c = rng.uniform(0, 2)
        m = rng.randrange(k+1)
        tol = rng.uniform(0, 1.5)
        loss = m*gamma*t+(k-m)*t
        info = k*(t-c)-loss+tol
        assert m/k <= (c+info/k)/((1-gamma)*t)+1e-10
        r = rng.uniform(0, .49)
        A = [rng.uniform(0, 4) for _ in range(4)]
        a = max(A)+(1-r)*A[-1]
        assert all(x+(1-r)*A[-1] <= a for x in A)
        h, w = 1+k/256, 1/32
        assert (k+1)*w+k/256+w+2+h == 2*w+3+k*(w+2/256)
        v = rng.uniform(-.3, .3)
        assert abs(math.exp(h*v)-1-h*v) <= .5*h*h*v*v*math.exp(h*max(0, v))+1e-12
    for z in (2**18, 2**21, 2**27, 2**30):
        k = int(.125*z**(1/3))
        assert k**4 <= k*z/64 and k**3 <= z/64
    print('Budget and actual-gap checks', 5000)


def physics():
    a, b = (1/math.tanh(math.pi*j/32) for j in (1, 3))
    r = 4*a*b/(a+b)**2
    assert 0 < r**3 < r < 1 and F(4, 3)**3 == F(64, 27)
    for n in (1024, 4096, 16384):
        e = [2*n*math.asinh(math.sin(math.pi/(n*ratio))) for ratio in (1, 8, 128)]
        assert e[0] > e[1] > e[2] and 2*math.pi-e[0] < .0001 and e[-1] < .05
        assert n/n**2 == 1/n and 4*math.sin(math.pi/n)**2*math.log(n) < .001
    assert 4*math.pi < 32 and abs(8*math.sin(math.pi/4)**2-4) < 1e-12
    assert 2-40*F(1, 20) == 0
    for u, v in product((F(1), F(1, 4), F(1, 9)), repeat=2):
        assert (u+3*v)*(u**3+3*v**3)-(u*u+3*v*v)**2 == 3*u*v*(u-v)**2
    print('Compact, Maxwell, conformal, critical and UV checks', round(r, 7), round(r**3, 7))


def docs():
    md = (HERE/'README.md').read_text()
    tags = re.findall(r'\\tag\{FXI(\d+)\}', md)
    assert tags == list(map(str, range(1, 35)))
    for left, right in [(r'\[', r'\]'), (r'\(', r'\)'), ('{', '}')]:
        assert md.count(left) == md.count(right), (left, md.count(left), md.count(right))
    for expr in re.findall(r'\\\[(.*?)\\\]', md, re.S):
        stack = []
        assert expr.count('{') == expr.count('}')
        for op, env in re.findall(r'\\(begin|end)\{([^}]+)\}', expr):
            if op == 'begin':
                stack.append(env)
            else:
                assert stack.pop() == env
        assert not stack
    for path in re.findall(r'\]\(([^)]+)\)', md):
        assert (HERE/path).is_file(), path
    print('README', len(tags), 'ordered equations, balanced delimiters and links')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--lean', action='store_true')
    args = parser.parse_args()
    geometry()
    kernel_checks()
    fxi_example()
    characters()
    full_messages()
    scalar_checks()
    physics()
    docs()
    if args.lean:
        lean()


if __name__ == '__main__':
    main()
