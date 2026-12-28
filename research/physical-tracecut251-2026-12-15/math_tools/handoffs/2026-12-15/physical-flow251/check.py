"""Finite checks for FLO. No network, builds, sampling or data files."""
import argparse
import cmath
from fractions import Fraction as Q
from itertools import product
from math import factorial, pi, sin
import os
from pathlib import Path
import re
import subprocess


def lean():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / "VerifiedCore"
    version = (core / "lean-toolchain").read_text().strip()
    assert version == "leanprover/lean4:v4.32.0"
    libs = sorted((core / ".lake" / "packages").glob("*/.lake/build/lib/lean"))
    assert libs, "Existing Mathlib cache required"
    path = here / "Audit.lean"
    result = subprocess.run(
        ["elan", "run", version, "lean", "-j2", "-DwarningAsError=true", str(path)],
        text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
        env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))))
    print(result.stdout, end="")
    result.check_returncode()
    audited = re.findall(r"'Flow251\.(\w+)' depends on axioms: \[([^\]]+)\]", result.stdout)
    audited += [(name, "") for name in re.findall(
        r"'Flow251\.(\w+)' does not depend on any axioms", result.stdout)]
    expected = re.findall(r"^theorem (\w+)", path.read_text(), flags=re.MULTILINE)
    assert expected and sorted(expected) == sorted(name for name, _ in audited)
    for _, ax in audited:
        assert not ax or set(ax.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
    print("Lean declarations", len(expected))


def mesh():
    grids = crossed = 0
    for q in range(3, 24):
        for remainder in range(4*q):
            k = 512*q*q+remainder
            n, big = 16*q, k//q
            widths = [big]*(2*q-1)+[2*k-(2*q-1)*big]
            half = [w//4+(j < w % 4) for w in widths for j in range(4)]
            ticks = half+half[::-1]
            assert len(ticks) == n and sum(ticks) == 4*k
            assert 0 < max(ticks) < 2*min(ticks)
            assert sum(ticks[:12]) == 3*big
            assert 7*4*k <= 2*n*big <= 9*4*k
            for j in range(1, 2*q-1):
                for left, right in [(4*j, -4*(j+1)), (-4*j, 4*(j+1))]:
                    p = min((left-right) % n, (right-left) % n)
                    assert 12 <= p <= n//2
                    crossed += 1
            grids += 1
    return grids, crossed


def inner(x, y):
    return sum(a*b for a, b in zip(x, y))


def matvec(k, v):
    return tuple(inner(row, v) for row in k)


def matmul(a, b):
    return tuple(tuple(inner(row, col) for col in zip(*b)) for row in a)


def heat(d, stop, decay=0):
    if d == 2:
        modes = [(1, (1, 2)), ([Q(2, 3), Q(4, 5)][decay], (2, -1))]
    else:
        modes = [(1, (1, 2, 2)), ([Q(1, 2), Q(4, 5)][decay], (2, -1, 0)),
                 ([Q(1, 4), Q(3, 5)][decay], (2, 4, -5))]
    k = [tuple(tuple(sum(Q(a[i]*a[j], inner(a, a))*v**t for v, a in modes)
                     for j in range(d)) for i in range(d)) for t in range(stop+1)]
    assert all(x > 0 for row in k[1] for x in row)
    assert all(matmul(k[t-1], k[1]) == k[t] for t in range(1, stop+1))
    return k


def triple(k, n, a, b):
    """First coordinate is the single fixed slice. Joint and conditional product."""
    d = len(k[0])
    trace = sum(k[n][i][i] for i in range(d))
    p, r = {}, {}
    for x, u, v in product(range(d), repeat=3):
        p[x, u, v] = k[a][x][u]*k[b-a][u][v]*k[n-b][v][x]/trace
        r[x, u, v] = (k[a][x][u]*k[n-a][u][x]*k[b][x][v]*
                      k[n-b][v][x]/(trace*k[n][x][x]))
        assert p[x, u, v]/r[x, u, v] == (
            k[b-a][u][v]*k[n][x][x]/(k[n-a][u][x]*k[b][x][v]))
    assert sum(p.values()) == sum(r.values()) == 1
    return p, r


def transport():
    entries = tails = splits = 0
    for d, rate, n in product([2, 3], [0, 1], [13, 17]):
        k = heat(d, n, rate)
        p, r = triple(k, n, 3, 4)
        for length in range(5, n):
            for x, u, v, z in product(range(d), repeat=4):
                two = k[1][u][v]*k[length][x][z]/(k[length-3][u][z]*k[4][x][v])
                extra = k[length-3][u][z]*k[n][x][x]/(k[n-3][u][x]*k[length][x][z])
                assert p[x, u, v]/r[x, u, v] == two*extra
                splits += 1
        for a, b in product([2, 3], range(4, n-1)):
            po, ro = triple(k, n, a, b)
            for x, y, z in po:
                def kernel(u, v):
                    return (k[a][x][y]*k[3-a][y][u]/k[3][x][u] *
                            k[b-4][v][z]*k[n-b][z][x]/k[n-4][v][x])
                for source, target in [(p, po), (r, ro)]:
                    assert sum(source[x, u, v]*kernel(u, v)
                               for u, v in product(range(d), repeat=2)) == target[x, y, z]
                    entries += 1
            for t in [Q(6, 5), Q(3, 2), 2, 3, 6, 12, 30]:
                pos = sum(po[key] for key in po if po[key] > t*t*ro[key])
                neg = sum(po[key] for key in po if ro[key] > t*t*po[key])
                ref = sum(p[key] for key in p if p[key] > t*r[key])
                assert pos <= ref+Q(1, t) and neg <= Q(1, t*t)
                tails += 1
    return entries, tails, splits


def cuts():
    """Check the two-coordinate bound including singular antitone laws and ties."""
    checks = 0
    for d in [3, 7, 11, 21]:
        for noise, tie in product([0, 1, 5], [1, 2, 4]):
            w = {(i, j): noise*(1+i+2*j)+d**3*(i+j == d-1)
                 for i, j in product(range(d), repeat=2)}
            den = sum(w.values())
            row = [sum(w[i, j] for j in range(d)) for i in range(d)]
            col = [sum(w[i, j] for i in range(d)) for j in range(d)]
            mass = {(i, j): sum(val for (a, b), val in w.items()
                                if a//tie <= i//tie and b//tie <= j//tie) for i, j in w}
            for delta, m, cap in product([Q(1, 128), Q(1, 32), Q(1, 10)],
                                         [3, 7, 11, 17, 21], [1, 2, 3, 8, 32]):
                bad = sum(val for (i, j), val in w.items() if mass[i, j] < delta*den
                          and val*den <= cap*row[i]*col[j])
                assert Q(bad, den) <= m*delta+Q(cap, m)
                checks += 1
    return checks


def cyclic():
    """All binary paths. Square normalized kernels to keep square roots out."""
    rows = triples = cyclic_sums = 0
    for lengths in [[1]*6, [1]*8, [2, 3, 2, 2, 3, 2, 2, 2]]:
        n, period = len(lengths), sum(lengths)
        for rate in [0, 1]:
            k = heat(2, period, rate)
            for x in product(range(2), repeat=n):
                def weight(i, p):
                    a, b = x[i % n], x[(i+p) % n]
                    t = sum(lengths[(i+j) % n] for j in range(p))
                    return k[t][a][b]**2/(k[period][a][a]*k[period][b][b])
                b = [weight(i+1, n-1) for i in range(n)]
                total = 1
                for t in b:
                    total *= t
                residual = 1
                for i in range(n):
                    residual *= b[i]*b[(i+1) % n]**(n-2)*b[(i+2) % n]/total
                    direct = b[i]
                    t = lengths[i]
                    for p in range(2, n):
                        a, u, v = x[i], x[(i+p-1) % n], x[(i+p) % n]
                        h = lengths[(i+p-1) % n]
                        c = k[period-t-h][v][a]*k[period][u][u]/(
                            k[period-h][v][u]*k[period-t][u][a])
                        direct *= b[(i+p-1) % n]*c*c
                        assert direct == weight(i+p, n-p)
                        t += h
                        triples += 1
                    rows += 1
                assert residual == 1
                cyclic_sums += 1
    return rows, triples, cyclic_sums


def bridges():
    truncated = slopes = 0
    for d, rate, lengths in product([2, 3], [0, 1],
                                     [[1]*8, [2, 3, 2, 2, 3, 2, 2, 2]]):
        n, span = len(lengths), sum(lengths)
        k = heat(d, span, rate)
        for i, p in product(range(n), range(3, 1+n//2)):
            seq = (lengths*2)[i:i+p]
            a, b, t = seq[0], seq[-1], sum(seq)
            c = t-a-b
            def score(j, x, s):
                return k[j][x][s]/k[span-j][x][s]
            def row(j, x, s):
                return tuple(k[j][x][h] if score(j, x, h) <= score(j, x, s) else 0
                             for h in range(d))
            for x, y in product(range(d), repeat=2):
                ab = {(u, v): k[a][x][u]*k[c][u][v]*k[b][v][y]/k[t][x][y]
                      for u, v in product(range(d), repeat=2)}
                assert sum(ab.values()) == 1
                for u, v in ab:
                    pu = sum(ab[u, s] for s in range(d))
                    pv = sum(ab[s, v] for s in range(d))
                    assert ab[u, v]/(pu*pv) == k[c][u][v]*k[t][x][y]/(
                        k[a+c][x][v]*k[c+b][u][y])
                    left, right = row(a, x, u), row(b, y, v)
                    mass = sum(val for (l, r), val in ab.items() if left[l] and right[r])
                    both = inner(left, matvec(k[c], right))
                    assert both == mass*k[t][x][y]
                    lcap, rcap = score(a, x, u), score(b, y, v)
                    dx, dy = k[span][x][x], k[span][y][y]
                    for vec, j, diag, cap in [(left, a, dx, lcap), (right, b, dy, rcap)]:
                        assert inner(vec, vec) <= cap*diag
                        assert inner(vec, matvec(k[span-2*j], vec)) <= diag
                    truncated += 1
                    if p == 3:
                        assert (both**2/(dx*dy))**(span-a-b) <= (lcap*rcap)**(span-t)
                        slopes += 1
    return truncated, slopes


def propagation():
    rows = interp = 0
    for rate, tilt in product([0, 1], [Q(2, 3), 1, Q(3, 2)]):
        k = heat(3, 24, rate)
        def f(vec, w, t):
            return tilt**t*inner(vec, matvec(k[t], w))
        states = [v for v in product(range(2), repeat=3) if any(v)]
        for vec, w in product(states, repeat=2):
            for t in range(4, 25):
                for z in range(2, t+1, 2):
                    if 2*z < t:
                        continue
                    maxnorm = max(f(vec, vec, 2*z-t), f(w, w, 2*z-t))
                    assert f(vec, w, z)**2 <= f(vec, w, t)*maxnorm
                    rows += 1
    for n, num in product([48, 64, 80, 144], range(2, 25)):
        length = 3*n//4
        assert Q((16*num*length)**(num-1), factorial(num-1)) <= (100*n)**num
        for t in [1, 2, 6, n//4, n//2]:
            points = [t*(5/8+(i+0.5)/(4*num)) for i in range(num)]
            for u, v in product(points, [0.5, 1, 2, n/2, length-0.5]):
                a, b = pi*u/length, pi*v/length
                direct = abs((cmath.exp(1j*b)-cmath.exp(1j*a))/
                             (cmath.exp(1j*b)-cmath.exp(-1j*a)))
                assert abs(direct-abs(sin((b-a)/2))/sin((a+b)/2)) < 1.e-12
                assert abs((1-direct**2)-sin(a)*sin(b)/sin((a+b)/2)**2) < 1.e-12
                assert direct >= abs(v-u)/length-1.e-12 and direct**2 <= 1-1/length**2
                interp += 1
    return rows, interp


def swaps():
    n, count = 12, 0
    k = heat(2, n, 1)
    def density(x):
        val = Q(1)
        for i in range(n):
            val *= k[1][x[i-1]][x[i]]
        return val
    sums = [0, 0]
    for x in product(range(2), repeat=n):
        y = list(x)
        for j in range(2, n//2, 2):
            y[j], y[-j] = y[-j], y[j]
        ratio = Q(1)
        for j in range(1, n//2-1):
            a, b, c, d = x[j], x[j+1], x[-j], x[-j-1]
            ratio *= k[1][a][b]*k[1][c][d]/(k[1][a][d]*k[1][c][b])
            def info(l, r):
                return k[1][l][r]*k[n//2][x[0]][x[n//2]]/(
                    k[n//2-j][l][x[n//2]]*k[j+1][x[0]][r])
            assert info(a, b)*info(c, d)/(info(a, d)*info(c, b)) == (
                k[1][a][b]*k[1][c][d]/(k[1][a][d]*k[1][c][b]))
            count += 1
        p, swapped = density(x), density(y)
        assert p == swapped*ratio
        sums[0] += p
        sums[1] += swapped
    assert sums[0] == sums[1] == sum(k[n][i][i] for i in range(2))
    return count


def determinant(m):
    if len(m) == 1:
        return m[0][0]
    return sum((-1)**j*x*determinant([r[:j]+r[j+1:] for r in m[1:]])
               for j, x in enumerate(m[0]))


def finite_rank():
    rows = tails = active = 0
    for d, v in product([5, 8, 13], [Q(1, 2), Q(2, 3), Q(3, 4), Q(4, 5)]):
        states = range(d)
        period = 64
        def k(t, a, b):
            return (1-v**t)/d+(a == b)*v**t
        def trace(t):
            return 1+(d-1)*v**t
        z = trace(period)
        # Spectral projections onto the constant and, optionally, e0-e1.
        basis = [1, -1]+[0]*(d-2)
        for rank in [1, 2]:
            def approx(y, a, b):
                return Q(1, d)+(rank == 2)*v*basis[a]*basis[b]/2
            hs = trace(2*period-2)*(d-rank)*v**2/z**2
            error = sum(abs(k(1, a, b)-approx(0, a, b))*k(period-1, a, b)
                        for a, b in product(states, repeat=2))/z
            probs = {t: Q(0) for t in [2, 4, 6, 8, 10, 12, 16, 24, 32]}
            full_error = Q(0)
            for y in states:
                # Additional signed rank-one row fit, chosen after seeing y.
                def signed(a, b):
                    return Q((a-y)*(b+y-2), 2*d)
                w = {(a, b): k(1, y, a)*k(period-2, b, y)/z
                     for a, b in product(states, repeat=2)}
                p = {ab: weight*k(1, *ab) for ab, weight in w.items()}
                full_error += sum(weight*abs(k(1, a, b)-approx(y, a, b))
                                  for (a, b), weight in w.items())
                signed_error = sum(weight*abs(k(1, a, b)-signed(a, b))
                                   for (a, b), weight in w.items())
                assert sum(p.values()) == Q(1, d)
                row = [sum(p[a, b] for b in states) for a in states]
                col = [sum(p[a, b] for a in states) for b in states]
                for t in probs:
                    event = [(a, b) for (a, b), val in p.items()
                             if val > t*d*row[a]*col[b]]
                    mass = sum((p[ab] for ab in event), Q(0))
                    probs[t] += mass
                    assert signed_error >= mass-Q(1, d*t)
                    for b in states:
                        assert d*sum(row[a] for a, j in event if j == b)*t <= 1
                    rows += 1
            assert full_error == error and error**2 <= hs
            for t, p in probs.items():
                gap = max(0, p-Q(rank, t))
                assert error >= gap and hs >= gap**2
                tails += 1
                active += gap > 0
    assert active > 0
    return rows, tails, active


def precision(params):
    n = len(params)
    out = [[Q(0)]*n for _ in range(n)]
    for j, t in enumerate(params):
        k = (j+1) % n
        out[j][j] += t*t/(1-t*t)
        out[k][k] += 1/(1-t*t)
        out[j][k] -= t/(1-t*t)
        out[k][j] -= t/(1-t*t)
    return out


def gaussian():
    count = 0
    for v, q in product([Q(i, j) for j in range(2, 12) for i in range(1, j)],
                         range(3, 12)):
        rho = v**(4*q-3)
        k = precision([v, v**2, rho])
        alt = precision([v**2, v, rho])
        pair = precision([v**3, rho])
        mix = [[(k[i][j]+alt[i][j])/2 for j in range(3)] for i in range(3)]
        assert determinant(k) == determinant(alt)
        assert determinant(k) == (1-v**3*rho)**2/((1-v**2)*(1-v**4)*(1-rho**2))
        assert k[1][1] == alt[1][1] == (1-v**6)/((1-v**2)*(1-v**4))
        for i, j in product([0, 1], repeat=2):
            assert pair[i][j] == k[2*i][2*j]-k[2*i][1]*k[1][2*j]/k[1][1]
        a = v/(1+v+v*v)
        assert (k[1][2]-k[1][0])/k[1][1] == a
        sig = 2*(1-v**3)*(1-rho)/(1-v**3*rho)
        assert sig*determinant(pair) == pair[0][0]+pair[1][1]+2*pair[0][1]
        lam = a*a*sig*k[1][1]
        assert lam > 0 and determinant(mix)/determinant(k) == 1+lam/4
        count += 1
    return count


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    parser = argparse.ArgumentParser()
    parser.add_argument("--lean", action="store_true")
    args = parser.parse_args()
    for name, check in [("grids, cross-pair positions", mesh),
                        ("transported masses, tail checks, second-anchor splits", transport),
                        ("joint cut bounds", cuts),
                        ("rows, cocycles, cycles", cyclic),
                        ("truncated bridges, three-step inequalities", bridges),
                        ("positivity, strip geometry", propagation),
                        ("swapped edges", swaps),
                        ("signed row tests, spectral tests, positive gaps", finite_rank),
                        ("Gaussian precisions and affinities", gaussian)]:
        print(name, check(), flush=True)
    if args.lean:
        lean()
