"""Offline exact tests for JUN. No simulation or writes to the libraries."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product, permutations
from pathlib import Path
import os
import re
import subprocess
import sys


def lean():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / "VerifiedCore"
    release = (core / "lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    libs = sorted((core / ".lake" / "packages").glob("*/.lake/build/lib/lean"))
    if not libs:
        raise RuntimeError("Mathlib cache required for --lean")
    path = here / "Audit.lean"
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    proc = subprocess.run(["elan", "run", release, "lean", "-j2",
                           "-DwarningAsError=true", str(path)],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, env=env)
    print(proc.stdout, end="")
    proc.check_returncode()
    results = re.findall(r"'Junction253\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, "") for name in re.findall(
        r"'Junction253\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 39
    assert sorted(n for n, _ in results) == sorted(re.findall(
        r"^theorem (\w+)", path.read_text(), flags=re.MULTILINE))
    assert all(not a or set(a.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, a in results)


def gram():
    """Expand the direct-sum covariance and its two copies at a fixed true base."""
    arms = tuple(range(4))
    pairs = tuple(product(arms, repeat=2))
    rows = projections = tails = 0
    for seed in range(1, 19):
        weights = [1+(seed*(i+3)+i*i) % 13 for i in arms]
        p = [F(a, sum(weights)) for a in weights]
        n = 2 + seed % 3
        labels = [(i+seed) % 2 for i in arms]
        s = [[labels[i]-labels[j] for j in arms] for i in arms]
        mass = sum(p[i]*p[j]*s[i][j]**2 for i, j in pairs)
        sub = sum(p[j]*sum(p[i]*s[i][j] for i in arms)**2 for j in arms)
        assert mass == 2*sub > 0
        for power in (1, 2, 3):
            values = [(j, b) for j in range(n) for b in (0, 1)]
            bval = [[(i >> (j % 2)) & 1 for i in arms] for j in range(n)]
            nu = {v: F((1+v[0]+power) if v[1] else 2, 3+v[0]+power) for v in values}
            actual = {(j, b): sum(p[i] for i in arms if bval[j][i] == b)
                      for j, b in values}
            h = {(u, j, b): ((u*u+u*(j+power)+seed*b+u*b) % 3)-1
                 for u in arms for j, b in values}
            mean = {v: sum(p[u]*h[u, *v] for u in arms) for v in values}
            z = {(u, v): sum(nu[w]*h[u, *w]*h[v, *w] for w in values)/n
                 for u, v in pairs}
            zmean = sum(p[u]*p[v]*z[u, v] for u, v in pairs)
            zcentered = {(u, v): sum(nu[w]*(h[u, *w]-mean[w])*(h[v, *w]-mean[w])
                                     for w in values)/n for u, v in pairs}
            lhs = sum(p[u]*p[v]*zcentered[u, v]**2 for u, v in pairs)
            assert lhs <= sum(p[u]*p[v]*(z[u, v]-zmean)**2 for u, v in pairs)
            blocks = {}
            for v, w in product(values, repeat=2):
                cov = sum(p[u]*h[u, *v]*h[u, *w] for u in arms)-mean[v]*mean[w]
                blocks[v, w] = cov
            assert lhs == sum(nu[v]*nu[w]*c*c for (v, w), c in blocks.items())/(n*n)
            rows += len(blocks)
            for cut in (F(1, 2), F(1), F(2), F(3)):
                for a, b in permutations(range(n), 2):
                    joint = defaultdict(F)
                    for i in arms:
                        joint[(a, bval[a][i]), (b, bval[b][i])] += p[i]
                    true = sum(w*blocks[v, z] for (v, z), w in joint.items())
                    high = sum(w for (v, z), w in joint.items() if w > cut*nu[v]*nu[z])
                    energy = sum(nu[v]*nu[w]*val*val for (v, w), val in blocks.items()
                                 if v[0] == a and w[0] == b)
                    assert max(abs(true)-high, F(0))**2 <= cut*energy
                    tails += 1
                # Absorb the square root of the reference into its inner-product weight.
                g = [F((i+seed+power) % 5 - 2) for i in arms]
                dg = {v: sum(p[i]*g[i] for i in arms if bval[v[0]][i] == v[1])
                      if actual[v] <= nu[v]*cut else F(0) for v in values}
                assert sum(dg[v]**2/nu[v] for v in values)/n <= cut*sum(
                    p[i]*g[i]**2 for i in arms)
                for u in arms:
                    result = sum(dg[w]*(h[u, *w]-mean[w]) for w in values)
                    direct = sum(p[i]*g[i]*(h[u, j, b]-mean[j, b]) for j, b in values
                                 for i in arms if bval[j][i] == b and actual[j, b] <= cut*nu[j, b])
                    assert result == direct
                    projections += 1
    return rows, tails, projections


def ratios():
    """Two rooms with strictly positive integer weights; all ratios by marginalizing."""
    tests = strict = 0
    def summation(fields, indices):
        out = defaultdict(int)
        for x, w in fields.items():
            out[tuple(x[i] for i in indices)] += w
        return out

    # Y=(c,d,u); each room has a middle m, a wall w and unobserved interior g.
    # Encode a two-bit wall by 0..3; the simultaneous central flip is w -> 3-w.
    rooms = list(product(range(2), range(4), range(2)))
    for level in (1, 2, 4, 7):
        records = {}
        def internal(c, m, w, g):
            return 3 + (2*w+1)*(1+g*c)+level*(m+2)*(2-g)
        for c, d, u in product(range(2), repeat=3):
            for (m, w, g), (n, v, h) in product(rooms, repeat=2):
                outside = (1+c+d+u+level*(1+m)*(1+u+v))*(3+2*w*n+v*m+u*w)
                val = outside*internal(c, m, w, g)*internal(d, n, v, h)
                records[c, d, u, m, w, g, n, v, h, min(w, 3-w), min(v, 3-v)] = val
        keys = [(0,), (1,), (0, 1), (0, 1, 2), (0, 3, 4, 5), (1, 6, 7, 8),
                (0, 1, 3, 4, 5, 6, 7, 8), (0, 1, 3, 6), (0, 1, 2, 3, 6),
                (0, 1, 3, 6, 4, 7), (0, 1, 2, 3, 6, 4, 7),
                (0, 1, 3, 6, 9, 10), (0, 1, 2, 3, 6, 9, 10),
                (0, 1, 3, 6, 9), (0, 1, 2, 3, 6, 9)]
        tables = [summation(records, key) for key in keys]
        for x, w in records.items():
            a, b, c, y, u, v, t, m, n, f, g, s, z, i, j = (
                table[tuple(x[p] for p in key)] for key, table in zip(keys, tables))
            local = F(u, a)*F(v, b)
            r = F(w, y)/local
            rx = F(t, c)/local
            rm = F(n, y)/F(m, c)
            rw = F(g, n)/F(f, m)
            assert r == rx*rm*rw
            q = F(z, n)/F(s, m)
            assert rw == q*(F(g, z)/F(f, s))
            assert q == (F(j, n)/F(i, m))*(F(z, j)/F(s, i))
            tests += 1
            strict += rw != q
    assert strict > 0
    return tests, strict


def tree():
    """Exact quaternion subgroup of SU(2), signed indices for 1,i,j,k."""
    mult = ((1, 2, 3, 4), (2, -1, 4, -3), (3, -4, -1, 2), (4, 3, -2, -1))
    group = tuple(range(1, 5))+tuple(range(-4, 0))
    def mul(a, b):
        return (1 if a*b > 0 else -1)*mult[abs(a)-1][abs(b)-1]
    def inv(a):
        return a if abs(a) == 1 else -a
    def act(a, g, h):
        return mul(mul(g, a), inv(h))
    for a, b, c in product(group, repeat=3):
        assert mul(a, inv(a)) == 1 and mul(a, mul(b, c)) == mul(mul(a, b), c)
    # Two time steps at two transverse sites, plus one internal transverse link.
    def reduced(x, y, u, v, z):
        return mul(x, y), mul(u, v), act(z, x, u)
    tests = 0
    for x, u, z, a, b in product(group, repeat=5):
        y, v = mul(z, x), mul(u, z)
        before = reduced(x, y, u, v, z)
        after = reduced(act(x, 1, a), act(y, a, 1),
                        act(u, 1, b), act(v, b, 1), act(z, a, b))
        assert before == after and before == reduced(1, before[0], 1, before[1], before[2])
        flip = reduced(x, -y, u, -v, z)
        assert flip == (-before[0], -before[1], before[2]) != before
        tests += 1
    return tests


def rank_test():
    """Signed outer sums, row truncation and high-density detection, all exact."""
    count = 0
    for n in range(2, 10):
        for j in range(1, 9):
            row = [F(1+(i+j) % 3) for i in range(n)]
            row[(j+1) % n] += n*n
            q = [[n*row[(a-b) % n]/sum(row) for b in range(n)] for a in range(n)]
            for r in range(1, n):
                approx = [[(q[a][b] if a < r else F((a+2)*(-1)**a, 3)*q[j % r][b])
                           for b in range(n)] for a in range(n)]
                norm = [max(F(1), sum(map(abs, vals))/n) for vals in approx]
                trunc = [[v/norm[a] for v in vals] for a, vals in enumerate(approx)]
                def dist(A, B):
                    return sum(abs(A[a][b]-B[a][b]) for a, b in product(range(n), repeat=2))/n**2
                error = dist(q, approx)
                assert dist(q, trunc) <= 2*error
                for t in range(1, n+1):
                    tail = sum((v for vals in q for v in vals if v > t), F(0))/n**2
                    assert tail <= 2*error+F(r, t)
                    count += 1
    return count


def affine():
    """A single arm can have small local likelihood and a high-rank comparison."""
    tests = gram_rows = conditional = 0
    for p in (3, 7, 11, 19, 23, 31, 43):
        sq = {i*i % p for i in range(1, p)}
        chi = [0]+[1 if i in sq else -1 for i in range(1, p)]
        assert len(sq)*2 == p-1
        sign = lambda v: chi[v % p]
        for u, v in product(range(p), repeat=2):
            assert sign(u-v) == -sign(v-u)
            assert sum(sign(u-k)*sign(v-k) for k in range(p)) == p*(u == v)-1
            gram_rows += 1
        for a in range(1, p):
            for u, v in product(range(p), repeat=2):
                assert sign(a*(u-v))*sign(a) == sign(u-v)
                tests += 1
        # Every off-diagonal ordered pair can come from each pair of distinct letters
        # via a unique affine map. A uniform multiplier conceals orientation.
        for v in (0, 1, p-1):
            letter = defaultdict(int)
            pair = set()
            for a, b in product(range(1, p), range(p)):
                letter[(a*v+b) % p, sign(a)] += 1
                pair.add(((a*v+b) % p, (a*(v+1)+b) % p))
            assert len(pair) == p*(p-1) and len(letter) == 2*p
            assert set(letter.values()) == {(p-1)//2}
            conditional += len(letter)
        assert F(1, p)/F(1, 2*p) == 2
        assert F(1, p)/F(1, 2*p)**2 == 4*p
    return tests, gram_rows, conditional


def calibration():
    """Recover exactly the chosen sign after a small, nonuniform confusion matrix."""
    runs = 0
    for n in (2, 3, 4, 5):
        ids = range(n)
        for step in range(1, 9):
            s = [F((i % 3)-1) for i in ids]
            mat = [[F((i+j+step) % 7+1, 32*n) if i != j else F(0) for j in ids]
                   for i in ids]
            for i in ids:
                mat[i][i] = 1-sum(mat[i])
            a = [row.copy()+[s[i]] for i, row in enumerate(mat)]
            for j in ids:
                a[j] = [v/a[j][j] for v in a[j]]
                for i in ids:
                    if i != j:
                        a[i] = [v-a[i][j]*w for v, w in zip(a[i], a[j])]
            v = [row[-1] for row in a]
            assert max(map(abs, v)) <= 2
            for i in ids:
                assert sum(mat[i][j]*v[j] for j in ids) == s[i]
                runs += 1
    return runs


def paired_bits():
    """Two quotient letters, each with its own sign. Check the likelihood bound."""
    count = 0
    for n, k in product(range(2, 7), range(1, 7)):
        cells = [(i, b) for i in range(n) for b in range(2)]
        p = {((i, b), (j, c)): 1+(i*j+k+2*b+5*c) % (k+2)
             for (i, b), (j, c) in product(cells, repeat=2)}
        total = sum(p.values())
        for x, y in product(cells, repeat=2):
            m = sum(p[x, t] for t in cells)
            n0 = sum(p[t, y] for t in cells)
            mu = sum(p[t, u] for t, u in p if t[0] == x[0])
            nu = sum(p[t, u] for t, u in p if u[0] == y[0])
            w = sum(p[t, u] for t, u in p if (t[0], u[0]) == (x[0], y[0]))
            assert F(total*p[x, y], m*n0) <= F(total*w, mu*nu)*F(mu, m)*F(nu, n0)
            count += 1
    return count


if __name__ == "__main__":
    print("JUN4–8,21 covariance blocks, likelihood cuts, projections", *gram())
    print("JUN9–12,16 exact density chains, changed after quotient", *ratios())
    print("JUN11 quaternion gauge changes", tree())
    print("JUN14–18 signed approximations and thresholds", rank_test())
    print("JUN26 affine identities, Gram entries, conditional letters", *affine())
    print("JUN20,27 exact calibrated rows, paired private signs", calibration(), paired_bits())
    if "--lean" in sys.argv:
        lean()

