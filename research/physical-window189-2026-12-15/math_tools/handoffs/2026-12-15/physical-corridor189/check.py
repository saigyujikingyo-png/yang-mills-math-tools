#!/usr/bin/env python3
"""NC1–42. Exact finite checks and numerical reference controls, no sampling."""
import argparse
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
from math import asinh, ceil, comb, cos, exp, factorial, pi, prod, sin, tanh
import os
from pathlib import Path
import re
import subprocess

HERE = Path(__file__).resolve().parent


def geometry():
    R, D = 8, Q(1, 128)
    count = 0
    for b in (Q(0), Q(1, 4), Q(8), Q(11), Q(16)):
        for length in {12*R*(1+2*b), Q(12*R*(1+4*R))}:
            assert length/12 >= 8
            u = length/6
            for w in (Q(1, 8), Q(1, 4), Q(3, 4), Q(255, 256)):
                positions = (-8*D, -D, Q(0), w/2, w, w+8*D)
                for s, t in product(positions, repeat=2):
                    for a, h in ((s, t), (0, t), (0, 0)):
                        mid = (length/4-a, -length/12+h, u, -u)
                        for i, j in combinations(mid, 2):
                            assert min(abs(i-j), length-abs(i-j)) > 5+w
                        count += 1
                    assert abs(s)+w/2 < R/2 and abs(t)+w/2 < R/2
                    if b >= R and length == 12*R*(1+2*b):
                        assert u % (1+2*b) == 0
                        assert b-2*w-16*D > 16*D
    layouts = 0
    for i, j, g1, g2 in product(range(1, 11), repeat=4):
        if i > j:
            continue
        src = set(range(i))
        wide = set(range(i+g1, i+g1+j))
        parked = {p+i+g1 for p in src}
        assert parked <= wide and not src & (parked | wide)
        assert min(wide) - max(src) > 1
        assert i+g1+j+g2 - max(wide) > 1
        layouts += 1
    print(f"Geometry   {count} event positions, {layouts} narrow-to-wide relocations")


def multiply(A, B):
    return tuple(tuple(sum(u*v for u, v in zip(row, col)) for col in zip(*B))
                 for row in A)


def transpose(A):
    return tuple(zip(*A))


def dot(A, B):
    return sum(u*v for a, b in zip(A, B) for u, v in zip(a, b))


def trace(A):
    return sum(row[i] for i, row in enumerate(A))


def kernel(r):
    return ((Q(1+r, 2), Q(1-r, 2)), (Q(1-r, 2), Q(1+r, 2)))


def bridges():
    count = 0
    S = (0, 1)
    edges = tuple(product(S, repeat=2))
    # Exact two-state bridges. Only the bounded insertion may be nonsymmetric.
    for r in (Q(1, 3), Q(2, 3), Q(6, 7)):
        W = kernel(r)
        assert multiply(W, W) == kernel(r*r)
        V = []
        for tags in product((-1, 1), repeat=4):
            f = dict(zip(edges, tags))
            G = tuple(tuple(W[x][y]*f[x, y] for y in S) for x in S)
            V.append(multiply(multiply(W, G), W))
        for a, b in product(V, repeat=2):
            assert dot(a, b) == trace(multiply(a, transpose(b)))
            diff = tuple(tuple(x-y for x, y in zip(row, col)) for row, col in zip(a, b))
            long = multiply(multiply(W, diff), kernel(r*r))
            assert dot(long, long) <= dot(diff, diff)
            for f in ((Q(1), Q(0)), (Q(3, 5), Q(4, 5))):
                P = tuple(tuple(x*y for y in f) for x in f)
                assert dot(P, P) == 1
                assert dot(P, diff)**2 <= dot(diff, diff)
            count += 1
    gaps = 0
    for r in (Q(1, 9), Q(3, 4), Q(9, 10)):
        W = kernel(r)
        for f in ((Q(1), Q(0)), (Q(3, 5), Q(4, 5)), (Q(5, 13), Q(12, 13))):
            P = tuple(tuple(x*y for y in f) for x in f)
            cost = sum(P[x][y]*abs(W[x][y]-P[x][y]) for x, y in edges)
            for bits in product(S, repeat=4):
                H = dict(zip(edges, bits))
                e2 = sum((W[x][y]*H[x, y]-P[x][y])**2 for x, y in edges)
                rem = cost-e2-abs(dot(P, W)-1)
                assert rem <= 0 or rem**2 <= 4*e2
                gaps += 1
            # Exact joint row and its rank-one replacement as full measures.
            for p, q in ((r, r), (r, r*r), (r*r, r**3)):
                L, R = kernel(p), kernel(q)
                shift = sum(f[x]*L[x][a]*abs(W[a][b]-P[a][b])*R[b][y]*f[y]
                            for x, a, b, y in product(S, repeat=4))
                alpha = {(x, a): f[x]*L[x][a]*f[a] for x, a in edges}
                beta = {(b, y): f[b]*R[b][y]*f[y] for b, y in edges}
                assert shift == sum(abs(f[x]*L[x][a]*W[a][b]*R[b][y]*f[y]
                                        -alpha[x, a]*beta[b, y])
                                    for x, a, b, y in product(S, repeat=4))
    print(f"Bridges    {count} reflected squares and extensions, {gaps} gap bounds")


def conv(a, b):
    out = defaultdict(Q)
    for i, x in a.items():
        for j, y in b.items():
            out[i+j] += x*y
    return dict(out)


def diff(m, step=1):
    return {j*step: (-1)**(m-j)*comb(m, j) for j in range(m+1)}


def midpoint():
    checks = 0
    for m, n in product(range(1, 7), range(1, 5)):
        atom = {j: Q(1, 2*n+1) for j in range(-n, n+1)}
        weights = {0: Q(1)}
        for _ in range(2*m):
            weights = conv(weights, atom)
        assert weights[0]*(4*m*n+1) >= 1
        lhs = defaultdict(Q)
        for i, wt in weights.items():
            for a, x in diff(m, 2).items():
                for b, y in diff(m, 2).items():
                    lhs[i+a, i+b] += wt*x*y
        rhs = defaultdict(Q)
        for q in range(m+1):
            order = 2*(m-q)
            wc = conv(weights, diff(order))
            assert sum(map(abs, wc.values())) <= Q(2, 2*n+1)**order
            for i, wt in wc.items():
                for d, coeff in diff(2*q).items():
                    x, y = i+d, i+2*q-d
                    rhs[x, y] += (-1)**q*comb(m, q)*wt*coeff
        # Test the bilinear identity coefficient by coefficient.
        assert sum(lhs.values()) == sum(rhs.values()) == 0
        for key in set(lhs) | set(rhs):
            assert lhs[key] == rhs[key]
            checks += 1
        assert sum(c*(-1)**i for i, c in diff(m, 2).items()) == 0
        assert abs(sum(c*(-1)**i for i, c in diff(m).items())) == 2**m
    print(f"Midpoint   {checks} exact coefficients, including zero and parity controls")


def series_mul(a, b, n):
    return [sum(a[k]*b[j-k] for k in range(j+1)) for j in range(n)]


def laurent():
    count = 0
    # V = sinh(qD), arcsinh(V) = qD. This is the real form of NC20.
    for q, m, n in product((4, 8, 2**14), range(2, 7), (9, 14, 19)):
        arc = [Q(0)]*n
        for j in range(1, n, 2):
            k = (j-1)//2
            arc[j] = Q((-1)**k*comb(2*k, k), j*4**k*q)
        sinh = [Q(0)]*n
        power = [Q(1)]+[Q(0)]*(n-1)
        for k in range(1, n):
            power = series_mul(power, arc, n)
            if k % 2:
                sinh = [u+2*v/factorial(k) for u, v in zip(sinh, power)]
        coeff = [Q(1)]+[Q(0)]*(n-1)
        for _ in range(m):
            coeff = series_mul(coeff, sinh, n)
        P = defaultdict(Q)
        for k, d in enumerate(coeff):
            for j in range(k+1):
                P[(2*j-k)*q] += d*Q(comb(k, j)*(-1)**(k-j), 2**k)
        assert sum(map(abs, P.values())) <= Q(4, q)**m
        assert sum(P.values()) == 0
        stencil = {2*j-m: (-1)**(m-j)*comb(m, j) for j in range(m+1)}
        for k in range(n):
            assert sum(c*j**k for j, c in P.items()) == sum(c*j**k for j, c in stencil.items())
            count += 1
    print(f"Laurent    {count} exact polynomial moments, signed-stencil bounds")


def interpolation():
    total = 0
    for m in range(2, 22):
        for k in range(1, m+1):
            nodes = tuple(range(k, k+m))
            coeff = {a: prod(Q(-b, a-b) for b in nodes if b != a) for a in nodes}
            assert sum(map(abs, coeff.values())) <= 32**m
            lhs = [Q(1)] + [Q(0)]*(k+m-1)
            for a, c in coeff.items():
                lhs[a] -= c
            rhs = [0]*(k+m)
            for j in range(k):
                for p, c in diff(m).items():
                    rhs[j+p] += (-1)**m*comb(j+m-1, m-1)*c
            assert lhs == rhs
            assert sum(comb(j+m-1, m-1) for j in range(k)) == comb(k+m-1, m)
            assert comb(k+m-1, m) <= 4**m
            total += len(lhs)
    R, D = 8, Q(1, 128)
    for m, g in product(range(2, 50), (Q(1, 2), Q(1, 7), Q(2, 97), Q(1, 4096))):
        h = g/(2**181*m)
        n = ceil(2**12*R*m/g)
        assert n*g/(2*R) >= 2048*m
        assert Q(R, 2**170) <= n*h
        assert 2*2**14*n*h <= D/2**143
        assert 2*m*h == g/2**180
    for r in range(1, 1000):
        for xi in (Q(1, 2), Q(4, 13), Q(32, 169)):
            # Floor of xi*log2(r)/13 by exact comparison of integers.
            p = (r**xi.numerator).bit_length()-1
            m = 2+p//(13*xi.denominator)
            assert 2**((m-2)*13*xi.denominator) <= r**xi.numerator
            assert 2**((m-1)*13*xi.denominator) > r**xi.numerator
    print(f"Extrapolate {total} identities, 192 scale tests and 2997 floor bounds")


def ranks_and_weights():
    count = 0
    for m in range(1, 7):
        n = 2**m
        char = [[(-1)**((i & j).bit_count()) for j in range(n)] for i in range(1, n)]
        for row in char:
            assert sum(row) == 0
        for x, y in product(range(n), repeat=2):
            assert sum(row[x]*row[y] for row in char) == n*(x == y)-1
            count += 1
        for xi in (Q(1, 4), Q(2, 5), Q(7, 8)):
            assert sum(abs(xi*v) for v in char[0])/(2*n) == xi/2
            assert xi**2*sum(abs(n*(x == y)-1) for x, y in product(range(n), repeat=2)) / (
                n*n*(n-1)) == 2*xi**2/n
    subsets = 0
    for n in range(2, 14):
        a = [Q((3*i+4) % (n+2), n*n) for i in range(n)]
        d = [Q(((i+1)**2+4) % (n+3), n+3) for i in range(n)]
        for r in range(1, n+1):
            for S in combinations(range(n), r):
                assert sum(a[i] for i in S)**2 <= r*sum(a[i]**2 for i in S)
                assert sum(d[i] for i in S)**2 <= r*sum(d[i]**2 for i in S)
                subsets += 1
        knots = sorted({Q(0), Q(1), *d})
        assert sum((b-u)*sum(ai for ai, di in zip(a, d) if di > u)
                   for u, b in zip(knots, knots[1:])) == sum(ai*di for ai, di in zip(a, d))
    print(f"Rows       {count} character matrix entries, {subsets} subset budgets")


def conditioning():
    # A=(C,a), B=(D,b). Check NC34–35 directly on positive 4 by 4 tables.
    count = 0
    pairs = tuple(product(range(4), repeat=2))
    blocks = tuple(product((0, 2), repeat=2))
    # lcm(4,5,6,7,8), the possible two-by-two block totals.
    L = 840
    for cells in product((1, 2), repeat=16):
        total = sum(cells)
        rows = [sum(cells[i:i+4]) for i in range(0, 16, 4)]
        cols = [sum(cells[j::4]) for j in range(4)]
        # Each TV below is multiplied by 2 * total^2.
        full = sum(abs(total*cells[4*i+j]-rows[i]*cols[j]) for i, j in pairs)
        marginal = 0
        local = 0
        for i, j in blocks:
            k = 4*i+j
            a, b, c, d = cells[k], cells[k+1], cells[k+4], cells[k+5]
            mass = a+b+c+d
            marginal += abs(total*mass - (rows[i]+rows[i+1])*(cols[j]+cols[j+1]))
            local += 4*total*abs(a*d-b*c)*(L//mass)
        assert marginal <= full
        assert local <= 6*L*full
        # Reveal C only and average TV(P(B|C),P(B)) under the actual C law.
        single = sum(abs(total*(cells[4*i+j]+cells[4*i+4+j])
                         -(rows[i]+rows[i+1])*cols[j])
                     for i, j in product((0, 2), range(4)))
        assert single <= full
        count += 1
    # A common seed may select different pairs. The seed stays conditioned on.
    # Compare every pair of positive 2 by 2 rows, clearing denominators exactly.
    choices = tuple(product((1, 2, 3), repeat=4))
    for row, ref in product(choices, repeat=2):
        p, q = sum(row), sum(ref)
        delta = sum(abs(q*x-p*y) for x, y in zip(row, ref))
        left = abs(row[0]*row[3]-row[1]*row[2])
        right = abs(ref[0]*ref[3]-ref[1]*ref[2])
        assert 4*q*q*left <= 4*p*p*right+3*p*q*delta
    print(f"Condition  {count} local reveals, {len(choices)**2} comparisons of rows")


def changing_lengths():
    edges = tuple(product((0, 1), repeat=2))
    count = 0
    for t, a, s in product((Q(1, 4), Q(2, 5), Q(7, 9), Q(9, 10)), repeat=3):
        T, A, S = kernel(t), kernel(a), kernel(s)
        for vals in product((Q(0), Q(1, 3), Q(1)), repeat=4):
            H = tuple(tuple(A[i][j]*vals[2*i+j] for j in range(2)) for i in range(2))
            h = dot(H, H)
            old = dot(H, S)
            assert h <= dot(H, A)
            for rel, raw in ((h, A), (dot(H, T), T)):
                e = sum((raw[i][j]-S[i][j])**2 for i, j in edges)
                assert rel <= old or (rel-old)**2 <= e*h
                assert rel <= 2*old+e+sum((A[i][j]-S[i][j])**2 for i, j in edges)
            count += 1
    layouts = 0
    for g in (Q(1, 65536), Q(1, 64), Q(1, 8), Q(1, 2)):
        for w in (Q(1, 2**20), Q(1, 8), Q(3, 4), Q(65535, 65536)):
            v = min(g, 1-w)
            omega = max(w, g)
            J = 4+ceil(2**180*omega/g)
            assert 0 < v <= omega and v <= 1-omega
            assert J*v <= 2**180+5
            assert 2**10*(J*v**3) <= 2**191
            net = ceil(64/v)
            assert v/128 <= Q(1, net) <= v/64
            assert g-2*Q(1, net) >= g/2
            assert w+2*Q(1, net) <= w+v/4
            assert min(g/2, 1-w-v/4) >= v/2
            assert 3*net**6*(1/g)**3 <= 3*128**6/v**9
            layouts += 1
    trees = 0
    for parts in product(range(1, 5), repeat=4):
        leaves = sum(parts)
        splits = len(parts)-1+sum(k-1 for k in parts)
        assert splits == leaves-1 and leaves <= 4**2
        trees += 1
    print(f"Changing   {count} arc replacements, {layouts} shrinking layouts, {trees} trees")


def controls():
    a, b = (1/tanh(pi*s/32) for s in (1, 3))
    ratio = 4*a*b/(a+b)**2
    assert 0 < ratio**3 < ratio < 1
    assert Q(4, 3)**3 == Q(64, 27)
    n = 256
    ev = []
    for k in (1, 2, 8, 32, 128):
        d = 4*sin(pi/(k*n))**2
        E = 2*n*asinh(sin(pi/(k*n)))
        R = (2/d)/sum((1+cos(pi*j/2))/(d+4*sin(pi*j/n)**2) for j in range(n))
        ev.append((E, R))
    assert abs(ev[0][0]-2*pi)<.001 and ev[0][1] <= 2/3 and 4*pi<32
    assert ev[-1][0]<.05 and ev[-1][1]>.9999
    assert 2-40*Q(1, 20) == 0
    for q in (Q(1, 5), Q(1, 2), Q(8, 9)):
        assert (1+3*q)*(1+3*q**3)-(1+3*q**2)**2 == 3*q*(1-q)**2 > 0
    assert tanh(1)**16<tanh(1)**4 and 0 < Q(1, 64) < Q(1, 16)
    assert abs(8*sin(pi/4)**2-4)<1e-14
    X, Y, u, v = 2*exp(-1), 3*exp(-4), 1, 4
    assert abs((X+Y)*(X*u*u+Y*v*v)-(X*u+Y*v)**2-X*Y*(u-v)**2)<1e-13
    print(f"Controls   U(1) {ratio:.6f}/{ratio**3:.6f}, Maxwell {ev[0]} to {ev[-1]}, BZ, thermal, Ising, UV")


def audit():
    doc = (HERE/"README.md").read_text()
    tags = re.findall(r"\\tag\{NC(\d+)\}", doc)
    assert tags == list(map(str, range(1, 43))), tags
    for a, b in ((r"\(", r"\)"), (r"\[", r"\]"), (r"\begin{", r"\end{")):
        assert doc.count(a) == doc.count(b), (a, b, doc.count(a), doc.count(b))
    links = re.findall(r"\]\(([^)]+)\)", doc)
    assert all((HERE/x.split("#")[0]).is_file() for x in links)
    lean = (HERE/"Audit.lean").read_text()
    names = re.findall(r"^theorem (\w+)", lean, re.M)
    assert not re.search(r"\b(axiom|unsafe|native_decide|admit|sorry)\b", lean)
    assert names == re.findall(r"^#print axioms Corridor189\.(\w+)", lean, re.M)
    assert len(names) == len(set(names)) > 0
    print(f"Audit      {len(tags)} displays, {len(links)} links, {len(names)} declarations")
    return names


def run_lean(names):
    core = HERE.parents[3]/"VerifiedCore"
    tc = (core/"lean-toolchain").read_text().strip()
    assert tc == "leanprover/lean4:v4.32.0"
    packages = sorted((core/".lake"/"packages").glob("*/.lake/build/lib/lean"))
    assert any("mathlib" in str(p) for p in packages)
    p = subprocess.run(["elan", "run", tc, "lean", "-j2", "-DwarningAsError=true", "Audit.lean"],
                       cwd=HERE, env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, packages))),
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if p.returncode:
        print(p.stdout)
        p.check_returncode()
    deps = re.findall(r"'Corridor189\.(\w+)' depends on axioms: \[([^\]]+)\]", p.stdout)
    deps += [(n, "") for n in re.findall(r"'Corridor189\.(\w+)' does not depend on any axioms", p.stdout)]
    assert sorted(n for n, _ in deps) == sorted(names)
    assert all(not dep or set(dep.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, dep in deps)
    assert "warning:" not in p.stdout
    print(f"Lean       4.32, {len(names)} declarations, standard axioms only, zero warnings")


def main():
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lean", action="store_true")
    args = parser.parse_args()
    names = audit()
    for check in (geometry, bridges, midpoint, laurent, interpolation, ranks_and_weights,
                  conditioning, changing_lengths, controls):
        check()
    if args.lean:
        run_lean(names)


if __name__ == "__main__":
    main()
