"""Exact finite tests for the folded Wilson reports NH1–34."""
from __future__ import annotations

import argparse
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import asinh, cos, fsum, log, pi, prod, sin, tanh
import json
import os
from pathlib import Path
import random
import re
import subprocess
import sys


ROOT = Path(__file__).resolve().parent
C = tuple(range(8))
AXES = tuple(range(1, 8))


def rational(x):
    if type(x) not in (int, str, Q):
        raise ValueError("Use integers and rational strings")
    return Q(x)


def normalized(row):
    row = tuple(map(rational, row))
    if not row or min(row) < 0 or not sum(row):
        raise ValueError("Positive total and nonnegative weights required")
    return tuple(v/sum(row) for v in row)


def dot(x, y):
    return sum((a*b for a, b in zip(x, y, strict=True)), Q(0))


def matrix(x, y):
    return tuple(tuple(dot(a, b) for b in y) for a in x)


def matmul(x, y):
    return matrix(x, tuple(zip(*y, strict=True)))


def vprod(x, y):
    return tuple(a*b for a in x for b in y)


def expectation(p, z):
    return dot(p, tuple(dot(p, row) for row in z))


def entrywise(x, y):
    return tuple(tuple(a*b for a, b in zip(u, v, strict=True))
                 for u, v in zip(x, y, strict=True))


def energy(p, z):
    return expectation(p, entrywise(z, z))


def double_center(p, z):
    rows = tuple(dot(p, u) for u in z)
    cols = tuple(dot(p, u) for u in zip(*z))
    mean = dot(p, rows)
    return tuple(tuple(t-r-c+mean for t, c in zip(u, cols)) for u, r in zip(z, rows))


def moments(p, x):
    return tuple(sum(t*a*b for t, a, b in zip(p, u, v))
                 for u in zip(*x) for v in zip(*x))


def gram_report(p, x, y):
    p = normalized(p)
    x, y = (tuple(tuple(map(rational, row)) for row in m) for m in (x, y))
    if not len(p) == len(x) == len(y) or not x[0] or any(
            len(row) != len(x[0]) or dot(row, row) > 1 for row in (*x, *y)):
        raise ValueError("Give two equal-shaped arrays of unit-ball vectors")
    a, b, k = matrix(x, x), matrix(y, y), matrix(x, y)
    x2, y2 = moments(p, x), moments(p, y)
    assert energy(p, k) == dot(x2, y2)
    assert energy(p, a) == dot(x2, x2) and energy(p, b) == dot(y2, y2)
    assert energy(p, k)**2 <= energy(p, a)*energy(p, b)
    assert energy(p, a)+energy(p, b)-2*energy(p, k) == sum(
        (u-v)**2 for u, v in zip(x2, y2))
    assert expectation(p, entrywise(a, b)) == sum(dot(p, row)**2 for row in zip(
        *(vprod(u, v) for u, v in zip(x, y))))
    da, db = (energy(p, double_center(p, m)) for m in (a, b))
    for d, z in ((da, a), (db, b)):
        assert d <= energy(p, z)-expectation(p, z)**2
    var = energy(p, k)-expectation(p, k)**2
    assert var >= 0 and max(Q(0), var*var-da-db)**2 <= 4*da*db
    return {"cross_square": energy(p, k), "left_square": energy(p, a),
            "right_square": energy(p, b), "variance": var,
            "centered_left_square": da, "centered_right_square": db}


def gram_cases():
    rng = random.Random(180)
    for n, d in product(range(2, 6), range(1, 4)):
        for _ in range(3):
            p = normalized([rng.randint(1, 9) for _ in range(n)])
            x, y = [tuple(tuple(Q(rng.randint(-4, 4), 4*d) for _ in range(d))
                          for _ in p) for _ in range(2)]
            gram_report(p, x, y)
            xx, yy, xy = (tuple(vprod(a, b) for a, b in zip(left, right))
                          for left, right in ((x, x), (y, y), (x, y)))
            gram_report(p, xx, xy)
            gram_report(p, xy, yy)
            k, a = matrix(x, y), matrix(x, x)
            assert matrix(xx, xy) == entrywise(k, a)
            assert matrix(xy, yy) == entrywise(k, matrix(y, y))
            d2 = energy(p, double_center(p, entrywise(a, a)))
            for u, v in product(range(n), repeat=2):
                columns = [z[u]*z[v] for z in k]
                variance = dot(p, [t*t for t in columns])-dot(p, columns)**2
                assert variance**2 <= d2
    print("NH11–14   108 rational Gram tests, tensor products and rectangular variances")


def sign(m, n):
    return -1 if (m & n).bit_count() % 2 else 1


def projected_rows():
    # Bit 0 is j. Flip in either half. Other bits flip simultaneously.
    def label(x, y):
        return ((x ^ y) & 1) | (x & 2) | (y & 4)

    def report(t):
        return [(Q(((x+2)*(t+2)) % 11 - 5, 8), Q((x*x+3*t) % 9-4, 8))
                for x in C]

    def rows(f, g):
        return tuple(sum(dot(f[x], g[y]) for x in C for y in C
                         if label(x, y) == a)/8 for a in C)

    def coeff(f, g, mask):
        return sum(t*sign(mask, a) for a, t in enumerate(rows(f, g)))/8

    def projected(f, m, right):
        return [tuple((u+sign(m, 1)*v)*(sign(m, c) if right else 1)/4
                      for c in (0, 2, 4, 6)
                      for u, v in zip(f[x ^ c], f[x ^ c ^ 1])) for x in C]

    for m in C:
        f, g = report(1), report(3)
        phi, psi = projected(f, m, False), projected(g, m, True)
        for x, y, i, j, r in ((phi, psi, f, g, m), (phi, phi, f, f, m & 1),
                             (psi, psi, g, g, m & 1)):
            q = coeff(i, j, r)
            assert rows(x, y) == tuple(q*sign(r, a) for a in C)
    print("NH7–9     8 characters, 3 conditioned kernels, two separate j flips")


def is_space(s):
    return 0 in s and all((a ^ b) in s for a in s for b in s)


def subgroup_list():
    return [s for mask in range(128)
            if is_space(s := frozenset([0]+[a for a in AXES if mask >> (a-1) & 1]))]


def classes(s):
    return sorted({tuple(sorted(t ^ a for t in s)) for a in AXES if a not in s})


def price(stabilizer, costs):
    if any(type(a) is not int or a not in C for a in stabilizer):
        raise ValueError("Stabilizer elements are integers 0..7")
    s = frozenset(stabilizer)
    weights = tuple(map(rational, costs))
    if not is_space(s) or len(weights) != 7 or min(weights) < 0:
        raise ValueError("Use a subgroup and seven nonnegative costs")
    z = dict(zip(AXES, weights))
    cosets = classes(s)
    options = [(z[a], {a: Q(1)}) for a in s if a]
    cheap = sorted((min((z[a], a) for a in h) for h in cosets))
    for m in range(2, len(cheap)+1):
        options.append((sum(b for b, _ in cheap[:m])/(m-1),
                        {a: Q(1, m-1) for _, a in cheap[:m]}))
    opt, certificate = min(options, key=lambda x: x[0])
    # Dual certificate. The final variable corresponds to leaving this orbit.
    dual = [max(Q(0), opt-min(z[a] for a in h)) for h in cosets]
    dual.append(opt-sum(dual))
    assert min(dual) >= 0 and sum(dual) == opt
    assert sum(z[a]*w for a, w in certificate.items()) == opt
    for h in cosets+[()]:
        assert sum(w for a, w in certificate.items() if a not in h) >= 1
    for a in AXES:
        assert sum(w for h, w in zip(cosets+[()], dual) if a not in h) <= z[a]
    return {"cost": opt, "weights": [certificate.get(a, Q(0)) for a in AXES],
            "nontrivial_cosets": cosets, "dual_including_exit": dual}


def check_prices():
    spaces = subgroup_list()
    assert len(spaces) == 16
    tests = 0
    for s in spaces:
        parts = classes(s)
        for h in parts:
            assert len(h) in (1, 2, 4)
            if len(s) <= 2:
                assert not all(axis in h for axis in (1, 2, 4))
            if len(s) == 1:
                assert len(set((1, 2, 4)).intersection(h)) <= 1
        for weights in product((0, 1), repeat=7):
            price(s, weights)
            tests += 1
        for n in range(9):
            row = [(n+a*a+3*a*n) % 19 for a in AXES]
            ans = price(s, row)
            missed = len(s) if len(s) < 8 else 0
            assert ans["cost"] <= Q(sum(row), 7-missed)
            tests += 1
    assert [Q(7-j, 14) for j in (4, 2, 1)] == [Q(3, 14), Q(5, 14), Q(3, 7)]
    assert 2*(Q(1, 4)-Q(1, 10))/3 == Q(1, 10)
    print(f"NH29–30   {tests} primal/dual certificates, 16 stabilizers, 7 leak choices")


def eighths():
    # [t] represented by 0, four singleton indicators, three 2+2 partitions.
    for denominator in range(1, 13):
        for i, j in product(range(denominator+1), repeat=2):
            if i+j > denominator:
                continue
            a, b = Q(i, denominator), Q(j, denominator)
            table = {0: 1-a-b, 1: a/4, 2: a/4, 4: a/4, 8: a/4,
                     3: b/3, 5: b/3, 9: b/3}
            p = a/2+2*b/3
            r, z = 2*p*(1-p), 1-2*p
            assert r == (1-z*z)/2 and 0 <= r <= Q(1, 2)
            for u, v in combinations((1, 2, 4, 8), 2):
                assert sum(t*sign(m, u+v) for m, t in table.items()) == z
            assert sum(t*sign(m, 15) for m, t in table.items()) == 1-2*a
            for mask in range(1, 8):
                # Given F_j, the two remaining coordinates translate by a common bit.
                changes = sum(t*s for m, t in table.items() for n, s in table.items()
                              if sign(m ^ n, 3) == -1 and sign(mask, 6) == -1)
                assert changes == (r if mask in (2, 3, 4, 5) else 0)
            cap = Q(9, 4)-3*max(Q(0), abs(z)-Q(1, 2))**2
            for q in (Q(0), Q(1, 11), Q(4, 5), Q(1)):
                assert cap <= Q(9, 4)-3*q/4+3*q*r
                assert r <= (1-q)/2 + q*r
    for a, b, c in product(range(-2, 3), repeat=3):
        assert max(a*b, a*c, b*c) >= 0
    print("NH18–22   integer block tables through mass 12, mixed odd and even support")


def ordinary_rectangles():
    axes = tuple(range(4))
    positions = [(i, j) for i in axes for j in axes if i != j]
    pairs = list(combinations(axes, 2))
    fibres = {}
    for n in range(4096):
        w = {p: n >> k & 1 for k, p in enumerate(positions)}
        check = tuple(sum(w[i, s] ^ w[j, s] for s in axes if s not in (i, j)) % 2
                      for i, j in pairs)
        fibres[check] = fibres.get(check, 0)+1
        if not any(check):
            t = [0]+[w[0, (i % 3)+1] ^ w[i, (i % 3)+1] for i in (1, 2, 3)]
            v = [w[(s+1) % 4, s] ^ t[(s+1) % 4] for s in axes]
            assert all(w[i, s] == v[s] ^ t[i] for i, s in positions)
    assert len(fibres) == 32 and set(fibres.values()) == {128}
    # All joint words of an ordinary free block, modulo the common sign.
    def word(v, t):
        return tuple(tuple(((v >> s) ^ (t >> i)) & 1 for s in axes if s != i)
                     for i in axes)

    words = {word(v, t): (v, t) for v in range(16) for t in range(8)}
    assert len(words) == 128
    for a, b in combinations(words, 2):
        v, t = words[a]
        w, u = words[b]
        same = [i for i in axes if a[i] == b[i]]
        d = 4-len(same)
        if d < 4:
            assert (v ^ w).bit_count() in (0, 1, 3, 4)
        if d <= 2 or (d == 3 and v ^ w in (0, 15)):
            assert v ^ w in (0, 15)
            changes = sum(sign(t ^ u, (1 << i)+(1 << j)) < 0 for i, j in pairs)
            assert changes == d*(4-d)
            assert d <= changes and (d == 3 or 2*d <= changes)
    # Non-symmetric marked blocks saturating (18/5)D.
    distances, costs = [], []
    for marked in axes:
        clique = [word(v << marked, t*(15 ^ (1 << marked))) for t, v in product((0, 1), repeat=2)]
        assert all(a[marked] == b[marked] for a, b in product(clique, repeat=2))
        costs.append(Q(sum(sum(i != j for i, j in zip(a, b))
                           for a, b in product(clique, repeat=2)), 16))
        full = [word(v, t << marked) for t in (0, 1) for v in range(16)]
        for i, j in pairs:
            counts = {}
            for a in full:
                key = (a[i], a[j])
                counts[key] = counts.get(key, 0)+1
            distances.append(1-8*sum(Q(c, 32)**2 for c in counts.values()))
    assert set(costs) == {Q(9, 4)}
    assert sum(distances)/24 == Q(5, 8) and Q(18, 5)*sum(distances)/24 == costs[0]
    for n in range(501):
        r = Q(n, 1000)
        assert min(Q(9, 4), Q(3, 2)+3*r) <= Q(9, 5)*(1+r)
        assert 3*r <= 1+r
    print("NH22a–e   4096 ordinary arrays, 32 fibres, 8128 word pairs, 18/5 equality")


def matched_orbits():
    # All 100 pairs of equal-rank quotient groups for a fixed pair of axes.
    full = tuple(range(16))

    def kernel(s, axis):
        return {((x & ((1 << axis)-1)) | ((x >> axis) << (axis+1))) | (t << axis)
                for t in (0, 1) for x in s}

    def quotient(s):
        return [min(x ^ a for a in s) for x in full]

    tests = 0
    for s, t in product(subgroup_list(), repeat=2):
        if len(s) != len(t):
            continue
        ki, kj = kernel(s, 0), kernel(t, 1)
        x, y = quotient(ki), quotient(kj)
        common = quotient({i ^ j for i in ki for j in kj})
        gx, gy = sorted(set(x)), sorted(set(y))
        for perm in permutations(gx[1:]):
            transport = dict(zip(gy, (0,)+perm))
            if not all(common[k] == common[transport[k]] for k in gy):
                continue
            if all(transport[y[j ^ k]] == x[transport[j] ^ transport[k]]
                   for j in gy for k in gy):
                break
        else:
            raise AssertionError("No compatible quotient isomorphism")
        m = len(gx)
        q = {(a, b): common[a ^ b]+1 for a in gx for b in gy}
        z = sum(q.values())
        p = {k: Q(v, z) for k, v in q.items()}
        rows = []
        for b in gy:
            row = {x[a ^ transport[b]]: m*p[a, b] for a in gx}
            assert sum(row.values()) == 1
            rows.append(row)
        assert all(row == rows[0] for row in rows)
        assert sum(v*v for v in rows[0].values()) == m*sum(v*v for v in p.values())
        for a, b in p:
            for c, d in p:
                if (a == c) != (b == d):
                    assert x[a ^ transport[b]] != x[c ^ transport[d]]
        tests += 1
    assert tests == 100
    print("NH22f–h   all 100 pairs of ordinary stabilizers of matching ranks")


def spectral():
    # A report discloses the a-quotient with probability delta, otherwise a blank.
    def eye(i, j):
        return Q(int(i == j))

    uniform = Q(1, 8)
    for delta in (Q(0), Q(1, 5), Q(1, 2), Q(1)):
        bank = []
        for a in AXES:
            labels = sorted({min(i, i ^ a) for i in C})
            joint = [[uniform*(1-delta)]+[uniform*delta*(min(i, i ^ a) == u)
                                          for u in labels] for i in C]
            posterior = [tuple(b/sum(row) for b in row) if sum(row) else tuple(0 for _ in C)
                         for row in zip(*joint)]
            d = [[8*dot(joint[i], col) for col in zip(*posterior)] for i in C]
            bank.append(d)
            for i, j in product(C, repeat=2):
                assert d[i][j] == (1-delta)*uniform+delta*((j == i)+(j == i ^ a))/2
            comp = [[eye(i, j)-d[i][j] for j in C] for i in C]
            power = comp
            for m in range(1, 5):
                value = sum(power[i][j]*uniform for i in C for j in (i, i ^ a))
                assert value == Q(3, 4)*(1-delta)**m
                power = matmul(power, comp)
        avg = [[sum(d[i][j] for d in bank)/7 for j in C] for i in C]
        for i, j in product(C, repeat=2):
            assert avg[i][j] == 3*delta*eye(i, j)/7+(1-3*delta/7)*uniform
    print("NH24–32   normalized posterior and residual powers for 28 report channels")


def hidden():
    for d in range(1, 6):
        n = 2**d
        rows = [[sign(i, j) for j in range(n)] for i in range(n)]
        assert all(dot(rows[i], rows[j]) == n*(i == j) for i, j in product(range(n), repeat=2))
        bad = sum(sign(i ^ k, j ^ l) < 0 for i, k, j, l in product(range(n), repeat=4))
        assert Q(bad, n**4) == Q(n-1, 2*n)
    print("NH33      Walsh half-reports of sizes 2..32 and all rectangular splices")


def physical():
    v1, v3 = 1/tanh(pi/32), 1/tanh(3*pi/32)
    for colors in (1, 3):
        assert 0 < (4*v1*v3/(v1+v3)**2)**colors < 1
    assert Q(4, 3)**3 == Q(64, 27)
    for n in (32, 128, 512):
        energies, fractions = [], []
        for ratio in (1, 2, 8, 64):
            N = ratio*n
            d = 4*sin(pi/N)**2
            energies.append(2*n*asinh(sin(pi/N)))
            fractions.append((2/d)/fsum((1+cos(pi*j/2))/(d+4*sin(pi*j/n)**2)
                                         for j in range(n)))
        assert 2*energies[0] < 4*pi < 32
        assert all(a > b for a, b in zip(energies, energies[1:]))
        assert all(a < b for a, b in zip(fractions, fractions[1:]))
        assert fractions[0] <= 2/3 and 0 < 1-fractions[-1]**2 < 1/512
    assert 2-40*Q(1, 20) == 0
    for r in (Q(1, 4), Q(1, 3), Q(5, 7)):
        assert (1+3*r)*(1+3*r**3)-(1+3*r**2)**2 == 3*r*(1-r)**2 > 0
        for m in range(1, 7):
            z = corr = Q(0)
            for x in product((-1, 1), repeat=m+1):
                weight = prod(1+r*a*b for a, b in zip(x, x[1:]))
                z += weight
                corr += weight*x[0]*x[-1]
            assert corr/z == r**m > r**(m+1)
    assert abs(8*sin(pi/4)**2-4) < 1e-12
    for L in (1024, 4096, 65536):
        assert 4*sin(pi/L)**2 < 1/log(L)
    for a, b, u, v in product(range(1, 6), repeat=4):
        assert (a+b)*(a*u*u+b*v*v)-(a*u+b*v)**2 == a*b*(u-v)**2
    print("NH34      U(1), Maxwell square and long axes, conformal heat, Ising, UV")


def audit():
    doc = (ROOT/"README.md").read_text()
    tags = [int(t) for t in re.findall(r"\\tag\{NH(\d+)\}", doc)]
    assert tags == list(range(1, 35)), tags
    extra = re.findall(r"\\tag\{NH(\d+[a-z]+)\}", doc)
    assert extra == ["22"+k for k in "abcdefgh"], extra
    assert doc.count(r"\(") == doc.count(r"\)")
    assert doc.count(r"\[") == doc.count(r"\]")
    links = re.findall(r"\]\(([^)]+)\)", doc)
    for url in links:
        assert (ROOT/url.split("#")[0]).is_file(), url
    src = (ROOT/"Audit.lean").read_text()
    assert not re.search(r"\b(axiom|admit|sorry|unsafe|native_decide)\b", src)
    names = re.findall(r"^theorem (\w+)", src, re.MULTILINE)
    calls = re.findall(r"^#print axioms Holonomy180\.(\w+)", src, re.MULTILINE)
    assert names == calls and len(names) == len(set(names)) > 0
    print(f"Audit     {len(tags)+len(extra)} displays, {len(links)} links, {len(names)} proofs")
    return names


def lean(names):
    core = ROOT.parents[3]/"VerifiedCore"
    release = (core/"lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    libs = sorted((core/".lake"/"packages").glob("*/.lake/build/lib/lean"))
    if not libs:
        raise RuntimeError("Read-only Mathlib cache not present")
    p = subprocess.run(["elan", "run", release, "lean", "-j2",
                        "-DwarningAsError=true", "Audit.lean"], cwd=ROOT,
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                       env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))))
    if p.returncode:
        print(p.stdout)
        p.check_returncode()
    deps = re.findall(r"'Holonomy180\.(\w+)' depends on axioms: \[([^\]]+)\]", p.stdout)
    deps.extend((name, "") for name in re.findall(
        r"'Holonomy180\.(\w+)' does not depend on any axioms", p.stdout))
    assert sorted(name for name, _ in deps) == sorted(names)
    assert all(not ax or set(ax.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, ax in deps)
    print(f"Lean 4.32.0  {len(deps)} declarations, no warnings, dependencies checked")


def main():
    if not __debug__:
        raise RuntimeError("Enable Python assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lean", action="store_true")
    select = parser.add_mutually_exclusive_group()
    select.add_argument("--gram", metavar="FILE", help="Rational vector report, - for stdin")
    select.add_argument("--orbit", metavar="FILE", help="Seven orbit prices, - for stdin")
    args = parser.parse_args()
    path = args.gram or args.orbit
    if path:
        table = json.loads(sys.stdin.read() if path == "-" else Path(path).read_text())
        if args.gram:
            out = gram_report(table["weights"], table["left"], table["right"])
        else:
            out = price(table["stabilizer"], table["costs"])
        print(json.dumps(out, default=str))
        if not args.lean:
            return
    names = audit()
    projected_rows()
    gram_cases()
    eighths()
    ordinary_rectangles()
    matched_orbits()
    check_prices()
    spectral()
    hidden()
    physical()
    if args.lean:
        lean(names)


if __name__ == "__main__":
    main()

