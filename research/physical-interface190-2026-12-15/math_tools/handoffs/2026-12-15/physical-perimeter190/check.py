#!/usr/bin/env python3
"""Finite NP checks. No new Wilson chains or downloads."""
import argparse
from fractions import Fraction as Q
from itertools import product, combinations
from math import asinh, cos, exp, log, log1p, pi, prod, sin, tanh
from pathlib import Path
import os
import re
import subprocess

HERE = Path(__file__).resolve().parent


def law(weights):
    total = sum(weights)
    return tuple(Q(x, total) for x in weights)


def tv(a, b):
    assert len(a) == len(b)
    return sum(abs(x-y) for x, y in zip(a, b))/2


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def transpose(K):
    return tuple(zip(*K))


def push(p, K):
    return tuple(dot(p, col) for col in transpose(K))


def geometry():
    positions = diagonal = layouts = 0
    for S in (8, 32, 128, 512, 2048):
        for d, cap in product((Q(1, 128), Q(1, 32)), (1, 2, 4, 16)):
            h, v = 4, Q(1, 256)
            qx = d/(4*cap)
            scales = []
            s = S
            while s >= 2:
                p = 1
                while (2*p)**3 <= s and 2*p <= cap:
                    p *= 2
                n = 1
                while n*p < s:
                    n *= 2
                assert s <= n*p < 2*s and (2*n+2)*p <= 6*s
                assert d/p-qx > 2*(d/(4*p))
                scales.append((s, n, p))
                s //= 4
            N = 8*h*max(n for _, n, p in scales)
            P = max(p for _, n, p in scales)
            qt = v/(2*N)
            for s, n, p in scales:
                b = v/(8*n*h)
                half = b-qt/2
                assert half >= b/2 and 2*half+qt == 2*b
                assert N % (8*n*h) == 0 and P % p == 0
                assert 4*n*b == v/(2*h)
                width = N//(4*n*h)
                times = [width*(2*n*l+j)+r for l, j, r in
                         product(range(2*h), range(2*n), range(width))]
                assert sorted(times) == list(range(N))
                offsets = [l*(P//p)+r for l, r in product(range(p), range(P//p))]
                assert sorted(offsets) == list(range(P))
                for l, r in product(range(2*h), range(width)):
                    x = 4*n*b*l + r*v/N
                    assert x+2*b*(2*n-1)+b == x-b+4*n*b
                    assert x-b >= -v and x-b+4*n*b <= 2*v
                    assert x-b+8*n*b >= x-b+4*n*b+v/(2*h)
                positions += N*P
                layouts += 1
    for L in (16, 32):
        for t, x, sg in product(range(L), range(L), (-1, 1)):
            y, z = t+sg*x, sg*x-t
            for tau in range(-L//4, L//4+1, 4):
                t1, x1 = t+tau//2, x+sg*tau//2
                assert (t1+sg*x1, sg*x1-t1) == (y+tau, z)
                assert (y+L) % L == y % L and (z-L) % (2*L) == (z+L) % (2*L)
                diagonal += 1
    for a, b in product(((1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 0, -1)), repeat=2):
        c = tuple(x+y for x, y in zip(a, b))
        assert Q(dot(c, c), 2)-2 == dot(a, b)-1
    assert -Q(2, 3)+Q(61, 96) == -Q(1, 32)
    assert Q(7, 24)*3 == Q(7, 8) and 1-Q(7, 24) == Q(17, 24)
    print(f"Layout     {layouts} scales, {positions} grid positions, {diagonal} oblique lifts")


def bridges():
    # A two-point open bridge with an event that need not be symmetric.
    count = blocks = 0
    f = (Q(3, 5), Q(4, 5))
    for a in (Q(1, 5), Q(1, 2), Q(7, 8)):
        W = tuple(tuple(a*(i == j)+(1-a)*f[i]*f[j] for j in range(2)) for i in range(2))
        assert push(f, W) == f
        for flags in product((0, 1), repeat=4):
            for z in (Q(1, 4), Q(1, 2), Q(7, 8)):
                def tilted(k):
                    return tuple(tuple(W[i][j]*z**(k*(1-flags[2*i+j]))
                                       for j in range(2)) for i in range(2))
                M, M2 = tilted(1), tilted(2)
                mass = dot(push(f, M2), f)
                mu = sum(f[i]*W[i][j]*f[j]*flags[2*i+j]
                         for i, j in product(range(2), repeat=2))
                assert mass == mu+(1-mu)*z*z
                for T, T2 in ((M, M2), (transpose(M), transpose(M2))):
                    val, rhs = push(f, T), push(f, T2)
                    assert all(x*x <= y*g for x, y, g in zip(val, rhs, f))
                    assert dot(val, val) <= mass
                    count += 1
                v, w = f, f
                for _ in range(3):
                    v = push(push(push(v, W), M), W)
                    w = push(push(push(w, W), transpose(M)), W)
                u = f
                for _ in range(6):
                    u = push(push(push(u, W), M), W)
                assert dot(u, f) == dot(v, w)
                assert dot(u, f)**2 <= dot(v, v)*dot(w, w)
                blocks += 1
    moments = 0
    for p, μ, theta in product((1, 2, 4, 8), (Q(1, 7), Q(1, 2), Q(4, 5)),
                               (0.00001, 0.001, 0.007)):
        prob = float(μ)
        m = sum(prob**sum(w)*(1-prob)**(p-sum(w))*exp(2*theta*(sum(w)-p))
                for w in product((0, 1), repeat=p))
        assert abs(log(m)-(-2*theta*p+p*log1p(prob*(exp(2*theta)-1)))) < 1e-12
        assert log(m) <= 2*theta*p*(prob-1+2*theta)+1e-12
        moments += 1
    print(f"Bridge     {count} directed inequalities, {blocks} half-products, {moments} tilts")


def nominations():
    # The positive set for each pair is a TV witness even for an unrelated third law.
    rows = tuple(law(x) for x in product((1, 2, 3), repeat=3))
    events = tuple(dict.fromkeys(tuple(int(x > y) for x, y in zip(a, b))
                                 for a, b in product(rows, repeat=2)))
    values = {r: tuple(dot(r, f) for f in events) for r in rows}
    dist = {(a, b): tv(a, b) for a, b in product(rows, repeat=2)}
    n = tests = 0
    for i, j, r in product(range(len(rows)), repeat=3):
        a, b, ref = rows[i], rows[j], rows[r]
        # Proxy for the outcome of an independent held-out empirical grid.
        obs = rows[(11*i+5*j+7*r) % len(rows)]
        ev = tuple(int(x > y) for x, y in zip(a, b))
        assert dot(a, ev)-dot(b, ev) == dist[a, b]
        v = min((a, b), key=lambda c: abs(dot(c, ev)-dot(obs, ev)))
        assert dist[ref, v] <= 3*min(dist[ref, a], dist[ref, b])+2*dist[ref, obs]
        n += 1
    for ix in combinations(range(8), 3):
        candidates = tuple(rows[k] for k in ix)
        for ref, obs in product(rows[:8], repeat=2):
            pick = min(candidates, key=lambda c: max(abs(x-y)
                       for x, y in zip(values[c], values[obs])))
            assert dist[ref, pick] <= 3*min(dist[ref, c] for c in candidates)+2*dist[ref, obs]
            tests += 1
    print(f"Finalist   {n} ordered pairs with references, {tests} three-way elections")


def radial():
    # Evaluate the nonnegative common test against two arbitrary frame laws.
    qs = tuple(law(v) for v in product((1, 3), repeat=3))
    shapes = ((1, 2, 1), (1, 1, 4), (6, 2, 1), (1, 3, 2))
    frames = layers = 0
    for shape in product(shapes, repeat=3):
        K = tuple(law(r) for r in shape)
        T = tuple(tuple(sum(min(x, y) for x, y in zip(r1, r2)) for r1 in K) for r2 in K)
        for q, q1 in combinations(qs, 2):
            v = tuple(x-y for x, y in zip(q, q1))
            a, b = push(q, K), push(q1, K)
            charge = dot(v, push(v, T))
            energy = Q(0)
            for col in transpose(K):
                nodes = sorted({Q(0), *col})
                for t, u in zip(nodes, nodes[1:]):
                    energy += (u-t)*sum(x for x, k in zip(v, col) if k > t)**2
            assert charge == energy >= 0
            frames += 1
            for L in (Q(1, 4), Q(1), Q(3, 2), Q(2), Q(4)):
                tail = Q(0)
                for m, base in ((q, a), (q1, b)):
                    tail += sum(m[i]*K[i][j] for i, j in product(range(3), repeat=2)
                                if K[i][j] > L*base[j])
                assert max(0, tv(a, b)-tail/2)**2 <= L*charge/2
                layers += 1
    print(f"Perimeter  {frames} overlap tests, {layers} threshold charges")


def ring_chain():
    # An inhomogeneous four-state Markov chain. Each state has two binary wall readings.
    d = 4
    z = range(4)
    pi0 = law((1, 2, 3, 4))
    K = [tuple(law(tuple(1+((j+3*i+h) % 4) for j in z)) for i in z) for h in range(d)]
    pirow = [pi0]
    for T in K:
        pirow.append(push(pirow[-1], T))
    L = {}
    for a in range(d):
        T = tuple(tuple(Q(i == j) for j in z) for i in z)
        for b in range(a+1, d+1):
            T = tuple(push(row, K[b-1]) for row in T)
            L[a, b] = tuple(tuple(T[i][j]/pirow[b][j] for j in z) for i in z)
    totals = {k: Q(0) for k in L}
    count = 0
    for path in product(z, repeat=d+1):
        mass = pi0[path[0]]*prod(T[path[i]][path[i+1]] for i, T in enumerate(K))
        outer = L[0, d][path[0]][path[d]]
        for a, b in L:
            l = L[a, b][path[a]][path[b]]
            totals[a, b] += mass*outer/l
            for mask in (1, 2):
                related = [j for j in z if j & mask == path[b] & mask]
                base = sum(pirow[b][j] for j in related)
                cx = sum(pirow[b][j]*L[a, b][path[a]][j] for j in related)
                marginal = cx/base
                second = (pirow[b][path[b]]*l/cx)/(pirow[b][path[b]]/base)
                assert l == marginal*second
                if marginal <= 2:
                    assert second >= l/2
                count += 1
    assert all(x == 1 for x in totals.values())
    print(f"Frame      {len(totals)} likelihood cancellations, {count} conditional splittings")
    scans = 0
    for levels in (((0, 4), (1, 4), (1, 3), (1, 2)), ((0, 4), (0, 3), (1, 3), (2, 3))):
        a, b = levels[-1]
        coords = tuple(range(a+1)) + tuple(range(b, d+1))
        p, q = {}, {}
        for values in product(z, repeat=len(coords)):
            path = dict(zip(coords, values))
            old = pi0[path[0]]*prod(K[j][path[j]][path[j+1]] for j in range(a))
            new = pirow[b][path[b]]*prod(K[j][path[j]][path[j+1]] for j in range(b, d))
            q[values] = old*new
            p[values] = q[values]*L[a, b][path[a]][path[b]]
        assert sum(p.values()) == sum(q.values()) == 1
        for mask in (1, 2, 3):
            ratios = {}
            for u, v in levels:
                marginal = {}
                keys = {}
                for values in p:
                    path = dict(zip(coords, values))
                    key = values[:u+1]+tuple(path[j] & mask for j in range(v, d+1))
                    keys[values] = key
                    x, y = marginal.get(key, (0, 0))
                    marginal[key] = x+p[values], y+q[values]
                ratios[u, v] = {atom: marginal[key][0]/marginal[key][1]
                                for atom, key in keys.items()}
            last = sum(abs(x-y) for x, y in marginal.values())/2
            for bound in (Q(101, 100), Q(6, 5), Q(3, 2), Q(2)):
                hit = sum(p[val] for val in p if any(ratios[l][val] > bound for l in levels))
                assert (bound-1)*hit <= bound*last
                for xi in (Q(9, 10), Q(4, 5), Q(1, 2)):
                    early = [val for val in p if ratios[levels[0]][val] > bound
                             and any(ratios[l][val] <= xi*bound for l in levels)]
                    assert sum(p[val] for val in early) <= xi*bound*sum(q[val] for val in early) <= xi
                    scans += 1
    print(f"Scan       {scans} nested first-exit inequalities")


def external_reference():
    # T provides the denominator. Given R, Y has a common channel K.
    trials = 0
    for bits in product((1, 4), repeat=8):
        f, g, k0, k1 = (law(bits[i:i+2]) for i in range(0, 8, 2))
        K = (k0, k1)
        for weights in (law((1, 3)), law((2, 1))):
            q = (push(f, K), push(g, K))
            base = push(weights, q)
            cost = sum(weights[t]*tv(q[t], base) for t in (0, 1))
            for L in (Q(2, 5), Q(3, 4), Q(1), Q(2)):
                tail = obs = Q(0)
                for t, r, y in product(range(2), repeat=3):
                    mass = weights[t]*(f, g)[t][r]*K[r][y]
                    if K[r][y] > 2*L*base[y]:
                        tail += mass
                    if K[r][y] > L*q[t][y]:
                        obs += mass
                assert tail <= obs+2*cost
                trials += 1
    print(f"External   {trials} bridge denominator substitutions")


def rank_bounds():
    # Two product terms (nonnegative rank at most two).
    count = 0
    for bits in product((1, 3), repeat=8):
        a, b, c, d = (law(bits[i:i+2]) for i in range(0, 8, 2))
        for t in (Q(1, 5), Q(1, 2), Q(4, 5)):
            vals = tuple(t*a[i]*b[j]+(1-t)*c[i]*d[j] for i, j in product(range(2), repeat=2))
            base = tuple((t*a[i]+(1-t)*c[i])*(t*b[j]+(1-t)*d[j])
                         for i, j in product(range(2), repeat=2))
            assert sum(x*x/y for x, y in zip(vals, base)) <= 2
            for ev in product((0, 1), repeat=4):
                assert dot(vals, ev)**2 <= 2*dot(base, ev)
                count += 1
    print(f"Rank       {count} finite density events")


def character():
    count = 0
    for n in (2, 4, 8, 16, 32):
        N = 2*n
        chi = tuple(tuple((-1)**((i & (u % n)).bit_count()+(u//n)) for u in range(N))
                    for i in range(n))
        for row in chi:
            assert sum(row) == 0
            assert all(row[d] == -row[d ^ n] for d in range(N))
        psi = tuple(sum(r[d] for r in chi) for d in range(N))
        assert sum(abs(x) for x in psi) == N
        for x, y in product(range(N), repeat=2):
            assert sum(r[x]*r[y] for r in chi) == psi[x ^ y]
            count += 1
        for u in (Q(1, 4), Q(1, 2), Q(3, 4)):
            for row in chi:
                q = tuple((1+u*c)/N for c in row)
                qg = tuple((1-u*c)/N for c in row)
                assert sum(q) == 1 and tv(q, qg) == u
                assert all(N/(1+u) <= 1/p <= N/(1-u) for p in q)
                assert sum(q[x ^ 1] for x in range(N)) == 1
            # N signed cells, N copies each, each copy has mass 1/N.
            assert N*N*Q(1, N)**2 == 1 and N*N*Q(1, N) == N
            assert 8*u*u*sum(abs(x) for x in psi)/N == 8*u*u
    print(f"Blind      {count} Walsh two-window entries")


def controls():
    a, b = (1/tanh(pi*s/32) for s in (1, 3))
    c = 4*a*b/(a+b)**2
    assert 0 < c**3 < c < 1 and Q(4, 3)**3 == Q(64, 27)
    n = 256
    levels = []
    for ratio in (1, 2, 8, 16, 128):
        arg = pi/(n*ratio)
        d = 4*sin(arg)**2
        E = 2*n*asinh(sin(arg))
        R = (2/d)/sum((1+cos(pi*j/2))/(d+4*sin(pi*j/n)**2) for j in range(n))
        levels.append((E, R))
    assert abs(levels[0][0]-2*pi) < .001 and levels[0][1] <= 2/3 and 4*pi < 32
    assert levels[-1][0] < .05 and levels[-1][1] > .9999
    assert 2-40*Q(1, 20) == 0
    for q in (Q(1, 7), Q(3, 4), Q(10, 11)):
        assert (1+3*q)*(1+3*q**3)-(1+3*q*q)**2 == 3*q*(1-q)**2 > 0
    assert Q(1, 1024) < Q(1, 16) and 0 < tanh(1)**64 < tanh(1)**4
    assert abs(8*sin(pi/4)**2-4) < 1e-14
    assert 4*sin(pi/8192)**2*log(8192) < 1e-4
    x, y = 2*exp(-1), 3*exp(-4)
    assert abs((x+y)*(x+16*y)-(x+4*y)**2-9*x*y) < 1e-13
    print(f"Controls   U(1) {c:.6f}/{c**3:.6f}, Maxwell {levels[0]} to {levels[-1]}, BZ, thermal, Ising, UV")


def audit():
    doc = (HERE/"README.md").read_text()
    tags = re.findall(r"\\tag\{NP(\d+)\}", doc)
    assert tags == [str(i) for i in range(1, 48)], tags
    for a, b in ((r"\(", r"\)"), (r"\[", r"\]"), (r"\begin{", r"\end{")):
        assert doc.count(a) == doc.count(b), (a, doc.count(a), b, doc.count(b))
    links = re.findall(r"\]\(([^)]+)\)", doc)
    assert all((HERE/x.split("#")[0]).is_file() for x in links)
    code = (HERE/"Audit.lean").read_text()
    names = re.findall(r"^theorem (\w+)", code, re.M)
    assert names == re.findall(r"^#print axioms Perimeter190\.(\w+)", code, re.M)
    assert len(set(names)) == len(names) > 0
    assert not re.search(r"\b(axiom|unsafe|native_decide|admit|sorry)\b", code)
    print(f"Audit      {len(tags)} displays, {len(links)} links, {len(names)} Lean statements")
    return names


def run_lean(names):
    core = HERE.parents[3]/"VerifiedCore"
    tc = (core/"lean-toolchain").read_text().strip()
    assert tc == "leanprover/lean4:v4.32.0"
    packages = sorted((core/".lake"/"packages").glob("*/.lake/build/lib/lean"))
    assert any("mathlib" in str(p) for p in packages)
    proc = subprocess.run(["elan", "run", tc, "lean", "-j2", "-DwarningAsError=true", "Audit.lean"],
                          cwd=HERE, env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, packages))),
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if proc.returncode:
        print(proc.stdout)
        proc.check_returncode()
    deps = re.findall(r"'Perimeter190\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    deps += [(n, "") for n in re.findall(r"'Perimeter190\.(\w+)' does not depend on any axioms", proc.stdout)]
    assert sorted(n for n, _ in deps) == sorted(names)
    assert all(not dep or set(dep.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, dep in deps)
    assert "warning:" not in proc.stdout
    print(f"Lean       4.32.0, {len(names)} statements, standard axioms only, zero warnings")


def main():
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lean", action="store_true")
    args = parser.parse_args()
    names = audit()
    for check in (geometry, bridges, nominations, radial, ring_chain, external_reference,
                  rank_bounds, character, controls):
        check()
    if args.lean:
        run_lean(names)


if __name__ == "__main__":
    main()
