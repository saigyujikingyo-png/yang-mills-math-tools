#!/usr/bin/env python3
"""Finite checks for NT1–NT41. No sampling, network or generated artifacts."""
import argparse
from collections import deque
from fractions import Fraction as Q
from itertools import combinations, product
import json
from math import asinh, comb, cos, exp, pi, sin, tanh
import os
from pathlib import Path
import re
import subprocess
import sys

HERE = Path(__file__).resolve().parent
PAIRS = tuple(combinations(range(4), 2))


def number(x):
    if not isinstance(x, (str, int)) or isinstance(x, bool):
        raise ValueError("Use integers or rational strings")
    return Q(x)


def normalized(x):
    v = list(map(number, x))
    total = sum(v)
    if not v or min(v) < 0 or total <= 0:
        raise ValueError("Every conditional row needs nonnegative entries and positive sum")
    return tuple(t / total for t in v)


def tv(a, b):
    assert len(a) == len(b)
    return sum(abs(x-y) for x, y in zip(a, b))/2


def match_table(data):
    """Exact max flow on positive and negative conditional rows within delta."""
    rows = list(map(normalized, data["rows"]))
    coeff = list(map(number, data["weights"]))
    delta = number(data["delta"])
    if not rows or len(rows) != len(coeff) or len(set(map(len, rows))) != 1:
        raise ValueError("One signed weight per nonempty row, with common columns")
    if not (0 <= delta <= 1):
        raise ValueError("delta must be in [0,1]")
    pos = [i for i, a in enumerate(coeff) if a > 0]
    neg = [i for i, a in enumerate(coeff) if a < 0]
    start, end = len(rows), len(rows)+1
    cap = [dict() for _ in range(end+1)]

    def arc(i, j, c):
        cap[i][j], cap[j][i] = c, Q(0)

    total = sum(map(abs, coeff))
    for i in pos:
        arc(start, i, coeff[i])
        for j in neg:
            if tv(rows[i], rows[j]) <= delta:
                arc(i, j, total+1)
    for i in neg:
        arc(i, end, -coeff[i])
    value = Q(0)
    while True:
        parent = {start: None}
        queue = deque([start])
        while queue and end not in parent:
            here = queue.popleft()
            for nxt, c in cap[here].items():
                if c > 0 and nxt not in parent:
                    parent[nxt] = here
                    queue.append(nxt)
        if end not in parent:
            break
        inc = total
        j = end
        while j != start:
            i = parent[j]
            inc = min(inc, cap[i][j])
            j = i
        j = end
        while j != start:
            i = parent[j]
            cap[i][j] -= inc
            cap[j][i] += inc
            j = i
        value += inc
    allocation = [[i, j, str(cap[j][i])] for i in pos for j in neg if cap[j].get(i)]
    B = [i for i in pos if i in parent]
    neighbors = [j for j in neg if j in parent]
    pos_mass = sum(coeff[i] for i in pos)
    neg_mass = -sum(coeff[i] for i in neg)
    assert sum(coeff[i] for i in B+neighbors) == pos_mass-value
    assert sum(Q(z) for _, _, z in allocation) == value
    return {"matched": str(value), "unmatched": str(total-2*value),
            "positive_deficit": str(pos_mass-value), "negative_deficit": str(neg_mass-value),
            "positive_set": B, "negative_neighbors": neighbors, "allocation": allocation}


def check_scales():
    # Huge capacities are handled in the logarithmic variable s.
    ns = []
    for j in range(10, 0, -1):
        s, z, w = 2**(48*j), Q(1, 16**j), Q(1, 2**j)
        n, h = s, (2**22) * 2**(12*j)
        b = w/(8*n*h)
        assert 2*s+h-s*z**3*h/64 <= -8*s
        assert b == Q(1, 2**(25+61*j))
        assert (4*n*b)**-3 == 2**(69+39*j)
        assert z**12*s == 1 and w**48*s == 1
        assert 2*z**2/256 + 2*(z**2/256) == (z/16)*z/4
        if ns:
            old_s, old_z, old_w, N = ns[-1]
            assert old_s == s*2**48 and z == 16*old_z and w == 2*old_w
            assert N % (8*n*h) == 0
        ns.append((s, z, w, 8*n*h))
    assert sum(w for _, _, w, _ in ns) < 1
    grids = samples = 0
    for n, h, mult in product((1, 2, 4, 8), repeat=3):
        N = 8*n*h*mult
        b = mult  # express all sites in units of one fine shift
        indices = []
        for parity, d in product((0, 1), range(2*b)):
            endpoint = None
            for l in range(parity, 2*h, 2):
                start = 4*n*b*l + d-b
                if endpoint is not None:
                    assert start-endpoint == 4*n*b
                endpoint = start + 4*n*b
                block = [start+b+2*b*p for p in range(2*n)]
                assert block[-1]+b == endpoint
                assert start >= -b and endpoint < N+b
                indices.extend(block)
        assert sorted(indices) == list(range(N))
        grids += 1
        samples += len(indices)
    print(f"Grid     10 nested scales, {grids} dyadic grids, {samples} distinct placements")


def matmul(a, b):
    return [[sum(x*y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def vec(a, v):
    return [sum(x*y for x, y in zip(row, v)) for row in a]


def norm2(v):
    return sum(x*x for x in v)


def dot(v, w):
    return sum(x*y for x, y in zip(v, w))


def check_transfer():
    # K is a positive contraction with uniform top vector, K^⊗2 has second root z.
    # Nonidentical multipliers correspond to simultaneous transverse translations.
    count = asymmetric = 0
    for z in (Q(1, 20), Q(1, 4), Q(3, 5)):
        k = [[(1+z)/2, (1-z)/2], [(1-z)/2, (1+z)/2]]
        w = [[k[i//2][j//2]*k[i%2][j%2] for j in range(4)] for i in range(4)]
        f = [Q(1, 2)]*4
        assert vec(w, f) == f
        for v in product((Q(0), Q(1, 4), Q(1, 2)), repeat=4):
            assert norm2(vec(w, v)) <= dot(f, v)**2+z*z*norm2(v)
        for tilt in (Q(31, 32), Q(7, 8)):
            for event in ((0,), (0, 1), (0, 3), (0, 2, 3)):
                T = []
                a = Q(len(event), 4)
                for shift in range(4):
                    u = [[v*(1 if i ^ shift in event else tilt) for v in row]
                         for i, row in enumerate(w)]
                    op = matmul(w, u)
                    assert op == list(map(list, zip(*op)))
                    T.append(op)
                    # First spectral part of the bound in NT14, squared.
                    col = [Q(1, 2)*(1 if i ^ shift in event else tilt) for i in range(4)]
                    assert norm2(col) == tilt**2*(1-a)+a
                for shifts in product(range(4), repeat=3):
                    seq = [0]+list(shifts)
                    left = vec(T[seq[1]], vec(T[seq[0]], f))
                    right = vec(T[seq[2]], vec(T[seq[3]], f))
                    out = f
                    for j in reversed(seq):
                        out = vec(T[j], out)
                    integral = dot(f, out)
                    assert integral == dot(left, right)
                    assert integral**2 <= norm2(left)*norm2(right)
                    asymmetric += int(norm2(left) != integral)
                    count += 1
        # Exact conditional bridges. The endpoints in the comparison law are iid,
        # the interior is drawn from the true 4-edge bridge, never iid.
        original = matmul(matmul(k, k), matmul(k, k))
        mass = Q(0)
        paths = list(product(range(2), repeat=5))
        for path in paths:
            weight = Q(1)
            for a, b in zip(path, path[1:]):
                weight *= k[a][b]
            end = original[path[0]][path[-1]]
            comp = weight / (4*end)
            assert end >= Q(1, 4) and comp <= 2*weight/2
            mass += comp
        assert mass == 1
    assert asymmetric > 0
    print(f"Transfer {count} non-stationary insertions, {asymmetric} require the split, 96 bridge paths")


def check_strip_kernels():
    # Integrate a marked two-step path, including the unreported internal spin.
    # The event need not be invariant under reversal of the path.
    total = nonsymmetric = 0
    for z in (Q(1, 8), Q(3, 4)):
        W = [[(1+z)/2, (1-z)/2], [(1-z)/2, (1+z)/2]]
        full = matmul(W, W)
        for mask in range(256):
            mark = [[Q(0), Q(0)] for _ in range(2)]
            doubled = [[Q(0), Q(0)] for _ in range(2)]
            for i, j, k in product(range(2), repeat=3):
                multiplier = Q(1) if mask & (1 << (4*i+2*j+k)) else Q(31, 32)
                weight = W[i][j]*W[j][k]
                mark[i][k] += weight*multiplier
                doubled[i][k] += weight*multiplier**2
            nonsymmetric += int(mark[0][1] != mark[1][0])
            for psi in ([Q(1), Q(1)], [Q(2), Q(1)], [Q(0), Q(1)]):
                f0 = vec(full, psi)
                for m, d in ((mark, doubled), (list(zip(*mark)), list(zip(*doubled)))):
                    f1, f2 = vec(m, psi), vec(d, psi)
                    assert all(x*x <= y*z for x, y, z in zip(f1, f0, f2))
                    assert norm2(f1) <= dot(f0, f2)
                    assert dot(psi, f2) == dot(psi, vec(doubled, psi))
                    total += 1
    assert nonsymmetric > 0
    print(f"Strips   {total} directed bridge inequalities, {nonsymmetric} asymmetric insertions")


def check_wide_rows():
    choices = [normalized(x) for x in product(range(7), repeat=3) if sum(x) == 6]
    tests = 0
    # Candidate selection in NT24e with the true posterior on three estimates.
    for p in choices:
        for r in (0, 1, 2):
            costs = [sum(p[j] for j in range(3) if abs(i-j)>r) for i in range(3)]
            selected = min((i for i in range(3) if p[i]), key=lambda i: costs[i])
            assert costs[selected] <= dot(p, costs)
            tests += 1
    # Check the one-sided witness, averaging and class-count bound.
    for row, proposed in product(choices, repeat=2):
        E = best_event(row, proposed)
        assert evaluate(row, E)-evaluate(proposed, E) == tv(row, proposed)
        for k in range(1,5):
            r = Q(k, 96)
            if tv(row, proposed) > 8*r:
                assert evaluate(row, E) > evaluate(proposed, E)+4*r
            tests += 1
    for a, b in product(range(64), repeat=2):
        if a*a <= b*(1+a):
            assert a*a <= 2*b+b*b
    posteriors = 0
    # Reveal the original label along with its report, as in NT24j.
    for n, a, b in product(range(5), range(7), range(7)):
        p = Q(n,4)
        lhs, rhs = (Q(a,6), Q(b,6)), (Q(1,6), Q(5,6))
        def joint(pair):
            u, v = pair
            return (p*u, p*(1-u), (1-p)*v, (1-p)*(1-v))
        cost = p*abs(lhs[0]-rhs[0])+(1-p)*abs(lhs[1]-rhs[1])
        assert tv(joint(lhs),joint(rhs)) == cost
        posteriors += 1
    print(f"Wide     {tests} candidates and witnesses, 4096 count bounds, {posteriors} posterior tables")


def best_event(p, q):
    return [i for i, (a, b) in enumerate(zip(p, q)) if a > b]


def evaluate(p, event):
    return sum(p[i] for i in event)


def check_elections():
    rows = [normalized(x) for x in product(range(5), repeat=3) if sum(x)==4]
    triples = 0
    for true, a, b in product(rows, repeat=3):
        event = best_event(a, b)
        assert evaluate(a, event)-evaluate(b, event) == tv(a, b)
        for eps in (Q(0), Q(1, 20), Q(-1, 20)):
            value = evaluate(true, event)+eps
            winner = min((a, b), key=lambda p: abs(evaluate(p, event)-value))
            radius = min(tv(true, a), tv(true, b))
            assert tv(true, winner) <= 3*radius+2*abs(eps)
            triples += 1
    # Every true row belongs to only one batch, earlier predictions may be arbitrary.
    batches = [rows[::3], rows[1::3], rows[2::3]]
    zetas = [Q(1, 16**j) for j in (5, 4, 3)]
    tests = [[best_event(p, q) for p, q in combinations(batch, 2)] for batch in batches]
    cases = 0
    for true, nuisance in product(rows, repeat=2):
        j = next(k for k, L in enumerate(batches) if true in L)
        leader = None
        for k, L in enumerate(batches):
            # Decisions use observable frequencies and precomputed rows only.
            train = true if k == j else nuisance
            valid = true if k >= j else nuisance
            fits = [v for v in L if all(abs(evaluate(v, E)-evaluate(train, E)) <= 3*zetas[k]
                                        for E in tests[k])]
            v = fits[0] if fits else L[0]
            if leader is None:
                leader = v
            else:
                E = best_event(leader, v)
                leader = min((leader, v), key=lambda p: abs(evaluate(p, E)-evaluate(valid, E)))
            if k >= j:
                assert tv(true, leader) <= 24*zetas[k]
        cases += 1
    radius = Q(1, 8)
    majority = 0
    for x in product((Q(0), radius, 2*radius, 3*radius, Q(1)), repeat=3):
        if sum(a <= radius for a in x) >= 2:
            selected = next(a for i, a in enumerate(x)
                            if any(i != j and abs(a-b) <= 2*radius for j, b in enumerate(x)))
            assert selected <= 3*radius
            majority += 1
    print(f"Vote     {triples} validation tests, {cases} batch sequences, {majority} robust selections")


def check_matching():
    rows = [[4-i, i] for i in range(5)]
    cases = 0
    for coeff in product((-2, -1, 0, 1, 2), repeat=5):
        for delta in (Q(0), Q(1, 4), Q(1, 2)):
            data = {"weights": list(coeff), "rows": rows, "delta": str(delta)}
            answer = match_table(data)
            pos = [i for i, c in enumerate(coeff) if c > 0]
            deficit = 0
            for flags in product((False, True), repeat=len(pos)):
                S = [i for i, flag in zip(pos, flags) if flag]
                N = [j for j, c in enumerate(coeff) if c < 0 and
                     any(abs(i-j) <= 4*delta for i in S)]
                deficit = max(deficit, sum(coeff[i] for i in S+N))
            assert Q(answer["positive_deficit"]) == deficit
            assert all(Q(z).denominator == 1 for _, _, z in answer["allocation"])
            cases += 1
    # Exercise a fractional coupling in which all exact equalities fail.
    data = {"weights": ["1/3", "2/3", "-2/5", "-3/5"],
            "rows": [[9, 1], [4, 6], [7, 3], [3, 7]], "delta": "3/10"}
    assert Q(match_table(data)["matched"]) == 1
    data["delta"] = "0"
    assert Q(match_table(data)["matched"]) == 0
    print(f"Matching {cases} signed tables cross-checked against every Hall set, 2 fractional tests")


def check_tensor():
    # Threshold kernel on 0,1,2,3,4. The leading 3 by 3 block is not PSD.
    grid = list(map(Q, range(5)))
    K = [[int(abs(x-y) <= 1) for y in grid] for x in grid]
    sign = [1, -1, 1, 0, 0]
    assert dot(sign, vec(K, sign)) == -1
    laws = [normalized(x) for x in product(range(3), repeat=5) if sum(x) == 2]
    trials = 0
    for i, j in product(range(5), repeat=2):
        for p, q in product(laws, repeat=2):
            mu = [x-y for x, y in zip(p, q)]
            errors = (1-p[i])+(1-q[j])
            assert dot(mu, vec(K, mu)) >= 2*int(abs(i-j) > Q(5, 2))-4*errors
            trials += 1
    # The Walsh example counts both points, so its total variation needs the factor 16.
    for k in range(1, 9):
        r = 2**k-1
        sums = [sum((-1)**((j & u).bit_count() % 2) for j in range(1, r+1))
                for u in range(r+1)]
        assert sums == [r]+[-1]*r
        assert Q(8*sum(map(abs, sums)), r+1) == Q(16*r, r+1)
    print(f"Tensor   {trials} tests of a non-PSD kernel, 8 Walsh obstructions")


def wedge(a, b):
    return sum((((a >> i & 1)*(b >> j & 1)) ^ ((a >> j & 1)*(b >> i & 1))) << n
               for n, (i, j) in enumerate(PAIRS))


def rows(v):
    return [sum(1 << (i ^ j ^ a) for k, (i, j) in enumerate(PAIRS)
                if a in (i, j) and (v >> k) & 1) for a in range(4)]


def span(gens):
    out = {0}
    for g in gens:
        out |= {x ^ g for x in out}
    return out


def legal(p, q, a):
    before, after = rows(p), rows(q)
    mask = 15 ^ (1 << a)
    frozen = [before[i] & mask for i in range(4) if i != a]
    return (frozen == [after[i] & mask for i in range(4) if i != a] and
            before[a] ^ after[a] in span(frozen))


def check_magnets():
    routes = 0
    for a, b in product(range(4), repeat=2):
        if a == b:
            continue
        t, x = 1 << a, 1 << b
        for ell, k, kp in product(range(16), range(2), range(2)):
            if ell & (t | x) or (ell == 0 and k != kp):
                continue
            start = wedge(t, ell ^ k*x)
            end = wedge(x, ell ^ kp*t)
            if ell == 0:
                assert start == end
            else:
                path = [start, wedge(t, ell), wedge(t ^ x, ell), wedge(x, ell), end]
                assert all(len(span(rows(e))) == 4 for e in path)
                assert all(legal(p, q, axis) for p, q, axis in zip(path, path[1:], [b,b,a,a]))
            routes += 1
    slots = 0
    for n in (8, 9, 16, 32, 64):
        for j in range(n):
            selected = (0, 2, 4)
            far = [k for k in selected if k not in (j, (j+1) % n)]
            assert len(far) >= 2
            for pro in (Q(1, 13), Q(7, 3), Q(1)):
                assert (n-2)*(pro/n) + 2*pro/n == pro
                assert 2*(2*pro/n) == 4*pro/n
            slots += 1
    # A two-point orbit visible only to 111 never has a straight separating character.
    spaces = {frozenset(span(basis)) for basis in product(range(8), repeat=3)}
    assert len(spaces) == 16
    pairs = slanted = 0
    for stabilizer in spaces:
        for g in range(1,8):
            if g in stabilizer:
                continue
            chi = [a for a in range(1,8) if (a & g).bit_count()%2 and
                   all(not (a & v).bit_count()%2 for v in stabilizer)]
            assert chi
            if min(a.bit_count() for a in chi) == 3:
                assert len(stabilizer) == 4 and (g ^ 1) in stabilizer
                slanted += 1
            pairs += 1
    assert (pairs, slanted) == (77, 4)
    print(f"Magnets  {routes} paths, {slots} slots, {pairs} moving pairs including {slanted} slanted")


def check_blocks():
    # Polynomial identity for the one-jump residual, including irrational eighth roots.
    coefficients = [comb(8,k)-Q(8*comb(7,k-1),8**(k-1)) for k in range(2,9)]
    assert coefficients == [21,Q(427,8),Q(4445,64),Q(28637,512),Q(114667,4096),
                            Q(262137,32768),Q(262143,262144)]
    count = 0
    for m in (2, 4, 8, 16, 64, 128):
        n = m*m
        z = Q(m+1, m)
        assert n*(z-1) == m
        assert n*(z+1/z-2) == Q(m,m+1)
        def free(t):
            return [[int(i==j)+(t-1)/8 for j in range(8)] for i in range(8)]
        assert matmul(free(z), free(z*z)) == free(z**3)
        for g in range(8):
            tr = n*(1/z + sum(free(z)[i][i^g] for i in range(8)))
            assert tr == n*(z+1/z+(-1 if g else 7))
        # Rational elementary transfer probes verify every slot and the transition count.
        u = 1 + Q(1,8*m)
        mat = free(u)
        for g in range(1,8):
            dp = {(0,-1): Q(1)}
            for pos in range(8):
                nxt = {}
                for (i,slot), p in dp.items():
                    for j in range(8):
                        new_slot = slot if i == j else (pos if slot == -1 else 8)
                        key = (j, new_slot)
                        nxt[key] = nxt.get(key,Q(0)) + p*mat[i][j]
                dp = nxt
            jumps = [dp[(g,j)] for j in range(8)]
            assert len(set(jumps)) == 1
            assert 8*sum(jumps) == 8*(u-1)*(1+(u-1)/8)**7
            assert 8*sum(p for (end,_),p in dp.items() if end == g) == u**8-1
            assert 8*dp[(g,8)] == sum(q*(u-1)**j for j,q in enumerate(coefficients,2))
            count += 1
    print(f"Blocks   6 positive semigroups, {count} twisted path sums and 7 residual coefficients")


def check_controls():
    v = [1/tanh(pi*s/32) for s in (1,3)]
    bound = 4*v[0]*v[1]/sum(v)**2
    assert 0 < bound**3 < bound < 1 and 4*pi < 32
    assert Q(4,3)**3 == Q(64,27)
    n = 256
    values = []
    for ratio in (1,8,64,128):
        N = n*ratio
        d = 4*sin(pi/N)**2
        R = (2/d)/sum((1+cos(pi*k/2))/(d+4*sin(pi*k/n)**2) for k in range(n))
        E = 2*n*asinh(sin(pi/N))
        values.append((E,R))
    assert abs(values[0][0]-2*pi)<0.001 and values[0][1] <= 2/3
    assert values[-1][0]<0.05 and values[-1][1]>0.9999
    assert 2-40*Q(1,20)==0 and tanh(1)**32<tanh(1)**8
    for q in (Q(1,16),Q(1,3),Q(1,2),Q(3,4)):
        assert (1+3*q)*(1+3*q**3)-(1+3*q*q)**2 == 3*q*(1-q)**2 > 0
    assert Q(1,128) < Q(1,16) and abs(8*sin(pi/4)**2-4)<1e-14
    a,b,u,w = 2*exp(-1),3*exp(-4),1,4
    assert abs((a+b)*(a*u*u+b*w*w)-(a*u+b*w)**2-a*b*(u-w)**2)<1e-14
    print("Controls U(1) %.6f, three %.6f, Maxwell %.5f/%.5f to %.5f/%.5f, BZ, thermal, Ising, UV"
          % (bound,bound**3,*values[0],*values[-1]))


def audit():
    doc = (HERE/"README.md").read_text()
    tags = re.findall(r"\\tag\{NT(\d+[a-j]?)\}",doc)
    assert tags == list(map(str,range(1,25))) + ["24"+l for l in "abcdefghij"] + list(map(str,range(25,42))), tags
    for a,b in ((r"\(",r"\)"),(r"\[",r"\]"),(r"\begin{",r"\end{")):
        assert doc.count(a) == doc.count(b), (a,doc.count(a),doc.count(b))
    links = re.findall(r"\]\(([^)]+)\)",doc)
    assert all((HERE/link.split("#")[0]).is_file() for link in links)
    lean = (HERE/"Audit.lean").read_text()
    names = re.findall(r"^theorem (\w+)",lean,re.M)
    assert not re.search(r"\b(axiom|unsafe|native_decide|admit|sorry)\b",lean)
    assert names == re.findall(r"^#print axioms Transfer188\.(\w+)",lean,re.M)
    assert len(names)==len(set(names))>0
    print(f"Audit    {len(tags)} displays, {len(links)} local links, {len(names)} finite declarations")
    return names


def run_lean(names):
    core = HERE.parents[3]/"VerifiedCore"
    tc = (core/"lean-toolchain").read_text().strip()
    assert tc=="leanprover/lean4:v4.32.0"
    libs = sorted((core/".lake"/"packages").glob("*/.lake/build/lib/lean"))
    assert any("mathlib" in str(p) for p in libs)
    p = subprocess.run(["elan","run",tc,"lean","-j2","-DwarningAsError=true","Audit.lean"],
                       env=dict(os.environ,LEAN_PATH=os.pathsep.join(map(str,libs))),
                       cwd=HERE,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
    if p.returncode:
        print(p.stdout)
        p.check_returncode()
    deps = re.findall(r"'Transfer188\.(\w+)' depends on axioms: \[([^\]]+)\]",p.stdout)
    deps += [(n,"") for n in re.findall(r"'Transfer188\.(\w+)' does not depend on any axioms",p.stdout)]
    assert sorted(n for n,_ in deps)==sorted(names)
    assert all(not dep or set(dep.split(", ")) <= {"propext","Classical.choice","Quot.sound"}
               for _,dep in deps)
    assert "warning:" not in p.stdout
    print(f"Lean     4.32, {len(names)} declarations, standard axioms only, zero warnings")


def main():
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    parser=argparse.ArgumentParser(description=__doc__)
    modes=parser.add_mutually_exclusive_group()
    modes.add_argument("--lean",action="store_true")
    modes.add_argument("--match",metavar="FILE",help="JSON row table, use - for stdin")
    args=parser.parse_args()
    if args.match:
        data=json.load(sys.stdin) if args.match=="-" else json.loads(Path(args.match).read_text())
        print(json.dumps(match_table(data),ensure_ascii=False))
        return
    names=audit()
    for f in (check_scales,check_transfer,check_strip_kernels,check_wide_rows,
              check_elections,check_matching,check_tensor,
              check_magnets,check_blocks,check_controls):
        f()
    if args.lean:
        run_lean(names)


if __name__ == "__main__":
    main()
