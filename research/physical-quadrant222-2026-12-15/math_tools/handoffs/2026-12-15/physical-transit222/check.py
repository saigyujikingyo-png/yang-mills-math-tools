"""EXT222. Standard library only. Optional offline Lean check uses existing caches."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import permutations, product
from math import asinh, exp, factorial, fsum, isqrt, log, pi, prod, sin, sqrt
import os
from pathlib import Path
import re
import subprocess


def check_lean():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / "VerifiedCore"
    version = (core / "lean-toolchain").read_text().strip()
    assert version == "leanprover/lean4:v4.32.0"
    f = here / "Audit.lean"
    text = f.read_text()
    names = re.findall(r"^(?:theorem|def) (\w+)", text, re.M)
    assert len(names) == len(set(names)) == 42
    assert len(re.findall(r"^theorem ", text, re.M)) == 36
    assert not re.search(r"\b(axiom|unsafe|sorry|admit|native_decide|set_option|opaque)\b", text)
    assert re.findall(r"^#print axioms Transit222\.(\w+)$", text, re.M) == names
    libs = sorted((core / ".lake" / "packages").glob("*/.lake/build/lib/lean"))
    assert libs
    process = subprocess.run(["elan", "run", version, "lean", "-j2",
                              "-DwarningAsError=true", str(f)],
                             env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
                             stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if process.returncode:
        print(process.stdout)
        process.check_returncode()
    ax = re.findall(r"'Transit222\.(\w+)' depends on axioms: \[([^\]]+)\]", process.stdout)
    ax += [(n, "") for n in re.findall(
        r"'Transit222\.(\w+)' does not depend on any axioms", process.stdout)]
    assert sorted(n for n, _ in ax) == sorted(names)
    assert all(not a or set(a.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for n, a in ax)
    print("Lean 4.32.0  36 theorems, 6 definitions, checked all axiom sets")


def near(x, y, tol=1e-11):
    assert abs(x-y) <= tol * max(1., abs(x), abs(y)), (x, y)


def normalize(p):
    total = sum(p.values())
    return {z: Q(v, total) for z, v in p.items()}


def push(p, f):
    d = {}
    for k, v in p.items():
        key = f(*k)
        d[key] = d.get(key, 0) + v
    return d


def likelihood(p):
    left = push(p, lambda x, y: x)
    right = push(p, lambda x, y: y)
    return {z: w/(left[z[0]]*right[z[1]]) for z, w in p.items()}



def cap(x):
    # Replace sqrt by an upper rational with error at most 1e-12.
    n = 10**12
    b = isqrt(x.numerator*n*n//x.denominator)
    return Q(b + (b*b*x.denominator < x.numerator*n*n), n)


def sign(perm):
    return (-1)**sum(y < x for i, x in enumerate(perm) for y in perm[i+1:])


def cross(key, perm):
    return tuple((a, key[perm[i]][1]) for i, (a, b) in enumerate(key))


def mass(table, key):
    return prod(table[e] for e in key)


def check_cycle(table, p, q, h):
    # Literal double-circle change of variables, upper and lower records.
    P = push(p, lambda a, b, a1, b1: (a, b))
    Q0 = push(q, lambda a, b, a1, b1: (a, b))
    L = likelihood(Q0)
    vals = [(2, (1, 0), (0,)), (3, (1, 2, 0), (1, 2)),
            (3, (2, 0, 1), (2,)), (4, (1, 0, 3, 2), (0, 3))]
    count = 0
    for n, perm, E in vals:
        def score(key):
            return prod(L[key[j]] for j in E)
        ratio, weight = {}, {}
        for key in product(P, repeat=n):
            changed = cross(key, perm)
            ratio[key] = mass(table, changed)/mass(table, key)
            weight[key] = score(key)
        left = fsum(float(mass(P, key)*ratio[key])*sqrt(weight[key]) for key in ratio)
        center = bound = 0
        for key in product(p, repeat=n):
            x = tuple(e[:2] for e in key)
            y = tuple(e[2:] for e in key)
            changed = tuple(a+b for a, b in zip(cross(x, perm), cross(y, perm)))
            actual = mass(p, key)*ratio[x]*ratio[y]
            estimate = mass(q, changed)*h**n
            assert actual <= estimate
            center += actual*weight[x]
            bound += estimate*weight[x]
            count += 1
        assert bound == h**n and center <= bound
        assert left**2 <= float(center)+2e-12
    print("EXT6-7  exact switched pairs", count, "rational cap", float(h))


def posterior_tests(k, p, h):
    # Enumerate actual observed ordered lists, including every repeated slot.
    stats = []
    for n in (2, 3, 4):
        perms = tuple(permutations(range(n)))
        total = rr = tt = mm = true_t = disagreement = 0
        for visible in product(p, repeat=n):
            weights = {s: mass(p, cross(visible, s)) for s in perms}
            c = sum(weights.values())/factorial(n)
            total += c
            pi0 = normalize(weights)
            pi1 = normalize({s: mass(k, cross(visible, s)) for s in perms})
            z0 = sum(sign(s)*pi0[s] for s in perms)
            z1 = sum(sign(s)*pi1[s] for s in perms)
            # Draw one independent return each way. Squaring is two such rounds.
            agree = sum(pi0[s]*pi1[s] for s in perms)
            bad = sum(pi0[s]*pi1[t] for s, t in product(perms, repeat=2)
                      if sign(s) != sign(t))
            assert 1-2*bad == z0*z1
            assert 1-(z0*z1)**2 <= 4*(1-agree)
            rr += c*agree
            tt += c*(1-2*bad)**2
            true_t += c*z0**2
            mm += c*max(pi0.values())
            disagreement += c*bad
        assert total == 1 and 0 <= rr <= mm <= 1 and 0 <= tt <= true_t <= 1
        stats.append((n, round(float(rr), 9), round(float(tt), 9), round(float(disagreement), 9)))
    print("EXT13-15  n, collision, squared parity, one-round odd", stats)
    # Test the marked rectangle argument on all nonempty subsets of the table.
    L = likelihood(p)
    a = {z: sum(v*min(1, mass(k, cross((z, y), (1, 0)))/(k[z]*k[y]))
                for y, v in p.items()) for z in p}
    checked = 0
    for mask in range(1, 1 << len(p)):
        D = [z for j, z in enumerate(p) if (mask >> j) & 1]
        m = sum(p[z] for z in D)
        assert m**7 <= max(L[z] for z in D)**4 * max(a[z] for z in D) * (1+h)
        checked += 1
    print("EXT22  all report masks", checked)


def spectral(p, q, k, h):
    a = push(p, lambda i, j, u, v: (i, j))
    b = push(q, lambda i, j, u, v: (i, j))
    c = push(p, lambda i, j, u, v: (u, v))
    I, J, T = map(likelihood, (a, b, c))
    nu = push(c, lambda u, v: v)
    B = {(v, t): fsum(float(w*k[u, t]*nu[t]/(k[u, v]*nu[v]))*sqrt(J[i, j])
                      for (i, j, u, vv), w in p.items() if vv == v)
         for v, t in product(nu, repeat=2)}
    vec = dict.fromkeys(nu, 1.)
    for _ in range(100):
        nextvec = {v: fsum(B[v, t]*vec[t] for t in nu) for v in nu}
        lam = max(nextvec.values())
        vec = {v: x/lam for v, x in nextvec.items()}
    for v in nu:
        near(lam*vec[v], fsum(B[v, t]*vec[t] for t in nu))
    assert lam <= sqrt(h)+1e-12
    s = {(u, v): float(k[u, v])*vec[v]/fsum(float(k[u, t]*nu[t])*vec[t] for t in nu)
         for u, v in c}
    near(fsum(float(w)*sqrt(J[i, j])/s[u, v] for (i, j, u, v), w in p.items()), lam)
    near(fsum(float(w/T[e])*s[e] for e, w in c.items()), 1)
    e = fsum(float(w)*float(I[i, j]/T[u, v]**2)**(1/6)
             for (i, j, u, v), w in p.items())
    assert e**3 <= float(h)+1e-12
    print("EXT9-12  moment, PF, cap", e, lam, sqrt(h))
    posterior_tests(k, c, h)

def closed_example():
    D = range(2)
    pairs = list(product(D, repeat=2))
    F = {(i, j): Q(i == j) for i, j in pairs}
    G = dict(zip(pairs, map(Q, [1, 0, Q(1, 4), 1])))
    K = dict(zip(pairs, map(Q, [24, 12, 8, 16])))
    joint = {(i, j, u, v): F[i, u]*K[u, v]*G[v, j]
             for i, j, u, v in product(D, repeat=4)}
    M = push(joint, lambda i, j, u, v: (i, j))
    assert M[0, 1] == M[1, 0] and M[0, 0]*M[1, 1] > M[1, 0]**2
    row = list(permutations(D))
    C = tuple(product(row, repeat=2))
    stacks = {(f, g): {(i, j): M[f[i], g[j]] for i, j in pairs} for f, g in C}
    S = {((i, a), (j, b)): sum(m[i, j]*m[a, b] for m in stacks.values())/len(C)
         for (i, a), (j, b) in product(pairs, repeat=2)}
    d = {x: cap(S[x, x]) for x in pairs}
    assert all(S[x, y] == S[y, x] and S[x, y]**2 <= S[x, x]*S[y, y]
               for x, y in S)
    full = {(i, j, a, b): M[i, j]*M[a, b]*S[(i, a), (j, b)]
            for i, j, a, b in product(D, repeat=4)}
    ref = {(i, j, a, b): M[i, j]*M[a, b]*d[i, a]*d[j, b] for i, j, a, b in full}
    h = sum(ref.values())/sum(full.values())
    tr2 = sum(s*s for s in S.values())
    assert sum(full.values()) == tr2
    assert sum(d[x]*s*d[y] for (x, y), s in S.items()) == h*tr2
    for (i, j, a, b), value in full.items():
        assert value == sum(M[i, j]*r[i, j]*M[a, b]*r[a, b]
                            for r in stacks.values())/len(C)
    bar = {((f, ff), (g, gg)): sum(stacks[f, g][z]*stacks[ff, gg][z] for z in pairs)
           for f, g, ff, gg in product(row, repeat=4)}
    assert sum(v**2 for v in bar.values())/len(C)**2 == tr2
    assert sum(bar[x, x] for x in C)/len(C) >= (M[0, 0]+M[1, 1])**2/2
    check_cycle(M, normalize(full), normalize(ref), h)

    def expanded(x):
        y = push(x, lambda i, j, a, b: (i, j))
        return normalize({e: w*y[e[:2]]/M[e[:2]] for e, w in joint.items() if w})
    spectral(expanded(full), expanded(ref), K, h)


def finite_group():
    # S3 plaquette class weight 1 + 3 * 1_{holonomy = 1}.
    # f b g^-1 a^-1 = identity iff f b = a g.
    group = list(permutations(range(3)))
    edges = list(product(group, repeat=2))
    mul = {(a, b): tuple(a[x] for x in b) for a, b in edges}
    M = {(f, g): {(a, b): 1+3*(mul[f, b] == mul[a, g]) for a, b in edges}
         for f, g in edges}
    assert any(any(m[a, b] != m[b, a] for a, b in edges) for m in M.values())
    S = {((a, aa), (b, bb)): sum(m[a, b]*m[aa, bb] for m in M.values())
         for a, b, aa, bb in product(group, repeat=4)}
    # S is a constant plus a positive multiple of equality of conjugacy classes.
    inv = {a: tuple(a.index(j) for j in range(3)) for a in group}
    def kind(edge):
        z = mul[inv[edge[0]], edge[1]]
        return sum(i == j for i, j in enumerate(z))
    kinds = {x: kind(x) for x in edges}
    count = {h: sum(k == h for k in kinds.values()) for h in set(kinds.values())}
    for (x, y), z in S.items():
        assert z == 72 + (324//count[kinds[x]] if kinds[x] == kinds[y] else 0)
    S2 = {(x, y): sum(S[x, z]*S[z, y] for z in edges) for x, y in S}
    assert all(v > 0 and v**2 <= S2[x, x]*S2[y, y] for (x, y), v in S2.items())
    # Keep both reflected strips. Direct row mixture and integrated return agree.
    traces = sum(z*z for z in S.values())
    assert traces == sum(sum(m[z]*n[z] for z in edges)**2
                         for m in M.values() for n in M.values())
    assert traces == sum(S2[x, x] for x in edges)
    print("S3  full walls, squared trace (counting measure)", len(edges), traces)


def sharp():
    delta = Q(1, 100)
    eps = Q(1, 10**12)
    A = 1 + delta*eps
    M = {(0, 0): A, (0, 1): eps, (1, 0): eps, (1, 1): eps}
    p = {z: v*v for z, v in M.items()}
    q = {(0, 0): A, (0, 1): eps*(delta*A+eps),
         (1, 0): (1-delta)*eps**2, (1, 1): (1+delta)*eps**2}
    assert sum(p.values()) == sum(q.values())
    # Avoid subtraction of nearly equal doubles in the dominant cell.
    def robust_info(w):
        prob = normalize(w)
        from math import log1p
        return fsum(float(prob[z])*log1p(float(L-1)) for z, L in likelihood(prob).items())
    ratio = robust_info(p)/robust_info(q)
    assert 1.64 < ratio < 2.0
    # More moderate parameters for the exact two-orbit and rotated trace checks.
    A, e = Q(33, 32), Q(1, 4)
    s0 = A*A+3*e*e
    rowsq = (A+e)**2+(2*e)**2
    total = (A+3*e)**2
    old = 0
    for r in (1, 2, 4, 8, 16, 32):
        D = 2**r
        m = D**8
        s = s0**r
        dd = s/m
        do2 = (rowsq**r-s)**2/(m*m*(m-1))
        oo = (total**r-2*rowsq**r+s)/(m*(m-1))
        tr2 = dd**2+2*do2+oo**2
        assert 0 <= do2 <= dd*oo
        assert do2 <= dd**2*D**2/(m-1) and oo <= dd*D**2/(m-1)
        assert dd**2/tr2 > old
        old = dd**2/tr2
        lower = (A+e)**(4*r)/m**2/tr2
        assert lower > 1
    print("EXT29-33  base info ratio, r=32 off-diagonal mass, rotated trace lower",
          ratio, float(1-old), sqrt(lower))


def controls():
    def theta(t):
        return fsum(exp(-t*j*j) for j in range(-160, 161))
    for t in (.3, .8, 1.5, 5., 30.):
        near(theta(t), sqrt(pi/t)*theta(pi*pi/t))
    def E(k, x):
        return 2*k*asinh(sin(pi/(k*x)))
    k, Y = 2**20, 4
    cube = Y*E(k, Y)
    tube = Y*E(k, Y*512)
    near(cube, 2*pi)
    near(tube, 2*pi/512)
    assert (1-exp(-tube))**-6 > (1-exp(-cube))**-6
    for s in (1., 3., 5.):
        Z = lambda t: 1+3*exp(-t/2)
        near(Z(s)-2*Z(s+1)+Z(s+2), 3*exp(-s/2)*(1-exp(-.5))**2)
    assert 2**-20 < 1.e-6 and 4*sin(pi/k)**2*log(k) < 1.e-8
    near(4*sin(pi/4)**2, 2)
    print("U1, three Maxwell colours YE (cube / tube), conformal, thickness, bare", cube, tube)



def center_checks():
    # Q8, represented by signed 1, i, j, k as ±1, ±2, ±3, ±4.
    H = tuple(i for j in range(1, 5) for i in (j, -j))
    law = ((1, 2, 3, 4), (2, -1, 4, -3), (3, -4, -1, 2), (4, 3, -2, -1))
    def mul(x, y):
        return law[abs(x)-1][abs(y)-1] * (1 if x*y > 0 else -1)
    def inv(x):
        return x if abs(x) == 1 else -x
    assert all(mul(mul(x, y), z) == mul(x, mul(y, z)) for x, y, z in product(H, repeat=3))
    def W(x, y):
        return 9 if x == y else 1 if x == -y else 3
    walls = ((4, 1, 1), (2, 1, -3), (-3, 4, -2), (3, 1, 1), (4, 3, -1))
    def flip(a):
        u, p, q = a
        return u, -p, -q
    # Two time steps, one transverse link at the interior row, pins at both ends.
    def pieces(x, y):
        u, p, q = x
        v, a, b = y
        for r, t in product(H, repeat=2):
            fixed = W(1, inv(r))*W(1, inv(t))
            fresh = (W(u, mul(mul(r, v), inv(t))), W(p, mul(r, a)), W(q, mul(t, b)))
            yield fixed, fresh
    def electric(x, y):
        return sum(fixed*prod(fresh) for fixed, fresh in pieces(x, y))
    E = {}
    tests = 0
    for a, b in product(walls, repeat=2):
        e = electric(a, b), electric(a, flip(b))
        assert e == (electric(flip(a), flip(b)), electric(flip(a), b))
        E[a, b] = e
        norm = sum(e)
        # Re-sample on the open quotient. For each of the three unknown links
        # the common coarse box has weight 1; the fine singleton has weight W-1.
        samples, factors = {}, {}
        for y in (b, flip(b)):
            for fixed, rows in pieces(a, y):
                for fine in product((0, 1), repeat=3):
                    tag = tuple(x if bit else 0 for x, bit in zip(a, fine))
                    num = prod((v-1 if bit else 1) for v, bit in zip(rows, fine))
                    post = Q(fixed*prod(rows), norm)*Q(num, prod(rows))
                    samples[tag] = samples.get(tag, 0)+post
                    factors[tag] = factors.get(tag, 0)+fixed*num
        assert sum(samples.values()) == 1
        for tag, p in samples.items():
            assert norm*p == factors[tag]
            tests += 1
    assert any(a != b for a, b in E.values())
    trials = 0
    diff = 0
    for path in product(walls, repeat=4):
        kernels = [E[x, y] for x, y in zip(path, path[1:])]
        open_mass = loop_mass = 0
        for signs in product((0, 1), repeat=4):
            term = prod(k[s ^ t] for k, s, t in zip(kernels, signs, signs[1:]))
            open_mass += term
            if signs[0] == signs[-1]:
                loop_mass += 2*term
        assert open_mass == 2*prod(a+b for a, b in kernels)
        diff += loop_mass != open_mass
        trials += 1
    assert diff > 0
    print("EXT35-39  Q8 report cells, paths, distinct closed sums", tests, trials, diff)


def main():
    ap = ArgumentParser()
    ap.add_argument("--lean", action="store_true")
    args = ap.parse_args()
    assert __debug__, "run without -O"
    document = Path(__file__).with_name("README.md")
    text = document.read_text()
    assert text.count(r"\(") == text.count(r"\)")
    assert text.count(r"\[") == text.count(r"\]")
    tags = re.findall(r"\\tag\{EXT(\d+)\}", text)
    assert list(map(int, tags)) == list(range(1, 43))
    finite_group()
    center_checks()
    closed_example()
    sharp()
    controls()
    if args.lean:
        check_lean()
    print("EXT222 checks passed")


if __name__ == "__main__":
    main()

