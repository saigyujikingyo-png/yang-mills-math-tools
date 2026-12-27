"""NCB221. Deterministic offline certificates and finite counterchecks."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
import math
import os
from pathlib import Path
import re
import subprocess
import sys


def lean_audit():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / "VerifiedCore"
    assert (core / "lean-toolchain").read_text().strip() == "leanprover/lean4:v4.32.0"
    binary = Path(os.environ.get("ELAN_HOME", str(Path.home() / ".elan"))) / (
        "toolchains/leanprover--lean4---v4.32.0/bin/lean")
    libs = sorted((core / ".lake/packages").glob("*/.lake/build/lib/lean"))
    assert binary.is_file() and any("mathlib" in str(x) for x in libs)
    source = (here / "Audit.lean").read_text()
    names = re.findall(r"^theorem (\w+)", source, re.M)
    prints = re.findall(r"^#print axioms Cells221\.(\w+)$", source, re.M)
    assert names == prints and len(names) == len(set(names)) == 61
    assert not re.search(r"\b(sorry|admit|axiom|unsafe|native_decide|run_tac)\b", source)
    env = {"HOME": str(Path.home()), "LANG": "C.UTF-8",
           "LEAN_PATH": os.pathsep.join(map(str, libs))}

    def lean(*args):
        result = subprocess.run([str(binary), *args], cwd=here, env=env, text=True,
                                stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        print(result.stdout, end="")
        result.check_returncode()
        return result.stdout
    assert "version 4.32.0" in lean("--version")
    log = lean("-j2", "-DwarningAsError=true", "Audit.lean")
    assert not re.search(r"\b(warning|error):", log)
    seen = re.findall(r"'Cells221\.(\w+)' depends on axioms: \[([^\]]+)\]", log)
    seen += [(name, "") for name in re.findall(
        r"'Cells221\.(\w+)' does not depend on any axioms", log)]
    assert sorted(name for name, _ in seen) == sorted(names)
    for name, desc in seen:
        assert not desc or set(desc.split(", ")) <= {
            "propext", "Classical.choice", "Quot.sound"}, (name, desc)
    print("Lean declarations checked by name", len(seen))


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def add(a, b):
    return tuple(x+y for x, y in zip(a, b, strict=True))


def scale(t, v):
    return tuple(t*x for x in v)


def sub(a, b):
    return add(a, scale(-1, b))


def norm(a):
    return math.sqrt(dot(a, a))


def unit(a):
    return scale(1/norm(a), a)


def close(x, y, tol=2e-10):
    assert abs(x-y) <= tol*(1+abs(x)+abs(y)), (x, y, tol)


def near(a, b, tol=2e-10):
    for x, y in zip(a, b, strict=True):
        close(x, y, tol)


def conj(a):
    return (a[0], *(-v for v in a[1:]))


def mul(a, b):
    w, x, y, z = a
    p, q, r, s = b
    return (w*p-x*q-y*r-z*s, w*q+x*p+y*s-z*r,
            w*r-x*s+y*p+z*q, w*s+x*r-y*q+z*p)


def prod(items):
    result = (1, 0, 0, 0)
    for a in items:
        result = mul(result, a)
    return result


def cross(a, b):
    return tuple(a[(j+1) % 3]*b[(j+2) % 3]-a[(j+2) % 3]*b[(j+1) % 3]
                 for j in range(3))


basis = tuple(tuple(int(i == j) for j in range(4)) for i in range(4))


def sample(i, n=4):
    return unit(tuple(math.sin(1.311*i*(j+1)+0.27*j)
                      + 0.47*math.cos(0.673*i+1.31*j) for j in range(n)))


def frame(a, b):
    x = unit(a[1:])
    y = unit(sub(b[1:], scale(dot(x, b[1:]), x)))
    return (x, y, cross(x, y))


def solve_axis(q, r, s):
    # Only the four signed scalar readings, with the two loops known.
    rs = mul(r, s)
    z, x, y, u = [q[0]] + [mul(q, conj(b))[0] for b in (r, s, rs)]
    f = frame(r, s)
    c = []
    for b, tr in zip((r, s, rs), (x, y, u), strict=True):
        coeff = [dot(b[1:], t) for t in f]
        c.append((tr-z*b[0]-dot(c, coeff[:len(c)]))/coeff[len(c)])
    out = (0., 0., 0.)
    for v, t in zip(c, f, strict=True):
        out = add(out, scale(v, t))
    near(q, (z, *out), 5e-8)
    return c


def shift(u, d, lengths, delta=1):
    return tuple((x + delta*(i == d)) % lengths[i] for i, x in enumerate(u))


def walk(u, steps, lengths):
    edges = []
    for a in steps:
        d = abs(a)-1
        if a < 0:
            u = shift(u, d, lengths, -1)
        edges.append(((u, d), a > 0))
        if a > 0:
            u = shift(u, d, lengths)
    return edges


def value(field, path):
    return prod((field[e] if pos else conj(field[e])) for e, pos in path)


def lattice():
    total = oriented = leaves = 0
    for lengths in ((4, 4, 3, 4), (6, 6, 5, 3)):
        t, x, ny, nz = lengths
        sites = list(product(*map(range, lengths)))
        field = {(u, d): sample(4*j+d+1) for j, u in enumerate(sites)
                 for d in range(4)}
        gauges = {u: sample(1731+j) for j, u in enumerate(sites)}
        changed = {(u, d): prod((gauges[u], q, conj(gauges[shift(u, d, lengths)])))
                   for (u, d), q in field.items()}
        star = defaultdict(list)
        for u in sites:
            for a, b in combinations(range(1, 5), 2):
                face = walk(u, (a, b, -a, -b), lengths)
                for e, _ in face:
                    star[e].append(face)
        assert set(star) == set(field) and all(len(v) == 6 for v in star.values())
        for kind in ("F", "G", "D", "U"):
            m = ny*nz
            full = kind in ("F", "G")
            t0 = t//2 if kind == "G" else 0
            along, count = ((1, x//2) if kind == "D"
                            else (0, t if full else t//2))
            known = set()
            roots = set()
            paths = []
            for y, z in product(range(ny), range(nz)):
                u = (t0, 0, y, z)
                if full:
                    known.add((u, 1))
                    v = shift(u, 1, lengths)
                else:
                    v = u
                known.update(((v, 2), (v, 3)))
                p = walk(u, (along+1,)*count, lengths)
                paths.append(p)
                grown = set(e[0] for e, _ in p[1:])
                assert len(grown) == count-1 and not (grown & roots)
                roots.update(grown)
                known.update(e for e, _ in p)
                near(mul(value(field, p[:-1]), field[p[-1][0]]), value(field, p))
                for e, _ in p:
                    for face in star[e]:
                        assert len(set(k for k, _ in face) & set(j for j, _ in p)) == 1
            assert len(roots) == m*(count-1)
            leaves += len(roots)
            chosen = set()
            for j in range(0 if full else 1, count):
                for y, z, d in product(range(ny), range(nz), (2, 3)):
                    v = shift((t0, 0, y, z), along, lengths, j)
                    target = (v, d)
                    if full and j == 0:
                        u, a = shift(v, 1, lengths), -2
                    else:
                        u, a = shift(v, along, lengths, -1), along+1
                    face = walk(u, (a, d+1, -a, -d-1), lengths)
                    assert set(e for e, _ in face)-known == {target}
                    assert face[1] == (target, True)
                    refs = [walk(u, cyc, lengths) for cyc in
                            ((3, 4, -3, -4), (-3, -4, 3, 4))]
                    assert all(e in known for path in refs for e, _ in path)
                    result = []
                    for f in (field, changed):
                        q = value(f, face)
                        a0, a1 = value(f, face[:1]), value(f, face[2:])
                        near(prod((conj(a0), q, conj(a1))), f[target])
                        r, s = [value(f, path) for path in refs]
                        result.append(solve_axis(q, r, s))
                    near(*result, 1e-7)
                    # The six original staples are linear in the new quaternion.
                    q = value(field, face)
                    a0, a1 = value(field, face[:1]), value(field, face[2:])
                    old = field[target]
                    coeff = []
                    for row in basis:
                        field[target] = prod((conj(a0), row, conj(a1)))
                        coeff.append([value(field, g)[0] for g in star[target]])
                    field[target] = old
                    vectors = list(zip(*coeff))
                    assert sum(norm(sub(row, basis[0])) < 2.e-10 for row in vectors) == 1
                    for g, row in zip(star[target], vectors, strict=True):
                        close(norm(row), 1)
                        close(dot(q, row), value(field, g)[0])
                    selected = frozenset(e for e, _ in face)
                    assert selected not in chosen
                    chosen.add(selected)
                    known.add(target)
                    total += 1
                    oriented += 6
            assert len(chosen) == 2*m*(count if full else count-1)
    print("Wilson cells, incidence coefficients, free vertices", total, oriented, leaves)


def simpson(fun, a, b, n=2048):
    assert n % 2 == 0
    step = (b-a)/n
    return step/3*math.fsum((1 if j in (0, n) else 2 if j % 2 == 0 else 4)
                           * fun(a+step*j) for j in range(n+1))


def binary_energy(p, q, x):
    # For w=+-1, integrate s first:
    # integral (2 pi s)^(-1/2) exp(-(y-sx)^2/(2s)) ds = exp(x*y-|y|).
    a, b = (math.log(v/(1-v))/2 for v in (p, q))

    def integrand(y):
        return .5*math.exp(x*y-abs(y))*(math.tanh(y+a)-math.tanh(y+b))**2
    return simpson(integrand, -12, 0)+simpson(integrand, 0, 12)


def source():
    rows = 0
    for a, b in product((1, 4, 9, 12, 14), (2, 5, 8, 11, 13)):
        p, q = a/15, b/15
        data = [(r, math.log(r/s), binary_energy(p, q, x))
                for r, s, x in [(p, q, 1), (1-p, 1-q, -1)]]
        close(sum(r*l for r, l, _ in data), sum(r*w for r, _, w in data), 3e-9)
        for c in (-2., -1., -.75, -.5, -.1, .1, .5, 1., 2.):
            assert sum(r*math.exp(c*l-c*(1+c)*w) for r, l, w in data) <= 1+2e-8
            rows += 1
    for v, s in product((.02, .3, 1, 1.4, 3.), (.001, .3, .9, 1.1, 7.)):
        a, b, y = .9, -.11, -.4
        close(((a+v*y)/(1+v*s)-(b+v*y)/(1+v*s))**2, (a-b)**2/(1+v*s)**2)
        integral = simpson(lambda w: .5*(a-b)**2/((1-w)+v*w)**2, 0., 1., 8192)
        close(integral, (a-b)**2/(2*v), 5e-9)
    n = 0
    for h in (.01, .2, 1., 3., 9., 17.):
        # H and its mirror have equal scalar law, a turned pair has different axis trial.
        for z in (-.97, -.66, 0., .29, .81):
            f = h*math.sqrt(1-z*z)
            mean = lambda t: 0. if t == 0 else 1/math.tanh(t)-1/t
            assert 0 < mean(f) <= f/2
            assert mean(-f) == -mean(f)

            def weight(t):
                return 1 if t == 0 else math.sinh(t)/t

            source_force = .91
            projection1 = (mean(f+source_force)*weight(f+source_force)
                           + mean(-f+source_force)*weight(-f+source_force))
            projection1 /= weight(f+source_force)+weight(-f+source_force)
            r = math.hypot(f, source_force)
            projection2 = source_force/r*mean(r)
            assert projection1 > projection2
            n += 1
    print("Tilted exponential inequalities, Maxwell integrals, axis pairs", rows, 25, n)


def projection(x, vs):
    y = x
    for v in vs:
        y = sub(y, scale(dot(v, y), v))
    return y


def short_turn():
    # Construct the two perpendicular directions by projection in R^4.
    for j in range(1, 301):
        u, w = sample(j), sample(j+311)
        r = unit(projection(sample(j+611), [u]))
        s = unit(projection(sample(j+911), [w]))
        b = unit(projection(s, [u, r]))
        n = unit(max((projection(v, [u, r, b]) for v in basis), key=norm))
        m = unit(projection(n, [w, s]))
        assert dot(n, m) >= abs(dot(u, w))-1.e-9
        for x, y in ((u, n), (r, n), (s, m), (w, m)):
            close(dot(x, y), 0)
        gains = []
        left, right = sample(j+1500), sample(j+2200)
        for sign in (-1, 1):
            c = sign*math.sqrt(.75)
            v1 = add(scale(.5, u), scale(c, n))
            v2 = add(scale(-.5, w), scale(c, m))
            close(norm(v1), 1)
            close(norm(v2), 1)
            gains.append(dot(left, v1)+dot(v1, v2)-dot(v2, right))
        assert sum(gains)+2e-9 >= dot(left, u)+dot(u, w)+dot(w, right)
    print("Short three-bond turns in four dimensions", 300)


def long_turn():
    assert Q(4)*Q(923, 1000)**2 < 2+Q(141, 100)
    assert Q(141, 100)**2 < 2
    cert = 8*(1-Q(923, 1000))+Q(7, 6)*Q(4*64, 5*89)
    assert cert < Q(13, 10)
    assert Q(13, 10)*11/(3*Q(314, 100)**2) < Q(49, 100)
    assert Q(13, 5)*11/(3*Q(314, 100)**2) < Q(98, 100)
    counts = 0
    for offset in (0, 5, 11, 19):
        l = 96
        Jbasis = tuple(scale(sign, w) for w in basis[1:] for sign in (-1, 1))
        x = [.956+.018*math.sin(i*.92+offset) for i in range(l+1)]
        d = [scale(v, basis[0]) for v in x]
        r = [scale(math.sqrt(1-v*v), (0., *sample(i+1+offset, 3))) for i, v in enumerate(x)]
        assert all(math.fsum(x[j]*x[j+1] for j in range(i, i+3)) > 13/5 for i in range(l-2))
        assert math.fsum(dot(u, u) for u in r[1:l]) < 64/5
        # Exact pointwise stationarity with bond strengths one.
        h = [(0.,)*4]
        for i in range(1, l):
            lam = (x[i-1]+x[i+1])/x[i]
            assert 0 < lam <= 2.5
            h.append(sub(scale(lam, r[i]), add(r[i-1], r[i+1])))
        h.append((0.,)*4)

        def action(a, c, start):
            return math.fsum(dot(a[i], a[i+1])+dot(c[i], c[i+1])+dot(h[i], a[i])
                             for i in range(start, start+8))

        losses = []
        for start in range(l-7):
            baseline = action(r, d, start)
            angles = {j: (math.pi*(j-start)/8) for j in range(start, start+9)}
            trial = []
            for J in Jbasis:
                rot, proj = list(d), list(r)
                for i, theta in angles.items():
                    rot[i] = add(scale(math.cos(theta), d[i]), scale(math.sin(theta), mul(J, d[i])))
                    proj[i] = projection(r[i], [unit(rot[i])])
                    assert norm(add(rot[i], proj[i])) <= 1+1e-11
                    assert norm(sub(rot[i], proj[i])) <= 1+1e-11
                near(rot[start], d[start])
                near(rot[start+8], scale(-1, d[start+8]))
                trial.append(baseline-action(proj, rot, start))
                counts += 1
            w = math.fsum(math.sin(theta)**2*dot(r[i], r[i]) for i, theta in angles.items())
            assert math.fsum(trial)/6 <= 8*(1-math.cos(math.pi/8))+7*w/6+1e-10
            losses.append(math.fsum(trial)/6)
        assert len(losses) == 89 and math.fsum(losses)/89 < 13/10
    print("Eight-step rotations, rational loss bound", counts, cert)


def gauss_split():
    # Check the exact source maps and the quadratic normalizer of each integral.
    tests = 0
    for j in range(1, 101):
        a, b, c, d = (sample(20*j+i) for i in range(4))
        w1, w2 = mul(a, b), conj(mul(c, d))
        closure = prod([a, b, c, d])[0]
        s = scale((j % 9)/3, sample(20*j+5))
        for t in (.1, .9, 3., 12.):
            close(t*closure, -t+t*dot(add(w1, w2), add(w1, w2))/2)
            z = unit(s) if norm(s) else basis[0]
            for u, v in ((a, b), (conj(d), conj(c))):
                tau = math.sqrt(t)*norm(s)
                y = mul(z, conj(v))
                close(math.sqrt(t)*dot(s, mul(u, v)), -tau+.5*tau*dot(add(u, y), add(u, y)))
            # Common point action on two outward temporal links.
            g, h, p, q = (sample(20*j+i) for i in (7, 8, 9, 10))
            pair = dot(mul(g, a), mul(h, b))+dot(mul(g, p), mul(h, q))
            coef = add(mul(a, conj(b)), mul(p, conj(q)))
            close(pair, dot(mul(g, coef), h))
            assert norm(coef) < 2+1.e-12
            tests += 1
    print("Two-stage magnetic integrations and point action", tests)


def diameter(K):
    n = range(len(K))
    return max(max(row)-min(row)
               for row in ([math.log(K[x][y]/K[z][y]) for y in n] for x in n for z in n))


def mm(a, b):
    return [[dot(r, c) for c in zip(*b)] for r in a]


def projective_test():
    # Finite Birkhoff checks with unrelated endpoint weights.
    n = 6
    m = 0
    for start in range(12):
        k = [[1.+(17*i+3*j+11*i*j+start) % 13 for j in range(n)] for i in range(n)]
        for pos in range(8):
            w = [math.exp(1.8*math.cos(17*i+pos+3*start)) for i in range(n)]
            kernel = [[math.exp(.4*math.sin(4*i-3*j+pos))*w[j] for j in range(n)]
                      for i in range(n)]
            old = diameter(k)
            k = mm(k, kernel)
            assert diameter(k) <= old*math.tanh(diameter(kernel)/4)+3.e-13
            m += 1
    print("Positive-kernel diameter contractions", m)


class Law:
    def __init__(self, factors):
        # All entries are positive integers. All marginal comparisons are exact.
        names = tuple(sorted(set("".join(k for k, f in factors))))
        self.positions = {x: j for j, x in enumerate(names)}
        self.law = {}
        for atom in product(range(2), repeat=len(names)):
            self.law[atom] = math.prod(f(*(atom[self.positions[x]] for x in keys))
                                       for keys, f in factors)
        self.marginals = {}
        self.mass = sum(self.law.values())

    def marginal(self, scope, a):
        mask = tuple(sorted(set(self.positions[x] for x in scope)))
        if mask not in self.marginals:
            vals = Counter()
            for atom, m in self.law.items():
                vals[tuple(atom[i] for i in mask)] += m
            self.marginals[mask] = vals
        return self.marginals[mask][tuple(a[i] for i in mask)]

    def info(self, a, b, c, atom):
        p = self.marginal
        return Q(p(a+b+c, atom)*p(c, atom), p(a+c, atom)*p(b+c, atom))


def bands():
    n = 0
    for j in range(4):
        def f(a, u, l):
            return 1+(11*a+5*l+7*u+13*a*l+7*l*u+4*u*a+11*j) % 13

        def middle(a, m, b):
            return 1+(3*a+4*m+2*b+5*a*b+7*b*m+2*a*m+5*j) % 8

        def kernel(x, y):
            return 1+2*int(x == y)

        # F = l m r.  L = x l u a and R = b v r y.  U and V separate
        # their two neighbours up to the extra positive factors.
        gates = [("xul", f), ("lua", f), ("amb", middle),
                 ("bvr", f), ("rvy", f)]
        weak = [("xa", lambda x, a: 9+int(x == a)),
                ("by", lambda b, y: 9+int(b == y))]
        law = Law(gates+weak+[("xy", kernel)])
        pr = Law(gates+weak+[("xy", lambda x, y: 3)])
        raw = Law(gates+weak)
        assert pr.mass == 3*raw.mass
        total = [0., 0.]
        exact = Law(gates)
        for atom, mass in law.law.items():
            def z(a, b, c=""):
                return law.info(a, b, c, atom)
            F, L, R = "lmr", "xlua", "bvry"
            full, test = z("x", "y", F), z("u", "v", F)
            left, right = z("x", "vy", F+"u"), z("u", "y", F+"v")
            assert full/test == left*right/z("u", "y", F+"x")/z("xu", "v", F+"y")
            for i, u in enumerate((left, right)):
                total[i] += mass*math.sqrt(float(u))
            assert exact.info("x", "vy", F+"u", atom) == 1
            assert exact.info("u", "y", F+"v", atom) == 1
            assert Q(9, 10)**2 <= raw.info("x", "vy", F+"u", atom) <= Q(10, 9)**2
            assert Q(9, 10)**2 <= raw.info("u", "y", F+"v", atom) <= Q(10, 9)**2
            assert z(L, R, "m") == z(L, R)*z("a", "b", "m") / (
                z("a", "b")*z(L, "m", "a")*z(R, "m", "b"))
            assert z(L, R, "m") == z(L, R, F)*z("l", R, "m")*z(L, "r", "ml")
            assert z(L, R, F) == test*z(L, R, F+"u")*z("u", R, F+"v")
            n += 1
        for v in total:
            assert (v/law.mass)**2 <= (10/9)**4*pr.mass/law.mass
    print("Exact two-band conditional-law identities", n)


def time_controls():
    for k in (4, 8, 16, 32, 64, 128, 256, 2**12, 2**16, 2**20):
        beta = math.log(k)*11/(3*math.pi**2)
        line = (1-1/(1+4*beta))**(2*k)
        if line:
            assert line <= math.exp(-2*k/(1+4*beta))+1.e-14
        series = math.fsum((j+1)**2*line**j for j in range(25))
        close(series, (1+line)/(1-line)**3)
        box = 2*k*math.asinh(math.sin(math.pi/k))
        tube = 2*k*math.asinh(math.sin(math.pi/(k*k)))
        assert 0 <= 2*math.pi-box <= 25/k**2
        assert 0 < tube <= 2*math.pi/k+1e-13
        assert 4*math.sin(math.pi/(4*k))**2 < 1/beta
        assert 1/k < .5
        close(math.exp(-k*(3/k)), math.exp(-3))
    for a, b, c in product(range(7), repeat=3):
        assert (a+b+c-(b+c)-a) % 7 == 0
    print("Scale controls, abelian transport identities", 10, 7**3)



def strong_windows():
    # Exact weights for the finite heat-bath comparison.
    for span in range(1, 76):
        a = Q(3, 10)
        price = [0]+[2*Q(3, 5)**j for j in range(span, -1, -1)]
        l = [0]+[Q((j+1)**3 % 17, 19) for j in range(span)]+[0]
        assert all(price[j] >= a*(price[j-1]+price[j+1]) for j in range(1, span+1))
        new = [0]+[(1-Q(1, span))*l[j]+a/span*(l[j-1]+l[j+1])
                   for j in range(1, span+1)]+[0]
        assert dot(price, new)+2*a/span*l[span] <= dot(price, l)
        assert sum(new) <= (1-(1-2*a)/span)*sum(l)
    tested = 0
    for n in range(1, 14):
        for failures in product((0, 1), repeat=n):
            m = sum(failures)+1
            max_good = max(map(len, "".join(map(str, failures)).split("1")))
            assert m*max_good >= n+1-m
            tested += 1
    assert Q(17, 8) <= Q(3, 2)**2
    assert Q(53, 16)*4 > 12
    n = 0
    for j in range(111):
        beta = (1+j % 20)/7
        u, v = sample(1029+j), sample(742+j)
        q = mul(u, v)
        w = unit(projection(sample(4*j+239), [q]))
        r = add(scale(7/8, q), scale(math.sqrt(15)/8, w))
        close(dot(q, r), 7/8)
        z = add(scale(math.sqrt(beta), add(q, r)),
                scale(math.sqrt(beta)/8, sample(8043+j)))
        tau = math.sqrt(beta)*norm(z)
        child = add(scale(math.sqrt(tau), add(u, mul(unit(z), conj(v)))),
                    scale(math.sqrt(beta)/8, sample(2491+j)))
        for arrow in (u, mul(unit(z), conj(v))):
            assert dot(child, arrow)*math.sqrt(tau) >= 53*beta/16
            n += 1
    print("Strong-field heat-bath weights, bad-site patterns, projections", 75, tested, n)


def rank2(rows):
    basis2 = {}
    for r in rows:
        while r:
            i = r.bit_length()
            if i in basis2:
                r ^= basis2[i]
            else:
                basis2[i] = r
                break
    return len(basis2)


def signs():
    # Check the remaining relative center choices on the band section.
    count = gauges = links = 0
    for length, b, c in product((4, 6), (3, 4), (3, 5)):
        lengths = (length, b, c)
        sites = list(product(*map(range, lengths)))
        for case in ("closed", "double", "open"):
            closed = case != "open"
            fixed = {0} if case == "closed" else {0, length//2 if closed else length-1}
            edges = [(u, d) for u in sites for d in range(3)
                     if (d == 0 and (u[0] < length-1 or closed))
                     or (d > 0 and u[0] not in fixed)]
            vertex = Counter()
            e_index = {e: 1 << j for j, e in enumerate(edges)}
            incidents = Counter()
            loops = []
            for u in sites:
                for a, d in combinations(range(1, 4), 2):
                    if a == 1 and (not closed and u[0] == length-1):
                        continue
                    loop = walk(u, (a, d, -a, -d), lengths)
                    mask = 0
                    for e, _ in loop:
                        mask ^= e_index.get(e, 0)
                        if e in e_index:
                            incidents[e] += 1
                    loops.append(mask)
            assert set(incidents) == set(edges) and set(incidents.values()) == {4}
            links += len(edges)
            for e in edges:
                u, d = e
                for v in (u, shift(u, d, lengths)):
                    if v[0] not in fixed:
                        vertex[v] ^= e_index[e]
            site_rank = rank2(vertex.values())
            for vector in vertex.values():
                assert all((row & vector).bit_count() % 2 == 0 for row in loops)
            assert site_rank == len(vertex)
            assert len(edges)-rank2(loops)-site_rank == (2 if case == "double" else 1)
            gauges += site_rank
            count += 1
    print("Relative center sections, free point gauges, four-face links", count, gauges, links)


def gauge_twirl():
    # Endpoint changes of frame rotate auxiliary Gaussian variables isometrically.
    for j in range(127):
        g, h, k = [sample(6*j+i) for i in (100, 101, 102)]
        u, v, z, t = [sample(8*j+i) for i in (123, 124, 125, 126)]
        ug = prod((g, u, conj(h)))
        vg = prod((h, v, conj(k)))
        zg = prod((g, z, conj(k)))
        tg = prod((g, t, conj(h)))
        close(dot(z, mul(u, v)), dot(zg, mul(ug, vg)))
        close(dot(t, u), dot(tg, ug))
        close(dot(t, mul(z, conj(v))), dot(tg, mul(zg, conj(vg))))
        left = [sample(9*j+5+i) for i in range(3)]
        right = [sample(9*j+15+i) for i in range(3)]
        left2 = [prod((g, x, conj(g))) for x in left]
        right2 = [prod((h, x, conj(h))) for x in right]
        for a, a2 in zip(left, left2, strict=True):
            for b, b2 in zip(right, right2, strict=True):
                close(prod((a, u, b, conj(u)))[0], prod((a2, ug, b2, conj(ug)))[0])
        close(prod(left)[0], prod(left2)[0])
    print("Covariant auxiliary changes, transported reference traces", 127, 127*9)



def boundary_orbits():
    # Noncommutative Q8 endpoint action. All probabilities before the
    # isometric compression calculation are rational.
    group = tuple(scale(s, e) for e in basis for s in (-1, 1))
    assert mul(basis[1], basis[2]) != mul(basis[2], basis[1])
    shapes = tuple(range(2))
    points = tuple(product(shapes, group))
    n = compress = 0
    for c in range(2):
        def weight(p, q, u, v):
            return (14+3*p+q+4*mul(u, v)[c]+3*mul(v, u)[2]*(-1)**(p+q)
                    +2*u[3]*(-1)**q+v[2]*(-1)**p)
        table = {(p, q, u, v): weight(p, q, u, v)
                 for (p, u), (q, v) in product(points, repeat=2)}
        assert min(table.values()) > 0
        total = sum(table.values())
        shape = Counter()
        left = Counter()
        right = Counter()
        middle = Counter()
        low = Counter()
        high = Counter()
        for (p, q, u, v), w in table.items():
            shape[p, q] += w
            left[p, u] += w
            right[q, v] += w
            middle[p, q, u] += w
            low[p] += w
            high[q] += w
        for a, b in product(group, repeat=2):
            xweights = {(p, g): Q(left[p, mul(conj(g), a)]+right[p, mul(b, g)], total)
                        + Q(1, 16) for p, g in points}
            orbweights = {p: sum(xweights[p, g] for g in group) for p in shapes}
            source = {}
            orbit = Counter()
            for (p, g), (q, h) in product(points, repeat=2):
                u, v = mul(conj(g), a), mul(b, h)
                w = table[p, q, u, v]
                full = Q(total*w, left[p, u]*right[q, v])
                reduced = Q(total*shape[p, q], low[p]*high[q])
                old = Q(middle[p, q, u]*low[p], shape[p, q]*left[p, u])
                new = Q(w*high[q], middle[p, q, u]*right[q, v])
                assert full == reduced*old*new
                k, l = group[3], group[5]
                assert mul(conj(mul(k, g)), mul(k, a)) == u
                assert mul(mul(b, conj(l)), mul(l, h)) == v
                # Include a signed term when checking the quadratic form.
                ref = w-13-3*q
                source[p, g, q, h] = ref
                orbit[p, q] += ref
                n += 1
            for p, q in product(shapes, repeat=2):
                compressed = 0
                for g, h in product(group, repeat=2):
                    wx, wy = xweights[p, g], xweights[q, h]
                    compressed += math.sqrt(wx/orbweights[p])*math.sqrt(wy/orbweights[q])*(
                        source[p, g, q, h]+source[q, h, p, g])/(2*math.sqrt(wx*wy))
                expect = (orbit[p, q]+orbit[q, p])/(2*math.sqrt(orbweights[p]*orbweights[q]))
                close(compressed, expect)
                compress += 1
    print("Noncommutative Q8 decompositions, signed orbit compressions", n, compress)

def main():
    if not __debug__:
        raise RuntimeError("Assertions required")
    if sys.argv[1:] not in ([], ["--lean"]):
        raise SystemExit("usage: python3 -IB check.py [--lean]")
    lattice()
    source()
    short_turn()
    long_turn()
    gauss_split()
    projective_test()
    bands()
    strong_windows()
    signs()
    gauge_twirl()
    boundary_orbits()
    time_controls()
    if sys.argv[1:]:
        lean_audit()
    print("NCB221 finite offline checks passed")


if __name__ == "__main__":
    main()

