"""NC220. Deterministic offline certificates and finite counterchecks."""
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
    prints = re.findall(r"^#print axioms Neutral220\.(\w+)$", source, re.M)
    assert names == prints and len(names) == len(set(names)) == 85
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
    seen = re.findall(r"'Neutral220\.(\w+)' depends on axioms: \[([^\]]+)\]", log)
    seen += [(name, "") for name in re.findall(
        r"'Neutral220\.(\w+)' does not depend on any axioms", log)]
    assert sorted(name for name, _ in seen) == sorted(names)
    for name, desc in seen:
        assert not desc or set(desc.split(", ")) <= {
            "propext", "Classical.choice", "Quot.sound"}, (name, desc)
    print("Lean declarations checked by name", len(seen))


def move(o, a, d=1):
    return tuple(v+d*(j == a) for j, v in enumerate(o))


def faces(cell):
    o, axes = cell
    for a in axes:
        for d in [0, 1]:
            yield move(o, a, d), tuple(i for i in axes if i != a)


def cofaces(cell):
    o, axes = cell
    for a in range(len(o)):
        if a not in axes:
            for d in [0, -1]:
                yield move(o, a, d), tuple(sorted(axes+(a,)))


def sleeves():
    # The outward cubes are recovered from the face incidence data.
    n = 0
    for a, r in product(range(4), repeat=2):
        if a == r:
            continue
        edge = ((0, 0, 0, 0), (a,))
        star = {f for f in cofaces(edge) if r not in f[1]}
        neck = set(cofaces(edge))-star
        basic = {c for f in star for c in cofaces(f) if r in c[1]}
        inside = {f for c in basic for f in faces(c)}
        assert len(inside) == 38 and len(basic) == 8
        kind = {f: ("T" if r not in f[1] else "U" if a in f[1] else "V")
                for f in inside-star-neck}
        assert Counter(kind.values()) == {"V": 16, "T": 8, "U": 8}
        for c in basic:
            assert Counter(kind[g] for g in faces(c) if g in kind) == {
                "V": 2, "T": 1, "U": 1}
        external = defaultdict(list)
        mult = Counter()
        for f in kind:
            for c in cofaces(f):
                s = set(faces(c))
                if s & inside == {f}:
                    external[f].append(s-{f})
                    mult.update(s-{f})
        assert Counter(mult.values()) == {1: 160, 2: 28, 4: 6}
        for f in kind:
            uses = sorted(tuple(sorted(mult[g] for g in gset)) for gset in external[f])
            assert uses == {"V": [(1, 1, 1, 2, 4)],
                            "T": [(1, 1, 1, 1, 4)],
                            "U": [(1, 1, 1, 1, 2)] + [(1, 1, 1, 2, 2)] * 2}[kind[f]]
            c = 1+sum(Q(1, sum(v)) for v in uses)
            assert c == {"V": Q(10, 9), "T": Q(9, 8), "U": Q(61, 42)}[kind[f]]
            n += len(uses)
    print("Exterior cube incidences in 12 orientations", n, "faces per witness", 38+len(mult))


def trig(x, sine):
    # Use two partial sums bracketing sine or cosine on 0 <= x <= 3.2, where the omitted tail decreases.
    assert 0 <= x <= Q(32, 10)
    def part(k):
        return sum((-1)**i*x**(2*i+sine)/math.factorial(2*i+sine) for i in range(k))
    return part(10), part(11)


def angle_certificates():
    c0 = (Q(10, 9), Q(9, 8), Q(61, 42))
    assert 2/c0[0]+1/c0[1]+1/c0[2] > Q(10, 3)
    assert trig(Q(208, 100), 1)[0] > Q(85, 100)
    assert trig(Q(208, 100), 0)[1] < 1-Q(5917, 4000)
    rows = [(2083, 140, 107099, (161349, 8832, 8723, 6753), 2694),
            (4000, 196, 157079, (327211, 17333, 17118, 13246), 5288),
            (5917, 238, 207059, (505337, 25589, 25271, 19545), 8080)]
    for d, a, theta, fs, total in rows:
        d, a, theta = Q(d, 1000), Q(a, 1000), Q(theta, 100000)
        assert trig(theta, 0)[0] > 1-d/4
        for j, c in enumerate((Q(1),)+c0):
            s = a if j else 4*a
            left, right = Q(0), Q(13, 10)
            assert trig(right, 1)[0] > s/c
            for _ in range(32):
                mid = (left+right)/2
                lo, hi = trig(mid, 1)
                if hi < s/c:
                    left = mid
                else:
                    assert lo > s/c
                    right = mid
            assert s*right+c*(trig(left, 0)[1]-1) < Q(fs[j], 10**6)
        q = 4*a*theta - Q(fs[0]+4*(sum(fs[1:])+fs[1]), 10**6)
        assert d+2*q > Q(total, 1000)
        print("For star deficit", d, "certified >", d+2*q, ">", Q(total, 1000))

    def AT(m, n):
        return sum((-1)**i*Q(1, (2*i+1)*m**(2*i+1)) for i in range(n))
    low = 16*AT(5, 10)-4*AT(239, 11)
    high = 16*AT(5, 11)-4*AT(239, 10)
    assert Q(314, 100) < low < high < Q(10, 3)
    b = Q(3715, 10000)
    assert b < Q(11, 3)/high**2 < Q(11, 3)/low**2 < Q(37152, 100000)
    M, E, T = (b*Q(j, 1000) for j in (2694, 5288, 8080))
    assert 3-M <= Q("1.999179") < Q("1.9995")
    assert 3-E <= Q("1.035508") < Q("1.036")
    assert 3-T <= Q("-0.00172")
    assert 3-3*M <= Q("-0.002463")
    assert Q("1.9995")+Q(2, 5000) < 2
    print("Bare exponent margins", 3-M, 3-E, 3-T, 3-3*M)


def angular_diagnostic():
    # This floating-point grid checks implementation only. The bounds above
    # use rational enclosures. No grid is used as a proof of convexity.
    c = 10/9, 10/9, 9/8, 61/42
    def phi(x):
        if x <= 0:
            return 0
        lo, hi = 0., .5
        for _ in range(36):
            m = (lo+hi)/2
            if sum(math.asin(m/i) for i in c) > x:
                hi = m
            else:
                lo = m
        return lo*x - sum(lo*math.asin(lo/i)-i+math.sqrt(i*i-lo*lo) for i in c)
    rows = 0
    for i in range(81):
        p = math.pi*i/80
        p0 = [phi(math.acos(1-j/75)-p) for j in range(151)]
        assert min(x-2*y+z for x, y, z in zip(p0, p0[1:], p0[2:])) > -2.e-11
        for d, total in [(2.083, 2.694), (4, 5.288), (5.917, 8.080)]:
            assert d+2*(1-math.cos(p)+4*phi(math.acos(1-d/4)-p)) > total
        rows += len(p0)
    print("Convexity and two-side numerical diagnostics", rows)


def echelon(vectors):
    pivot = {}
    for v in vectors:
        while v:
            i = v.bit_length()-1
            if i not in pivot:
                pivot[i] = v
                break
            v ^= pivot[i]
    return len(pivot)


def geometry():
    # Slab [0,h] times the periodic transverse lattice. A wall gives two
    # such slabs, glued only on the prescribed end planes.
    cases = plaquettes = 0
    for h, y, z in product((3, 4, 5, 6), (3, 5, 7), (4, 6, 8)):
        pts = list(product(range(h+1), range(y), range(z)))
        def step(p, a):
            i, j, k = move(p, a)
            return i, j % y, k % z
        edges = [(p, a) for p in pts for a in range(3)
                 if ((a == 0 and p[0] < h) or (a != 0 and 0 < p[0] < h))]
        ids = {e: 1 << i for i, e in enumerate(edges)}
        fs = {}
        for p in pts:
            for a, b in combinations(range(3), 2):
                if a == 0 and p[0] == h:
                    continue
                fs[p, a, b] = (ids.get((p, a), 0) ^ ids.get((p, b), 0) ^
                               ids.get((step(p, a), b), 0) ^ ids.get((step(p, b), a), 0))
                if a != 0 and p[0] in (0, h):
                    assert fs[p, a, b] == 0
        ray = sum(ids[(x, 0, 0), 0] for x in range(h))
        assert len(ids)-echelon(fs.values()) == (h-1)*y*z+1
        assert len(ids)-echelon([*fs.values(), ray]) == (h-1)*y*z
        for p in pts:
            if p[0] == h:
                continue
            v = 0
            for a in range(3):
                b, c = (j for j in range(3) if j != a)
                v ^= fs[p, b, c] ^ fs[step(p, a), b, c]
            assert v == 0
        cases += 1
        plaquettes += len(fs)
    print("Relative slabs, fixed tangential boundary, ray parity", cases, plaquettes)


def dual_fillings():
    # Dual loops of up to 8 distinct edges anchored at one of the two
    # boundary layers. Fill each inside its own coordinate box.
    origin, start = (0, 0, 0), (0, 1, 0)
    counts = Counter()

    def test(edges):
        verts = set().union(*edges)
        b = tuple(map(min, zip(*verts)))
        c = tuple(map(max, zip(*verts)))
        assert b[0] >= 0
        disks = set()
        cycle = set(edges)
        for a in range(3):
            out = set()
            for v, w in cycle:
                u = v[:a]+(b[a],)+v[a+1:]
                z = w[:a]+(b[a],)+w[a+1:]
                if u == z:
                    continue
                idx, = [j for j in range(3) if u[j] != z[j]]
                out ^= {(u, z)}
                for level in range(b[a], v[a]):
                    disk = (v[:a]+(level,)+v[a+1:], tuple(sorted((a, idx))))
                    disks ^= {disk}
            cycle = out
        assert not cycle
        shell = set()
        for q in disks:
            for p, (a,) in faces(q):
                shell ^= {(p, move(p, a))}
                assert all(lo <= x <= hi for x, lo, hi in zip(p, b, c))
        assert shell == set(edges)
        counts[len(edges)] += 1
        if len(edges) == 4:
            assert len(disks) == 1
    def visit(v, used):
        if v == origin:
            test(used)
        if len(used) == 8 or len(used)+sum(map(abs, v)) > 8:
            return
        for a, d in product(range(3), (1, -1)):
            w = move(v, a, d)
            e = tuple(sorted((v, w)))
            if w[0] >= 0 and e not in used:
                visit(w, used | {e})
    visit(start, {(origin, start)})
    assert set(counts) == {4, 6, 8}
    print("Dual fillings inside bounding boxes at a true end", dict(sorted(counts.items())))


def multiply(u, v):
    a, b, c, d = u
    e, f, g, h = v
    return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
            a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e)


def conj(q):
    return (q[0], *(-a for a in q[1:]))


def local_switch():
    # Rational points in S^3. A star and a two-edge switch share a face.
    compared = noncommuting = cases = 0
    e0 = ((0, 0, 0, 0), (0,))
    e1 = ((0, 1, 0, 0), (0,))
    flips = ({e0}, {e1}, {e0, e1})
    support = sorted(set(cofaces(e0)) | set(cofaces(e1)))
    for seed in range(40):
        def get_edge(o, a):
            g = sum((i+7)**3 * v for i, v in enumerate(o))+113*a+29*seed
            xyz = [((g*g+(j+3)*g+j**2*17+seed*j) % 13)-6 for j in range(3)]
            m = sum(x*x for x in xyz)
            return (Q(41**2-m, 41**2+m), *(Q(82*x, 41**2+m) for x in xyz))

        def trace(f, flip):
            nonlocal noncommuting, compared
            o, (a, b) = f
            def read(p, j):
                return tuple(x*(-1 if (p, (j,)) in flip else 1) for x in get_edge(p, j))
            A, B = read(o, a), read(move(o, a), b)
            C, D = conj(read(move(o, b), a)), conj(read(o, b))
            u = multiply(A, B)
            compared += 1
            noncommuting += u != multiply(B, A)
            t = multiply(u, multiply(C, D))
            assert sum(x*x for x in t) == 1
            return t[0]

        for flip in flips:
            T = {f for f in support if len(set(faces(f)) & flip) % 2}
            assert len(T) == (6 if len(flip) == 1 else 10)
            assert all(not len(T & set(faces(c))) % 2 for f in T for c in cofaces(f))
            beta = 0.11+seed/63
            b = {f: trace(f, set()) for f in support}
            z = {f: trace(f, flip) for f in support}
            assert all(z[f] == (-b[f] if f in T else b[f]) for f in support)
            tau = float(sum(b[f] for f in T))
            assert sum(b.values())-sum(z.values()) == 2*sum(b[f] for f in T)
            x, y = [math.exp(float(sum(a.values()))*beta) for a in [b, z]]
            assert abs((1+math.tanh(beta*tau))/2-x/(x+y)) < 5e-15
            cases += 1
    assert noncommuting > .95*compared
    print("Local sign switches, rational traces, noncommuting", cases, compared, noncommuting)


def logistic_orbits():
    checked = 0
    for a, b in product(range(1, 34), repeat=2):
        for sign in [0, 1]:
            h = Q(1, 2)*(1+(2*sign-1)*Q(a-b, a+b))
            h2 = Q(1, 2)*(1+(1-2*sign)*Q(b-a, b+a))
            assert h == h2 and (a+b)*h == a*sign+b*(1-sign)
            checked += 1
    print("Binary orbit identities", checked)


def tilted_drift():
    # For eta = 1/2 use rational square-root coordinates from the unit circle.
    def pairs():
        for j in range(1, 20):
            t = Q(j, 20)
            yield (1-t*t)/(1+t*t), 2*t/(1+t*t)
    def f(z):
        return max(0, 1-z)**2

    n = 0
    for p, q in product(pairs(), repeat=2):
        h2 = sum((a-b)**2 for a, b in zip(p, q))
        assert sum(b*b for b in q) == 1
        for j in range(31):
            x = Q(j, 11)
            nxt = sum(a*a*f(x*b/a) for a, b in zip(p, q))
            assert nxt <= f(x)+h2
            n += 1
    print("Rational clipped Hellinger steps", n)

    n = 0
    for p, q, x, t in product((.0001, .05, .21, .5, .93, .999),
                              (.0003, .1, .33, .6, .88, .99999),
                              (1.e-8, .12, .75, .99, 1., 2., 23., 1.e6),
                              (.001, .1, .25, .5)):
        h = lambda z: 1-z**t+t*(z-1) if z < 1 else 0
        d = 1-p**(1-t)*q**t-(1-p)**(1-t)*(1-q)**t
        a, b = q/p, (1-q)/(1-p)
        assert p*h(x*a)+(1-p)*h(x*b) <= h(x)+d+5.e-15
        n += 1
    print("General tilted numerical diagnostics", n)


def sequential():
    # The next bit and the responsible endpoint both depend on the public
    # prefix. A stopping decision may additionally use the two actual endpoints.
    n = 5
    axes = tuple(range(n))
    U, V, S = range(3), range(4), range(1 << n)
    totals = nodes = main = stopped = 0

    def bit(q, i):
        return (q >> i) & 1

    for seed in range(9):
        table = {(u, v, s): 1+((s*(u+3)*(v+2)+17*seed+(s+3*u+v+seed)**2) % 19)**3
                 for u, v, s in product(U, V, S)}
        mass = sum(table.values())
        accum = Counter()

        def basic(subset, u=None, v=None):
            return sum(table[i, j, s] for s in subset for i in (U if u is None else [u])
                       for j in (V if v is None else [v]))

        def visit(subset, rest, address, state):
            nonlocal totals, nodes, main, stopped
            weight = basic(subset)
            if not rest:
                s, = subset
                for u, v in product(U, V):
                    w = table[u, v, s]
                    rn, mr, ml, rstop, stream, cost = state[u, v]
                    ratios = Q(w*weight, basic(subset, u)*basic(subset, v=v))
                    base = Q(basic(S, u, v)*mass, basic(S, u)*basic(S, v=v))
                    assert ratios*rn == base*ml*mr
                    accum["L"] += w*ml
                    accum["R"] += w*mr
                    accum["T"] += w*rn
                    accum["cross"] += w*max(0, 1-math.sqrt(rstop))**2
                    accum["cost"] += w*cost
                    accum["rare"] += w*(not stream)
                    totals += 1
                return
            nodes += 1
            j = rest[(seed+address) % len(rest)]
            split = [[s for s in subset if bit(s, j) == r] for r in [0, 1]]
            side = (seed+address+len(rest)) % 2
            data = {}
            for u, v in product(U, V):
                families = ((), (u,), (None, v), (u, v))
                data[u, v] = [Q(basic(split[1], *args), basic(subset, *args)) for args in families]
            for own in U if not side else V:
                bucket = [(u, v) for u, v in data if (u, v)[side] == own]
                z = sum(basic(subset, *uv) for uv in bucket)
                w = {uv: basic(subset, *uv)/z for uv in bucket}
                a = {uv: (math.sqrt(1-data[uv][3]), math.sqrt(data[uv][3])) for uv in bucket}
                avg = tuple(sum(w[uv]*a[uv][i] for uv in bucket) for i in [0, 1])
                r = math.hypot(*avg)
                delta = sum(w[i]*w[h]*math.dist(a[i], a[h])**2 for i, h in product(bucket, repeat=2))
                lhs = sum(w[i]*math.dist(a[i], [x/r for x in avg])**2 for i in bucket)
                assert abs(2*(1-r)-delta/(1+r)) < 5.e-15
                assert abs(lhs-2*(1-r)) < 5.e-15
                main += 1
            for r in [0, 1]:
                child = {}
                for u, v in product(U, V):
                    t, l, y, p = (z if r else 1-z for z in data[u, v])
                    q, qa, qb = (l, l, t) if not side else (y, t, y)
                    rn, mr, ml, rstop, stream, cost = state[u, v]
                    live = stream and not ((u+v+address+seed) % 13 == 1)
                    if stream and not live:
                        stopped += 1
                    h2 = (math.sqrt(p)-math.sqrt(q))**2+(math.sqrt(1-p)-math.sqrt(1-q))**2
                    child[u, v] = (rn*q/p, mr*qb/y, ml*qa/l, rstop*(q/p if live else 1),
                                   live, cost+(h2 if live else 0))
                visit(split[r], tuple(k for k in rest if k != j), 2*address+1+r, child)
        visit(list(S), axes, 0,
              {uv: (Q(1), Q(1), Q(1), Q(1), True, 0.) for uv in product(U, V)})
        assert all(accum[key] == mass for key in ("L", "R", "T"))
        assert 0 < accum["cross"] <= accum["cost"]+1.e-10
    print("Adaptive trees: leaves by endpoint, internal nodes, optima, stopping branches",
          totals, nodes, main, stopped)


def heat():
    # Exact first spherical harmonic under H_s on S^3. Numerical quadrature
    # checks both the sign of the derivative and the finite-time bound.
    cases = 0
    for c, d, p, eta in product([.35, .85], [-.9, .05], [.015, .53, .93], [.1, .5]):
        def measure(time):
            a, b = c*math.exp(-3*time), d*math.exp(-3*time)
            m = p*a+(1-p)*b
            val = rate = count = 0.
            n = 96
            for j in range(n):
                x = math.cos(math.pi*(j+.5)/n)
                w = 2*(1-x*x)/n
                y = p*(1+a*x)/(1+m*x)
                delta2 = (1-x*x)*((a/(1+a*x))-(b/(1+b*x)))**2
                q0, q1 = (1-y)**(1-eta)*(1-p)**eta, y**(1-eta)*p**eta
                h = q0*y*y+q1*(1-y)**2
                val += w*(1+m*x)*(1-q0-q1)
                rate += w*(1+m*x)*h*delta2
                count += w*(1+m*x)*h
            assert count <= p*(1-p)+3.e-15
            return val, (1-eta)*eta*rate
        v0, _ = measure(0)
        v1, _ = measure(1)
        n = 240
        integrals = [measure(j/n)[1] for j in range(n+1)]
        area = (integrals[0]+integrals[-1]+4*sum(integrals[1::2])+2*sum(integrals[2:-1:2]))/(3*n)
        assert abs(v0-v1-area) < 3.e-9, (v0, v1, area)
        assert .75*v0 < area < v0
        cases += 1
    print("Noisy far-end harmonic quadratures", cases, cases*96*241)



def asymmetric_trials():
    # Rebuild the two exterior configurations by incidence, in milliradians
    # before scaling. The central link is handled analytically.
    def diagram(side):
        edges = {}
        for y, z in product((-1, 0, 1), repeat=2):
            j = abs(y)+abs(z)
            for x, u0, u1 in [(0, [201, 29, 7], [28, 7, 0]),
                              (-1, [35, 9, 0], [8, 0, 0])]:
                for level, u in enumerate([u0[j], u1[j]]):
                    if u:
                        for col, sign in [(x, 1), (1-x, -1)]:
                            edges[(col, y, z, side*level+min(0, side)), 3] = side*sign*u
            for x in [0, -1, 1]:
                u1, u2 = ([204, 29, 7], [25, 0, 0]) if not x else ([31, 7, 0], [8, 0, 0])
                for level, u in enumerate([u1[j], u2[j]], 1):
                    if u:
                        edges[(x, y, z, side*level), 0] = u
        return edges
    m = diagram(1) | diagram(-1)
    assert len(m) == 124 and not any(i != 3 and o[3] == 0 for o, i in m)
    origin = (0, 0, 0, 0)
    e = origin, (0,)
    star = set(cofaces(e))
    ms = {f for o, a in m for f in cofaces((o, (a,)))} | star
    angles = {}
    for f in ms:
        o, (a, b) = f
        angles[f] = (m.get((o, a), 0)+m.get((move(o, a), b), 0)
                     -m.get((move(o, b), a), 0)-m.get((o, b), 0))
        assert all(abs(x) <= 3 for p, _ in faces(f) for x in p)
    assert sorted(angles[f] for f in star) == [-606, 0, 0, 0, 0, 606]
    assert angles[origin, (0, 3)] == -606
    tail = [v for f, v in angles.items() if v and f not in star]
    assert len(tail) == 496 and max(map(abs, tail)) == 175
    assert sum(v*v for v in tail) == 998248
    t, a, b = Q("1.092"), Q(".73"), Q("1.18")
    for v, lo, hi in [(t, ".46071", ".46072"),
                      (t+Q(".606")*b, "-.23410", "-.23409"),
                      (t-Q(".606")*a, ".79631", ".79632")]:
        x, y = trig(v, 0)
        assert Q(lo) < x < y < Q(hi)
    extra = Q(".499124")*b**2
    assert extra*(1-(Q(".175")*b)**2/12) > Q(".6925")
    assert 4*(1-Q(".46071"))+2*(1-Q(".79631"))+Q(".499124")*a*a < Q("2.831")
    assert 4*(1+Q(".46071"))+2*(1-Q(".23410"))+Q(".6925") > Q("8.067")
    assert 4*(1+Q(".46072"))+2*(1-Q(".23409"))+extra < Q("8.070")
    assert 4*(1-Q(".46072"))+2*(1+Q(".23409"))+Q(".6925") > Q("5.31")
    assert 4*(1-Q(".46072"))+2*(1-Q(".23410"))+3*(2-(Q(".175")*b)**2/2) > Q("9.62")
    lo, hi = Q(".3715"), Q(".37152")
    assert 3-Q("8.070")*hi > Q(".0018")
    assert (Q("8.067")-Q("2.831"))*lo > Q("1.945")
    assert (Q("5.31")-Q("2.831"))*lo > Q(".92")
    assert 3-4*(1+Q(".46071"))*lo < Q(".83")
    assert 3-Q("5.36131")*hi > Q("1.0081")
    print("Unequal lifts, exterior edges, affected faces, noncentral square sum",
          len(m), len(ms), sum(v*v for v in tail))



    # The observer need not see the probes. Vary the two exterior costs
    # so that even the more favourable central lift is expensive.
    hist = Counter(tail)
    def costs(scale):
        lo, hi = Q(0), Q(0)
        for v, count in hist.items():
            u, w = trig(Q(abs(v), 1000)*scale, 0)
            lo += count*(1-w)
            hi += count*(1-u)
        return lo/2, hi/2

    for m0, theta, u, v, upper, lowminus, highminus, lowflip, cut, eps, cap in [
            (2, "1.0908", ".73", "1.18", "2.8246", "8.0743", "8.0744", "5.3118",
             "1.95", ".92", ".85"),
            (2, "1.1845", ".79", "2.046", "3.282", "8.071", "8.073", "8.071",
             "1.779", "1.779", "1"),
            (1, "1.36945", ".89", "2.906", "4.523", "8.072", "8.073", "8.072",
             "1.318", "1.318", "1.25")]:
        theta, u, v = map(Q, [theta, u, v])
        cl, cu = trig(theta, 0)
        gl, gu = [-h for h in reversed(trig(theta+Q(".606")*v, 0))]
        hl, _ = trig(theta-Q(".606")*u, 0)
        K = 6-m0
        el, eh = costs(v)
        assert K*(1-cl)+m0*(1-hl+costs(u)[1]) < Q(upper)
        assert K*(1+cl)+m0*(1-gu+el) > Q(lowminus)
        assert K*(1+cu)+m0*(1-gl+eh) < Q(highminus)
        assert K*(1-cu)+m0*(1+gl+el) > Q(lowflip)
        assert K*(1-cu)+m0*(1-gu)+3*(2-(Q(".175")*v)**2/2) > Q("8.79")
        assert 3-hi*Q(highminus) > 0
        assert lo*(Q(lowminus)-Q(upper)) > Q(cut)
        assert lo*(Q(lowflip)-Q(upper)) > Q(eps)
        assert 3-4*(1+cl)*lo < Q(cap) < Q(eps)
        print("Stronger exposed and hidden probe exponents", m0, cut, eps, cap)


def hidden_triggers():
    c = Q(10, 9), Q(10, 9), Q(9, 8), Q(61, 42)
    def Fbound(w):
        z = 0
        for ci in c:
            l, r = Q(0), Q(1)
            for _ in range(32):
                m = (l+r)/2
                lo, hi = trig(m, 1)
                if hi < w/ci:
                    l = m
                else:
                    assert lo > w/ci
                    r = m
            z += w*r+ci*(trig(l, 0)[1]-1)
        return z
    prev = Q("2.083")
    for b, x, w, A, B, F in [
            (2270, 210, 38, 201806, 70749, 24609),
            (2345, 100, 38, 199736, 68012, 24609),
            (2380, 45, 38, 198777, 66406, 24609),
            (2396, 20, 39, 198340, 65672, 25934),
            (2400, 5, 39, 198231, 64766, 25934)]:
        b, x, w = Q(b, 1000), Q(x, 1000), Q(w, 100)
        A, B, F = [Q(i, 100000) for i in (A, B, F)]
        z = (4-b-x)/2
        assert z > Q(1, 2) and w > Q(1, 4)
        assert trig(A, 0)[0] > 1-(8-b)/4
        assert trig(B, 0)[1] < z
        assert Fbound(w) < F
        assert (8-b)+2*(1-z+4*(w*(A-B)-F)) > Q("8.08")
        assert Q("2.694")+Q("1.28")*(prev-Q("2.083"))+2*x > Q("3.099")
        prev = b
    assert Q("2.694")+Q("1.28")*(prev-Q("2.083")) > Q("3.099")
    assert 3-Q("3.099")*Q(".3715") < Q("1.85")
    checks = 0
    for a, w, b, z in product(range(9), range(9), range(9), range(9)):
        prob = [Q(1+a*b, 76), Q(1+w, 76), Q(1+z % 2, 76)]
        mass = sum(prob)
        assert mass <= 1
        A = Q((a+b+w+z) % 17, 16)
        trigger = [A*min(1, mass/A)*p/mass if A else Q(0) for p in prob]
        p = [1-mass]+prob
        q = [1-sum(trigger)]+trigger
        assert sum(abs(x-y)for x,y in zip(p,q))/2 == max(0, mass-A)
        checks += 1
    print("Five trigger ranges and exact simulator checks", checks)


def adaptive_queries():
    # First hit and an unqueried transcript do not depend on that column.
    n, tested = 6, 0
    for start in range(n):
        for length in range(1, 6):
            def algorithm(u):
                seen = []
                j = start
                y = 0
                for _ in range(length):
                    seen.append(j)
                    y = (2*y+u[j]) % 9
                    j = (j+y+1) % n
                return set(seen), y
            for x in product([0, 1], repeat=n):
                seen, ans = algorithm(x)
                for j in range(n):
                    y = list(x)
                    y[j] ^= 1
                    s, z = algorithm(y)
                    assert (j in s) == (j in seen)
                    if j not in s:
                        assert (s, z) == (seen, ans)
                    tested += 1
    print("Adaptive first-hit and untouched transcript checks", tested)


def anchor_lifts():
    # Over a strip of length one, a corner bit equals a transverse lift
    # plus the gradient of the longitudinal lifts and the given far edge.
    patterns = fibers = swaps = 0
    for y, z in [(2, 2), (2, 3)]:
        n = y*z
        masks = []
        for i, j in product(range(y), range(z)):
            for k, l in [((i+1) % y, j), (i, (j+1) % z)]:
                masks.append((1 << (i*z+j)) ^ (1 << (k*z+l)))
        g = [sum(((v & m).bit_count() % 2) << r for r, m in enumerate(masks))
             for v in range(1 << n)]
        u0 = (1 << (2*n))-1
        counts = Counter()
        for x, a in product(range(1 << n), range(1 << (2*n))):
            o = a ^ g[x] ^ u0
            counts[o] += 1
            patterns += 1
            d = (x+3*a) % (1 << n)
            assert (a ^ g[d]) ^ g[x ^ d] ^ u0 == o
            assert o ^ u0 ^ g[x] == a
        assert set(counts.values()) == {1 << n}
        fibers += len(counts)
        for j in range(2*n):
            b = 1 << j
            for x in range(1 << n):
                assert ((u0 ^ b) ^ g[x]) ^ (u0 ^ g[x]) == b
                swaps += 1
    print("Corner lifts, equal fibres, individual switches", patterns, fibers, swaps)


def corner_feedback():
    # Abstract two-arm laws with the same independent centre-gauge fibre
    # in each arm. The large-step predictors and the bitwise factors agree.
    n = 0
    for typ in ['wall', 'row']:
        g = range(4 if typ == 'wall' else 1)
        xs = list(product(g, range(4)))
        states = list(product(range(3), range(2), xs, xs))
        def signed(u, x):
            a, b = x
            return (u ^ a ^ b) if typ == 'wall' else (u ^ b)
        table = {}
        for l, r, i, j in states:
            a, b = signed(l, i), signed(r, j)
            table[l, r, i, j] = 1+(3*l+7*r+5*a+11*b+l*b+r*a+l*a*b) % 13
        margins = {}
        def val(z, keep):
            if keep not in margins:
                m = Counter()
                for t, w in table.items():
                    m[tuple(t[j] for j in keep)] += w
                margins[keep] = m
            return margins[keep][tuple(z[j] for j in keep)]
        for t, w in table.items():
            l, r, a, b = t
            p = lambda *keep: val(t, keep)
            y0 = Q(p(0,1)*p(), p(0)*p(1))
            y2 = Q(w*p(2,3), p(0,2,3)*p(1,2,3))
            z = Q(p(0,1,2)*p(0), p(0,1)*p(0,2))*Q(w*p(1,2), p(0,1,2)*p(1,2,3))
            mL = Q(p(2,3)*p(0,2), p(2)*p(0,2,3))
            mR = Q(p(2)*p(1), p()*p(1,2))
            assert y2 == y0*z*mL*mR
            def event(j, u, target, fixed):
                return sum(val(tuple(v if k == j else t[k] for k in range(4)), fixed)
                           for v in xs if signed(u, v) == signed(u, target))
            z2 = Q(event(2,l,a,(0,1,2))*p(0),p(0,1)*event(2,l,a,(0,2)))
            z2 *= Q(event(3,r,b,(0,1,2,3))*p(1,2),p(0,1,2)*event(3,r,b,(1,2,3)))
            assert z == z2
            n += 1
    print("Anchored conditional chain and lifted/unlifted predictors", n)


def controls():
    # This diagnostic is on scalar laws, never a replacement Wilson prior.
    for j in range(2, 23):
        k = 2**j
        box = 2*k*math.asinh(math.sin(math.pi/k))
        tube = 2*k*math.asinh(math.sin(math.pi/k**2))
        assert 0 <= 2*math.pi-box <= 25/k**2
        assert 0 <= tube <= 2*math.pi/k+1.e-14
        assert abs(8*math.sin(math.pi/4)**2-4) < 1.e-14
        if k >= 8:
            assert 4*math.sin(math.pi/(4*k))**2 < 1/math.log(k)
        assert math.exp(-k*(3/k)) == math.exp(-3.)
        assert 1/k < .5
    for x, y, z in product(range(9), repeat=3):
        assert (x+y+z-(x+z)-y) % 9 == 0
    # A posterior with no dependence on EITHER endpoint can still have
    # extensive bit-bit correlation. XOR has the opposite behaviour.
    for eps in (Q(1, 16), Q(1, 8), Q(1, 4)):
        for x, y, s in product([0, 1], repeat=3):
            t = eps if s != (x ^ y) else 1-eps
            assert sum(eps if s != (x ^ h) else 1-eps for h in [0, 1]) == 1
            assert sum(eps if s != (h ^ y) else 1-eps for h in [0, 1]) == 1
            assert Q(t, 4)/Q(1, 8) == 2*t
        assert (1-float(eps))*math.log(2*(1-float(eps)))+float(eps)*math.log(2*float(eps)) > 0
    print("Maxwell and scale controls, commuting twists, noisy XOR laws", 21, 729, 3)


def main():
    if not __debug__:
        raise RuntimeError("Assertions required")
    if sys.argv[1:] not in ([], ["--lean"]):
        raise SystemExit("usage: python3 -IB check.py [--lean]")
    sleeves()
    angle_certificates()
    angular_diagnostic()
    geometry()
    dual_fillings()
    local_switch()
    logistic_orbits()
    tilted_drift()
    sequential()
    heat()
    asymmetric_trials()
    hidden_triggers()
    adaptive_queries()
    anchor_lifts()
    corner_feedback()
    controls()
    if sys.argv[1:]:
        lean_audit()
    print("NC220 finite offline checks passed")


if __name__ == "__main__":
    main()
