"""Deterministic finite checks of DSR. No simulation or file output."""
import argparse
from collections import defaultdict
from fractions import Fraction as F
import importlib.util
from itertools import combinations, product
from math import asinh, comb, exp, factorial, log, pi, prod
import os
from pathlib import Path
import re
import subprocess

for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np
from scipy.special import ive

HERE = Path(__file__).resolve().parent
SPEC = importlib.util.spec_from_file_location("dpl", HERE.parent/"physical-pulse186/check.py")
dpl = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(dpl)
close, le = dpl.close, dpl.le


def text_check():
    s = (HERE/"README.md").read_text()
    tags = re.findall(r"\\tag\{DSR(\d+\w*)\}", s)
    assert tags == [str(j) for j in range(1, 14)]+["13a", "13b", "13c"]+[
        str(j) for j in range(14, 39)], tags
    assert not re.search(r"[\x00-\x09\x0b-\x1f]|(?<!\\)\\$", s, re.M)
    for op, cl in [(r"\(", r"\)"), (r"\[", r"\]")]:
        assert s.count(op) == s.count(cl)
        for block in re.findall(re.escape(op)+"(.*?)"+re.escape(cl), s, re.S):
            assert block.count("{") == block.count("}"), block
    for env in set(re.findall(r"\\begin\{(\w+)\}", s)):
        assert s.count(r"\begin{"+env+"}") == s.count(r"\end{"+env+"}"), env
    links = re.findall(r"\]\(([^ #)]+)\)", s)
    for link in links:
        assert (HERE/link).is_file(), link
    assert s.count("~~~") % 2 == 0
    print(f"Text        {len(tags)} DSR labels, {len(links)} relative links")


def lean():
    core = HERE.parents[3]/"VerifiedCore"
    version = (core/"lean-toolchain").read_text().strip()
    assert version == "leanprover/lean4:v4.32.0"
    cache = sorted((core/".lake/packages").glob("*/.lake/build/lib/lean"))
    assert cache
    f = HERE/"Audit.lean"
    source = f.read_text()
    assert not re.search(r"\b(?:axiom|sorry|admit|sorryAx|unsafe|set_option)\b", source)
    names = re.findall(r"^theorem (\w+)", source, re.M)
    assert len(names) == len(set(names)) == 58
    result = subprocess.run(["elan", "run", version, "lean", "-j2",
                             "-DwarningAsError=true", str(f)], cwd=HERE,
                            env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, cache))),
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if result.returncode:
        print(result.stdout)
        result.check_returncode()
    rows = re.findall(r"'String190\.(\w+)' depends on axioms: \[([^\]]+)\]", result.stdout)
    rows += [(n, "") for n in re.findall(
        r"'String190\.(\w+)' does not depend on any axioms", result.stdout)]
    assert sorted(n for n, _ in rows) == sorted(names), result.stdout
    for n, used in rows:
        assert not used or set(used.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}, n
    print(f"Lean        {len(names)} finite theorems, 4.32.0, standard axioms only")


# Exact unit quaternions indexed by 0=1,1=i,2=j,3=k, high bit for sign.
def times(x, y):
    i, j = x & 3, y & 3
    neg = int(i != 0 and j != 0 and (j-i) % 3 != 1)
    return x ^ y ^ (4*neg)


def inv(x):
    return x if not (x & 3) else x ^ 4


def word(xs):
    w = 0
    for x in xs:
        w = times(w, x)
    return w


def real(x):
    return int(x == 0)-int(x == 4)


def shift(p, j, length):
    q = list(p)
    q[j] = (q[j]+1) % length
    return tuple(q)


def plaquette(p, j, k, length):
    return ((p, j), (shift(p, j, length), k),
            (shift(p, k, length), j), (p, k))


def wilson():
    for x, y, z in product(range(8), repeat=3):
        assert times(times(x, y), z) == times(x, times(y, z))
        assert times(x, inv(x)) == 0
    assert times(1, 2) == 3 and times(2, 1) == 7
    L = 8
    sites = list(product(range(L), repeat=4))
    # All entries are assigned algebraically. No updates or random samples.
    u = {(p, j): (5*pow(n+17*j+1, 3, 65537)+j*n+n//7) % 8
         for n, p in enumerate(sites) for j in range(4)}
    stars = defaultdict(list)
    faces = []
    for p in sites:
        for j, k in combinations(range(4), 2):
            f = plaquette(p, j, k, L)
            faces.append(f)
            for e in f:
                stars[e].append(f)
    assert len(faces) == 6*L**4 and all(len(s) == 6 for s in stars.values())

    def trace(f, e=None, val=None):
        a, b, c, d = [val if t == e else u[t] for t in f]
        return real(word((a, b, inv(c), inv(d))))

    checks = 0
    for n, (e, patch) in enumerate(stars.items()):
        if n % 31 == 0:
            h = [sum(trace(f, e, val) for f in patch) for val in range(8)]
            assert h[:4] == [-a for a in h[4:]]
            assert sum(a*a for a in h[:4]) <= 36
            assert h[u[e]] == sum(trace(f) for f in patch)
            checks += 1
    incidence = 0
    for f in faces:
        for j in range(4):
            levels = [p[j] for p, d in f if d == j]
            assert not levels or (len(levels) == 2 and levels[0] == levels[1])
            if levels:
                colors = [sum(p)-p[j] for p, d in f if d == j]
                assert (colors[0]-colors[1]) % 2 == 1
                incidence += 1
    # All cuts leave every face fixed and reverse each straight winding product.
    loops = 0
    for d in (2, 3):
        for p in sites:
            if p[d] != 0:
                continue
            t = p
            row = []
            for _ in range(L):
                row.append(u[t, d])
                t = shift(t, d, L)
            for cut in range(L):
                m = list(row)
                m[cut] ^= 4
                assert t == p and word(m) == word(row) ^ 4
                loops += 1
    print(f"DSR1–5      {len(faces)} faces, {checks} six-staple stars, "
          f"{incidence} layer-color incidences, {loops} loops with cuts")


def spheres():
    n = 512
    theta = pi*np.arange(1, n+1)/(n+1)
    z = np.cos(theta)
    w = 2*np.sin(theta)**2/(n+1)
    close("sphere normalization", w.sum(), 1.)
    pairs = 0
    for k in (.01, .1, .33, 1., 2.75, 4., 10., 21., 40., 99., 200., 512.):
        a = w*np.exp(k*(z-1))
        peak = 1/a.sum()
        a /= a.sum()
        le(peak, 32*(1+k)**1.5)
        r = ive(2, k)/ive(1, k)
        close("sphere first moment", a@z, r)
        close("sphere derivative", a@((z-r)**2), 1-r*r-3*r/k)
        le(.75, (2+k/2)*(1-r*r))
        # Pointwise lower barrier for the two angular equations after WF17.
        for alpha, radial in ((.2, 0), (.4, 1)):
            c = alpha-z/10
            value = 3+(1+radial-5*c)*k*z+(-k/10+c*(1-c)*k*k)*(1-z*z)
            le(2+k/2, value)
        for degree in range(1, 25):
            chi = np.sin((degree+1)*theta)/np.sin(theta)
            multiplier = ive(degree+1, k)/ive(1, k)
            close("sphere Fourier", a@chi/(degree+1), multiplier)
            le(multiplier, r**degree)
            le(r**degree, exp(-degree*asinh(1.5/k)))
            pairs += 1
    print(f"DSR3–5      {pairs} SU(2) Fourier moments and {24*n} barrier points")


def bsc():
    # Hidden fair bit and two signs with arbitrary correlation.
    checked = 0
    for pp in product(range(5), repeat=4):
        den = sum(pp)
        if not den:
            continue
        p = [F(a, den) for a in pp]
        m = p[0]+p[2]-p[1]-p[3]
        a = p[0]+p[1]-p[2]-p[3]
        c = p[0]+p[3]-p[1]-p[2]-m*a
        for b in map(F, (-1, "-2/3", "-1/5", 0, "1/4", "3/4", 1)):
            gain = F(0)
            for s in (-1, 1):
                mass = (1+s*b*m)/2
                if mass:
                    pred = (a+s*b*(a*m+c))/(2*mass)
                    gain += mass*(pred-a)**2
            if m*m == 1:
                assert gain == c == 0
            else:
                assert gain == b*b*c*c/(1-b*b*m*m)
                assert gain <= b*b*c*c/(1-m*m)
            checked += 1
    # Projective Q8 outputs. Summing over both representatives gives the
    # same retention as the square of the conditional sign bias.
    q8 = 0
    for v in product(range(1, 5), repeat=4):
        p = [F(a, 20) for a in v] + [F(5-a, 20) for a in v]
        assert sum(p) == 1
        x = sum((p[i]-p[i+4])**2/(p[i]+p[i+4]) for i in range(4))
        y = sum((p[i]-p[i ^ 4])**2/(2*(p[i]+p[i ^ 4])) for i in range(8))
        assert x == y and 0 <= x <= 1
        q8 += 1
    print(f"DSR6–7      {checked} posterior increments, {q8} projective channels")


def odd_cycle(vertices, edges):
    # A consistent system of vertex signs is equivalent to no odd cycle.
    return not any(all((v[a] ^ v[b]) == c for a, b, c in edges)
                   for v in product((0, 1), repeat=vertices))


def graph_checks():
    # Exact integer masses with denominator 16 on each edge.
    graphs = [
        (3, ((0, 1), (1, 2), (0, 2)), (2, 1, -3)),
        (3, ((0, 1), (0, 1), (1, 2), (2, 2)), (1, 3, 4, -2)),
        (4, ((0, 1), (1, 2), (2, 0), (2, 3), (3, 0)), (4, -2, 3, 2, 1)),
    ]
    hybrid = erasures = 0
    for nv, endpoints, bias in graphs:
        m = len(endpoints)
        for cuts in product((0, 1), repeat=m):
            es = [(a, b, c) for (a, b), c in zip(endpoints, cuts)]
            scales = 2**(nv+1)*16**m
            hidden = []
            for x in (0, 1):
                for v in product((0, 1), repeat=nv):
                    hidden.append((x, tuple(v[a] ^ v[b] ^ (c*x) for a, b, c in es)))
            prev = F(-1)
            for k in range(m+1):
                table = defaultdict(lambda: [0, 0])
                for x, t in hidden:
                    options = []
                    for j, (u, b) in enumerate(zip(t, bias)):
                        if j < k:
                            options.append(((u, b*b), (2, 16-b*b)))
                        else:
                            options.append(((u, 8+2*b), (1-u, 8-2*b)))
                    for obs in product(*options):
                        mass = prod(v for _, v in obs)
                        if mass:
                            table[tuple(a for a, _ in obs)][x] += mass
                assert sum(a+b for a, b in table.values()) == scales
                val = sum(F((a-b)**2, a+b) for a, b in table.values())/scales
                tv = F(sum(abs(a-b) for a, b in table.values()), scales)
                assert tv*tv <= val <= 1 and prev <= val
                if not k:
                    orig = tv
                prev = val
                hybrid += 1
            probability = F(0)
            for keep in product((0, 1), repeat=m):
                op = [e for e, j in zip(es, keep) if j]
                if odd_cycle(nv, op):
                    probability += prod(F(b*b if j else 16-b*b, 16)
                                        for b, j in zip(bias, keep))
                erasures += 1
            assert probability == val and orig*orig <= probability
            if m == 3:
                assert orig*orig == probability
    # One common noise on parallel edges disobeys independent retention.
    assert odd_cycle(2, [(0, 1, 1), (0, 1, 0)])
    assert not odd_cycle(2, [(0, 1, 1)])
    assert odd_cycle(1, [(0, 0, 1)])  # same link with both endpoints pinned
    assert all((s ^ 1) ^ s == 1 for s in (0, 1))
    print(f"DSR8–10     {hybrid} exact hybrid tables, {erasures} open subgraphs")


def mesh():
    for j in range(1, 500):
        assert (2*j+3)**2*9 <= (2*j+1)**2*25
        assert (2*j+4)**2 <= 4*(2*j+2)**2
    assert sum(F(95, 48)**n/factorial(n) for n in range(6)) > 7
    even = F(9, 49)/(1-F(25, 441))
    odd = F(4, 49)/(1-F(4, 2401))
    assert even == F(81, 416) < F(1, 5)
    assert odd == F(196, 2397) < F(1, 12)
    assert odd/(1-even) < F(5, 48) and 7*F(5, 48) < F(3, 4)
    for b in range(1, 161):
        assert exp(-8*b*asinh(1/(4*b))) < 1/7
    # Four-dimensional periodic coarse grids with unequal spacings.
    checked = 0
    for spacing in ((4, 4), (4, 6, 5), (10, 11), (10, 11, 10)):
        L = sum(spacing)
        points = [sum(spacing[:n]) for n in range(len(spacing))]
        stars = set()
        for p in product(points, repeat=4):
            for d in range(4):
                for k in range(1, spacing[points.index(p[d])]-1):
                    x = list(p)
                    x[d] += k
                    for j in range(4):
                        if j == d:
                            continue
                        prev = list(x)
                        prev[j] = (prev[j]-1) % L
                        for y in (tuple(prev), tuple(x)):
                            f = (min(j, d), max(j, d), y)
                            assert f not in stars
                            stars.add(f)
                            checked += 1
    for L in (8, 64, 512, 4096, 10**9):
        n = int(32*log(L))+1
        assert L**3*F(3, 4)**n < F(1, L**6)
    print(f"DSR11–14    {checked} disjoint mesh faces, 160 coupling bounds")


def one_sheet():
    # The two exterior faces are joined in the complementary y-arc.
    # There are entrances only on the left and exits only on the right.
    # Test every retained subset of a small three-dimensional transverse mesh.
    nodes = list(product(range(3), range(2), range(2)))
    ind = {x: j+1 for j, x in enumerate(nodes)}
    rails = [(0, ind[x], int(x[0] == 0)) for x in nodes if x[0] != 1]
    mesh_edges = []
    for x in nodes:
        for i in range(3):
            y = list(x)
            y[i] += 1
            if tuple(y) in ind and (i == 0 or x[0] == 1):
                mesh_edges.append((ind[x], ind[tuple(y)], 0))
    # One extra axial grid step in the complement only subtracts the
    # fixed path between faces, whose center sign is positive.
    assert len(mesh_edges) == 12
    masses = [0]*(len(mesh_edges)+1)
    count = 0
    start = {ind[x] for x in nodes if x[0] == 0}
    end = {ind[x] for x in nodes if x[0] == 2}
    for mask in product((0, 1), repeat=len(mesh_edges)):
        open_edges = [e for e, v in zip(mesh_edges, mask) if v]
        adj = defaultdict(list)
        for a, b, c in rails+open_edges:
            adj[a].append((b, c))
            adj[b].append((a, c))
        color = {0: 0}
        todo = [0]
        odd = False
        while todo:
            u = todo.pop()
            for v, bit in adj[u]:
                if v not in color:
                    color[v] = color[u] ^ bit
                    todo.append(v)
                if color[v] ^ color[u] != bit:
                    odd = True
        dist = dict.fromkeys(start, 0)
        todo = list(start)
        for u in todo:
            for v, _ in adj[u]:
                if v and v not in dist:
                    dist[v] = dist[u]+1
                    todo.append(v)
        assert odd == bool(end.intersection(dist))
        if odd:
            assert min(dist[v] for v in end if v in dist) >= 2
            masses[sum(mask)] += 1
        count += 1
    for p in (F(1, 100), F(1, 20), F(5, 48), F(1, 4)):
        prob = sum(a*p**j*(1-p)**(len(mesh_edges)-j) for j, a in enumerate(masses))
        assert 0 < prob <= 4*5*p**2
    assert masses[:2] == [0, 0] and masses[2] == 4 and masses[-1] == 1
    print(f"DSR13a      {count} intermediate-sheet subgraphs, {sum(masses)} odd crossings")


def posterior_sheets():
    # A finite posterior h on input bits. Omission k discloses all other
    # bits, with a low-mass extra observation sometimes revealing the parity.
    cases = 0
    for n in range(2, 8):
        states = list(product((-1, 1), repeat=n))
        for leak in (F(0), F(1, 32), F(1, 3), F(1, 2)):
            for tilt in (F(1, 4), F(3, 4), F(1)):
                h = {x: tilt*prod(x) for x in states}
                d = sum(abs(v) for v in h.values())/len(states)
                loss = 0
                for j in range(n):
                    q0 = q1 = tv = 0
                    for x in states:
                        z = x[:j]+(-x[j],)+x[j+1:]
                        a = (h[x]+h[z])/2
                        q0 += h[x]**2
                        q1 += leak*h[x]**2+(1-leak)*a**2
                        tv += leak*abs(h[x])+(1-leak)*abs(a)
                    assert tv == len(states)*tilt*leak
                    assert q0-q1 >= len(states)*(d**2-tilt*leak)
                    loss += (q0-q1)/len(states)
                    cases += 1
                assert loss >= n*(d**2-tilt*leak)
    for L in (64, 1024, 4096, 2**20):
        for r in (10, 13, 22):
            nx, nz = L//r+1, L//r
            n = int(32*log(L))+1
            edges = n*nx*nz + (n-1)*((nx-1)*nz+nx*nz)
            assert edges*(r-2) <= 3*(r-2)*(n+1)*(1+F(L, r))**2
    print(f"DSR13b–c    {cases} exact posterior losses, 12 reserved-link counts")


def tuples():
    # Q8^4, with all four coordinates separately visible at one layer.
    # Each later layer uses two adjacent latent variables in alternating pairs.
    d = 4
    coords = np.array(list(product(range(8), repeat=d)), dtype=np.int64)
    N = len(coords)
    code = 8**np.arange(d-1, -1, -1)
    mul = np.array([[times(a, b) for b in range(8)] for a in range(8)])
    invs = np.array([inv(x) for x in range(8)])
    assert np.all(coords@code == np.arange(N))
    bits = np.array(list(product((0, 1), repeat=d)))
    signs = (-1)**(bits@bits.T)
    flips = np.array([(coords ^ (4*row))@code for row in bits])
    odd = (bits.sum(1) & 1).astype(bool)

    def grades(p):
        f = signs@p[flips]/(2**d)
        close("finite group components", f.sum(0), p)
        close("odd projection", f[odd].sum(0), (p-p[flips[-1]])/2)
        out = N*np.sum(f*f, axis=1)
        close("orthogonal components", out.sum(), N*(p@p))
        return out

    parts = ((0, 0, 1, 1), (0, 1, 0, 1), (0, 1, 1, 0))
    xy = np.array(list(product(range(8), repeat=2)), dtype=int)
    counts = steps = 0
    for seed in range(3):
        p = np.prod(1+5*(coords == np.arange(4)+seed), axis=1).astype(float)
        p /= p.sum()
        initial = grades(p)[odd].sum()
        upper = initial
        for j in range(9):
            # Joint law is positive, generally not a product.
            a, b = xy.T
            pxy = 2+((a+2*b+seed+j) % 3)+5*(a == seed)+7*(b == (j+2) % 8)
            law = pxy.reshape(8, 8)
            assert np.linalg.matrix_rank(law) > 1
            cond = [law/law.sum(axis=k, keepdims=True) for k in range(2)]
            eta = [1-8*float(x.min()) for x in cond]  # L2 contraction on odd modes
            probs = pxy/pxy.sum()
            part = np.array(parts[j % 3])
            g = xy[:, part]
            connector = (np.arange(4)+3*j+2*seed) % 8
            g = mul[g, connector]
            old = grades(p)
            # Mix from the left and from the right of the common anchor.
            if j % 2:
                ix = mul[invs[g[:, None]], coords[None, :]]@code
            else:
                ix = mul[coords[None, :], invs[g[:, None]]]@code
            p = probs@p[ix]
            close("preserved mass", p.sum(), 1.)
            new = grades(p)
            for l in np.flatnonzero(odd):
                latent = [np.sum(bits[l, part == k]) % 2 for k in (0, 1)]
                assert sum(latent) == 1
                k = latent.index(1)
                le(new[l], old[l]*eta[k]**2)
                counts += 1
            upper *= max(eta)**2
            tv = .5*np.sum(abs(p-p[flips[-1]]))
            le(tv*tv, new[odd].sum())
            le(new[odd].sum(), upper)
            steps += 1
    print(f"DSR15–19    {steps} noncommuting Q8^4 layers, {counts} odd-grade contractions")


def interpolation():
    count = rows = 0
    for r in range(1, 32):
        nodes = [F(j, 2*r) for j in range(r+1)]
        coeff = [prod((1-v)/(x-v) for v in nodes if v != x) for x in nodes]
        assert sum(abs(x) for x in coeff) <= 8**r
        for j, x in enumerate(coeff):
            assert abs(x) == comb(2*r, r)*comb(r, j)*F(r, 2*r-j)
        for degree in range(r+1):
            assert sum(c*s**degree for c, s in zip(coeff, nodes)) == 1
            count += 1
    # A nonlinear layer observable with all one-site means matched, but
    # tilting the joint distribution affects the cubic character.
    for n in range(2, 10):
        u = list(product((-1, 1), repeat=3))
        for t in (1, 2, 3):
            q = F(3, 4)
            nu = [F(1, 8)+F(t*prod(x)+sum(x), 64) for x in u]
            assert sum(nu) == 1 and all(y > 0 for y in nu)
            m = [sum(p*x[j] for p, x in zip(nu, u)) for j in range(3)]
            lam = [prod((1+x[j]*m[j]/q)/2 for j in range(3)) for x in u]
            assert sum(lam) == 1
            for r in range(1, min(4, n)+1):
                nodes = [F(j, 2*r) for j in range(r+1)]
                coeff = [prod((1-v)/(x-v) for v in nodes if v != x) for x in nodes]

                def value(s):
                    weights = [s*a+(1-s)*q*b for a, b in zip(nu, lam)]
                    first = sum(a*x[0] for a, x in zip(weights, u))
                    cubic = sum(a*prod(x) for a, x in zip(weights, u))
                    assert first == m[0]
                    return first**(n-r)*cubic**r

                assert sum(c*value(v) for c, v in zip(coeff, nodes)) == value(1)
                assert abs(value(1)) <= 8**r*((1+q)/2)**n
                rows += 1
    print(f"DSR20–23    {count} exact extrapolations, {rows} tilted products")


def pinning():
    # One small positive product of Q8 measures. H has a nonconstant known
    # connector between every pair of factors, including inverse readings.
    h = 4
    cols = np.array(list(product(range(8), repeat=h)))
    n = len(cols)
    vals = np.array([word((1, a, 2, inv(b), 3, c, 6, d))
                     for a, b, c, d in cols])
    gu = np.eye(4)[vals & 3]*(1-2*(vals//4))[:, None]
    pass_count = diags = 0
    masks = np.array(list(product((0, 1), repeat=h)))
    for j in range(8):
        r = ((np.arange(h)+j) % 4+1)/6
        w = 2+((3*np.arange(h)+j) % 5)/2
        W = max(w)
        center = (np.arange(h)+j) % 8
        kernels = (1-r[:, None])/8+r[:, None]*(np.arange(8) == center[:, None])
        weights = np.prod(kernels[np.arange(h), cols], axis=1)
        close("product mass", weights.sum(), 1.)
        le(.75, w*(1-r*r))

        def project(f, e):
            shape = (8,)*h+(f.shape[1],)
            x = np.moveaxis(f.reshape(shape), e, 0)
            reduced = np.tensordot(kernels[e], x, axes=1)
            return np.moveaxis(np.broadcast_to(reduced, x.shape), 0, e).reshape(f.shape)

        def norm2(f):
            return weights@np.sum(f*f, axis=1)

        # Center-invariant stochastic side information, with a second
        # deterministic bit for the sharp coupling convention.
        rho = (.125+.0625*((cols[:, 0]+cols[:, 2]+cols[:, 3]) % 4))
        k = np.stack([rho, 1-rho], axis=1)
        assert np.allclose(k.reshape((8,)*4+(2,))[:4], k.reshape((8,)*4+(2,))[4:])
        f = np.sqrt(k)
        cost = sum(w[e]*norm2(f-project(f, e)) for e in range(h))
        energy = np.zeros(len(masks))
        mcoords = []
        ev = masks@w
        pieces = np.zeros_like(gu)
        for i, mask in enumerate(masks):
            a, t = gu, f
            for e, choose in enumerate(mask):
                ra, rt = project(a, e), project(t, e)
                if choose:
                    a, t = a-ra, t-rt
                else:
                    a, t = ra, rt
            pieces += a
            mcoords.append(norm2(a))
            energy[i] = norm2(t)
            close("product spectral weights", norm2(a), np.prod(np.where(mask, 1-r*r, r*r)))
            pass_count += 1
        close("product expansion", pieces, gu)
        close("square root norm", energy.sum(), 1.)
        close("weighted sensitivity", energy@ev, cost)
        le(np.sum(np.array(mcoords)[ev <= h/4]), exp(-h/(8*W)))
        for tau in (.2/W, .7/W, 1/W):
            retain = np.exp(-tau*w)
            changes = 0.
            contraction = 0.
            frozen = np.zeros((2, 8))
            original = np.array([np.bincount(vals, weights=weights*q, minlength=8)
                                 for q in k.T])
            for mask in masks:
                mass = np.prod(np.where(mask, 1-retain, retain))
                proj = f
                pu = k
                for e in np.flatnonzero(mask):
                    proj = project(proj, e)
                    pu = project(pu, e)
                changes += 2*mass*(1-norm2(proj))
                contraction += mass*np.prod(r[mask == 1])
                frozen += mass*np.array([np.bincount(vals, weights=weights*q, minlength=8)
                                         for q in pu.T])
                diags += 1
            close("two copies", changes, 2*((1-np.exp(-tau*ev))@energy))
            close("retained odd product", contraction, np.prod(1-(1-retain)*(1-r)))
            le(contraction, exp(-3*tau*h/16))
            le(changes, 2*tau*cost)
            le(.5*np.sum(abs(frozen-original)), np.sqrt(changes))
            flipped = np.arange(8) ^ 4
            le(.5*np.sum(abs(original-original[:, flipped])),
               contraction+2*np.sqrt(2*tau*cost))
    # Test the lower tail on long, heterogeneous arrays without expanding 2^h.
    tails = 0
    for h in (10, 40, 150, 360):
        for base in (1, 4, 10):
            w = 2+np.arange(h) % (3*base)
            r2 = 1-.75/w
            distribution = np.ones(1)
            for s, c in zip(w, r2):
                one = np.zeros(s+1)
                one[[0, s]] = [c, 1-c]
                distribution = np.convolve(distribution, one)
            close("weighted tail mass", distribution.sum(), 1.)
            le(distribution[:h//4+1].sum(), exp(-h/(8*max(w))))
            tails += 1
    print(f"DSR24–33    {pass_count} Q8 components, {diags} copied subsets, {tails} weighted tails")


def costs():
    cases = 0
    for h, b in product((400, 1200, 4000, 10000), (1, 2, 4)):
        W = 2+3*b
        for d in (F(1, 8), F(1, 4), F(3, 4), F(1)):
            delta = float(d)
            tau = 16*log(44/delta)/(3*h)
            if tau <= 1/W:
                I = 3*delta**2*h/(512*log(44/delta))
                close("necessary information", 22*exp(-3*tau*h/16)+2*np.sqrt(2*tau*I), delta)
                cases += 1
            for k in np.linspace(0, 6*b, 32):
                r = ive(2, k)/ive(1, k) if k else 0.
                t = 1/W
                w = 2+k/2
                le(3*t/16, .5*(1-exp(-t*w))*(1-r*r))
                cases += 1
    # The exact two-room inequality and a failure of marginal-only prediction.
    laws = np.array(list(product((1, 2, 4), repeat=4)), dtype=float)
    laws = laws.reshape(-1, 2, 2)
    laws /= laws.sum(axis=(1, 2), keepdims=True)
    prodlaws = laws.sum(axis=1)[:, None, :]*laws.sum(axis=2)[:, :, None]

    def dist(p, q):
        return .5*np.sum(abs(p-q), axis=(-1, -2))
    fee = dist(laws, prodlaws)
    dists = dist(laws[:, None], laws[None, :])
    upper = fee[:, None]+fee[None, :]
    for axis in (1, 2):
        p = laws.sum(axis=axis)
        upper += .5*np.sum(abs(p[:, None]-p[None, :]), axis=-1)
    le(dists, upper)
    a, b = np.eye(2)/2, np.fliplr(np.eye(2))/2
    assert all(np.array_equal(a.sum(axis=i), b.sum(axis=i)) for i in range(2))
    assert dist(a, b) == 1
    print(f"DSR33–38    {cases} single and multiple path bounds, {dists.size} room comparisons")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lean", action="store_true")
    args = parser.parse_args()
    text_check()
    wilson()
    spheres()
    bsc()
    graph_checks()
    mesh()
    one_sheet()
    posterior_sheets()
    tuples()
    interpolation()
    pinning()
    costs()
    dpl.controls()
    if args.lean:
        lean()
    print("DSR         all finite checks passed")


if __name__ == "__main__":
    main()
