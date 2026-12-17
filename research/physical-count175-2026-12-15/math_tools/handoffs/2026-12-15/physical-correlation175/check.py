"""Offline finite checks for EW1–100. No Wilson samples or external calls."""
import argparse
from fractions import Fraction
from itertools import product, combinations
from collections import Counter, defaultdict
import math
import os
from pathlib import Path
import re
import subprocess

for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np

HERE = Path(__file__).resolve().parent


def lean():
    core = HERE.parents[3] / "VerifiedCore"
    release = (core / "lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    libs = sorted((core / ".lake" / "packages").glob("*/.lake/build/lib/lean"))
    if not libs:
        raise RuntimeError("Cached Mathlib is required for --lean")
    source = HERE / "Audit.lean"
    out = subprocess.run(
        ["elan", "run", release, "lean", "-j2", "-DwarningAsError=true", str(source)],
        env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    print(out.stdout, end="")
    out.check_returncode()
    axioms = dict(re.findall(
        r"'Wall175\.(\w+)' depends on axioms: \[([^\]]+)\]", out.stdout))
    for name in re.findall(r"'Wall175\.(\w+)' does not depend on any axioms", out.stdout):
        axioms[name] = ""
    statements = re.findall(r"^theorem (\w+)", source.read_text(), re.M)
    assert len(axioms) == len(statements) == 40 and set(axioms) == set(statements)
    assert all(not s or set(s.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for s in axioms.values())




def tor_dist(i, j, length):
    return min((i-j) % length, (j-i) % length)


def geometry():
    # The LCM covers every compatible pair of residues mod 256 and mod 14.
    pairs = set()
    for offset in range(0, math.lcm(256, 14), 8):
        length = 65536 + offset
        pairs.add((length % 256, length % 14))
        b, i, o = length//256, (length+30)//31, length//29
        centers = [h * length//14 for h in range(14)]
        delta = length//2-128*b
        assert 0 <= delta < 128
        assert 8*b < i-1 and i < o
        assert length//64 < i-1
        assert length//14 > 2*o+2
        marks = sorted({(s*(2*k+1)*b) % length
                        for s in (-1, 1) for k in range(64)})
        gaps = [(marks[(k+1) % len(marks)]-x) % length
                for k, x in enumerate(marks)]
        assert len(marks) == 128
        assert sorted(gaps) == [2*b]*127 + [2*b+2*delta]
        cf = sorted((j*length//8) % length for j in (-1, 1, 3, 5))
        assert {(cf[(i+1) % 4]-v) % length
                for i, v in enumerate(cf)} == {length//4}
        for h, t in enumerate(centers):
            assert (centers[(h+7) % 14]-t) % length == length//2
            for direction in (-1, 1):
                for k in range(1, 7):
                    other = centers[(h+direction*k) % 14]
                    gap = ((other-t)*direction) % length
                    assert gap-8*b > 8*b and gap+8*b < 120*b
                    if k <= 3:
                        assert gap+o < length//4
                    assert tor_dist(t, other, length) > o+1+length//64
    assert len(pairs) == 224

    # In two dimensions the number of outward edges from shell r is 8r+4.
    # Check this formula directly before assigning the multiplicity L^2.
    for radius in (16, 37, 60):
        for width in (1, 2, 5):
            lam = math.log(radius/width)
            phi = np.log(radius/np.maximum(np.arange(radius+1), width))/lam
            line = np.abs(np.arange(-radius, radius+1))
            weights = phi[np.maximum.outer(line, line)]
            energy = sum(np.square(np.diff(weights, axis=ax)).sum()
                         for ax in (0, 1))
            shell = np.sum((8*np.arange(radius)+4)*np.diff(phi)**2)
            assert abs(energy-shell) < 1.e-10 and energy*lam <= 24
            other = np.roll(weights, 3, 0)
            diff = lambda u: sum(np.square(np.roll(u, 1, ax)-u).sum() for ax in (0, 1))
            assert diff(np.maximum(weights, other)) <= diff(weights)+diff(other)+1.e-10
    print("EW4,12,27–29,71   224 joint residue classes, shells and overlaps OK")


def rooms():
    # t,x carry all geometry. Directions 2 and 3 retain the same t,x.
    faces = 0
    for length, width, half in ((16, 0, 1), (32, 0, 2), (48, 1, 3), (64, 2, 4)):
        walls = [k*length//8 for k in (1, 3, 5, 7)]
        second = [((x+length//8) % length) for x in walls]
        depth = length//8-2*width-1

        def move(p, mu):
            return ((p[0]+(mu == 0)) % length, (p[1]+(mu == 1)) % length)

        def in_center(p):
            return tor_dist(p[0], 0, length) <= half

        def dist(p, panel):
            return min(tor_dist(p[1], t, length) for t in panel)

        def height(p):
            return min(depth, max(0, dist(p, walls)-width))

        def cell(p):
            if in_center(p) or dist(p, walls) <= width:
                return None
            return ((p[1]-walls[0]) % length)//(length//4)

        def edge(p, mu):
            q = move(p, mu)
            h = min(height(p), height(q))
            in_wall = max(dist(p, walls), dist(q, walls)) <= width
            if in_wall:
                assert h == 0
            if max(dist(p, second), dist(q, second)) <= width:
                assert h == depth
            if (in_center(p) and in_center(q)) or in_wall:
                return None, h
            labels = {cell(p), cell(q)} - {None}
            assert len(labels) == 1
            return next(iter(labels)), h

        for p in product(range(length), repeat=2):
            for mu, nu in combinations(range(4), 2):
                face = (edge(p, mu), edge(move(p, mu), nu),
                        edge(move(p, nu), mu), edge(p, nu))
                assert len({a for a, _ in face} - {None}) <= 1
                levels = [h for _, h in face]
                assert max(levels)-min(levels) <= 1
                if max(levels) != min(levels):
                    assert sum(a != b for a, b in zip(levels, levels[1:]+levels[:1])) == 2
                faces += 1
    print(f"EW37–55          {faces} plaquettes, room and bridge assignments OK")


def bernoulli_mi(law):
    a = np.asarray(law, dtype=float)
    a = a/a.sum()
    b = np.outer(a.sum(axis=1), a.sum(axis=0))
    keep = a > 0
    return float((a[keep]*np.log(a[keep]/b[keep])).sum())


def small_bridges():
    # Eight-site auxiliary example. Endpoints x[0],x[4], central reads
    # (x[±1],x[±2]), extra reads x[±3]. All identities below are rational.
    mat = [[9, 2, 1], [2, 6, 2], [1, 2, 7]]
    j = 1
    cells = defaultdict(Counter)
    thick = defaultdict(Counter)
    for state in product(range(3), repeat=8):
        if not all(min(state[s], state[2*s]) == j for s in (-1, 1)):
            continue
        mass = math.prod(mat[x][state[(k+1) % 8]] for k, x in enumerate(state))
        bits = (int(state[-3] != j), int(state[3] != j))
        cells[state[0], state[4]][bits] += mass
        thick[state[0], state[3], state[4], state[5]][bits] += mass

    def values(row):
        n = sum(row.values())
        return (n, Fraction(row[1, 0]+row[1, 1], n),
                Fraction(row[0, 1]+row[1, 1], n), Fraction(row[1, 1], n))

    marg = defaultdict(Counter)
    rates = {}
    for (u, v), row in cells.items():
        n, p, q, joint = values(row)
        assert p == q and joint == p*q
        rates[u, v] = p
        marg[v].update(row)
    total = sum(sum(row.values()) for row in cells.values())
    means = {v: values(row)[1] for v, row in marg.items()}
    residual = sum(sum(row.values())*(rates[u, v]-means[v])**2
                   for (u, v), row in cells.items())
    assert residual == sum(n*(pq-p*q) for n, p, q, pq in map(values, marg.values()))
    assert residual > 0
    h0 = sum(sum(row.values())*rates[key]**2 for key, row in cells.items())
    hw = change = 0
    for (u, y, v, z), row in thick.items():
        n, p, q, joint = values(row)
        assert p*q == joint and p == int(z != j) and q == int(y != j)
        hw += n*q*q
        change += n*(q-rates[u, v])**2
    assert hw-h0 == change
    assert len(cells) == 9 and len(thick) == 81 and total > 0
    print("EW7–13           exact endpoint and thick-wall laws on 3^8 loops OK")


def information():
    count = 0
    negative = False
    for a, b, c, d in product(range(5), repeat=4):
        if not a+b+c+d:
            continue
        true = d/(a+b+c+d)
        indep = (b+d)*(c+d)/(a+b+c+d)**2
        negative |= true < indep
        excess = max(true-indep, 0.)
        mi = bernoulli_mi([[a, b], [c, d]])
        if indep:
            assert mi+1.e-13 >= excess*math.log1p(excess/indep)/2
        else:
            assert true == 0
        count += 1
    assert negative
    # Conditioning is not ordered. Giving xor creates a bit, giving either
    # common value removes it.
    assert abs(bernoulli_mi([[1, 1], [1, 1]])) < 1.e-14
    assert abs(bernoulli_mi([[1, 0], [0, 1]])-math.log(2)) < 1.e-14
    for x in (8., 40., 1.e2, 1.e5, 1.e9):
        for r in (1., 2., math.sqrt(x), x):
            for t in (0., 1/x, .01, .25, 1., 100., 1.e4):
                base = r/x**2
                u = (1+t)*base
                mi = .5*base*t*math.log1p(t)
                bound = r/x + math.sqrt(r*mi)+x*mi/math.log(2+x*x*mi/r)
                assert x*u <= 6*bound
    print(f"EW17,25–26,70    {count} binary tables and inverse bounds OK")


def projections():
    rng = np.random.default_rng(175)
    for _ in range(100):
        law = rng.uniform(.001, 1., size=(4, 5))
        law /= law.sum()
        f = rng.normal(size=law.shape)
        f -= (law*f).sum()
        v = (law*f**2).sum()
        l, r = law.sum(axis=1), law.sum(axis=0)
        cross = law/np.sqrt(np.outer(l, r))
        sigma = np.linalg.svd(cross, compute_uv=False)[1]
        t = (law*f).sum(axis=1)/l
        u = (law*f).sum(axis=0)/r
        d = (law*(f-t[:, None])**2).sum()+(law*(f-u[None, :])**2).sum()
        assert (1-sigma)*v <= d+1.e-12
        # Product conditional rooms given an arbitrary fixed exterior.
        p = np.outer(l, r)
        f -= (p*f).sum()
        v0 = (p*f*f).sum()
        d0 = (p*(f-(f@r)[:, None])**2).sum()+(p*(f-(l@f)[None, :])**2).sum()
        assert v0 <= d0+1.e-12
        # Reversible hard-label quotient for EW67.
        m = rng.uniform(.01, 1., size=(8, 8))
        m = m + m.T + 30*np.eye(8)
        m /= m.sum()
        p = m.sum(axis=1)
        losses = 1.-np.diag(m)/p
        keep = np.argsort(losses)[:5]
        compression = (np.eye(8)-m/np.sqrt(np.outer(p, p)))[np.ix_(keep, keep)]
        assert np.linalg.eigvalsh(compression)[-1] <= 2*losses[keep].max()+1.e-12
    print("EW36,46,53,67    conditional projections, product rooms and row bounds OK")


def graph():
    # A smaller d=2 periodic analogue checks the counting argument over
    # a composite group. Both directed bonds between adjacent vertices count.
    n = 4
    nodes = list(product(range(2), repeat=2))
    edges = [(a, a ^ bit) for bit in (2, 1) for a in range(4)]
    sectors = Counter()
    strips = defaultdict(Counter)
    weights = (11, 1, 3, 1)
    layer = np.zeros((n*n, n*n), dtype=object)
    paths = 0
    for f in product(range(n), repeat=len(edges)):
        div = [0]*len(nodes)
        for x, (i, j) in zip(f, edges):
            div[i] += x
            div[j] -= x
        q = tuple(v % n for v in div)
        assert sum(q) % n == 0
        f0, g0 = (f[2]+f[3]) % n, (f[5]+f[7]) % n
        sectors[q, f0, g0] += 1
        if q[0] == q[2] == 0:
            strips[q, f0][f[0]] += 1
        paths += math.prod(weights[i] for i in q)
    assert len(sectors) == n**(len(nodes)-1+2)
    assert set(sectors.values()) == {n**(len(edges)-len(nodes)+1-2)}
    assert len(strips) == n*n
    assert all(len(row) == n and len(set(row.values())) == 1 for row in strips.values())
    p = np.array([[weights[(j-i) % n] for j in range(n)]
                  for i in range(n)], dtype=object)
    p2 = p@p
    for a, y in enumerate(product(range(n), repeat=2)):
        for b, z in enumerate(product(range(n), repeat=2)):
            count = 0
            for u, v in product(range(n), repeat=2):
                q0 = (z[0]-y[0]+u-v) % n
                q1 = (z[1]-y[1]+v-u) % n
                count += weights[q0]*weights[q1]
            assert count == n*p2[sum(y) % n, sum(z) % n]
            layer[a, b] = count
    assert paths == np.trace(layer@layer) == n**4*np.trace(p2@p2)
    print("EW56–58,63       65,536 exact composite-group flows and layer counts OK")


def geometry4d():
    # True four-dimensional combinatorics of the unobserved exterior.
    length = 12
    nodes = list(product(range(length), repeat=4))
    for sign in (-1, 0, 1):
        ext = {p for p in nodes if tor_dist(p[0], length//2, length) > 2 or
               tor_dist((p[1]+sign*p[2]) % length, 1, length) > 2}
        start = (0, 6, 0, 0)
        assert all((t, *start[1:]) in ext for t in range(length))
        seen = {start}
        stack = [start]
        while stack:
            p = stack.pop()
            for mu, delta in product(range(4), (-1, 1)):
                q = (*p[:mu], (p[mu]+delta) % length, *p[mu+1:])
                if q in ext and q not in seen:
                    stack.append(q)
                    seen.add(q)
        assert seen == ext
    print("EW63–65          12^4 exterior connectivity and time windings OK")


def exact_stencil(n, volume, model):
    # Common positive denominator for the two stencils in EW57.
    if model == 1:
        den = volume*n
        return den, den, 0, 1
    den = volume*n**5
    return den, den, n**5//math.isqrt(n), 1


def rational_flux():
    # Exact rational checks for P^a = D I + S Swap + U (all ones).
    # A small volume here tests the identities, not the 64-cell geometry.
    volume = 4**4
    for model, n in product((1, 2), (4, 16, 64, 256)):
        den, diag, swap, uniform = exact_stencil(n, volume, model)
        plus, minus = diag+swap, diag-swap
        large = plus+n*uniform
        assert large > plus >= minus > 0

        def entries(a):
            even, odd = (plus**a+minus**a)//2, (plus**a-minus**a)//2
            assert (large**a-plus**a) % n == 0
            u = (large**a-plus**a)//n
            return even+u, odd+u, u

        def trace(a):
            return n*entries(a)[0]

        p00 = entries(volume)[0]
        q_any = Fraction(p00-(diag+uniform)**volume, p00)
        prev = entries(volume-1)
        one = Fraction((swap+uniform)*prev[1]+(n-2)*uniform*prev[2], p00)
        assert Fraction(1, 10) <= n*q_any <= 4
        assert Fraction(1, 10) <= volume*n*one <= 8
        k1, k2, k3 = [trace(s*volume) for s in (1, 2, 3)]
        x = Fraction(k1*k1, k2)
        rho = Fraction(k1*k3, k2*k2)-1
        assert abs(x-n) < 4 and 0 <= x*rho <= 16
        # Reassign two opposite charges in a fixed connected room.
        # Pick the two time strips in disjoint regions, 1/64 each.
        card = volume//2
        pair = (swap+uniform)**2+(n-2)*uniform**2
        event = Fraction((volume//64)**2*pair*(diag+uniform)**(card-2),
                         entries(card)[0])
        assert Fraction(1, 20000) < n*event < 1
        assert k1 == large**volume+(n//2-1)*plus**volume+n//2*minus**volume
        assert den == diag
    print("EW57,59–61,64    both weights, n=4,16,64,256, exact charge and trace laws OK")


def signs():
    # The full slice conditional on F is uniform in the flux model. Computing
    # Hellinger affinity on F is therefore exact for the full slice law.
    tests = []
    for length, n, model in product((256, 1016), (4, 16, 64), (1, 2)):
        b, half = length//256, length//2
        delta = half-128*b
        plain = transfer(n, length, length, model)
        lc = math.log(np.trace(plain)/np.trace(plain@plain))

        def w(steps):
            return math.exp(lc*steps/length)*transfer(n, length, steps, model)

        a0, a1 = w(b), w(2*b)
        t, rem = w(half-8*b), w(delta)
        full = w(length)
        f, cols = [], []
        labels = np.arange(n)
        for j in range(n):
            h = a0@(a1*(np.minimum.outer(labels, labels) == j))@a0
            ev, vec = np.linalg.eigh(h)
            nu, fj = ev[-1], np.abs(vec[:, -1])
            assert np.linalg.norm(h@fj-nu*fj) < 1.e-10
            f.append(fj)
            col = np.linalg.norm(h@h@t-np.linalg.matrix_power(h, 32)@rem, axis=0)
            cols.append(col)
            pred = (nu**2*t-nu**32*rem)@fj
            assert pred.min() > -1.e-10
            assert np.linalg.norm(col-pred) < 8/n
        f = np.column_stack(f)
        mat = np.column_stack(cols)
        total = np.sum(mat**2)
        z = np.ones(n)/math.sqrt(n)
        spec = t-rem
        error = np.linalg.norm(mat-spec@f, 2)
        assert error < 8/math.sqrt(n)
        g = f@z
        affinity = np.linalg.norm(mat@z)**2
        assert abs(math.sqrt(affinity)-np.linalg.norm(spec@g)) <= error+1.e-10
        assert g@spec@g >= -np.linalg.norm(g)*error-1.e-10
        roots, base = np.linalg.eigh(full)
        ratios = roots**((half-8*b)/length)-roots**(delta/length)
        coeffs = (g@base)**2
        cost = (ratios**2)@coeffs
        assert abs(cost-np.linalg.norm(spec@g)**2) < 1.e-9
        pos = np.maximum(ratios, 0)@coeffs
        assert cost <= np.max(abs(ratios))*(2*pos+np.linalg.norm(g)*error)+1.e-10
        for root, e in zip(ratios, base.T):
            assert abs(root)*sum(abs(e@f))/math.sqrt(n) <= math.sqrt(affinity)+error+1.e-9
        prob = mat**2/total
        posterior = prob/prob.sum(axis=1)[:, None]
        eff = np.sum(np.sqrt(posterior), axis=1)**2/n
        assert abs(affinity/total-eff@prob.sum(axis=1)) < 1.e-12
        laws = mat/np.linalg.norm(mat, axis=0)
        hpair = laws.T@laws
        if model == 1:
            assert hpair.min() > .01 and affinity > 1.e-3
        else:
            loss = 1.-sum(prob[k, (k+n//2) % n] for k in range(n))
            assert n*loss < 5
            assert affinity/total <= 2/n+2*loss+1.e-12
            assert .01 <= n*affinity < 5
        tests.append((length, n, model, float(affinity)))
    print("EW76–86          paired and common root spectra, all conditional columns OK")
    for length, n, model, affinity in tests:
        print(f"  L={length:4d}  n={n:2d}  P={model}  A={affinity:.9g}")


def transfer(n, length, layers, model):
    volume = length**4
    power = layers*length**3
    if model == 1:
        return np.eye(n)+math.expm1(power*math.log1p(1/volume))/n
    shift = 1/(volume*math.isqrt(n))
    tiny = 1/(volume*n**4)
    a = math.exp(power*math.log1p(shift))
    b = math.exp(power*math.log1p(-shift))
    c = a*math.expm1(power*math.log1p(tiny/(1+shift)))
    return ((a+b)/2*np.eye(n)+(a-b)/2*np.roll(np.eye(n), n//2, 1)+c/n)


def full_circles():
    rows = 0
    for n, length, model in product((4, 16, 64, 256), (256, 776, 65528), (1, 2)):
        b = length//256
        half = length//2
        delta = half-128*b
        d = 4*b
        first = transfer(n, length, b, model)
        middle = transfer(n, length, 2*b, model)
        cover = transfer(n, length, delta, model)
        last = transfer(n, length, half-2*d, model)
        whole = transfer(n, length, length, model)
        norm = np.trace(whole)
        assert np.max(np.abs(whole-last@np.linalg.matrix_power(first, 16)@last)) < 1.e-11
        labels = np.arange(n)
        for j in (0, n//2, n-1):
            mark = np.minimum.outer(labels, labels) == j
            h = first@(middle*mark)@first
            a = h@h@last
            good = np.linalg.matrix_power(h, 32)@cover
            fail = a-good
            assert fail.min() > -1.e-13
            fail = np.maximum(fail, 0)
            mass = a*a
            z = mass.sum()
            t = z/norm
            q = (a*fail).sum()/z
            u = (fail*fail).sum()/z
            cov = u-q*q
            psi = (a*fail).sum(axis=0)/mass.sum(axis=0)
            err = np.square(fail-a*psi).sum()/z
            explained = (mass*np.square(psi-q)).sum()/z
            assert abs(cov-err-explained) < 1.e-12
            assert abs(np.square(good).sum()/z-(a*good).sum()**2/z**2-cov) < 1.e-11
            mi = bernoulli_mi([[1-2*q+u, q-u], [q-u, u]])
            assert .2 < n*t < 3
            assert 1.e-5 < n*q < 8 and 1.e-6 < n*cov < 8
            assert 1.e-7 < mi*n/math.log(n) < 12
            assert err*n*n < 8
            partner = (j+n//2) % n
            assert psi[partner] > .01 and psi[j] < 8/n
            if model == 1:
                assert np.min(np.delete(psi, j)) > .01
            # Exact DLR-strip law predicts identical two-arm probabilities
            # in the absence of charges in the hidden tube (EW63).
            # A one-site charge rate was checked separately above.
            rows += 1
    print(f"EW7–9,59–62      {rows} full 4D transfer rows, 64 cells with remainders OK")


def controls():
    # Two rate identity, two long-cylinder orders, bare dispersion.
    for length in (64, 512, 4096, 32768):
        theta = math.pi/length
        physical = 2*length*math.asinh(math.sin(theta))
        assert abs(physical-2*math.pi) < 30/length**2
        assert 2*math.asinh(math.sin(theta)) < 2*math.pi/length
        assert 4*math.sin(theta)**2*math.log(length) < .05
    for v in (0., .5, 1., 7.):
        weights = np.array([3., 4.])*np.exp(-2*v*np.array([1., 2.]))
        x = np.array([1., 2.])
        rate = (x@weights)/weights.sum()
        derivative = -2*((x*x@weights)/weights.sum()-rate**2)
        assert derivative < 0
        assert abs(derivative+2*np.prod(weights)/weights.sum()**2) < 2.e-14
    print("EW74–75          finite dispersions and two-rate slope OK")



def entropy(p):
    a = np.asarray(p, dtype=float).ravel()
    a = a[a > 0.]
    return -float(a@np.log(a))


def autonomy():
    rng = np.random.default_rng(17596)
    for _ in range(60):
        # EW91 algebra. Three positive rank-one connectors imply full
        # independence, even if the observed layers have arbitrary matrices.
        blocks = [rng.uniform(.1, 1., (2, 3, 3)) for _ in range(3)]
        links = [np.outer(rng.uniform(size=3), rng.uniform(size=3)) for _ in range(3)]
        prob = np.empty((2, 2, 2))
        for i, j, k in product(range(2), repeat=3):
            prob[i, j, k] = np.trace(blocks[0][i]@links[0]@blocks[1][j]@links[1]
                                     @blocks[2][k]@links[2])
        prob /= prob.sum()
        assert abs(entropy(prob)-sum(entropy(prob.sum(axis=ax))
                                     for ax in ((1, 2), (0, 2), (0, 1)))) < 1.e-12
        # Preserve an arbitrary classifier kernel on top of independent records.
        dz = rng.uniform(.01, 1., size=(3, 2, 2, 2))
        joint = dz/dz.sum(axis=0)*prob
        hz = entropy(joint.sum(axis=(1, 2, 3)))
        info = sum(hz+entropy(prob.sum(axis=ax))
                   -entropy(joint.sum(axis=tuple(i+1 for i in ax)))
                   for ax in ((1, 2), (0, 2), (0, 1)))
        assert -1.e-11 <= info <= hz+1.e-11

        # General reversible joint fields, no conditional independence imposed.
        flow = rng.uniform(.01, 1., (5, 5))
        flow += flow.T.copy()
        flow /= flow.sum()
        rec = rng.uniform(.01, 1., size=(5, 5, 4))
        rec /= rec.sum(axis=2, keepdims=True)
        joint = flow[:, :, None]*rec
        p = flow.sum(axis=1)
        mu = joint.sum(axis=1)/p[:, None]
        nu = joint.sum(axis=0)/p[:, None]
        tau = .5*np.sum(p[:, None]*abs(mu-nu))
        i0 = np.sum(joint*np.log(rec/mu[:, None, :]))
        i1 = np.sum(joint*np.log(rec/nu[None, :, :]))
        tv = .5*np.sum(abs(mu[:, None, :]-mu[None, :, :]), axis=2)
        assert np.sum(flow*tv**2) <= 3*(.5*i0+.5*i1+tau)+1.e-12
        discrepancy = []
        for signs in product((-1., 1.), repeat=4):
            d = mu@np.array(signs)
            discrepancy.append(np.sum(flow*(d[:, None]-d[None, :])**2))
        exact = np.sum(flow[:, :, None]*(mu[:, None, :]-mu[None, :, :])**2)
        assert abs(exact-np.mean(discrepancy)) < 1.e-12
    print("EW91–95          product connectors, entropy, two-endpoint and sign tests OK")
    # EW97–100: exponents after taking r of order ell^(1/3).
    for ell in (64., 512., 4096., 32768.):
        r = round(ell**(1./3.))
        assert r**3 == int(ell)
        error = math.sqrt(r)*ell**(-1.5)
        assert abs(error*ell - 1/r) < 1.e-14
        for fraction in (.125, .25, .5, 1.):
            # A spread transition row of mass fraction has entropy at least
            # fraction times the log of the reciprocal threshold.
            threshold = math.exp(-.125*r)
            count = math.ceil(fraction/threshold)+1
            probs = np.array([1.-fraction]+[fraction/count]*count)
            assert entropy(probs)+1.e-12 >= fraction*.125*r
    print("EW97–100         short-time exponents and diffuse-row entropy OK")


def dossier():
    tags = []
    links = 0
    for path in sorted(HERE.glob("*.md")):
        data = path.read_text()
        tags.extend(int(s) for s in re.findall(r"\\tag\{EW(\d+)\}", data))
        for link in re.findall(r"\]\(([^)]+)\)", data):
            if "://" not in link:
                target = (path.parent/link.split("#")[0]).resolve()
                assert target.is_file(), (path.name, link)
                links += 1
    assert sorted(tags) == list(range(1, 101)), sorted(tags)
    print(f"EW1–100           all 100 labels unique and {links} local links present")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--lean", action="store_true", help="use cached Lean and Mathlib")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Checks require assertions enabled")
    dossier()
    geometry()
    rooms()
    small_bridges()
    information()
    projections()
    graph()
    geometry4d()
    rational_flux()
    full_circles()
    controls()
    signs()
    autonomy()
    if args.lean:
        lean()
        print("Lean             40 scalar theorems, warning-free, axiom list checked")


if __name__ == "__main__":
    main()
