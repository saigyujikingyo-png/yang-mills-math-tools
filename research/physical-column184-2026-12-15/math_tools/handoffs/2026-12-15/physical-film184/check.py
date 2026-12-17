"""Finite audits of FI1–100. Read-only Lean cache. No chain and no output files."""
import argparse
from fractions import Fraction as Rat
from itertools import product, combinations, permutations
from pathlib import Path
import math
import os
import re
import subprocess

os.environ["OMP_NUM_THREADS"] = os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np

HERE = Path(__file__).resolve().parent
RNG = np.random.default_rng(1840328)
I = np.eye(3)
ONE = np.array([1., 0., 0., 0.])
SIGN = np.array([1., -1., -1., -1.])


def docs():
    text = (HERE / "README.md").read_text()
    tags = re.findall(r"\\tag\{FI(\d+a?)\}", text)
    assert tags == [str(i) for i in range(1, 88)] + ["87a"] + [str(i) for i in range(88, 101)], tags
    for a, b in [(r"\[", r"\]"), (r"\(", r"\)"), ("{", "}")]:
        assert text.count(a) == text.count(b), (a, b, text.count(a), text.count(b))
    for eq in re.findall(r"\\\[(.*?)\\\]", text, re.S):
        assert eq.count("{") == eq.count("}")
        assert re.findall(r"\\begin\{([^}]+)\}", eq) == re.findall(r"\\end\{([^}]+)\}", eq)
    links = set(re.findall(r"\]\(([^)]+)\)", text))
    assert all((HERE / path).is_file() for path in links)
    print("README    ", len(tags), "display labels and", len(links), "local links OK")


def lean():
    root = HERE.parents[3] / "VerifiedCore"
    tc = (root / "lean-toolchain").read_text().strip()
    assert tc == "leanprover/lean4:v4.32.0"
    libs = sorted((root / ".lake/packages").glob("*/.lake/build/lib/lean"))
    assert libs, "No Mathlib build in the read-only local cache"
    src = HERE / "Audit.lean"
    body = src.read_text()
    assert not re.search(r"\b(sorry|unsafe|admit|axiom|native_decide)\b", body)
    names = re.findall(r"^theorem (\w+)", body, re.M)
    inspect = re.findall(r"^#print axioms (\w+)", body, re.M)
    assert names == inspect and len(set(names)) == len(names)
    command = ["elan", "run", tc, "lean", "-j2", "-DwarningAsError=true", str(src)]
    run = subprocess.run(command, env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
                         text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if run.returncode:
        print(run.stdout)
        run.check_returncode()
    reports = dict(re.findall(r"'Film184\.(\w+)' depends on axioms: \[([^\]]+)\]", run.stdout))
    for name in re.findall(r"'Film184\.(\w+)' does not depend on any axioms", run.stdout):
        reports[name] = ""
    assert set(reports) == set(names)
    assert all(not a or set(a.split(", ")) <= {"propext", "Quot.sound", "Classical.choice"}
               for a in reports.values())
    print("Lean      ", len(names), "theorems, standard axioms only,", tc, "OK")


def close(x, y, tol=3e-9):
    assert np.allclose(x, y, atol=tol, rtol=tol), float(np.max(abs(np.array(x)-y)))


def norm(x):
    return np.linalg.norm(x, axis=-1)


def unit(x):
    return x/norm(x)[..., None]


def mul(x, y):
    a, b, c, d = np.moveaxis(x, -1, 0)
    e, f, g, h = np.moveaxis(y, -1, 0)
    return np.stack((a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
                     a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e), axis=-1)


def expq(x):
    t = norm(x)
    return np.column_stack((np.cos(t), x*np.sinc(t[:, None]/math.pi)))


def spin(x):
    return unit(np.column_stack((np.ones(x.shape[0]), x)))


def lift(a):
    return np.column_stack((np.sqrt(1-norm(a)**2), a))


def cross(a):
    return np.cross(I[None, :, :], a[:, None, :]).transpose(0, 2, 1)


def gauge(z, u, x, y):
    zz = np.vstack((z, ONE))
    return mul(mul(zz[x], u), zz[y]*SIGN)


def op(a):
    return np.linalg.norm(a, 2)


def invsqrt(a):
    w, v = np.linalg.eigh(a)
    assert min(w) > 0
    return (v*w**-.5) @ v.T


def jac(a, d):
    b = np.einsum("ev,eij->eivj", d, I[None]*np.sqrt(1-norm(a)**2)[:, None, None])
    b += np.einsum("ev,eij->eivj", abs(d), cross(a))
    return np.kron(d.T, I) @ b.reshape(len(a)*3, d.shape[1]*3)


def plus(x, i):
    return x[:i]+(x[i]+1,)+x[i+1:]


def free_graph():
    tiles = list(product(range(2), repeat=4))
    pts = tiles + [(x+2, y, z, t) for x, y, z, t in tiles]
    pos = dict(zip(pts, range(len(pts))))
    ij = [(pos[p], pos[plus(p, i)]) for p in pts for i in range(4) if plus(p, i) in pos]
    return len(pts), np.array(ij).T


def test_reports():
    # A deterministic coarsening on one support, a noisy private bit on the other.
    n, m = 3, 4
    support = list(product(range(n), range(m)))
    obs = list(product(range(2), repeat=2))
    a = [[Rat((i % 2) == j) for j in range(2)] for i in range(n)]
    b = [[Rat(4-i, 5), Rat(1+i, 5)] for i in range(m)]
    count = 0
    for seed in range(12):
        k = {(i, j): (1+(i+2*j+1)*(i+seed+2)%11, 1+(j+seed+1)*(i+1)%7)
             for i, j in support}
        j0 = {(i, j): (i+2)*(j+1)*u*v for (i, j), (u, v) in k.items()}
        j = {p: Rat(w, sum(j0.values())) for p, w in j0.items()}
        joint = {(t, (x, y)): j[x, y]*a[x][t[0]]*b[y][t[1]]
                 for t in obs for x, y in support}
        report = {t: sum(joint[t, p] for p in support) for t in obs}
        assert sum(report.values()) == 1
        for t, r in product(obs, repeat=2):
            pos = report[t]*report[r]
            alt = report[t[0], r[1]]*report[r[0], t[1]]
            # The two posteriors condition on the two positive pairs separately.
            lhs = sum(joint[t, (i, h)]*joint[r, (l, g)]*j[i, g]*j[l, h]
                      / (pos*j[i, h]*j[l, g])
                      for (i, h), (l, g) in product(support, repeat=2))
            assert lhs == alt/pos
            count += 1
        tv, budget = Rat(0), Rat(0)
        for (i, h), (l, g) in product(support, repeat=2):
            pos = j[i, h]*j[l, g]
            alt = j[i, g]*j[l, h]
            tv += abs(pos-alt)/2
            ratios = [Rat(k[i, g][z]*k[l, h][z], k[i, h][z]*k[l, g][z])
                      for z in range(2)]
            assert ratios[0]*ratios[1] == alt/pos
            budget += pos*sum(max(0, 1-y) for y in ratios)
        diagonal = sum(j[i, h] for i, h in support if i == h)
        best = max(sum(j[i, h] for h in range(m)) for i in range(n))
        assert diagonal-best <= tv <= budget
    print("FI7,89    ", count, "exact posterior comparisons, 12 TV projections OK")


def test_gauge():
    n, (left, right) = free_graph()
    d0 = np.eye(n)[left]-np.eye(n)[right]
    low = np.zeros((n, n))
    for k in range(0, 16, 4):
        low[k:k+4, k:k+4] = 1/16
    low[16:, 16:] = np.eye(16)
    # Omit an entire vertex and one additional bad link between singleton cells.
    mask = (left != 31) & (right != 31)
    mask[np.flatnonzero((left >= 16) & mask)[0]] = False
    x, y = left[mask], right[mask]
    d = d0[mask]
    r = d.T@d + low
    m = d0.T@d0 + .019*np.eye(n)
    assert np.linalg.slogdet(m)[1]-np.linalg.slogdet(r)[1] <= np.trace(np.linalg.solve(r, m-r))
    r3 = np.kron(r, I)
    ri = invsqrt(r3)
    for _ in range(24):
        u = expq(.003*RNG.normal(size=(len(x), 3)))

        def phi(z):
            w = gauge(z, u, x, y)
            return d.T@w[:, 1:]+low@z[:, 1:]
        a = u[:, 1:]
        f = jac(a, d)+np.kron(low, I)
        v = RNG.normal(size=(n, 3))
        h = 1e-6
        close((phi(expq(h*v))-phi(expq(-h*v))).ravel()/(2*h), f@v.ravel())
        bt = ri@(f-r3)@ri
        assert op(bt) < .15
        # The linear color trace vanishes, also with lost edges.
        close(np.trace(ri@(jac(a, d)-jac(-a, d))@ri), 0.)
        q = np.linalg.slogdet(f)[1]-np.linalg.slogdet(r3)[1]
        assert abs(q-np.trace(bt)) <= np.sum(bt**2)
        z1, z2 = (expq(.002*RNG.normal(size=(n, 3))) for _k in range(2))
        w = mul(z1, z2*SIGN)-ONE
        bb = gauge(z1, u, x, y)
        cc = gauge(z2, u, x, y)
        close(d@w, bb-cc+mul(bb-ONE, w[y])-mul(w[x], cc-ONE))
        assert np.sum(w[:, 1:]*(phi(z1)-phi(z2))) >= .8*np.sum(w*(r@w))
    for x0 in range(n):
        g = np.linalg.inv(m)[:, x0]
        assert min(g) > 0
        close(np.sum(g), 1/.019)
        for t in np.linspace(0, max(g), 15):
            cap = np.minimum(g, t)
            assert cap@m@cap <= t+1e-10
            assert np.sum((d0@cap)**2) <= t+1e-10
    print("FI10–27    24 four-dimensional charts, missing edges, 480 Green tests OK")


def test_spin():
    m = 1500
    a = .03*RNG.normal(size=(m, 3))
    u = lift(a)
    x, y = RNG.normal(size=(2, m, 3))

    def pair(t):
        return mul(mul(spin(t*x), u), spin(t*y)*SIGN)[:, 1:]
    h = 1e-6
    close((pair(h)-pair(-h))/(2*h), u[:, :1]*(x-y)+np.cross(x+y, a))
    z = RNG.normal(size=(m, 3))
    v = spin(z)
    dvd = np.stack([(spin(z+h*e)-spin(z-h*e))/(2*h) for e in I], axis=-1)
    close(np.sqrt(np.linalg.det(dvd.transpose(0, 2, 1)@dvd)), (1+norm(z)**2)**-2)
    close(np.sum(v*v, axis=1), np.ones(m))
    # Taylor step in FI49 uses a right trivialized derivative.
    q, p = .1*x, .1*y
    t = (expq(q+h*(q-p))-expq(q-h*(q-p)))/(2*h)
    d = mul(t, expq(q)*SIGN)
    left = mul(mul(expq(q), u), expq(p)*SIGN)
    right = mul(mul(expq(q), u), expq(q)*SIGN)
    assert np.all(norm(left-right-d) <= 3*norm(q-p)*(norm(q-p)+norm(u-ONE))+1e-8)
    print("FI28–49   ", m, "spin Jacobians, noncommutative derivatives and noise signs OK")


def test_mesh():
    n = 1024
    words = unit(RNG.normal(size=(n, 9, 4)))
    a, b = unit(RNG.normal(size=(2, n, 4)))
    u = np.tile(ONE, (n, 1))
    frame = a.copy()
    for e in np.moveaxis(words, 1, 0)[:-1]:
        u = mul(u, e)
        nxt = mul(a, u)
        close(mul(mul(frame, e), nxt*SIGN), ONE)
        frame = nxt
    close(mul(mul(frame, words[:, -1]), b*SIGN), mul(mul(a, mul(u, words[:, -1])), b*SIGN))
    # The gauge on the common graph can be noisy and differ at true integrals.
    x = unit(RNG.normal(size=(n, 4)))
    y = unit(RNG.normal(size=(n, 4)))
    p = mul(mul(a, x*SIGN), mul(u, y*SIGN))
    close(mul(mul(p, y), x), mul(mul(a, x*SIGN), mul(u, x)))
    # A corrected edge is solved in its own orientation, also for reverse readings.
    for flip in (1, -1):
        h = mul(mul(a, x), b)
        t = mul(mul(y*SIGN, h), u*SIGN)
        e = t if flip == 1 else t*SIGN
        close(mul(mul(y, e if flip == 1 else e*SIGN), u), h)
    counts = 0
    for d in range(2, 80):
        for h in [1, int(math.sqrt(d)), d, int(d**1.5), d*d]:
            dh, hh, bb = map(Rat, [d, h, max(d, h)**2])
            if hh**2 <= dh**3:
                assert hh/dh**3 <= 1/hh
            assert hh/bb <= 1/hh
            assert dh**2*(bb*dh)/bb**3 <= dh/bb
            assert (dh/bb)/dh**4 == 1/(bb*dh**3)
            counts += 1
    # Fixed field patches in the same realization, incl. changes of norm near zero.
    q = unit(RNG.normal(size=(n, 6, 4)))
    w = RNG.random(size=(n, 6))
    w /= w.sum(axis=1)[:, None]
    v = (w[:, :, None]*q).sum(axis=1)
    diameter = np.max(norm(q[:, :, None, :]-q[:, None, :, :]), axis=(1, 2))
    mask = norm(v) < .75
    assert np.all(diameter[mask] >= .25)
    assert np.all(norm(unit(v)-q[:, 0]) <= 8*diameter)
    print("FI55–69   ", n, "ordered words and relative frames,", counts, "exact budgets OK")


def test_iteration():
    # Exact common parts of positive 2-copy transfer matrices. Each row is a
    # fixed pair of incident left endpoints. Terminal pairing is kept explicit.
    count = 0
    for size in (2, 3, 4):
        flip = np.arange(size**2).reshape(size, size).T.ravel()
        for length in range(2, 8):
            for _ in range(40):
                ks = [RNG.integers(1, 10, (size, size)).astype(object) for _j in range(length)]
                ps = [np.kron(t, t) for t in ks]
                qs = [t[:, flip] for t in ps]
                ms = [np.minimum(a, b) for a, b in zip(ps, qs)]
                p, q = ps[-1], qs[-1]
                lost, remainder = ps[-1], qs[-1]
                for t, m in zip(ps[-2::-1], ms[-2::-1]):
                    assert np.array_equal(m@q, m@p)
                    p, q = t@p, t@q
                    lost, remainder = (t-m)@lost, (t-m)@remainder
                    assert np.array_equal(p-q, lost-remainder)
                    assert np.all(q >= p-lost)
                    count += size**4
    for n in range(1, 12):
        p = Rat(1, 2**(2*n+4))
        k = 2**n
        pk = (1-(1-2*p)**k)/2
        assert 0 < pk <= k*p < 1
        assert ((1-pk)/pk)**2 >= ((1-k*p)/(k*p))**2
    print("FI70–73   ", count, "integer transfer comparisons, 11 persistent binary rows OK")


def cylinder(dx, dy, dz, t):
    shape = dx+1, dy+1, dz+1, t
    points = list(product(*(range(i) for i in shape)))
    v = [x for x in points if all(0 < x[i] < shape[i]-1 for i in range(3))]
    vindex = {p: i for i, p in enumerate(v)}
    edges = [(x, i) for x in points for i in range(4)
             if x[i]+1 < shape[i] and (x in vindex or plus(x, i) in vindex)]
    eindex = {p: i for i, p in enumerate(edges)}
    n = len(v)
    left = np.array([vindex.get(x, n) for x, i in edges])
    right = np.array([vindex.get(plus(x, i), n) for x, i in edges])
    d = (np.eye(n+1)[left]-np.eye(n+1)[right])[:, :n]
    curls = []
    for x in points:
        for i, j in combinations(range(4), 2):
            if x[i]+1 == shape[i] or x[j]+1 == shape[j]:
                continue
            row = np.zeros(len(edges))
            for e, sign in [((x, i), 1), ((plus(x, i), j), 1),
                            ((x, j), -1), ((plus(x, j), i), -1)]:
                if e in eindex:
                    row[eindex[e]] = sign
            if row.any():
                curls.append(row)
    curl = np.array(curls)
    # Independently assemble the tensor scalar operator. Own spatial
    # direction has free normal difference. Time direction is the opposite.
    expected = np.zeros((len(edges), len(edges)))
    for k, (x, i) in enumerate(edges):
        for j in range(4):
            for s in (-1, 1):
                y = x[:j]+(x[j]+s,)+x[j+1:]
                if (y, i) in eindex:
                    expected[k, eindex[y, i]] -= 1
                    expected[k, k] += 1
                elif (j == i) == (j == 3):
                    expected[k, k] += 1
    close(curl@d, 0)
    close(d@d.T+curl.T@curl, expected)
    assert np.linalg.eigvalsh(expected)[0] > 1/max(shape)**2
    return d, np.array([x[3] for x in v]), np.array([x[3] for x, i in edges]), left, right


def test_cylinder():
    for q in [(2, 2, 2, 4), (3, 2, 3, 7), (2, 4, 3, 5), (3, 3, 2, 4)]:
        d, t, et, left, right = cylinder(*q)
        b = np.kron(d, I)
        delta = b.T@b
        ri = invsqrt(delta)
        assert np.linalg.eigvalsh(delta)[0] > .05
        a = .004*RNG.normal(size=(len(d), 3))
        u = lift(a)
        m = jac(a, d)
        assert not np.allclose(m, m.T)
        assert op(ri@m@ri-np.eye(len(m))) < .1 and np.linalg.slogdet(m)[0] == 1
        z = RNG.normal(size=(len(t), 3))
        h = 1e-6

        def phi(y):
            return d.T@gauge(expq(y), u, left, right)[:, 1:]
        close((phi(h*z)-phi(-h*z)).ravel()/(2*h), m@z.ravel())
        # Newton inversion at a small nonzero target, via left composition.
        target = .001*RNG.normal(size=z.shape)
        y = lift(np.zeros_like(z))
        for _ in range(6):
            trial = gauge(y, u, left, right)[:, 1:]
            step = np.linalg.solve(jac(trial, d), (target-d.T@trial).ravel()).reshape(-1, 3)
            y = mul(expq(step), y)
        close(d.T@gauge(y, u, left, right)[:, 1:], target)
        # FI82/83. Check a weighted log-det Hessian contraction using
        # independent directional finite differences of the exact determinant.
        f = RNG.normal(size=a.shape)
        g = RNG.normal(size=a.shape)
        pv = np.repeat(np.exp(.09*t), 3)
        pe = np.exp(.09*et)
        ep = np.repeat(pe, 3)
        inv = np.linalg.inv(m)@b.T
        weighted = pv[:, None]*inv/ep[None, :]
        assert op(np.linalg.solve(ri, weighted)) < 2
        c = u[:, 0]

        def first(v):
            dc = -np.sum(a*v, axis=1)/c
            tensor = np.einsum("ev,eij->eivj", d, dc[:, None, None]*I[None])
            tensor += np.einsum("ev,eij->eivj", abs(d), cross(v))
            return tensor.reshape(len(a)*3, m.shape[0])
        d2 = -np.sum(f*g, axis=1)/c-np.sum(a*f, axis=1)*np.sum(a*g, axis=1)/c**3
        direct = np.trace((np.repeat(d2, 3)[:, None]*b)@inv)
        indirect = np.trace((ep[:, None]*(first(f)@inv)/ep[None, :])@(first(g)@inv))
        v, w = pe[:, None]*f, g/pe[:, None]
        close(indirect, np.trace((first(v)@inv)@(first(w)@inv)))
        step = .0001

        def logdet(ff, gg):
            return np.linalg.slogdet(jac(a+step*(ff*v+gg*w), d))[1]
        numerical = sum(ff*gg*logdet(ff, gg) for ff, gg in product((-1, 1), repeat=2))/(4*step**2)
        close(numerical, direct-indirect, 2e-5)
        # FI80 contraction tested at the actual lattice operator, no noise
        # truncation assumed in the analytic statement.
        delta1 = d.T@d
        q0 = np.zeros_like(z)
        for _ in range(8):
            q0 += np.linalg.solve(delta1, target-phi(q0))
        close(phi(q0), target)
    print("FI76–84    4 relative Hodge cylinders, 2 gauge inversions each, weighted Hessians OK")


def test_padding():
    # k can be strictly smaller than the largest even p with p*r <= L.
    cases = 0
    genuine = 0
    for l in (48, 64, 80, 104, 120, 168, 200, 280):
        for r in (3, 4, 5, 6, 7, 8, 9, 11):
            p = 2*(l//(2*r))
            k = 1 << ((l//r).bit_length()-1)
            s = Rat(l, k)-r
            assert l/2 < k*r <= l and k <= p and 0 <= s < r
            assert k*s == l-k*r
            for m in range(1, min(l//(2*r), 6)+1):
                assert m <= k and l-m*r >= m*s
                if m < p:
                    assert Rat(l-m*r, 1-Rat(m, p)) >= l
                for _ in range(4):
                    # The transfer is positive definite. The event operators
                    # are selfadjoint, with both signs and noncommuting.
                    n = 4
                    eig = RNG.uniform(.93, .997, size=n)
                    eig[0] = 1.
                    z = sum(eig**l)
                    cost = 1.
                    lhs = np.eye(n)
                    gaps = [r]*(m-1)+[l-(2*m-1)*r]
                    for gap in gaps:
                        q, _r = np.linalg.qr(RNG.normal(size=(n, n)))
                        ev = RNG.uniform(.42, .95, size=n)*np.array([1., -1., 1., -1.])
                        a = (q*ev)@q.T
                        assert norm(a[0]) > 0 and op(a*eig-eig[:, None]*a) > 1e-9
                        b = eig**(float(s)/2)
                        padded = b[:, None]*a*b[None, :]
                        x = np.trace(np.linalg.matrix_power(padded, k))
                        y = np.sum(np.diag(np.linalg.matrix_power(a, k))*eig**(l-k*r))
                        assert 0 <= x <= y+3e-12
                        if s > 0:
                            genuine += 1
                        cost *= (y/z)**(1/k)
                        lhs = (lhs@a)*eig**gap
                    assert abs(np.trace(lhs))/z <= cost+3e-12
                    cases += 1
    print("FI85–88   ", cases, "Schatten products,", genuine, "nonzero padding tests OK")


def test_harmonic():
    checks = 0
    for dims in [(3, 3, 4, 7), (3, 6, 4, 4), (2, 2, 2, 5)]:
        points = list(product(*(range(i+1) for i in dims[:3]), range(dims[3])))
        ids = {p: j for j, p in enumerate(points)}
        boundary = np.array([any(x[i] == 0 or x[i] == dims[i] for i in range(3)) for x in points])
        m = len(points)
        lap = np.zeros((m, m))
        for i, x in enumerate(points):
            if boundary[i]:
                continue
            for j in range(4):
                for s in [-1, 1]:
                    y = x[:j]+(x[j]+s,)+x[j+1:]
                    if y not in ids:
                        assert j == 3
                        continue
                    lap[i, i] += 1
                    lap[i, ids[y]] -= 1
        wall = np.diag(boundary.astype(float))
        r = unit(RNG.normal(size=(m, 4)))
        # The reflected chain retains both endpoint vertices. Its wall states
        # are absorbing. A zero exterior value would violate this comparison.
        walk = np.eye(m)-lap/16
        close(walk.sum(axis=1), 1.)
        for mu in (.03, .18, .71):
            u = np.linalg.solve(lap+mu**2*(np.eye(m)-wall)+wall, wall@r)
            gain = 1/(1+mu**2/16)
            close(u[boundary], r[boundary])
            close(u[~boundary], gain*(walk@u)[~boundary])
            close((lap@u)[~boundary], -mu**2*u[~boundary])
            assert norm(u).max() <= 1+1e-10
            z = u.copy()
            z[norm(z) < .75] += np.array([.04, -.12, .05, .11])
            z = unit(z)
            close(z[boundary], r[boundary])
            frame = unit(RNG.normal(size=(m, 4)))
            tilted = mul(mul(z, frame*SIGN), frame)
            close(tilted[boundary], r[boundary])
            checks += len(u)
    for d in [2, 10, 60, 230, 1500]:
        for beta in [400, 2500, 4900]:
            h = math.isqrt(min(d, beta))
            assert Rat(h, d) <= Rat(1, h)
    for x in np.linspace(0., 40., 401):
        assert x <= (1+x)*(-math.expm1(-x))+1e-13
    print("FI90–96   ", checks, "reflected Dirichlet samples, 401 scalar conversions OK")


def test_reconnect():
    # Uniform marginals. The optimal empirical matching can depend on all samples.
    pts = list(product(range(2), repeat=2))
    m = 3
    opts = list(permutations(range(m)))
    for a in range(1, 10):
        j = {(i, h): Rat(a if i == h else 10-a, 20) for i, h in pts}
        f = {p: math.log(4*j[p]) for p in pts}
        info = sum(j[p]*f[p] for p in pts)
        pi = {(i, h): Rat((i == h) == (a < 5), 2) for i, h in pts}
        back = {(l, g): sum(pi[i, h]*2*j[i, g]*2*j[l, h] for i, h in pts)
                for l, g in pts}
        assert sum(back.values()) == 1
        rev = sum(back[p]*f[p] for p in pts)
        assert rev <= info+1e-12
        penalty = info-sum(pi[p]*f[p] for p in pts)
        posterior_loss = 2*info-rev-sum(pi[p]*f[p] for p in pts)
        assert penalty <= posterior_loss+1e-12
        gen = {p: Rat(0) for p in pts}
        empirical = 0.
        for sample in product(pts, repeat=m):
            prob = math.prod(j[p] for p in sample)
            costs = [sum(f[sample[i]]-f[sample[i][0], sample[perm[i]][1]]
                         for i in range(m)) for perm in opts]
            chosen = opts[costs.index(max(costs))]
            empirical += prob*max(costs)
            for i in range(m):
                gen[sample[i][0], sample[chosen[i]][1]] += prob/m
        for i in range(2):
            assert sum(gen[i, h] for h in range(2)) == Rat(1, 2)
            assert sum(gen[h, i] for h in range(2)) == Rat(1, 2)
        close(empirical, m*(info-sum(gen[p]*f[p] for p in pts)))
        assert empirical <= m*penalty+1e-12
    print("FI97–100  ", 9*len(pts)**m*len(opts), "sample-dependent reconnections OK")


def controls():
    u, v = (1/math.tanh(math.pi*i/32) for i in (1, 3))
    z = 4*u*v/(u+v)**2
    assert 0 < z**3 < z < 1 and Rat(4, 3)**3 == Rat(64, 27)
    for n in (10**6, 10**7):
        e = 2*math.asinh(math.sin(math.pi/n))
        assert abs(n*e-2*math.pi) < 1e-9 and 8*e < .0001
        assert 4*math.sin(math.pi/n)**2 < .0001/math.log(n)
        assert Rat(16, n) < Rat(1, 1000)
    for p, q in product((1, 2, 3, 5), repeat=2):
        r, t = Rat(1, 5), Rat(4, 5)
        diff = (p*r+q*t)*(p*r**3+q*t**3)-(p*r**2+q*t**2)**2
        assert diff == p*q*r*t*(r-t)**2 > 0
    assert 2-40*Rat(1, 20) == 0
    close(8*math.sin(math.pi/4)**2, 4.)
    # Wrong assignment of a constant bare mass at nonzero momentum.
    assert (4*math.sin(math.pi/10000)**2)*math.log(10000) < .00001
    print("Controls   U(1), 3 colors, longitudinal orders, CFT, Ising and bare scales OK")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--lean", action="store_true")
    args = parser.parse_args()
    docs()
    test_reports()
    test_gauge()
    test_spin()
    test_mesh()
    test_iteration()
    test_cylinder()
    test_padding()
    test_harmonic()
    test_reconnect()
    controls()
    if args.lean:
        lean()


if __name__ == "__main__":
    main()

