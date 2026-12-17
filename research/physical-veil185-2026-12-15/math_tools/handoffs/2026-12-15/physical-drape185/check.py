"""Finite checks for FD1–80. Nothing is written. Lean uses the existing cache."""
import argparse
from fractions import Fraction as F
from itertools import combinations, product
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys

os.environ["OPENBLAS_NUM_THREADS"] = os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np

ROOT = Path(__file__).resolve().parent
RNG = np.random.default_rng(1850317)
CONJ = np.array([1., -1., -1., -1.])
ONE = np.array([1., 0., 0., 0.])
I = np.eye(3)


def docs():
    body = (ROOT / "README.md").read_text()
    assert re.findall(r"\\tag\{FD(\d+)\}", body) == list(map(str, range(1, 81)))
    for a, b in [(r"\[", r"\]"), (r"\(", r"\)"), ("{", "}")]:
        assert body.count(a) == body.count(b), (a, b, body.count(a), body.count(b))
    for x in re.findall(r"\\\[(.*?)\\\]", body, re.S):
        assert x.count("{") == x.count("}")
        stack = []
        for op, env in re.findall(r"\\(begin|end)\{([^}]+)\}", x):
            if op == "begin":
                stack.append(env)
            else:
                assert stack and stack.pop() == env
        assert not stack
    links = set(re.findall(r"\]\(([^)]+)\)", body))
    assert all((ROOT / p).is_file() for p in links)
    sub = re.findall(r"\\tag\{FD(\d+[a-z])\}", body)
    assert sub == ["65a", "65b", "68a"]+["76"+c for c in "abcdefghijkl"]+["78a", "78b"]
    print("README     80 displays, 17 sublabels and", len(links), "local links OK")


def lean():
    repo = ROOT.parents[3] / "VerifiedCore"
    tc = (repo / "lean-toolchain").read_text().strip()
    assert tc == "leanprover/lean4:v4.32.0"
    src = ROOT / "Audit.lean"
    s = src.read_text()
    assert not re.search(r"\b(sorry|admit|axiom|native_decide|unsafe)\b", s)
    names = re.findall(r"^theorem (\w+)", s, re.M)
    assert f"核验 {len(names)} 条" in (ROOT / "README.md").read_text()
    assert names == re.findall(r"^#print axioms (\w+)", s, re.M)
    assert len(set(names)) == len(names) and names
    libs = sorted((repo / ".lake/packages").glob("*/.lake/build/lib/lean"))
    assert libs
    p = subprocess.run(["elan", "run", tc, "lean", "-j2", "-DwarningAsError=true", str(src)],
                       env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
                       text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if p.returncode:
        print(p.stdout)
        p.check_returncode()
    ax = dict(re.findall(r"'Drape185\.(\w+)' depends on axioms: \[([^\]]+)\]", p.stdout))
    for t in re.findall(r"'Drape185\.(\w+)' does not depend on any axioms", p.stdout):
        ax[t] = ""
    assert set(ax) == set(names)
    assert all(not v or set(v.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for v in ax.values())
    print("Lean      ", len(names), "theorems, standard axioms only,", tc, "OK")


def close(x, y, tol=2e-9):
    assert np.allclose(x, y, rtol=tol, atol=tol), np.max(abs(np.asarray(x)-y))


def mul(x, y):
    a, b, c, d = np.moveaxis(x, -1, 0)
    e, f, g, h = np.moveaxis(y, -1, 0)
    return np.stack([a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g, a*g+c*e-b*h+d*f,
                     a*h+d*e+b*g-c*f], -1)


def norm(x):
    return np.linalg.norm(x, axis=-1)


def sq(x):
    return float(np.sum(x*x))


def unit(x):
    return x / norm(x)[..., None]


def imaglift(x):
    return np.concatenate((np.sqrt(1-norm(x)**2)[..., None], x), -1)


def sphere_exp(x):
    t = norm(x)
    return np.concatenate((np.cos(t)[..., None], x * np.sinc(t[..., None]/math.pi)), -1)


def psi_move(x, ax):
    return np.roll(x, -1, ax)


def plaquette(u, i, j):
    a, b = u[..., i, :], u[..., j, :]
    return mul(mul(a, psi_move(b, i)), mul(b, psi_move(a, j))*CONJ)


def test_covariant():
    count = 0
    for dims in [(2, 3, 3, 4), (3, 4, 3, 4), (3, 3, 5, 4)]:
        for scale in [1.e-3, .1, 1.]:
            v = unit(RNG.normal(size=(*dims, 4)))
            u = sphere_exp(scale*RNG.normal(size=(*dims, 4, 3)))

            def d(j, w):
                return mul(psi_move(w, j), u[..., j, :]*CONJ) - w

            def adj(j, w):
                return np.roll(mul(w, u[..., j, :]), 1, j) - w

            lap = sum(adj(i, d(i, v)) for i in range(4))
            rhs = sq(lap)
            lhs = 0.
            for i, j in product(range(4), repeat=2):
                h = d(j, d(i, v))
                lhs += sq(h)
                rhs += np.sum((adj(j, d(i, d(j, v)))-d(i, adj(j, d(j, v))))*d(i, v))
                rhs += np.sum((h-d(i, d(j, v)))*h)
                close(norm(h-d(i, d(j, v))), norm(ONE-plaquette(u, i, j)))
                count += 1
            close(lhs, rhs)
            f = math.sqrt(sum(sq(ONE-plaquette(u, i, j)) for i, j in combinations(range(4), 2)))
            l4 = math.sqrt(sum(np.sum(norm(d(i, v))**4) for i in range(4)))
            assert l4 <= 4*math.sqrt(lhs) and math.sqrt(lhs) <= 20*(norm(lap.ravel())+f)
            b = np.stack([mul(mul(v, u[..., i, :]), psi_move(v, i)*CONJ)
                          for i in range(4)], -2)
            a = b[..., 1:]
            div = sum(a[..., i, :]-np.roll(a[..., i, :], 1, i) for i in range(4))
            close(div, mul(lap, v*CONJ)[..., 1:])
            curl = sum(sq(a[..., i, :]+psi_move(a[..., j, :], i)-a[..., j, :]
                          -psi_move(a[..., i, :], j)) for i, j in combinations(range(4), 2))
            close(sq(div)+curl, sum(sq(a-psi_move(a, i)) for i in range(4)))
    print("FD4–12    ", count, "covariant commutators, 9 four-dimensional Bochner/Hodge identities OK")


def graph(dims):
    points = np.array(list(product(*(range(i) for i in dims))))
    labels = {tuple(v): j for j, v in enumerate(points)}
    edges = []
    for i, p in enumerate(points):
        for k in range(len(dims)):
            v = p.copy()
            v[k] += 1
            if tuple(v) in labels:
                edges.append((i, labels[tuple(v)], k))
    x, y, axis = np.asarray(edges).T
    d = np.eye(len(points))[x]-np.eye(len(points))[y]
    return points, x, y, axis, d


def test_reflection():
    tested = 0
    for dims in [(2, 2, 2, 2), (3, 2, 3, 2), (3, 3, 2, 3)]:
        p, x, y, ax, _ = graph(dims)
        n = len(p)
        b = sphere_exp(.002*RNG.normal(size=(len(x), 3)))
        right = mul(np.eye(4)[None], (b*CONJ)[:, None, :]).transpose(0, 2, 1)
        d = (np.einsum("ev,eij->eivj", np.eye(n)[y], right)
             -np.einsum("ev,ij->eivj", np.eye(n)[x], np.eye(4))).reshape(4*len(x), 4*n)
        lap = d.T@d
        h = max(dims)
        u = np.linalg.solve(np.eye(4*n)+h*h*lap, np.tile(ONE, n))
        v = u.reshape(n, 4)
        assert np.all(norm(v) <= 1.+1.e-11) and min(norm(v)) > .95
        close((v-ONE)+h*h*(lap@u).reshape(n, 4), 0.)
        # Half-step even extension of the potential. Step edges reflected
        # backwards take the inverse connection, turning steps are identities.
        pd = np.mgrid[tuple(slice(2*k) for k in dims)]
        rr = np.stack([np.minimum(pd[i], 2*dims[i]-1-pd[i]) for i in range(4)])
        ids = np.ravel_multi_index(tuple(rr), dims)
        c = np.broadcast_to(ONE, (n, 4, 4)).copy()
        c[x, ax] = b
        extlap = np.zeros_like(v[ids])
        for i in range(4):
            j = psi_move(ids, i)
            edges = np.where((j > ids)[..., None], c[ids, i],
                             np.where((j == ids)[..., None], ONE, c[j, i]*CONJ))
            fwd = v[ids]-mul(v[j], edges*CONJ)
            extlap += fwd - np.roll(mul(fwd, edges), 1, i)
        close(extlap, (lap@u).reshape(n, 4)[ids])
        tested += ids.size
    print("FD7–8     ", tested, "reflected points in 3 free boxes OK")


def op(x):
    return np.linalg.norm(x, 2)


def invsqrt(a):
    e, v = np.linalg.eigh(a)
    assert min(e) > 0
    return (v/np.sqrt(e)) @ v.T


def block_diag(entries):
    n = entries.shape[0]
    return np.einsum("av,aij->aivj", np.eye(n), entries).reshape(3*n, 3*n)


def left_block(u):
    c = np.cross(I[None], u[:, None, 1:]).transpose(0, 2, 1)
    return u[:, 0, None, None]*I[None]+c


def bmat(u, d):
    real = np.einsum("ev,eij->eivj", d, u[:, 0, None, None]*I[None])
    cross = np.einsum("ev,eij->eivj", abs(d), np.cross(I[None], u[:, None, 1:]).transpose(0, 2, 1))
    return (real+cross).reshape(3*len(d), 3*d.shape[1])


def jac(u, d):
    return np.kron(d.T, I) @ bmat(u, d)


def det(a):
    sg, ld = np.linalg.slogdet(a)
    assert sg > 0
    return ld


def transform(z, b, x, y):
    return mul(mul(z[x], b), z[y]*CONJ)


def test_jacobian():
    tests = 0
    entries = 0
    for dims in [(2, 2, 2, 2), (3, 2, 2, 3), (2, 3, 3, 2)]:
        pts, x, y, ax, d = graph(dims)
        n, e = d.shape[1], d.shape[0]
        unit3 = np.eye(3*n)
        mass = .47
        M = d.T@d+mass**2*np.eye(n)
        M3 = np.kron(M, I)
        inv = np.linalg.inv(M3)
        inv2 = np.linalg.inv(M)
        half = invsqrt(M3)
        beta = 400000.
        b0 = imaglift(.002*RNG.normal(size=(e, 3)))
        b = b0.copy()
        # A few larger true coordinates, the rest left exactly unchanged.
        b[::19] = imaglift(.009*RNG.normal(size=(len(b[::19]), 3)))
        g = RNG.normal(size=(n, 3))

        def solve(target):
            q = np.zeros_like(target)
            for _ in range(12):
                z = imaglift(q)
                w = transform(z, b0, x, y)
                q += inv2@(target/math.sqrt(beta)-d.T@w[:, 1:]-mass**2*q)
            z = imaglift(q)
            w = transform(z, b0, x, y)
            close(d.T@w[:, 1:]+mass**2*q, target/math.sqrt(beta), 1.e-12)
            return z, w
        z, w0 = solve(g)
        L = block_diag(left_block(z))
        J = jac(w0, d)+mass**2*L
        iv = np.linalg.inv(J)
        assert op(half@(J-M3)@half) < .1
        v = RNG.normal(size=(n, 3))
        eps = 1.e-6
        vel = []
        for t in (-eps, eps):
            zz = mul(sphere_exp(t*v), z)
            vel.append(d.T@transform(zz, b0, x, y)[:, 1:]+mass**2*zz[:, 1:])
        close((vel[1]-vel[0]).ravel()/(2*eps), J@v.ravel())
        close(np.trace(iv)-3*np.trace(inv2), np.trace(iv@(M3-J)@inv))
        assert abs(np.trace(iv)-np.trace(inv)) <= 1.5*norm(inv.ravel())*norm((half@(J-M3)@half).ravel())
        for hole in [(), (0,), (0, n-1)]:
            deleted = np.isin(x, hole) | np.isin(y, hole)
            w1 = transform(z, b, x, y)
            w1[deleted] = ONE
            T = w1-w0
            T1 = T.copy()
            T1[deleted] -= ONE
            A = jac(w1, d)+mass**2*unit3
            assert op(half@(A-M3)@half) < .2
            C = (jac(T1, d)-mass**2*L)@iv
            # Divergence after deleting the pinned edges, in the true left frame.
            def residual(u):
                zg, wg = solve(u)
                obs = transform(zg, b, x, y)
                obs[deleted] = ONE
                return (d.T@(obs[:, 1:]-wg[:, 1:])-mass**2*zg[:, 1:]).ravel()*math.sqrt(beta)
            derivative = (residual(g+eps*v)-residual(g-eps*v))/(2*eps)
            close(derivative, C@v.ravel(), 2.e-7)
            close((residual(g)+g.ravel())/math.sqrt(beta), (d.T@w1[:, 1:]).ravel())
            # FD39–43: the L_z term cancels, even when there are holes.
            close(C+(J-A)@iv, (-jac(np.where(deleted[:, None], ONE, np.zeros_like(w0)), d)
                                -mass**2*unit3)@iv)
            err = det(J)-det(A)-np.trace((J-A)@iv)
            assert abs(err) <= 2*sq(half@(J-A)@half)+1.e-12
            # Rank comparison for R against the full massive inverse.
            affected = set(hole) | set(x[deleted]) | set(y[deleted])
            select = sorted(set(range(n))-affected)
            Tlow = np.diag(np.isin(range(n), list(affected)).astype(float))
            if select:
                q = np.zeros(n)
                q[select] = 1/math.sqrt(len(select))
                Tlow += mass**2*np.outer(q, q)
            R = d[~deleted].T@d[~deleted]+Tlow
            rank = np.linalg.matrix_rank(Tlow-d[deleted].T@d[deleted])
            assert np.linalg.eigvalsh(R).min() > 0
            assert np.linalg.matrix_rank(np.linalg.inv(R+mass**2*np.eye(n))-inv2, tol=1.e-9) <= rank
            ir = np.linalg.inv(R)
            assert np.trace(ir) <= np.trace(inv2)+rank/mass**2+mass**2*np.trace(ir@ir)+1.e-8
            tests += 1
        # Off-diagonal determinant term, with nonsymmetric gauge Jacobian.
        v, w = RNG.normal(size=(2, e, 3))
        a = w0[:, 1:]
        base = jac(w0, d)+mass**2*unit3
        R = np.linalg.inv(base)@np.kron(d.T, I)
        weight = np.repeat(np.exp(.11*pts[x, 0]), 3)
        c = w0[:, 0]

        def first(u):
            dc = -np.sum(a*u, axis=1)/c
            return bmat(np.column_stack((dc, u)), d)
        mixed = -np.sum(v*w, axis=1)/c - np.sum(a*v, axis=1)*np.sum(a*w, axis=1)/c**3
        second = bmat(np.column_stack((mixed, np.zeros_like(a))), d)
        dd = np.trace(second@R)-np.trace((weight[:, None]*(first(v)@R)/weight[None, :])@(first(w)@R))
        step = 1.e-4
        costs = []
        for i, j in product([-1, 1], repeat=2):
            trial = a+step*(i*weight[::3, None]*v+j*w/weight[::3, None])
            costs.append(i*j*det(jac(imaglift(trial), d)+mass**2*unit3))
        close(sum(costs)/(4*step**2), dd, 3.e-5)
        entries += 3*e
    print("FD19–46   ", tests, "pinned Jacobian, trace and Stein checks,", entries, "weighted coordinates OK")



def test_blocks():
    # A tensor hat with exact support inside the free box, and an explicit
    # bound on the weighted spectral perturbation of the block mass.
    for h in [8, 16, 32, 64]:
        t = (np.arange(h)+.5)/h
        w = np.maximum(0., 1.-4.*abs(t-.5))**2
        w /= norm(w)
        assert w.sum()**4 >= .01*h*h and max(w)**4 <= 100/h**2
        assert h*norm(np.diff(w, prepend=0, append=0)) <= 12
        p = np.outer(w, w)
        phi = np.exp(.1*t)
        weighted = phi[:, None]*p/phi[None]
        close(p@p, p)
        assert op((weighted+weighted.T)/2-p) <= .01
        d = np.diff(np.eye(h), axis=0)
        lap = d.T@d
        assert np.linalg.eigvalsh(h*h*lap+p).min() > .1
        assert abs(np.linalg.eigvalsh(p)[-1]-1.) < 1.e-12
    # Inverse-mass and seam terms after division by N. All powers are
    # compared exactly at beta = t^2, h <= t including the endpoint.
    count = 0
    for t in [3, 4, 7, 16, 31, 33, 50, 117, 250]:
        b = F(t**2)
        for h in map(F, range(1, t+1)):
            m = 1/h
            cap = m**4+m*m/t
            terms = (b**-2, b**-3*h**3, b**-2*h, m*m/b, F(1, t**3),
                     b*m*m*b**-3*h**2, m**4*b*(1/b+h*h/t**3))
            assert all(cost <= cap for cost in terms)
            assert h*cap == h**-3+1/(t*h)
            if h == t:
                assert h*cap <= 2/b
            count += 1
    print("FD16–18   ", count, "rational budgets and 4 smooth block projections OK")


def rowlaw(m, n):
    a = RNG.uniform(.01, 1., (m, n))
    return a/a.sum(axis=1, keepdims=True)


def productlaw(j):
    return np.outer(j.sum(axis=1), j.sum(axis=0))


def cap(j, r, k):
    return np.minimum(np.sqrt(j*r), k*j).sum()


def excess(j, x, k):
    return np.maximum(np.sqrt(x*j*productlaw(j))-k*j, 0).sum()


def xor(n, m):
    assert m in (1, 2, 4, 8) and n % m == 0
    ids = np.arange(n)
    return [ids ^ a for a in range(m)]


def test_excess():
    cases = 0
    for n, m in product(range(2, 8), (1, 2, 4, 8)):
        # True orbit weights and conditional reports, shuffled together.
        ids = xor(n*m, m)
        p = RNG.uniform(.65, 1.35, n)
        p = np.repeat(p/p.sum()/m, m)
        x = len(p)*1.03
        h = np.eye(n*m)
        left = .97*h+.03*rowlaw(n*m, n*m)
        right = .98*h+.02*rowlaw(n*m, n*m)
        left = sum(left[a][:, a] for a in ids)/m
        right = sum(right[a][:, a] for a in ids)/m
        q = left.T@(p[:, None]*right)
        pi = productlaw(q)
        j = .99*q+.01*pi
        delta = abs(j-q).sum()
        close(pi, productlaw(j))
        k = 2.
        lower = np.dot(p, np.sqrt(x*p))
        assert k >= np.sqrt(x*p).max() and lower >= math.sqrt(x/len(p))-1.e-12
        assert cap(j, x*pi, k)+k*delta >= cap(q, x*pi, k)-1.e-12
        assert cap(q, x*pi, k) >= lower-1.e-12
        close(excess(j, x, k)+cap(j, x*pi, k), np.sqrt(x*j*pi).sum())
        avg = sum(j[:, a] for a in ids)/m
        double = sum(j[a][:, b] for a, b in product(ids, repeat=2))/m**2
        close(avg, double)
        j0 = j.reshape(n, m, n, m).sum(axis=(1, 3))
        close(excess(avg, x, k*math.sqrt(m)), excess(j0, x, k*math.sqrt(m)))
        assert excess(avg, x, k*math.sqrt(m)) <= math.sqrt(m)*excess(j, x, k)+1.e-12
        # Modify both marginals, so the square-root perturbation must
        # include the difference between the two product laws.
        shifted = .99*j+.01*rowlaw(1, len(p)**2).reshape(j.shape)
        delta = abs(shifted-j).sum()
        assert abs(excess(j, x, k)-excess(shifted, x, k)) <= (
            (1+math.sqrt(2))*math.sqrt(x*delta)+k*delta)
        cases += 1
    print("FD58–62   ", cases, "latent mixtures, capped affinity and relative-center quotients OK")


def test_ratios():
    cases = 0
    for n, noise in product(range(2, 11), (.1, .003, 1.e-6)):
        j = (1-noise)*np.eye(n)/n+noise*rowlaw(n, n)/n
        pi = productlaw(j)
        row = j.sum(axis=1)
        a = j/pi
        mass = j[:, :, None, None]*j[None, None]
        crossed = a[:, None, None, :]*a.T[None, :, :, None]
        d = (a[:, :, None, None]*a[None, None])/crossed
        d1 = a[:, :, None]/a.T[None]
        mass1 = j[:, :, None]*row[None, None, :]
        close((j[None, None]/d).sum(axis=(2, 3)), 1/a)
        close(np.sum(mass/d), 1)
        close(np.sum(mass1/d1), 1)
        ent = np.sum((j-pi)*np.log(a))
        close(np.sum(mass*np.log(d)), 2*ent)
        close(np.sum(mass1*np.log(d1)), ent)
        for x, k in [(n, 2.), (1.e4, 6.), (1.e6, 6.)]:
            q = excess(j, x, k)+1.e-12
            close(q, np.sum(j*np.maximum(np.sqrt(x/a)-k, 0)))
            for z in [.003, .02, .08, .31, .99]:
                u = x/(k+q/z)**2
                v = 4*q*q/(x*z*z)
                assert j[a < u].sum() <= z+1.e-12
                assert pi[a > v].sum() <= z+4*k*k/x
                assert mass[d < (u/v)**2].sum() <= 4*z+8*k*k/x
                assert mass1[d1 < u/v].sum() <= 2*z+4*k*k/x
                for t in (1., 5., x*x):
                    assert np.sum(mass*np.minimum(1., t/d)) <= 4*z+8*k*k/x+t*(v/u)**2
                cases += 1
        # Arbitrary, strictly positive, stochastic local processing.
        l, r = rowlaw(n, 2), rowlaw(n, 3)
        observed = l.T@j@r
        for i, b, c, f in product(range(2), range(3), range(2), range(3)):
            u = j*l[:, i, None]*r[None, :, b]/observed[i, b]
            v = j*l[:, c, None]*r[None, :, f]/observed[c, f]
            val = np.sum(u[:, :, None, None]*v[None, None]/d)
            close(val, observed[i, f]*observed[c, b]/(observed[i, b]*observed[c, f]))
    print("FD56,63–69", cases, "thresholds, inverse conditional laws and local processing OK")


def sqrt_bounds(r, bits=128):
    if r < 0:
        raise ValueError("Negative square-root input")
    d = 1 << bits
    n = math.isqrt(r.numerator*d*d//r.denominator)
    lo = F(n, d)
    hi = lo if lo*lo == r else F(n+1, d)
    return lo, hi


def rational_report(obj):
    """Exact finite neutral law, with rational q and Theta enclosures."""
    a = [[F(v) for v in row] for row in obj["table"]]
    x, k = F(obj["X"]), F(obj.get("k", 1))
    z, Qfloor = F(obj.get("z", "1/40")), F(obj.get("Qfloor", "1/1000000000000"))
    if (not a or not a[0] or any(len(row) != len(a[0]) for row in a)
            or min(map(min, a)) <= 0 or x <= 0 or k <= 0 or not 0 < z <= 1 or Qfloor <= 0):
        raise ValueError("Expected a strictly positive rectangular table, X,k,Qfloor>0, 0<z<=1")
    total = sum(map(sum, a))
    row = [sum(v)/total for v in a]
    col = [sum(v)/total for v in zip(*a)]
    # The admissible cap is 6 >= 2*sqrt(8). No asymptotic input needed.
    low = high = affinity_high = F(0)
    for i, vals in enumerate(a):
        for j, val in enumerate(vals):
            p = val/total
            l, h = sqrt_bounds(x*p*row[i]*col[j])
            affinity_high += h
            low += max(0, l-6*p)
            high += max(0, h-6*p)
    q = max(Qfloor, high)
    b = x*x*z*z/(4*q*q*(6+q/z)**2)
    exception = min(F(1), 4*z+288/x)
    lower = max(F(0), (1-exception)*(1-k/b**2))
    out = {"q6_lower": low, "q6_upper": high, "Q": q, "z": z, "D_threshold": b*b,
           "prob_D_below_at_most": exception, "Theta_lower": lower}
    if "M_upper" in obj or "tv" in obj:
        if "M_upper" not in obj or "tv" not in obj:
            raise ValueError("FD68a needs both M_upper and tv")
        M, tv = F(obj["M_upper"]), F(obj["tv"])
        if M < 1 or x/M > 16 or not 0 <= tv <= 1:
            raise ValueError("Expected M_upper>=1, X/M_upper<=16, 0<=tv<=1")
        bound = affinity_high-sqrt_bounds(x/M)[0]+12*tv
        if bound < 0:
            raise ValueError("Negative FD68a upper bound, inconsistent inputs")
        out["unbinned_q6_upper"] = bound
    return out


def test_rational():
    for n in range(2, 16):
        x = F(n)
        j = [[10**6 if i == k else i+k+1 for k in range(n)] for i in range(n)]
        a = np.asarray(j, float)
        a /= a.sum()
        cert = rational_report({"table": j, "X": x, "M_upper": n, "tv": 0})
        close(float(cert["q6_lower"]), excess(a, n, 6.))
        assert cert["q6_lower"] <= cert["unbinned_q6_upper"]
        assert cert["q6_upper"]-cert["q6_lower"] <= F(n*n, 2**128)
        for i in range(1, n+1):
            l, h = sqrt_bounds(i/x)
            assert l*l <= i/x <= h*h and h-l <= F(1, 2**128)
    for m in range(1, 8):
        cert = rational_report({"table": [[1]], "X": 8*m, "M_upper": m, "tv": 0})
        assert cert["unbinned_q6_upper"] >= 0
    print("FD63–68a   14 rational certificates, 7 coarse bounds and dyadic root enclosures OK")



def positive_root(a):
    e, v = np.linalg.eigh(a)
    tol = 1.e-11*op(a)
    if min(e) < -tol:
        raise ValueError("The pointwise square root is not positive semidefinite")
    b = (v*np.sqrt(np.maximum(e, 0))) @ v.T
    if np.min(b) <= 1.e-13*op(b):
        raise ValueError("A quarter step is nonpositive or unresolved at this precision")
    return b


def antipodal(obj, reference=None):
    """Full finite joint weights on the antipodal slices. Equal base atoms."""
    m = obj.get("order", 1)
    p = np.array(obj["table"], dtype=float)
    n = len(p)
    if (p.ndim != 2 or p.shape != (n, n) or n == 0 or not np.isfinite(p).all()
            or np.min(p) <= 0 or not np.isfinite(p.sum())
            or type(m) is not int or m not in (1, 2, 4, 8) or n % m):
        raise ValueError("Expected a strictly positive finite square table in complete XOR orbits")
    p /= p.sum()
    g = xor(n, m)
    if not np.allclose(p, p.T, rtol=1.e-11, atol=0.):
        raise ValueError("Asymmetric antipodal law")
    if any(not np.allclose(p, p[a][:, a], rtol=1.e-11, atol=0.) for a in g):
        raise ValueError("Joint law is not invariant under simultaneous translations")
    U = np.sqrt(p)
    V = positive_root(U)
    close(V@V, U)
    close(np.trace(U@U), 1.)
    if reference is not None:
        close(V, reference)
    H = np.diag(V)
    W3 = V@U
    ja = V*W3
    marg = ja.sum(axis=1)
    close(marg, p.sum(axis=1))
    R = V/np.sqrt(np.outer(H, H))
    assert R.max() <= 1.+1.e-9 and R.min() > 0.
    cost = -np.log(R)
    A = np.sum(ja*cost)
    B = marg@cost@marg
    rho = np.linalg.eigvalsh(V).max()
    assert A <= math.log(rho**3*np.trace(V))+1.e-8
    b = np.sqrt(np.outer(H, H))/W3
    assert b.min() >= 1/rho**2-1.e-8
    xi0 = xi1 = raw0 = raw1 = kl = rev = minimum = prob = 0.
    block = np.zeros_like(V)
    for i, j in product(range(n), repeat=2):
        # Indices i,j are fixed. The two live indices k,l are the other
        # slab. This avoids materializing any array of shape n^4.
        p0 = ja[i, j]*ja
        p1 = V[i, j]*V[j, :, None]*V*V[None, :, i]
        terms = [np.outer(R[j, a], R[a, i]) for a in g]
        CB = sum(terms)/m
        xi = -np.log(CB)
        ratio = b[i, j]*b*CB
        neutral = sum(p1[a][:, a] for a in g)/m
        close(neutral, ratio*p0)
        close(p1.sum(), ja[i, j])
        block += p1
        close((ja*b*CB).sum()*b[i, j], 1.)
        xi0 += np.sum(p0*xi)
        xi1 += np.sum(p1*xi)
        raw0 -= np.sum(p0*np.log(terms[0]))
        raw1 -= np.sum(p1*np.log(terms[0]))
        kl += np.sum(neutral*np.log(ratio))
        rev -= np.sum(p0*np.log(ratio))
        minimum -= np.sum(p0*np.log(np.maximum.reduce(terms)))
        prob += p1.sum()
    close(block, ja)
    close(prob, 1.)
    close((raw0, raw1), (2*B, 2*A))
    close(xi0-xi1, kl+rev)
    assert -1.e-8 <= xi1 <= math.log(m)+2*A+1.e-8
    assert -1.e-8 <= min(kl, rev) and kl+rev <= 2*(B-A)+1.e-8
    assert abs(2*(kl+rev-minimum)) <= 2*math.log(m)+4*A+1.e-8
    return {key: float(v) for key, v in {
        "A_quarter": A, "B_quarter": B, "Xi_independent": xi0, "Xi_circle": xi1,
        "I_B": kl, "R_B": rev, "mean_log_D_B": 2*(kl+rev),
        "upper_mean_log_plus_D": 2*(kl+rev)+1/math.e,
        "full_upper_mean_log_plus_D": 4*(B-A)+1/math.e,
        "best_common_center_cost": minimum}.items()}


def normalized_quarter(v):
    w = v@v
    tr = np.sum(w*w)
    return w*w/tr, v/tr**.25


def test_quarter():
    cases = 0
    for m, n_orbits in product((1, 2, 4, 8), (2, 3)):
        n = m*n_orbits
        g = xor(n, m)
        v = RNG.uniform(.1, 1., (n, n))
        v = sum(v[a][:, a] for a in g)/m
        v = v@v.T/n+np.eye(n)*.8
        p, V = normalized_quarter(v)
        u = antipodal({"table": p, "order": m}, V)
        if m == 1:
            close(u["full_upper_mean_log_plus_D"], u["upper_mean_log_plus_D"])
        by_rel = np.stack([p[::m, a::m]*m for a in range(m)], -1)
        close(by_rel.sum(axis=2), p.reshape(n_orbits, m, n_orbits, m).sum(axis=(1, 3)))
        for a, b in product(range(m), repeat=2):
            close(p[a::m, b::m], by_rel[:, :, a ^ b]/m)
        cases += 1
    for p, m in [([[1., 3.], [3., 1.]], 1), ([[2., 1.], [1., 3.]], 2),
                 ([[2., 1.], [1.5, 2.]], 1), ([[2., 0.], [0., 3.]], 1)]:
        try:
            antipodal({"table": p, "order": m})
        except ValueError:
            continue
        raise AssertionError("invalid table accepted")
    print("FD70–77   ", cases, "antipodal reconstructions with shared signs, 4 invalid tables rejected")


def two_by_two_offdiag(d, x):
    # (sqrt(E))12*(E^(3/2))12 = (d^2+x^2-d*sqrt(d^2-x^2))/2.
    l, u = sqrt_bounds(d*d-x*x)
    return (d*d+x*x-d*u)/2, (d*d+x*x-d*l)/2


def test_obstructions():
    samples = []
    for a, b, low in [(F(2), F(0), 7313), (F(80, 41), F(18, 41), 7302)]:
        assert a*a+b*b == 4 and a/4 > b >= 0 and 16-a*a > 1-b*b > 0
        E = np.array([[4, a], [a, 4]], float)
        O = np.array([[1, b], [b, 1]], float)
        K = (np.kron(E, np.ones((2, 2)))+np.kron(O, [[1., -1.], [-1., 1.]]))/2
        e, u = np.linalg.eigh(K)
        generator = (u*np.log(e))@u.T
        assert np.min(generator[~np.eye(4, dtype=bool)]) > 0.
        V = positive_root(K)
        p, W = normalized_quarter(V)
        ja = W*(W@W@W)
        marginal = p.reshape(2, 2, 2, 2).sum(axis=(1, 3))
        close(marginal, np.array([[17, 4], [4, 17]])/42)
        short_off = ja.reshape(2, 2, 2, 2).sum(axis=(1, 3))[0, 1]
        intervals = [two_by_two_offdiag(F(4), a), two_by_two_offdiag(F(1), b)]
        lo, hi = [sum(x)/42 for x in zip(*intervals)]
        assert F(low, 100000) < lo <= hi < F(low+2, 100000)
        close(short_off, float(lo))
        samples.append((short_off, antipodal({"table": p, "order": 2})["Xi_independent"]))
    assert samples[0][1] != samples[1][1]
    count = 0
    for n in [4, 8, 16, 32, 64, 128]:
        for d in [.7, 1./n]:
            trace = lambda t: 1.+(n-1)*math.exp(-d*t)
            H1, H2, H3 = map(trace, [1., 2., 3.])
            x, c = H1**2/H2, math.log(H1/H2)
            assert 0 <= n-x <= 4 and 0 <= x*(H1*H3/H2**2-1) <= 4. and c <= d
            eig = None
            samples_q = []
            samples_log = []
            for radius in (0., 2., 5., 12.):
                v = np.full(n, math.exp(-radius)/math.sqrt(n))
                v[0] = math.sqrt(1.-np.sum(v[1:]**2))
                def T(t):
                    return math.exp(-d*t)*np.eye(n)-math.expm1(-d*t)*np.outer(v, v)
                K = T(.5)
                close(K@K, T(1.))
                if eig is None:
                    eig = np.linalg.eigvalsh(K)
                else:
                    close(np.linalg.eigvalsh(K), eig)
                J = K*K/H1
                close(J.sum(), 1.)
                p = np.diag(J)
                assert p.sum()**2-p@p >= 1.-8./n
                D = J[1, 1]*J[2, 2]/(J[1, 2]*J[2, 1])
                exact = (1.+1./(math.expm1(d/2)*v[1]**2))**4
                close(D, exact)
                samples_q.append(excess(J, x, 6.))
                samples_log.append(math.log(D))
                if radius == 0 and d == 1./n:
                    assert 8 <= D/n**8 <= 30
                count += 1
            assert samples_log[-1] >= samples_log[0]+90
            assert samples_q[-1] < samples_q[0]*1.e-4
            assert samples_q[-1] <= 4*(math.exp(-24)+math.exp(-12)/math.sqrt(n))
    print("FD78–80    2 distinct neutral quarter laws, exact intervals,", count, "same-spectrum tests OK")



def round_up(r, bits=88):
    return F(-((-r.numerator << bits)//r.denominator), 1 << bits)


def round_down(r, bits=88):
    return -round_up(-r, bits)


def log_series(r):
    # log((1+u)/(1-u)), with 0 <= u <= 1/3. Every recurrence rounds
    # outwards to a fixed dyadic denominator. The tail is at most 3u^(2N+1).
    if not 1 <= r <= 2:
        raise ValueError("log_series argument out of range")
    u = (r-1)/(r+1)
    if not u:
        return F(0), F(0)
    bits = 104
    scale = 1 << bits
    def ceil(n, d):
        return (n+d-1)//d
    l = (u.numerator << bits)//u.denominator
    h = ceil(u.numerator << bits, u.denominator)
    lo = hi = 0
    v = u*u
    for i in range(1, 65, 2):
        lo += (2*l)//i
        hi += ceil(2*h, i)
        l = l*v.numerator//v.denominator
        h = ceil(h*v.numerator, v.denominator)
    return F(lo, scale), F(hi+3*h, scale)


LOG2_INTERVAL = log_series(F(2))


def log_bounds(r):
    if r <= 0:
        raise ValueError("Expected a strictly positive logarithm argument")
    s = r.numerator.bit_length()-r.denominator.bit_length()
    if r < F(2)**s:
        s -= 1
    lo, hi = log_series(r/(F(2)**s))
    anchor = [s*q for q in LOG2_INTERVAL]
    return lo+min(anchor), hi+max(anchor)


def rational_swaps(table, k, relative=F(0), normalized=True):
    """Enclose the true two-root statistics, including the positive part."""
    if k <= 0 or not 0 <= relative < 1:
        raise ValueError("Need k>0, 0<=relative<1")
    # table is possibly unnormalized. True entries differ by factors
    # between (1-relative)^4 and (1+relative)^4.
    lower = (1-relative)**8
    upper = (1+relative)**8
    windows = [k*lower/upper, k*upper/lower]
    theta = [F(0), F(0)]
    loglo = loghi = F(0)
    logs = [[log_bounds(r) for r in row] for row in table]
    for i, j in product(range(len(table)), repeat=2):
        if i == j and all(w >= 1 for w in windows):
            continue
        a, b = table[i], table[j]
        ratio = [p/q for p, q in zip(a, b)]
        order = sorted(range(len(a)), key=ratio.__getitem__)
        bottom = [u[0]-v[1] for u, v in zip(logs[i], logs[j])]
        top = [u[1]-v[0] for u, v in zip(logs[i], logs[j])]
        # Negative rounding error at ties is harmless in this enclosure.
        total = prefix_lo = prefix_hi = F(0)
        for c in order:
            loglo += a[c]*(total*bottom[c]-prefix_hi)
            loghi += a[c]*(total*top[c]-prefix_lo)
            total += b[c]
            prefix_lo += b[c]*bottom[c]
            prefix_hi += b[c]*top[c]
        for t, w in enumerate(windows):
            idx = 0
            ac = bc = F(0)
            for c in order:
                while idx < len(order) and w*ratio[order[idx]] < ratio[c]:
                    ac += a[order[idx]]
                    bc += b[order[idx]]
                    idx += 1
                theta[t] += a[c]*bc-w*b[c]*ac
    mass = sum(map(sum, table))**2
    slack = log_bounds(upper/lower)[1]*mass
    out = {
        "mean_log_plus_D_lower": max(F(0), lower*(loglo-slack)),
        "mean_log_plus_D_upper": upper*(loghi+slack),
        "Theta_lower": lower*theta[1],
        "Theta_upper": min(F(1) if normalized else mass, upper*theta[0])}
    return {name: (round_up if name.endswith("upper") else round_down)(v)
            for name, v in out.items()}


def positive_pivots(v, eta):
    # Exact rational Schur complements of v - eta I.
    a = [[x-eta if i == j else x for j, x in enumerate(row)] for i, row in enumerate(v)]
    for i in range(len(a)):
        if a[i][i] <= 0:
            return False
        for j in range(i+1, len(a)):
            c = a[j][i]/a[i][i]
            for l in range(i+1, len(a)):
                a[j][l] -= c*a[i][l]
    return True


def quotient_quarter(v, m):
    n = len(v)
    ends = list(product(range(0, n, m), range(n)))
    # Sum the m^2 full endpoint combinations, using simultaneous symmetry.
    return [[m*sum(v[i][j]*v[j][l ^ g]*v[l ^ g][q ^ g]*v[q ^ g][i]
                   for g in range(m)) for l, q in ends] for i, j in ends]


def certified_antipodal(obj):
    """Certified finite antipodal calculation, for well-resolved inputs."""
    m = obj.get("order", 1)
    k = F(obj.get("k", 1))
    p = [[F(w) for w in row] for row in obj["table"]]
    n = len(p)
    if (not n or any(len(row) != n for row in p) or type(m) is not int
            or m not in (1, 2, 4, 8) or n % m or k <= 0 or min(map(min, p)) <= 0):
        raise ValueError("Expected exact positive square weights, complete orbits, k>0")
    Z = sum(map(sum, p))
    p = [[v/Z for v in row] for row in p]
    for i, j in product(range(n), repeat=2):
        if p[i][j] != p[j][i] or any(p[i][j] != p[i ^ g][j ^ g] for g in range(m)):
            raise ValueError("Exact symmetry and simultaneous center invariance are required")
    # Floating point only proposes a matrix and a spectral lower bound.
    candidate = positive_root(np.sqrt(np.asarray(p, float)))
    eta = F(float(np.linalg.eigvalsh(candidate).min())/2)
    v = [[sum(F(float(candidate[i ^ g, j ^ g]))+F(float(candidate[j ^ g, i ^ g]))
              for g in range(m))/(2*m) for j in range(n)] for i in range(n)]
    if eta <= 0 or not positive_pivots(v, eta):
        raise ValueError("No positive rational lower pivot certificate")
    error = F(0)
    for i, j in product(range(n), repeat=2):
        r = sum(a*b for a, b in zip(v[i], v[j]))
        l, h = sqrt_bounds(p[i][j], 160)
        error += max(abs(l-r), abs(h-r))**2
    residual = sqrt_bounds(error, 160)[1]
    if residual >= eta**2:
        raise ValueError("Positivity of the operator was not resolved")
    rel = round_up(residual/(eta*min(map(min, v))), 120)
    if rel >= 1:
        raise ValueError("Strict positivity of the quarter law was not resolved")
    table = quotient_quarter(v, m)
    mass = sum(map(sum, table))
    if not (1-rel)**4*mass <= 1 <= (1+rel)**4*mass:
        raise ArithmeticError("Quarter-circle total mass failed")
    out = rational_swaps(table, k, rel)
    return {"quarter_relative_error_upper": rel, "k": k,
            **{key.replace("D_", "D_B_").replace("Theta_", "Theta_B_"): val
               for key, val in out.items()}}


def test_certificates():
    for x in [F(1), F(3, 2), F(1, 7), F(7, 11), F(10**35+1), F(9, 10**34)]:
        l, h = log_bounds(x)
        assert l <= h and h-l < F(1, 2**80)
        close(float(l), math.log(float(x)))
    for n, m in [(2, 1), (3, 1), (4, 2), (8, 8)]:
        # A rational quarter matrix. No numerical data enter the reference law.
        v = [[F(8 if i == j else 1+int(i//m == j//m))
              for j in range(n)] for i in range(n)]
        u = [[sum(a*b for a, b in zip(row, col)) for col in v] for row in v]
        p = [[r*r for r in row] for row in u]
        total = sum(map(sum, p))
        ends = list(product(range(0, n, m), range(n)))
        j = [[sum(v[i][k]*v[k][s ^ g]*v[s ^ g][t ^ g]*v[t ^ g][i]*m
                  for g in range(m))/total for s, t in ends] for i, k in ends]
        assert sum(map(sum, j)) == 1
        for w in [F(1), F(17, 8)]:
            cert = certified_antipodal({"table": p, "order": m, "k": w})
            exact = rational_swaps(j, w)
            for prefix, bprefix in [("mean_log_plus_D", "mean_log_plus_D_B"), ("Theta", "Theta_B")]:
                l, h = cert[bprefix+"_lower"], cert[bprefix+"_upper"]
                assert l <= exact[prefix+"_upper"] and exact[prefix+"_lower"] <= h
                assert h-l < F(1, 10**8)
            # Expand every pair for a second, independent check of the sorted sums.
            theta = F(0)
            logplus = 0.
            for a, b, c, d in product(range(len(j)), repeat=4):
                den = j[a][d]*j[b][c]
                num = j[a][c]*j[b][d]
                theta += max(F(0), num-w*den)
                logplus += float(num)*max(0., math.log(float(num/den)))
            assert cert["Theta_B_lower"] <= theta <= cert["Theta_B_upper"]
            close(float(cert["mean_log_plus_D_B_lower"]), logplus)
    print("FD73,76    8 rational quarter-step and sorted swap enclosures OK")



def enclosed_boxes(obj):
    """Bounds for the actual law from equal-Haar boxes and supplied analytic bounds."""
    m = obj.get("order", 1)
    k = F(obj.get("k", 1))
    C = F(obj["kernel_max"])
    c = F(obj["kernel_min"])
    A = F(obj["kernel_ratio"])
    lo = [[F(w) for w in row] for row in obj["lower"]]
    hi = [[F(w) for w in row] for row in obj["upper"]]
    n = len(lo)
    bits = obj.get("bits", 160)
    if (not n or len(hi) != n or any(len(row) != n for row in lo+hi)
            or not 0 < c <= 1 <= C or A < 1 or type(bits) is not int or bits <= 0
            or type(m) is not int or m not in (1, 2, 4, 8) or n % m or k <= 0
            or sum(map(sum, lo)) > 1 or sum(map(sum, hi)) < 1):
        raise ValueError("Inconsistent bounds, dimensions or orbit order")
    # Intersect intervals under transposition and the simultaneous action.
    for i, j in product(range(n), repeat=2):
        lower = max(max(lo[i ^ g][j ^ g], lo[j ^ g][i ^ g]) for g in range(m))
        upper = min(min(hi[i ^ g][j ^ g], hi[j ^ g][i ^ g]) for g in range(m))
        if not 0 <= lower <= upper <= 1:
            raise ValueError("Inconsistent box weights")
        lo[i][j], hi[i][j] = lower, upper
    lower = [[sqrt_bounds(p, bits)[0]/A**2 for p in row] for row in lo]
    upper = [[sqrt_bounds(p, bits)[1]*A**2 for p in row] for row in hi]
    tau = sum(upper[i][i] for i in range(n))
    if "gram" in obj:
        R = [[F(z) for z in row] for row in obj["gram"]]
        if len(R) != n or any(len(row) != len(R[0]) for row in R):
            raise ValueError("Expected n equally long Gram rows")
    else:
        mid = [[(a+b)/2 for a, b in zip(lrow, hrow)] for lrow, hrow in zip(lower, upper)]
        uncertainty_sq = sum(((b-a)/2)**2 for lrow, hrow in zip(lower, upper)
                             for a, b in zip(lrow, hrow))
        e, u = np.linalg.eigh(np.asarray(mid, float))
        threshold = 4*float(sqrt_bounds(uncertainty_sq, bits)[1])
        eig = np.where(e > threshold, np.maximum(e, 0.)**.25, 0.)
        R = [[F(float(y)) for y in row] for row in (u*eig)]
    D = [[sum((a*b for a, b in zip(row, col)), F(0)) for col in R] for row in R]
    trace = sum(D[i][i] for i in range(n))
    hs2 = sum(x*x for row in D for x in row)
    error_sq = F(0)
    for i, j in product(range(n), repeat=2):
        u = sum(a*b for a, b in zip(D[i], D[j]))
        error_sq += max(abs(u-lower[i][j]), abs(u-upper[i][j]))**2
    r = sqrt_bounds(error_sq, bits)[1]
    gap = sqrt_bounds(r, bits)[1]
    sq_bound = min(tau-hs2+2*gap*trace, (A-1)**2*tau+sqrt_bounds(F(n), bits)[1]*r)
    hs_error = sqrt_bounds(sq_bound, bits)[1]
    # Clip the kernel, then restore exact center symmetry. Since D is in
    # the normalized indicator basis, the cell density on (i,j) is n D_ij.
    v = [[sum(max(c, min(C, n*D[i ^ g][j ^ g])) for g in range(m))/(m*n)
          for j in range(n)] for i in range(n)]
    j = quotient_quarter(v, m)
    finite = rational_swaps(j, k, normalized=False)
    delta = 8*C**7*hs_error
    width = 8*log_bounds(C/c)[1]
    loss = delta*(1+width+(C/c)**8)
    out = {
        "hs_error_upper": hs_error,
        "mean_log_plus_D_B_lower": max(F(0), finite["mean_log_plus_D_lower"]-loss),
        "mean_log_plus_D_B_upper": min(width, finite["mean_log_plus_D_upper"]+loss),
        "Theta_B_lower": max(F(0), finite["Theta_lower"]-(1+k)*delta),
        "Theta_B_upper": min(F(1), finite["Theta_upper"]+(1+k)*delta)}
    for name in ("Theta_B", "mean_log_plus_D_B"):
        if out[name+"_lower"] > out[name+"_upper"]:
            raise ValueError("The supplied bounds are inconsistent")
    return {name: (round_up if name.endswith("upper") else round_down)(val)
            for name, val in out.items()}


def test_boxes():
    # A two-state quarter kernel with exact rational entries up to its
    # scalar normalization. Constant kernel on each pair of coarse cells.
    for m in [1, 2]:
        p = [[625, 576], [576, 625]]
        exact = certified_antipodal({"table": p, "order": m})
        p = [[F(x, 2402) for x in row] for row in p]
        for eps in [F(0), F(1, 10**18)]:
            obj = {"lower": [[v-eps for v in row] for row in p],
                   "upper": [[v+eps for v in row] for row in p],
                   "order": m, "kernel_ratio": 1+eps, "kernel_min": F(3, 4),
                   "kernel_max": F(3, 2)}
            audit = enclosed_boxes(obj)
            for key in ["Theta_B_", "mean_log_plus_D_B_"]:
                assert audit[key+"lower"] <= exact[key+"upper"]
                assert audit[key+"upper"] >= exact[key+"lower"]
                assert audit[key+"upper"]-audit[key+"lower"] < F(1, 10)
    # Rank deficient input after a redundant split. Use a supplied Gram
    # candidate so the proof never depends on the tiny computed eigenvalues.
    for m in [1, 2, 4]:
        p = [[F(1, 16)]*4 for _ in range(4)]
        obj = {"lower": p, "upper": p, "kernel_ratio": 1, "kernel_min": 1,
               "kernel_max": 1, "order": m, "gram": [[F(1, 2)]]*4}
        out = enclosed_boxes(obj)
        assert all(v == 0 for v in out.values())
    print("FD76       7 box enclosures, including singular projected operators OK")



def test_cycles():
    cases = 0
    for n in [2, 3, 4, 5]:
        for s in ([n] if n % 2 else [n, 2]):
            target = (np.arange(n)//s)*s+(np.arange(n)+1) % s
            for delta in (.015, .25, .48):
                m = 3 if n < 5 else 2
                p = RNG.uniform(.8, 1.2, m)
                p /= p.sum()
                j = (1-delta)*np.diag(p)+delta*rowlaw(m, m)/m
                pi = productlaw(j)
                a = j/pi
                h = np.sqrt(a)
                alpha = op(np.sqrt(j))
                words = np.array(list(product(range(m*m), repeat=n)))
                u, v = words//m, words % m
                pa = np.prod(j[u, v], axis=1)
                d = np.prod(a[u, v]/a[u, v[:, target]], axis=1)
                close(pa.sum(), 1.)
                close(np.sum(pa/d), 1.)
                for cut in [.1, .3, 1., 2., 4.]:
                    c = np.where(a <= cut, h, 0.)
                    keep = np.all(a[u, v[:, target]] <= cut, axis=1)
                    value = np.sum(pa[keep]*d[keep]**(-1/(2*n)))
                    assert value <= alpha*np.sum(c*pi)+1.e-12
                    x = 4*cut*6**2
                    assert np.sum(c*pi) <= 2*excess(j, x, 6.)/math.sqrt(x)+1.e-12
                    cases += 1
    print("FD65a     ", cases, "truncated cycle inequalities through 5 copies OK")


def test_matchings():
    # Explicitly remove many disjoint perfect matchings while the minimum
    # degree on both sides remains above half the number of observations.
    count = 0
    for n in [2, 6, 9, 16, 20, 33, 64, 127]:
        allow = ~np.eye(n, dtype=bool)
        for _ in range(math.ceil(n/8)-1 if n >= 16 else 0):
            allow[np.arange(n), RNG.permutation(n)] = False
        costs = RNG.random((n, n))
        original = np.sum(costs[allow])
        taken = n-1 if n < 16 else n//4
        values = []
        for _ in range(taken):
            hit = [-1]*n
            def fill(x, used):
                for y in np.flatnonzero(allow[x]):
                    if y in used:
                        continue
                    used.add(y)
                    if hit[y] < 0 or fill(hit[y], used):
                        hit[y] = x
                        return True
                return False
            for i in range(n):
                assert fill(i, set())
            assert sorted(hit) == list(range(n))
            assert all(i != t for i, t in enumerate(hit))
            values.append(np.sum(costs[hit, range(n)]))
            allow[hit, range(n)] = False
            count += 1
        assert min(values)/n <= 6*original/(n*(n-1))
    print("FD65b     ", count, "edge-disjoint derangements through 127 samples OK")


def test_seams():
    # A positive commuting transfer matrix with a genuine endpoint
    # involution. Reweight the visible seam transition and put it back.
    count = 0
    for n in [2, 4, 6, 8]:
        J = np.arange(n) ^ 1
        u = RNG.uniform(.03, .2, (n, n))
        v = np.eye(n)+u@u.T
        v = (v+v[J][:, J])/2
        p0, V = normalized_quarter(v)
        Z = np.trace(np.linalg.matrix_power(V, 4)[:, J])
        i, j, k, l = np.indices((n, n, n, n))
        sewn = V[i, j]*V[j, k]*V[k, l]*V[l, J[i]]/Z
        close(sewn.sum(), 1.)
        ww = V[l, i]/V[l, J[i]]
        close(np.sum(sewn*ww), 1/Z)
        p = (sewn*ww).sum(axis=(1, 3))*Z
        close(p, p0)
        assert not np.allclose(p0, sewn.sum(axis=(1, 3)))
        close(positive_root(np.sqrt(p)), V)
        ja = V*np.linalg.matrix_power(V, 3)[:, J]/Z
        close(ja, sewn.sum(axis=(0, 1)))
        close(ja, sewn.sum(axis=(2, 3)))
        actual = ja.sum(axis=1)
        close(actual, actual[J])
        R = V/np.sqrt(np.outer(np.diag(V), np.diag(V)))
        A = -np.sum(ja*np.log(R))
        B = -actual@np.log(R)@actual
        assert A <= math.log(op(V)**3*np.trace(V)/Z)+1.e-10
        pairs = ja[i, j]*ja[k, l]
        Xi = -np.log(R[j, k]*R[l, J[i]])
        close(np.sum(Xi*sewn), 2*A)
        close(np.sum(Xi*pairs), 2*B)
        close(np.sum((sewn-pairs)*np.log(sewn/pairs)), 2*(B-A))
        product4 = actual[i]*actual[j]*actual[k]*actual[l]
        I4 = np.sum(sewn*np.log(sewn/product4))
        I2 = np.sum(ja*np.log(ja/np.outer(actual, actual)))
        close(I4-2*I2, np.sum(sewn*np.log(sewn/pairs)))
        assert I4 <= 4*math.log(np.trace(V))-math.log(Z)+1.e-10
        bound = (op(V)+op(V)**3)/2
        assert I2 >= math.log(Z)-2*math.log(bound)-1.e-10
        assert I4-2*I2 <= 4*math.log(np.trace(V)*bound)-3*math.log(Z)+1.e-10
        count += 1
    # Check exactly where positive-edge labels of plaquettes change when
    # an oblique periodic generator is reglued by the translation L.
    for L in [8, 12, 16]:
        # Coordinates (u, (v-u)/2, y, z). t step adds (1,-1,0,0),
        # x step adds (1,0,0,0). The twist increments the second index by L/2.
        shifts = np.array([[1, -1, 0, 0], [1, 0, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]])
        pts = np.array(list(product(range(L), repeat=4)))
        tab = RNG.uniform(0, .1, (len(pts), 4, 3))
        links = sphere_exp(tab)
        def step(q, d, twist):
            p = q+shifts[d]
            p[:, 1] += twist*(L//2)*(p[:, 0] >= L)
            return p % L
        def idx(q):
            return np.ravel_multi_index(q.T, (L,)*4)
        altered = 0
        for i, j in combinations(range(4), 2):
            plaquettes = []
            for twist in [0, 1]:
                pi, pj = step(pts, i, twist), step(pts, j, twist)
                assert np.array_equal(step(pi, j, twist), step(pj, i, twist))
                a = mul(links[:, i], links[idx(pi), j])
                b = mul(links[:, j], links[idx(pj), i])
                plaquettes.append(np.sum(a*b, axis=1))
            diff = abs(plaquettes[0]-plaquettes[1]) > 1.e-14
            assert np.all(pts[diff, 0] == L-1)
            altered += diff.sum()
        assert 0 < altered <= 6*L**3
    print("FD76h–l   ", count, "twisted traces and entropy splits, 3 oblique seam indexings OK")



def test_all_orbit_laws():
    # FD78a. Orthogonal conjugacy commutes with arbitrary functions of
    # the orbit and with each simultaneous center translation.
    assert 3*15**7 > 17**7
    m = 8
    J = [[F(1, m) for _ in range(m)] for _ in range(m)]
    U = [[F(int(i == j)) if i < m and j < m else
          (2*J[i-m][j-m]-F(int(i == j)) if i >= m and j >= m else F(0))
          for j in range(2*m)] for i in range(2*m)]
    u = np.asarray(U, dtype=object)
    assert np.array_equal(u@u, np.eye(2*m, dtype=int))
    mats = []
    for sign, lo, th in [(1, 273130, 56334), (-1, 273107, 56316)]:
        b = F(sign, 16)
        K = [[(F(4) if i//m == j//m else F(2))+
              (m*int(i % m == j % m)-1)*(F(1) if i//m == j//m else b)
              for j in range(2*m)] for i in range(2*m)]
        p = [[x*x for x in row] for row in K]
        mats.append(np.asarray(K, dtype=object))
        out = certified_antipodal({"table": p, "order": m})
        for prefix, low in [("mean_log_plus_D_B", lo), ("Theta_B", th)]:
            assert F(low, 100000) < out[prefix+"_lower"]
            assert out[prefix+"_lower"] <= out[prefix+"_upper"] < F(low+1, 100000)
    assert np.array_equal(u@mats[0]@u, mats[1])
    for i in range(m):
        perm = np.arange(2*m) ^ i
        assert np.array_equal(u[perm][:, perm], u)
    assert not np.any(u[:m, m:]) and not np.any(u[m:, :m])
    print("FD78a–b    all one-slice orbit observations conjugate, two separated 32-state slab ratios OK")


def test_controls():
    for i in [1, 3]:
        v = [1./math.tanh(math.pi*j/32) for j in [1, 3]]
        assert 0 < (4*v[0]*v[1]/sum(v)**2)**i < 1
    assert F(2**6, 3**3) == F(64, 27)
    for x in [1., 3., 99.]:
        a = x/100000
        E = 2*math.asinh(math.sin(math.pi*a/x))/a
        close(x*E, 2*math.pi)
        assert 2*x*E < 32
        if x > 3:
            assert E < .1
    for i, j in product(range(1, 6), repeat=2):
        p, q, u, v = i, j, F(1), F(i+j, i+j+1)
        trace = lambda t: p*u**t+q*v**t
        assert trace(1)*trace(3)-trace(2)**2 == p*q*u*v*(u-v)**2 > 0
    assert 2-40*F(1, 20) == 0
    for i in range(4, 25):
        L = 2**i
        assert 4*math.sin(math.pi/L)**2*math.log(L) < 1
        assert 16/L <= 1
    close(8*math.sin(math.pi/4)**2, 4.)
    print("Controls   U(1), three Maxwell fields, two elongations, BZ/N=4, Ising and UV arithmetic OK")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    opt = parser.add_mutually_exclusive_group()
    opt.add_argument("--neutral", help="finite neutral table JSON, '-' for stdin")
    opt.add_argument("--antipodal", help="finite full antipodal table JSON, '-' for stdin")
    opt.add_argument("--boxes", help="equal-Haar box bounds JSON, '-' for stdin")
    parser.add_argument("--certify", action="store_true",
                        help="rational bounds for the exact finite joint table and k")
    parser.add_argument("--lean", action="store_true")
    args = parser.parse_args()
    if args.certify and not (args.neutral or args.antipodal or args.boxes):
        parser.error("--certify requires a table")
    if args.neutral or args.antipodal or args.boxes:
        source = args.neutral or args.antipodal or args.boxes
        body = sys.stdin.read() if source == "-" else Path(source).read_text()
        if args.neutral or args.certify or args.boxes:
            data = json.loads(body, parse_float=F)
            if args.neutral:
                values = rational_report(data)
                if args.certify:
                    j = [[F(v) for v in row] for row in data["table"]]
                    tot = sum(map(sum, j))
                    exact = rational_swaps([[v/tot for v in row] for row in j], F(data.get("k", 1)))
                    values["Theta_FD64_lower"] = values.pop("Theta_lower")
                    values.update(exact)
            elif args.boxes:
                values = enclosed_boxes(data)
            else:
                values = certified_antipodal(data)
            values = {k: str(v) for k, v in values.items()}
        else:
            values = antipodal(json.loads(body))
        print(json.dumps(values, indent=2, allow_nan=False))
    else:
        docs()
        test_covariant()
        test_reflection()
        test_blocks()
        test_jacobian()
        test_excess()
        test_ratios()
        test_cycles()
        test_matchings()
        test_rational()
        test_quarter()
        test_obstructions()
        test_certificates()
        test_boxes()
        test_seams()
        test_all_orbit_laws()
        test_controls()
    if args.lean:
        lean()


if __name__ == "__main__":
    main()
