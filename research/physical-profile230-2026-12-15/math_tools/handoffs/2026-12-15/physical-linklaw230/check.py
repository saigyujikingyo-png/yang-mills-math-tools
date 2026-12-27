"""DLG230 finite checks. Independent, deterministic, no production samples."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import math
import os
import re
import subprocess
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
SEED = 23020261227
RNG = np.random.default_rng(SEED)
COUNT = Counter()


def lean():
    release = "leanprover/lean4:v4.32.0"
    libs = [Path(p).resolve() for p in os.getenv("LEAN_PATH", "").split(os.pathsep) if p]
    roots = [Path(os.getenv("VERIFIED_CORE", ".")).resolve()]
    roots += [p / "VerifiedCore" for root in (HERE, Path.cwd()) for p in (root, *root.parents)]
    for root in roots:
        toolchain = root / "lean-toolchain"
        if toolchain.is_file() and toolchain.read_text().strip() == release:
            built = sorted((root / ".lake/packages").glob("*/.lake/build/lib/lean"))
            if any((p / "Mathlib").is_dir() for p in built):
                libs = built + libs
                break
    if not any((p / "Mathlib").is_dir() for p in libs):
        raise RuntimeError("Set VERIFIED_CORE or LEAN_PATH to compiled Lean 4.32.0 Mathlib.")
    source = (HERE / "Audit.lean").read_text()
    assert not re.search(r"\b(axiom|unsafe|admit|sorry|partial|native_decide|opaque)\b", source)
    names = re.findall(r"^theorem (\w+)", source, re.M)
    assert names and len(set(names)) == len(names)
    assert names == re.findall(r"^#print axioms LinkLaw230\.(\w+)", source, re.M)
    result = subprocess.run(["elan", "run", release, "lean", "-j2", "-DwarningAsError=true",
                             "Audit.lean"], cwd=HERE,
                            env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if result.returncode:
        print(result.stdout)
        result.check_returncode()
    reports = re.findall(r"'LinkLaw230\.(\w+)' depends on axioms: \[([^]]+)\]", result.stdout)
    reports.extend((x, "") for x in re.findall(
        r"'LinkLaw230\.(\w+)' does not depend on any axioms", result.stdout))
    assert sorted(x for x, _ in reports) == sorted(names), result.stdout
    assert all(not u or set(u.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, u in reports)
    print(release, "kernel checked", len(names), "theorems")


def close(a, b, tol=4.e-10):
    assert np.allclose(a, b, atol=tol, rtol=tol), np.max(np.abs(np.asarray(a)-b))


def normalize(x):
    return x/np.linalg.norm(x)


def mul(u, v):
    return np.r_[u[0]*v[0]-u[1:]@v[1:],
                 u[0]*v[1:]+v[0]*u[1:]+np.cross(u[1:], v[1:])]


def inv(q):
    return q*np.array([1., -1., -1., -1.])


def expq(v):
    s = np.linalg.norm(v)
    return np.r_[np.cos(s), np.sinc(s/math.pi)*v]


def chart(y, beta):
    t = y/(2*math.sqrt(beta))
    return np.r_[1-t@t, 2*t]/(1+t@t)


def jac(y, beta):
    t = y/(2*math.sqrt(beta))
    return (np.eye(4, 3, k=-1)-np.outer(np.r_[1., np.zeros(3)]+chart(y, beta), t)) / (
        (1+t@t)*math.sqrt(beta))


def chart_and_plaquettes():
    for _ in range(160):
        beta = 10**RNG.uniform(0., 3.)
        y = RNG.normal(size=3)*10**RNG.uniform(-3, 3)
        q = chart(y, beta)
        close(q@q, 1.)
        close(2*math.sqrt(beta)*q[1:]/(1+q[0]), y)
        D = jac(y, beta)
        close(D.T@D, np.eye(3)/(beta*(1+y@y/(4*beta))**2))
        b = normalize(RNG.normal(size=3))
        left = math.sqrt(beta)*mul(D@b, inv(q))
        assert np.linalg.norm(left-np.r_[0., b]) <= 3*np.linalg.norm(q-np.r_[1., np.zeros(3)])
        COUNT["立体投影与左导数"] += 1
        p = np.array([normalize(RNG.normal(size=4)) for _ in range(4)])
        z, a = normalize(RNG.normal(size=4)), normalize(RNG.normal(size=4))
        u, v = mul(mul(inv(z), q), a), mul(mul(inv(z), expq(b)), a)
        close(mul(mul(z, mul(u, inv(v))), inv(z)), mul(q, inv(expq(b))))
        # V²S for a single oriented face. The symmetric finite difference
        # is compared with the ordered product rule, including inverse edges.
        b4 = RNG.normal(size=(4, 3))/3

        def exact(roots):
            val, slope, second = np.r_[1., np.zeros(3)], np.zeros(4), np.zeros(4)
            for i, edge in enumerate(roots):
                db = mul(np.r_[0., b4[i]], edge)
                ddb = -(b4[i]@b4[i])*edge
                if i >= 2:
                    edge, db, ddb = inv(edge), inv(db), inv(ddb)
                second = mul(second, edge)+2*mul(slope, db)+mul(val, ddb)
                slope = mul(slope, edge)+mul(val, db)
                val = mul(val, edge)
            return -second[0]

        def action(t):
            w = [mul(expq(t*b), g) for b, g in zip(b4, p)]
            return 1-mul(mul(w[0], w[1]), mul(inv(w[2]), inv(w[3])))[0]

        h = .00025
        close(exact(p), (action(h)+action(-h)-2*action(0))/h**2, 3.e-7)
        curl = b4[0]+b4[1]-b4[2]-b4[3]
        close(exact(np.eye(4)[[0]*4]), curl@curl)
        COUNT["原面有向二次型"] += 1


def cell_graph(shape):
    points = list(product(*(range(n) for n in shape)))
    ids = {x: i for i, x in enumerate(points)}
    inc = [tuple(int(i == j) for i in range(len(shape))) for j in range(len(shape))]

    def step(x, a):
        return tuple(z+y for z, y in zip(x, inc[a]))

    edges = [(x, a) for x in points for a in range(len(shape)) if step(x, a) in ids]
    ei = {x: i for i, x in enumerate(edges)}
    grad = np.zeros((len(edges), len(ids)))
    for i, (x, a) in enumerate(edges):
        grad[i, ids[x]], grad[i, ids[step(x, a)]] = -1, 1
    faces, matrix = [], []
    for col, (x, a) in enumerate(edges):
        for b in range(a+1, len(shape)):
            if (x, b) in ei:
                row = np.zeros(len(edges))
                row[col], row[ei[step(x, a), b]] = 1, 1
                row[ei[step(x, b), a]], row[ei[x, b]] = -1, -1
                faces.append((x, a, b))
                matrix.append(row)
    curl = np.array(matrix)
    close(curl@grad, 0., 0.)
    return points, edges, faces, grad, curl


def modes(R):
    p, edges, faces, d0, d1 = cell_graph((R, R))
    T = np.eye(R)-np.eye(R, k=-1)
    ks = np.arange(R)*math.pi/R
    omegas = 4*np.sin(ks/2)**2
    for k, l in product(range(R), repeat=2):
        q = omegas[k]+omegas[l]
        if q == 0:
            continue
        phi = normalize(np.array([math.cos((a+.5)*ks[k])*math.cos((b+.5)*ks[l])
                                  for a, b in p]))
        eg = (d0@phi)/math.sqrt(q)
        basis = [(eg, True)]
        if k*l:
            psi = normalize(np.array([math.sin((a+1)*ks[k])*math.sin((b+1)*ks[l])
                                      for (a, b), _, _ in faces]))
            basis.append((d1.T@psi/math.sqrt(q), False))
        for jj in range(R):
            theta = (2*jj+1)*math.pi/(2*R+1)
            w = 4*math.sin(theta/2)**2
            u = normalize(np.sin(np.arange(1, R+1)*theta))
            s = q+w
            for e, is_grad in basis:
                y = np.outer(u, e)
                a = w if is_grad else s
                close(T.T@T@y + y@d1.T@d1, a*y)
                scalar = np.outer(u, phi)*math.sqrt(q)/s if is_grad else np.zeros((R, R*R))
                t0 = T@scalar
                y0 = scalar@d0.T
                close(np.sum((y-y0)**2)+np.sum(t0**2), a/s)
                close(np.sum((y-y0)*y0)-np.sum(t0**2), 0.)
                close(T@y0, t0@d0.T)
                close(y0@d1.T, 0.)
                COUNT["驻波方向"] += 1
                yield y, y0, t0, a, s, edges, T, d1


def area(y, edge, T, d1):
    normal = np.sum(np.diff(y, axis=0)**2)+np.sum(np.diff(edge, axis=0)**2)
    tangent = np.sum((y@d1.T)**2)
    return normal + tangent, T@y


def open_box():
    for R in range(2, 8):
        basis = []
        L = math.ceil(math.sqrt(R))
        x = np.arange(-L, L+1)
        h = np.maximum(1-np.abs(x)/L, 0)
        for j, (y, y0, t0, a, s, edges, T, d1) in enumerate(modes(R)):
            basis.append(y.ravel())
            rho = math.sqrt(s*(s+4))
            z = ((2+s-rho)/2)**np.abs(x)
            E = np.sum(np.diff(h*z)**2)+s*np.sum((h*z)**2)
            close(E, rho + np.sum(z[:-1]*z[1:]*np.diff(h)**2))
            COUNT["法向恒等式"] += 1
            if j % max(1, R-2):
                continue
            # Embed zero-extended tangential modes into the actual four
            # lattice directions, with one layer of untouched exterior.
            B = np.zeros((4, len(x), R+2, R+2, R+2))
            yt = h[:, None, None]*(z[:, None, None]*(y-y0)+y0)
            tt = (h*(1-z))[:, None, None]*t0
            for b, ((m, n), axis) in enumerate(edges):
                B[axis+2, :, 1:R+1, 1+m, 1+n] = yt[:, :, b]
            B[1, :, :R, 1:R+1, 1:R+1] = tt.reshape(len(x), R, R, R)
            close(B[1, L], 0.)
            # Forward differences, padded on every face. Only the
            # nonzero support and its one-step neighbours matter.
            E4 = 0.
            for i in range(4):
                for l in range(i+1, 4):
                    delta = np.roll(B[l], -1, axis=i)-B[l]-np.roll(B[i], -1, axis=l)+B[i]
                    E4 += np.sum(delta**2)
            _, _, _, d0, _ = cell_graph((R, R))
            direct, dy = area(yt, tt, T, d1)
            direct += np.sum((dy-tt@d0.T)**2)
            close(direct, E*a/s+np.sum(np.diff(h)**2)*(1-a/s))
            assert direct-1.e-9 <= E4 <= direct+300*L/R
            assert np.sum(B*B) <= 2*L
            COUNT["四维延拓含外沿"] += 1
        basis = np.array(basis)
        assert basis.shape == (2*R*R*(R-1),)*2
        close(basis@basis.T, np.eye(len(basis)))
        COUNT["整基正交"] += 1


def entropy_checks():
    for R in (2, 3, 5, 9, 17, 33, 64, 100):
        om = 4*np.sin(np.arange(R)*math.pi/(2*R))**2
        q = om[:, None]+om[None, :]
        q = np.r_[q.ravel()[1:], q[1:, 1:].ravel()]
        w = 4*np.sin((2*np.arange(R)+1)*math.pi/(4*R+2))**2
        s = w[:, None]+q[None, :]
        a = s.copy()
        a[:, :R*R-1] = w[:, None]
        eps, th = R**(-.5), R**(-1/16)
        b = np.sqrt(s*(s+4))*a/s
        U = b+7*eps
        fitted = np.minimum(b+eps, a/th)
        assert np.max(b**2/a) <= 16
        assert np.all(fitted > 0)
        close(a/b, np.sqrt(s/(s+4)))
        count = R*(2*R*(R-1)+(R-1)**2)
        err = abs(float(np.sum(a/b))-count/2)
        assert err <= 10*R**2
        delta = np.sum(a/b-a/U)
        assert 0 <= delta <= 6*R**3*math.sqrt(eps)
        COUNT["全迹网格"] += 1
        if R > 33:
            continue
        x2 = 1/U + RNG.random(a.shape)
        excess = np.sum(a*(x2-1/U))
        exact = .5*np.sum(fitted*x2-1-np.log(fitted*x2))
        upper = .5*(np.log(U/fitted).sum()+excess/th)
        assert 0 <= exact <= upper
        COUNT["高斯预测精度"] += x2.size
    # Four-axis symmetry: average away the origin, so that the
    # missing finite-grid zero mode does not perturb the identity.
    for period in range(2, 18):
        w = 4*np.sin((np.arange(period)+.5)*math.pi/period)**2
        s = w[:, None, None]+w[None, :, None]+w[None, None, :]
        close(np.mean(s[..., None]/(s[..., None]+w)), .75)
        COUNT["四轴对称"] += 1


def projection(matrix):
    if matrix.shape[1] == 0:
        return np.zeros((matrix.shape[0],)*2)
    return matrix @ np.linalg.pinv(matrix, rcond=1.e-10)


def hodge():
    # Open boxes. Complete primal and dual spaces built independently.
    pts, edges, faces, grad, curl = cell_graph((3, 4, 2, 2))
    target = edges.index(((1, 1, 0, 0), 2))
    f = np.zeros(len(curl))
    f[faces.index(((1, 0, 0, 0), 1, 2))] = 1.
    assert (curl.T@f)[target] == 1
    Pi = projection(curl)
    lift = np.linalg.pinv(curl.T, rcond=1.e-10)
    close(np.trace(Pi), len(edges)-len(pts)+1)
    for branch in range(3):
        for choice in range(8):
            given = np.zeros(len(edges), dtype=bool)
            j = 0
            for ix, ((x, t, y, z), d) in enumerate(edges):
                if branch == 0:
                    given[ix] = t == 0 and x >= 1 and d != 1
                if x == 1:
                    given[ix] |= d == 1 or (d >= 2 and (t == 0 or (branch == 2 and t >= 2)))
                    if d >= 2 and t == 1 and ix != target:
                        given[ix] = bool((choice >> j) & 1)
                        j += 1
            assert not given[target]
            assert set(np.flatnonzero(curl.T@f))-set(np.flatnonzero(given)) == {target}
            # All closed flow combinations on the given graph.
            _, singular, vt = np.linalg.svd(grad[given].T, full_matrices=True)
            cycles = vt[np.count_nonzero(singular > 1.e-9):].T
            edge_cycles = np.zeros((len(edges), cycles.shape[1]))
            edge_cycles[given] = cycles
            close(grad.T@edge_cycles, 0.)
            fillings = lift@edge_cycles
            close(curl.T@fillings, edge_cycles)
            primal = projection(curl[:, ~given])
            dual = Pi-projection(fillings)
            close(primal, dual)
            gap = f@dual@f
            assert 1/6 - 1.e-11 < gap <= 1+1.e-11
            target_residual = curl[:, target]-projection(
                curl[:, (~given) & (np.arange(len(given)) != target)])@curl[:, target]
            close(gap*(target_residual@target_residual), 1.)
            COUNT["闭路投影与自由位移对偶"] += 1
            COUNT["独立给定闭路"] += fillings.shape[1]
            # Separate truncations of the two infima, keeping the
            # ambient open-box Hodge projector fixed at every radius.
            centre = np.array([1, 1, 0, 0])
            dist = np.sum(np.abs(np.array(pts)-centre), axis=1)
            radius = np.max(np.abs(grad)*dist, axis=1)
            last_v = last_j = math.inf
            for window in range(1, int(radius.max())+2):
                local = given & (radius <= window)
                _, sig, vt = np.linalg.svd(grad[local].T, full_matrices=True)
                y = vt[np.count_nonzero(sig > 1.e-9):].T
                fixed = lift[:, local]@y
                v = f@(Pi-projection(fixed))@f
                free = (~given) & (radius < window) & (np.arange(len(edges)) != target)
                vector = curl[:, target]-projection(curl[:, free])@curl[:, target]
                jval = vector@vector
                assert v <= last_v+1.e-10 and jval <= last_j+1.e-10
                assert v*jval >= 1-1.e-10
                last_v, last_j = v, jval
                COUNT["两端独立截取"] += 1
            close(last_v*last_j, 1.)


def conditional_law():
    # Hidden state h, full local boundary b, informative remote word k.
    # Each b-state has its own distribution of hidden completions.
    for _ in range(40):
        raw = [RNG.integers(1, 80, size=(2, 3, 2)).tolist(),
               RNG.integers(1, 80, size=(3, 3)).tolist()]
        mh, mk = raw
        norm = sum(mh[h][b][s]*sum(mk[b])
                   for h, b, s in product(range(2), range(3), range(2)))
        p = {(h,b,s,k): F(mh[h][b][s]*mk[b][k], norm)
             for h,b,s,k in product(range(2), range(3), range(2), range(3))}
        assert sum(p.values()) == 1

        def mass(**kw):
            return sum(v for t, v in p.items() if all(t["hbsk".index(k)] == j
                                                       for k, j in kw.items()))

        def pred(s, **kw):
            return mass(s=s, **kw)/mass(**kw)

        q = [F(1, 4), F(3, 4)]
        A, B, C, D = 0., 0., 0., 0.
        for (h,b,s,k), v in p.items():
            w, r, target, prior = (pred(s, h=h, b=b), pred(s, b=b), pred(s, k=k), pred(s))
            assert pred(s, h=h, b=b, k=k) == w
            assert pred(s, b=b, k=k) == r
            A += float(v)*math.log(r/prior)
            B += float(v)*math.log(target/prior)
            C += float(v)*math.log(r/q[s])
            D += float(v)*math.log(prior/q[s])
        close(A+D, C)
        assert B <= A+1.e-11
        COUNT["真条件熵链"] += 1
        for s, k, r0 in product(range(2), range(3), (F(1, 7), F(1), F(5))):
            prior = pred(s)
            target = pred(s, k=k)
            numer, denom = 0, 0
            for h, b in product(range(2), range(3)):
                w = pred(s, h=h, b=b)
                r = pred(s, b=b)
                weight = mass(h=h,b=b,k=k)*(w+r0)
                numer += weight*(r/(r+r0)-prior/(prior+r0))
                denom += weight
            assert numer/denom == target/(target+r0)-prior/(prior+r0)
            COUNT["原权局部源投影"] += 1
    # A finite mass-balanced near failure, and a second sparse one.
    for n in range(1, 30):
        ratio = math.exp(-n)
        for q in (.25, .5, 1/(n+2)**2):
            p = ratio*q
            kl = p*math.log(p/q)+(1-p)*math.log((1-p)/(1-q))
            assert kl >= 2*(q-p)**2-1.e-14
            if q < .2:
                assert kl <= 2*q
            COUNT["亏格与稀有格"] += 1
        margin = 1/(n+2)
        p = ratio*margin**2
        table = np.array([[p, margin-p], [margin-p, 1-2*margin+p]])
        law = np.array([margin, 1-margin])
        close(table.sum(axis=0), law)
        divergence = np.sum(table*np.log(table/np.outer(law, law)))
        assert divergence <= -2*margin*math.log1p(-margin)
        COUNT["真实同边缘稀有表"] += 1


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--lean"]):
        raise SystemExit("python3 -IB check.py [--lean]")
    print("DLG230, seed", SEED)
    for test in (chart_and_plaquettes, open_box, entropy_checks, hodge, conditional_law):
        test()
        print(test.__name__, "ok")
    print(dict(COUNT), flush=True)
    if "--lean" in sys.argv:
        lean()


if __name__ == "__main__":
    main()
