"""NSH. Offline finite checks only, no production-lattice samples."""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, product
import math
import os
from pathlib import Path
import re
import subprocess
import sys

import numpy as np


def lean():
    here = Path(__file__).resolve().parent
    root = Path(os.environ.get("VERIFIED_CORE", here / "../../../../VerifiedCore")).resolve()
    release = (root / "lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    libraries = sorted((root / ".lake" / "packages").glob("*/.lake/build/lib/lean"))
    if not libraries:
        raise RuntimeError("Prebuilt Lean libraries required for --lean")
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libraries)))
    path = here / "Audit.lean"
    result = subprocess.run(
        ["elan", "run", release, "lean", "-j2", "-DwarningAsError=true", str(path)],
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, env=env)
    print(result.stdout, end="")
    result.check_returncode()
    proofs = re.findall(r"'ScaleHeat235\.(\w+)' depends on axioms: \[([^\]]+)\]", result.stdout)
    proofs += [(n, "") for n in re.findall(
        r"'ScaleHeat235\.(\w+)' does not depend on any axioms", result.stdout)]
    names = re.findall(r"^theorem (\w+)", path.read_text(), flags=re.MULTILINE)
    assert len(proofs) == len(names) == 48
    assert sorted(names) == sorted(n for n, _ in proofs)
    assert all(not ax or set(ax.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, ax in proofs)


counts, errors = Counter(), defaultdict(float)


def check(name, x, y=0., tol=3e-9):
    err = np.max(np.abs(np.asarray(x) - np.asarray(y)))
    assert np.isfinite(err) and err < tol, (name, err)
    counts[name] += 1
    errors[name] = max(errors[name], float(err))


def le(name, x, y, tol=3e-9):
    check(name, np.maximum(np.asarray(x) - np.asarray(y), 0), tol=tol)


def entropy(p):
    p = p[p > 0.]
    return -p @ np.log(p)


def kl(p, q):
    nz = p > 0
    return p[nz] @ np.log(p[nz] / q[nz])


def coupling_of_first(p, q):
    a = np.minimum(p, q)
    remain = 1. - a.sum()
    return np.diag(a) + (np.outer(p-a, q-a) / remain if remain > 1e-12 else 0)


def table_tests(rng):
    # Shell index, observed block, remaining coordinates.
    p = np.exp(rng.uniform(-3, 3, size=(5, 6, 7)))
    p /= p.sum()
    prior = p.sum((1, 2))
    truth = p / prior[:, None, None]
    report = truth.sum(2)
    mixture = prior @ report
    targets = np.array([kl(a, mixture) for a in report])
    costs = np.empty((5, 5))
    both = np.empty_like(costs)
    for i, j in product(range(5), repeat=2):
        x, y = truth[i], truth[j]
        u, v = report[i], report[j]
        coupling = coupling_of_first(u, v)
        # z keeps the second block of x and takes the first block of y.
        z, w = coupling.T @ (x / u[:, None]), coupling @ (y / v[:, None])
        check("hard cut marginals", z.sum(1), v)
        check("hard cut marginals", w.sum(1), u)
        gain = entropy(z) + entropy(w) - entropy(x) - entropy(y)
        le("conditional entropy gain", 0, gain)
        energy = -np.sum((z-x)*np.log(x) + (w-y)*np.log(y))
        check("signed swap", kl(z, x) + kl(w, y), energy-gain)
        both[i, j] = kl(u, v) + kl(v, u)
        le("projection", both[i, j], energy-gain)
        costs[i, j] = energy
        independent = np.outer(v, x.sum(0))
        check("independent entropy", entropy(independent),
              entropy(v) + entropy(x.sum(0)))
    check("symmetry", costs, costs.T)
    check("two KLs", prior @ both @ prior / 2, prior @ targets +
          prior @ np.array([kl(mixture, a) for a in report]))
    le("prior shell", prior @ targets, prior @ costs @ prior / 2)
    soft = -np.log(np.exp(-costs) @ prior)
    le("soft neighbourhood", targets, soft)
    for threshold in (.001, .2, 1, 3, 8):
        mass = (costs <= threshold) @ prior
        le("cheap neighbourhood", soft, threshold - np.log(mass))
    for prob in (0, .2, .5, .8, 1):
        pair = prob*np.diag(prior) + (1-prob)*np.outer(prior, prior)
        le("coupling entropy", prior @ targets, kl(pair, np.outer(prior, prior))
           + (costs*pair).sum()/2)


def wrong_coupling():
    x = np.full((2, 2), .25)
    y = x.copy()
    # Y=(X2,X1), partial exchange makes two diagonal pairs.
    z = np.eye(2)/2
    check("anticipation failure", entropy(x)+entropy(y)-2*entropy(z), 2*math.log(2))


def sphere_test(rng):
    # Partial sum for SU(2) class densities with independent shell labels.
    N = 100
    angle = np.pi*np.arange(1, N+1)/(N+1)
    x, haar = np.cos(angle), 2*np.sin(angle)**2/(N+1)
    l = np.arange(22)
    U = np.sin((l[:, None]+1)*angle)/np.sin(angle)
    grad = np.zeros_like(U)
    grad[1] = 2
    for j in range(2, len(l)):
        grad[j] = 2*U[j-1] + 2*x*grad[j-1] - grad[j-2]
    lam = rng.uniform(-2.2, 2.2, size=4)
    p = np.exp(lam[:, None]*x)
    p /= (p @ haar)[:, None]
    coeff = (p*haar) @ U.T
    prior = rng.uniform(.1, 1., 4)
    prior /= prior.sum()
    ref = rng.uniform(.1, 1., 4)
    ref /= ref.sum()
    check("sphere expansion", coeff @ U, p)
    rates = l*(l+2)
    def observables(t):
        c = coeff*np.exp(-t*rates)
        density, gradient = c @ U, c @ grad
        q, dq = ref @ density, ref @ gradient
        score = gradient/density
        dissipation = (density * (score - dq/q)**2) @ (haar*(1-x*x))
        divergence = (density * np.log(density/q)) @ haar
        return prior @ divergence, prior @ dissipation
    T = 1.4
    nodes, weights = np.polynomial.legendre.leggauss(96)
    integral = sum(w*T/2*observables(T*(t+1)/2)[1] for t, w in zip(nodes, weights))
    check("sphere score integral", integral, observables(0)[0]-observables(T)[0])
    cross = np.empty((4, 4))
    for i, j in product(range(4), repeat=2):
        cross[i, j] = (haar*p[i]) @ np.log(p[i]/p[j])
    le("sphere mixed prediction", observables(0)[0], -prior @ np.log(np.exp(-cross) @ ref))


def heatbath_test(rng):
    # Conditional Gibbs chains with opposite boundary signs.
    n = 4
    bits = np.array(list(product((-1, 1), repeat=n)))
    fields = rng.uniform(-.3, .3, size=n)
    beta = rng.uniform(.02, .28)
    def law(sign):
        field = fields.copy()
        field[0] += sign*beta
        t = np.exp(beta*((bits[:, 1:]*bits[:, :-1]).sum(1)) + bits @ field)
        return t/t.sum()
    p, q = law(-1), law(1)
    R = np.outer(p, q)
    for _ in range(48):
        for i in range(n):
            step = 1 << (n-1-i)
            lo = np.flatnonzero(bits[:, i] < 0)
            hi = lo+step
            mass = sum(R[np.ix_(a, b)] for a, b in product((lo, hi), repeat=2))
            u = (p[hi]/(p[lo]+p[hi]))[:, None]
            v = (q[hi]/(q[lo]+q[hi]))[None, :]
            R[np.ix_(hi, hi)] = mass*np.minimum(u, v)
            R[np.ix_(hi, lo)] = mass*np.maximum(0, u-v)
            R[np.ix_(lo, hi)] = mass*np.maximum(0, v-u)
            R[np.ix_(lo, lo)] = mass*(1-np.maximum(u, v))
    check("coupled sweep", R.sum(0), q)
    check("coupled sweep", R.sum(1), p)
    disagreements = np.einsum("ij,ijv->v", R, bits[:, None, :] != bits[None, :, :])
    le("boundary propagation", disagreements, (2*beta)**np.arange(1, n+1))
    le("oscillation bound", np.tanh(beta), beta)


def mul(x, y):
    # Real quaternion part followed by the vector part.
    a, b = x[..., :1], y[..., :1]
    u, v = x[..., 1:], y[..., 1:]
    return np.concatenate((a*b - (u*v).sum(-1, keepdims=True),
                           a*v + b*u + np.cross(u, v)), axis=-1)


def face(words):
    return mul(mul(words[0], words[1]), mul(words[2], words[3]))[..., 0]


def chart_jet(x, d):
    # q=(cos a, sin a cos b, sin a sin b cos c, sin a sin b sin c).
    # Returns q, q' and q'' along a straight chart line, vectorized.
    c, s = np.cos(x), np.sin(x)
    vals = []
    for i in range(4):
        a = np.ones_like(x[..., 0])
        b = np.zeros_like(a)
        h = b.copy()
        for j in range(min(3, i+1)):
            v = s[..., j] if j < i else c[..., j]
            g = (c[..., j] if j < i else -s[..., j])*d[..., j]
            r = -v*d[..., j]**2
            a, b, h = a*v, b*v+a*g, h*v+2*b*g+a*r
        vals.append((a, b, h))
    return [np.stack(m, axis=-1) for m in zip(*vals)]


def chart_test(rng):
    lengths = np.array([np.pi, np.pi, 2*np.pi])
    x = rng.uniform(.02, .98, (4, 3))*lengths
    strength = rng.uniform(-.8, .8, (4, 3))
    delta = strength*lengths/np.pi*np.sin(x*np.pi/lengths)
    slope = 1+strength*np.cos(x*np.pi/lengths)
    angle = np.array([0., *rng.uniform(0, np.pi/2, size=2), np.pi/2])
    f = np.sin(angle)**2
    v = np.sin(angle)*np.cos(angle)
    det = (1-f[:, None]+f[:, None]*slope)*(f[:, None]+(1-f[:, None])*slope)
    le("chart determinant", slope, det)
    def log_haar(a):
        return 2*np.log(np.sin(a[:, 0])) + np.log(np.sin(a[:, 1]))
    u, w = x+f[:, None]*delta, x+(1-f[:, None])*delta
    le("chart entropy", log_haar(x)+log_haar(x+delta), log_haar(u)+log_haar(w))
    signs = np.array([[1., 1., 1., 1.]]*2 + [[1., -1., -1., -1.]]*2)
    def energy(coords):
        return 1.-face(signs*chart_jet(coords, delta)[0])
    gain = energy(u)+energy(w)-energy(x)-energy(x+delta)
    nodes, weights = np.polynomial.legendre.leggauss(12)
    nodes, weights = (nodes+1)/2, weights/2
    area = np.outer(weights, weights)
    t = nodes[None, :, None]*f + nodes[:, None, None]*(1-f)
    q, dq, ddq = [np.moveaxis(m*signs, -2, 0)
                  for m in chart_jet(x+t[..., None]*delta, delta)]
    d = np.linalg.norm(delta, axis=1)
    le("chart path length", np.linalg.norm(dq, axis=-1), d[:, None, None])
    hessian = np.zeros((4, 4))
    for i in range(4):
        a = list(q)
        a[i] = ddq[i]
        hessian[i, i] = -(area*face(a)).sum()
        for j in range(i):
            a = list(q)
            a[i], a[j] = dq[i], dq[j]
            hessian[i, j] = hessian[j, i] = -(area*face(a)).sum()
            le("mixed derivative", abs(hessian[i, j]), d[i]*d[j])
    check("rectangle derivative", gain, -f @ hessian @ (1-f))
    diff = np.sin(angle[:, None]-angle)**2
    curv = v @ hessian @ v
    check("signed curvature", gain, -curv-(hessian*diff).sum()/2)
    le("smooth cut upper", gain, -curv+((diff @ d)*d).sum()/2)
    for i, j in combinations(range(4), 2):
        check("angle identity", diff[i, j], (f[i]-f[j])**2+(v[i]-v[j])**2)


def geometry_test():
    for nt, nx, ny, nz in ((6, 8, 3, 3), (8, 10, 3, 4)):
        dims = np.array([nt, nx, ny, nz])
        for a in range(1, 4):
            for b in range(a+2, nx-1):
                def in_G(site, i):
                    t, x, y, z = site
                    return t == 0 and ((i == 1 and a <= x < b)
                                      or (i > 1 and a < x < b))
                def in_A(site, i):
                    return site[0] == 0 and i != 0 and not in_G(site, i)
                n = (3*(b-a)-2)*ny*nz
                mixed = 0
                unit = np.eye(4, dtype=int)
                for site in product(*(range(s) for s in dims)):
                    if site[0] not in (0, nt-1):
                        continue
                    for i, j in combinations(range(4), 2):
                        edges = [(site, i), ((site+unit[i]) % dims, j),
                                 ((site+unit[j]) % dims, i), (site, j)]
                        touches = [in_G(*e) for e in edges]
                        if any(touches) and not all(u or in_A(*e)
                                                   for u, e in zip(touches, edges)):
                            assert i == 0 and sum(touches) == 1
                            mixed += 1
                assert mixed == 2*n
                counts["Wilson face count"] += 1


def gaussian(rng, side, signed, reverse):
    # 4D ring, nearest-neighbour quadratic form, sparse pin on t=0.
    shape = (2*side, 5, 3, 3)
    mesh = np.array(list(product(*(range(b) for b in shape))))
    n = len(mesh)
    Q = np.zeros((n, n))
    rows = np.arange(n)
    for a in range(4):
        nxt = (mesh+np.eye(4, dtype=int)[a]) % shape
        cols = np.ravel_multi_index(nxt.T, shape)
        c = rng.uniform(.7, 1.4, n)
        sign = rng.choice((-1, 1), n) if signed else 1.
        Q[rows, rows] += c
        Q[cols, cols] += c
        Q[rows, cols] -= sign*c
        Q[cols, rows] -= sign*c
    A = (mesh[:, 0] == 0) & (mesh[:, 1] == 0)
    G = (mesh[~A, 0] == 0) & (mesh[~A, 1] == 2)
    S = mesh[~A, 0] == side
    P, R = (S, G) if reverse else (G, S)
    Q = Q[np.ix_(~A, ~A)]
    u = ~R
    Q0 = Q[np.ix_(u, u)]
    C = np.linalg.inv(Q)
    C0 = np.linalg.inv(Q0)
    K = C[np.ix_(u, u)]-C0
    H = -C0 @ Q[np.ix_(u, R)]
    check("conditional covariance", K, H @ C[np.ix_(R, R)] @ H.T)
    dist = abs(mesh[~A, 0][u]-side)
    if reverse:
        dist = side-dist
    angle = np.pi/2*np.clip((dist-side+3)/3, 0, 1)
    f, v = np.sin(angle)**2, np.sin(angle)*np.cos(angle)
    f[dist <= side-3] = v[dist <= side-3] = 0.
    J = P[u]
    assert (np.abs(f[J]-1)<1e-12).all()
    align = Q0*K
    cost = 2*f @ align @ f
    check("harmonic shift", cost, -2*f @ align @ (1-f))
    cut = np.sin(angle[:, None]-angle)**2
    check("quadratic signed split", cost, -2*v @ align @ v-(align*cut).sum())
    le("quadratic cut budget", cost, np.sum(np.abs(align)*cut))
    M = C0[np.ix_(J, J)]
    L = C[np.ix_(P, P)]
    I = (np.linalg.slogdet(L)[1]-np.linalg.slogdet(M)[1])/2
    B = np.linalg.solve(M, L)
    both = 2*(np.trace(B)-len(M))
    le("Gaussian prior", 2*I, both)
    le("Gaussian projection", both, cost)
    # Degree 2m-3 for (1-r)/lambda, r is the square of a Fejer kernel.
    m = max(2, side-3)
    active = dist >= side-3
    # A diagonal path returning to its start needs at least twice the distance.
    assert 2*m-3 < 2*(side-3)
    def remainders(matrix):
        eig, basis = np.linalg.eigh(matrix)
        L = 24
        assert min(eig) > 0 and max(eig) < L
        t = np.arcsin(np.sqrt(eig/L))
        r = (np.sin(m*t)/(m*np.sin(t)))**4
        le("Fejer remainder", r, np.minimum(1., (L/(m*m*eig))**2))
        return (basis**2) @ ((1-r)/eig), (basis**2) @ (r/eig)
    poly, rem = remainders(Q)
    poly0, rem0 = remainders(Q0)
    check("finite propagation", poly[u][active], poly0[active])
    check("diagonal remainder", np.diag(K)[active], (rem[u]-rem0)[active])
    le("variance sum", np.trace(K[np.ix_(active, active)]), rem.sum())


def dyadic():
    # Equality case of the recurrence, with C0 scaled to one.
    for J in range(3, 41):
        k = 2**J
        m = [Fraction(k**4, (2**j)**2) for j in range(J)]
        e = [Fraction(k**4, (2**j)**4) for j in range(J)]
        v = Fraction(k**4)
        for j in range(2, J):
            v = v/8 + m[j] + 4**j*e[j]/8
        unrolled = Fraction(k**4, k**2 * 8**(J-2))
        for i in range(J-2):
            j = J-i-1
            assert Fraction(4**j, k**2 * 8**i) == Fraction(1, 4 * 32**i)
            unrolled += m[j]/(k**2 * 8**i) + e[j]/(32 * 32**i)
            counts["dyadic weights (exact)"] += 1
        assert v/k**2 == unrolled
        counts["dyadic recurrence (exact)"] += 1


def convex_test(rng):
    # Nonquadratic one-bond potential, curvature bounded below by c.
    nodes, weights = np.polynomial.legendre.leggauss(200)
    x = 14*nodes
    for _ in range(32):
        a = rng.uniform(1.2, 2.)
        b = rng.uniform(-.65, .65)
        c = a-abs(b)
        t, h = rng.uniform(-1., 1., 2)
        base = 14*weights*np.exp(-a*x*x/2-b*(1-np.cos(x)))
        def psi(u):
            return math.log(base @ np.exp(u*x))
        le("convex midpoint", psi(t+h)+psi(t-h)-2*psi(t), h*h/c)
        p = base*np.exp(t*x-psi(t))
        le("nonlinear covariance", p @ (x - p@x)**2, 1/c)


def main():
    rng = np.random.default_rng(235235)
    for _ in range(64):
        table_tests(rng)
        chart_test(rng)
    for _ in range(10):
        sphere_test(rng)
        heatbath_test(rng)
    wrong_coupling()
    geometry_test()
    dyadic()
    convex_test(rng)
    for side, sign, reverse in product((5, 7), (False, True), (False, True)):
        gaussian(rng, side, sign, reverse)
    for name in sorted(counts):
        print(f"{name:32s} {counts[name]:4d}  {errors[name]:.3g}")
    print("maximum residual or excess over an upper bound", max(errors.values()))


if __name__ == "__main__":
    if sys.argv[1:] not in ([], ["--lean"]):
        raise SystemExit("Usage: python3 -IB check.py [--lean]")
    main()
    if sys.argv[1:]:
        lean()
