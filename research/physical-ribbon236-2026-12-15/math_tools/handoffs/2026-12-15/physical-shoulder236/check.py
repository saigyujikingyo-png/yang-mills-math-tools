"""NSD. Reproducible finite tests. No samples from a production lattice."""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
import math
import os
from pathlib import Path
import re
import subprocess
import sys

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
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
    proofs = re.findall(r"'Shoulder236\.(\w+)' depends on axioms: \[([^\]]+)\]", result.stdout)
    proofs += [(n, "") for n in re.findall(
        r"'Shoulder236\.(\w+)' does not depend on any axioms", result.stdout)]
    names = re.findall(r"^theorem (\w+)", path.read_text(), flags=re.MULTILINE)
    assert len(proofs) == len(names) == 40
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


def geometry():
    # y,z are translation invariant. The two periodic transverse slices
    # have both parities at every tested position.
    for k, d in [(8, 3), (12, 5), (16, 7)]:
        p, q = 2, 2*k-2
        a, b = p+d, q-d

        def kind(edge):
            (t, x, _, _), mu = edge
            if abs(t) > d:
                return "T"
            if not p <= x <= q:
                return "E"
            if t == 0 and mu != 0:
                if (mu == 1 and a <= x < b) or (mu > 1 and a < x < b):
                    return "G"
                return "A"
            return "U"

        def side(edge, i):
            if kind(edge) in {"A", "T"}:
                return "fixed"
            (_, x, _, _), mu = edge
            if mu == 1:
                return "inner" if p+i <= x < q-i else "outer"
            if x in (p+i, q-i):
                return "wall"
            return "inner" if p+i < x < q-i else "outer"

        def shift(v, mu):
            return tuple(a+int(i == mu) for i, a in enumerate(v))

        for v in product(range(-d-1, d+1), range(p-1, q+1), range(2), range(2)):
            for mu in range(4):
                for nu in range(mu):
                    face = [(v, mu), (shift(v, mu), nu), (shift(v, nu), mu), (v, nu)]
                    if not any(kind(e) in {"G", "U", "A"} for e in face):
                        continue
                    for (t, x, _, _), j in face:
                        if kind(((t, x, 0, 0), j)) == "E":
                            assert x in {p-1, q+1}
                        if kind(((t, x, 0, 0), j)) == "T":
                            assert abs(t) == d+1
                    for i in range(d):
                        sides = {side(e, i) for e in face}
                        assert not {"inner", "outer"} <= sides
                        assert all(side(e, i) == "inner" for e in face if kind(e) == "G")
                        counts["face-cut"] += 1


def exact_catalogues():
    weights = [[2, 5, 12, 3], [60, 8, 5, 1], [6, 5, 22, 3]]
    p = np.array([Fraction(x, 11) for x in [1, 3, 7]], dtype=object)
    channel = np.array([[Fraction(x, sum(row)) for x in row] for row in weights])
    base = p @ channel
    ratios = channel / base
    marked = np.array([1, 0, 1])
    # Omitting the partition functions changes the prior over all indices.
    assert Fraction(sum(weights[0]), sum(map(sum, weights))) != Fraction(1, 3)
    for n in range(2, 6):
        score = deficit = marked_loss = union_loss = Fraction(0)
        for words in product(range(3), repeat=n):
            ids = np.array(words)
            weight = math.prod(p[ids])
            x = ratios[ids]
            posterior = x / x.sum(0)
            kernel = channel[ids] @ posterior.T
            assert np.all(kernel.sum(1) == 1) and np.all(kernel == kernel.T)
            assert np.all(kernel > 0)
            rate = np.trace(kernel) / n
            law = channel[ids].sum(0) / n
            assert rate == law @ (posterior**2).sum(0)
            assert rate-Fraction(1, n) == law @ ((posterior-Fraction(1, n))**2).sum(0)
            score += weight * rate
            deficit += weight * ((1-kernel.diagonal()) @ marked[ids])
            if n == 2:
                rho = 2*rate-1
                assert rho == law @ ((posterior[0]-posterior[1])**2)
                assert 1-rho == 2*base @ (x[0]*x[1]/(x[0]+x[1]))
                marked_loss += weight * marked[ids[0]] * (1-rho)
                union_loss += weight * max(marked[ids]) * (1-rho)
            counts["rational-catalogue"] += 1
        assert score >= Fraction(1, n)
        for t in [Fraction(1, 4), Fraction(1, 2), Fraction(1), Fraction(2), Fraction(5)]:
            mass = (p * marked) @ (channel * (ratios <= t)).sum(1)
            assert deficit <= n * (mass+(n-1)/t)
            if n == 2:
                assert mass**2 / t <= marked_loss <= 2*(mass+1/t)
                assert marked_loss <= union_loss <= 2*marked_loss
            counts["rational-threshold"] += 1


def averaged_catalogues(rng):
    for _ in range(6):
        # Joint law of A,T,E,G. Sampling E uses p(E|A,T).
        p = np.exp(rng.uniform(-6., 6., size=(2, 3, 3, 4)))
        p /= p.sum()
        b = p.sum((2, 3))
        law_g = p.sum((1, 2)) / p.sum((1, 2, 3))[:, None]
        law_gb = p.sum(2) / b[..., None]
        ch = p / p.sum(3)[..., None]
        l0 = np.log(law_gb/law_g[:, None, :])[:, :, None, :]
        l = np.log(ch/law_gb[:, :, None, :])
        check("split", np.log(ch/law_g[:, None, None, :]), l+l0)
        for t in (0., .75, 1., 2., 3., 4.):
            for ll in (l0, l, l+l0):
                le("negative-tail", np.sum(p * (ll <= -t)), math.exp(-t))
        marker = rng.integers(2, size=(2, 3, 3))
        z = (marker*p.sum(3)).sum(2)/b
        for n in range(2, 6):
            dsum = ret = loss = union = 0.
            for a, t in product(range(2), range(3)):
                prior = p[a, t].sum(1)/b[a, t]
                for cols in product(range(3), repeat=n):
                    ids = list(cols)
                    prob = b[a, t]*np.prod(prior[ids])
                    x = ch[a, t, ids]
                    ker = x @ (x/x.sum(0)).T
                    le("positive-gram", 0., np.linalg.eigvalsh(ker)[0])
                    m = marker[a, t, ids]
                    h = m.sum()
                    r = np.trace(ker)/n
                    d = np.dot(m, 1-np.diag(ker))
                    if h:
                        proj = np.eye(n)-np.ones((n, n))/n
                        basis, _ = np.linalg.qr(proj[:, m > 0])
                        basis = basis[:, :h-int(h == n)]
                        le("marked-span", np.linalg.eigvalsh(
                            basis.T @ (np.eye(n)-ker) @ basis)[-1], n*d)
                    ret += prob*r
                    dsum += prob*d
                    if n == 2:
                        loss += prob*m[0]*2*(1-r)
                        union += prob*max(m)*2*(1-r)
            for v in (0., .3, .9, 1.7, 2.6, 3.2):
                low = np.sum(p*(l <= v)*marker[..., None])
                le("marked-upper", dsum, n*(low+(n-1)*math.exp(-v)))
                if n == 2:
                    le("marked-lower", math.exp(-v)*low**2, loss)
                    le("marked-upper", loss, 2*(low+math.exp(-v)))
                    le("marked-union", union, 2*loss)
                    le("marked-union", np.sum(b*(2*z-z*z))-union, 2*ret-1)
                le("catalogue-scale", np.sum(p*(l > math.log(n)+v))-math.exp(-v), ret)
                le("catalogue-scale", ret, np.sum(p*(l > math.log(n)-v))+math.exp(-v))


def harmonic(rng):
    # Log-time quadrature, independent of the exact finite tuple enumeration.
    nodes, weights = np.polynomial.legendre.leggauss(18)
    v = np.concatenate([j+(nodes+1)/2 for j in range(-60, 20)])
    t = np.exp(v)
    dt = t*np.tile(weights/2, 80)
    gamma = np.euler_gamma
    for part in range(24):
        p = rng.uniform(.2, 1., 4)
        p /= p.sum()
        x = np.exp(rng.uniform(-4, 4, 4)) if part else np.ones(4)
        x /= x @ p
        star = x*p
        j = star @ np.log(x)
        a = np.exp(-t[:, None]*x)
        one_minus = -np.expm1(-t[:, None]*x)
        phi, f, q = a @ p, one_minus @ p, a @ star
        density = a @ (star*x)
        avg = dt*density
        y = -np.log(f)
        check("laplace-probability", avg.sum(), 1)
        check("laplace-probability", avg @ (np.log(t)*(-1)), j+gamma)
        alive = q > 0
        check("laplace-uniform", -avg[alive] @ np.log(q[alive]), 1.)
        h = avg @ y
        residual = h-j-1.
        rad = one_minus/x
        variance = (rad*(a/rad-(q/f)[:, None])**2) @ star
        check("laplace-residual", residual, dt @ variance)
        le("harmonic-bracket", 0., residual)
        le("harmonic-bracket", residual, gamma)
        check("harmonic-score", h-j, gamma-avg @ np.log(f/t))
        score = (dt*y) @ a * x
        check("harmonic-score", score @ star, h)
        le("score-inflation", np.log(x)+gamma, score)
        for c in (0., .2, .6, 1., 1.4, 4.):
            fast = np.ceil(x*math.exp(-c)).astype(int)-1
            late = np.floor(x*math.exp(c)).astype(int)
            pdf = dt[:, None]*a*x
            le("clock-stop", (pdf*(1-phi[:, None]**fast)).sum(0), math.exp(-c))
            le("clock-stop", (pdf*(phi[:, None]**late)).sum(0) @ star, 3.*math.exp(-c/3))
            le("score-inflation", star @ np.maximum(0., score-np.log(x)-gamma-c), math.exp(-c))
        if not part:
            check("independence", residual)
        for n in range(2, 7):
            words = np.array(list(product(range(len(x)), repeat=n)))
            val = np.prod(p[words[:, 1:]], axis=1)*star[words[:, 0]]
            direct = val @ (x[words[:, 0]]/x[words].sum(1))
            check("harmonic-moment", direct, avg @ (phi**(n-1)))
            le("harmonic-moment", 1/n, direct)
        partial = np.zeros_like(y)
        for n in range(1, 65):
            partial += phi**n/n
            if n in {1, 2, 7, 32, 64}:
                for r in (0., .5, 1., 3., 6.):
                    bound = math.exp(-math.exp(r)-r) + np.maximum(0., y-math.log(n)+r+1.)
                    le("harmonic-tail", y-partial, bound)


def folded_bridges(rng):
    # States are pairs of binary walls. The core weight joining the two
    # shoulders is not required to factor. Catalogue rows have distinct Z_j.
    for test in range(10):
        d, n = 5, 2+test%4
        inp = np.exp(rng.uniform(-2, 2, (n, 4)))
        steps = [np.kron(np.exp(rng.uniform(-2, 2, (2, 2))),
                         np.exp(rng.uniform(-2, 2, (2, 2)))) for _ in range(d-1)]
        core = np.exp(rng.uniform(-2, 2, (4, 3)))
        h = [core.sum(1)]
        for u in reversed(steps):
            h.insert(0, u @ h[0])
        z = inp @ h[0]
        matrix = inp*h[0]/z[:, None]
        chain = [matrix]
        for i, u in enumerate(steps):
            chain.append(u*h[i+1]/h[i][:, None])
        chain.append(core/h[-1][:, None])
        k = np.eye(n)
        marginals = [np.ones(n)/n]
        for u in chain:
            check("bridge-row", u.sum(1), 1.)
            k = k @ u
            marginals.append(marginals[-1] @ u)
        truth = np.linalg.multi_dot([inp, *steps, core])/z[:, None]
        check("bridge-forward", k, truth)
        for i in range(len(chain)-1, -1, -1):
            back = chain[i].T*marginals[i]/marginals[i+1][:, None]
            check("bridge-row", back.sum(1), 1.)
            k = k @ back
        check("bridge-reverse", k, truth @ (truth/truth.sum(0)).T)
        check("bridge-reverse", k, k.T)


def projection(paths, mass, kept):
    # Conditional expectation given coordinates in kept.
    same = np.ones((len(mass), len(mass)), dtype=bool)
    for i in kept:
        same &= paths[:, i, None] == paths[None, :, i]
    prob = same*mass
    return prob/prob.sum(1)[:, None]


def finite_chain(rng, last_reset=False):
    # Level 0 is the sign. Levels 1 through 5 are intermediate walls.
    # Level 6 is a two-valued G. The test uses strictly positive kernels.
    paths = np.array(list(product(range(2), repeat=7)))
    mass = np.ones(len(paths))*.5
    for i in range(6):
        x, y = rng.uniform(.55, .995, size=2)
        if last_reset:
            x = y = .5 if i == 5 and last_reset == 1 else .9999
        p = np.array([[x, 1-x], [1-y, y]])
        mass *= p[paths[:, i], paths[:, i+1]]
    check("path-mass", mass.sum(), 1.)
    return paths, mass


def kinetic(rng):
    for case in range(10):
        paths, mass = finite_chain(rng, {8: 2, 9: 1}.get(case, 0))
        sign = 1.-2*paths[:, 0]
        axes = set(range(7))

        def dot(x, y):
            return np.dot(x*mass, y)

        def norm2(x):
            return dot(x, x)

        def resample(active):
            return projection(paths, mass, axes-set(active))

        q = [projection(paths, mass, [i]) for i in range(7)]
        f = np.array([a @ sign for a in q])
        sizes = np.array([norm2(a) for a in f])
        delta = 1.-sizes[-1]
        changes = np.array([norm2(f[i]-f[i+1]) for i in range(6)])
        check("posterior-drop", sizes[:-1]-sizes[1:], changes)
        check("posterior-drop", changes.sum(), delta)
        for i, j in product(range(7), repeat=2):
            check("posterior-gram", dot(f[i], f[j]), sizes[max(i, j)])
        r, s = 2, 5
        m = s-r
        w = f[r:s].mean(0)
        check("averaged-gram", norm2(w), np.dot(1+2*np.arange(m), sizes[r:s])/m**2)
        check("averaged-gram", q[-1] @ w, f[-1])
        le("averaged-gram", norm2(sign-w), delta)
        cuts = [resample([i]) for i in range(1, 7)]
        wallcost = sum(norm2(w-p @ w) for p in cuts)
        le("wall-energy", wallcost, (sizes[r]-sizes[s])/m**2)
        theta = 1./changes[r:s]
        theta /= theta.sum()
        best = theta @ f[r:s]
        le("wall-energy", sum(norm2(best-p @ best) for p in cuts), 1/(1/changes[r:s]).sum())
        colors = [resample(range(i, 7, 4)) for i in range(1, 5)]
        for p in colors:
            le("color-energy", norm2(w-p @ w), wallcost)
        p_out = resample([0, 1])
        p_in = resample([6])
        ell = (p_out+p_in+sum(colors))/6.
        check("heat-fixed", ell.sum(1), 1.)
        check("heat-fixed", mass @ ell, mass)
        check("heat-fixed", p_out @ w, w)
        check("heat-fixed", p_in @ w, w)
        le("heat-energy", dot(w, w-ell @ w), 2*delta/m**2)
        v = sign
        for j in range(m+1):
            check("short-propagation", q[-1] @ v, f[-1])
            v = ell @ v
        root = np.sqrt(mass)
        sym = root[:, None]*ell/root[None, :]
        check("heat-reversible", sym, sym.T)
        eig, basis = np.linalg.eigh(sym)
        le("heat-spectrum", 0., eig[0])
        check("heat-spectrum", eig[-1], 1.)
        assert eig[-2] < 1.-1.e-9
        powers = (basis.T @ (root*sign))**2
        check("heat-spectrum", powers[-1])
        if case == 9:
            check("reset-obstruction", sizes[-1])
            le("reset-obstruction", .995, norm2(w))
            le("reset-obstruction", dot(w, w-ell @ w), .0005)
        half = m//2
        u = f[r:r+half].mean(0)
        for j in range(half+1):
            check("short-propagation", q[-1] @ np.linalg.matrix_power(ell, j) @ u, f[-1])
        for t in (1, m, m**2, 32, 64, 512):
            out = (basis @ (eig**t*(basis.T @ (root*sign))))/root
            err = 1.-norm2(q[-1] @ out)
            btime = 1.+2.*math.sqrt(t)/m
            le("heat-mouth", delta/2, err)
            le("heat-mouth", err, (btime**2+(1+btime)**2)*delta)
            short = (basis @ (eig**t*(basis.T @ (root*u))))/root
            tail = math.exp(-half**2/(2*t))
            le("heat-smeared", norm2(q[-1] @ short-f[-1]), 16.*tail**2*sizes[r])
            le("heat-smeared", abs(norm2(q[-1] @ short)-sizes[-1]), 8.*tail*sizes[r])
            if t <= 32:
                coeffs = np.zeros(t+1)
                for j in range(t+1):
                    coeffs[abs(2*j-t)] += math.comb(t, j)/2**t
                check("heat-walk", np.polynomial.chebyshev.chebval(eig, coeffs), eig**t)
            le("heat-time", 1.-np.dot(powers, eig**t), (1.+math.sqrt(2*t)/m)**2*delta)
        for a in (.001, .05, .2, .45, .6):
            window = powers[eig > 1.-a].sum()
            le("heat-projector", 1.-window, (1.+math.sqrt(2/a)/m)**2*delta)
            coeff = [0.]*m+[1.]
            bound = np.polynomial.chebyshev.chebval((1+a)/(1-a), coeff)
            poly = np.polynomial.chebyshev.chebval(2*eig/(1-a)-1, coeff)/bound
            filtered = (basis @ (poly*(basis.T @ (root*sign))))/root
            check("heat-filter", q[-1] @ filtered, f[-1])
            le("heat-filter", sizes[-1], window+(1.-window)/bound**2)
            cf = [0.]*half+[1.]
            top = np.polynomial.chebyshev.chebval((1+a)/(1-a), cf)
            fil = np.polynomial.chebyshev.chebval(2*eig/(1-a)-1, cf)/top
            low = basis.T @ (root*u)
            after = (basis @ ((eig > 1.-a)*fil*low))/root
            le("heat-filter", norm2(q[-1] @ after-f[-1]), 4*math.exp(-4*half*math.sqrt(a))*sizes[r])


def level_kernel(n, a):
    p = np.diag(np.ones(n)*.5)
    p += np.diag(np.ones(n-1)*.25, -1)+np.diag(np.ones(n-1)*.25, 1)
    p[0, 0] += .25
    p[-1, -1] += (1-a)/4
    return p


def suffix_sweep(paths, mass, refresh):
    # Build the full suffix state space, different at each active level.
    n = paths.shape[1]
    suffixes, laws, entry = [], [], []
    for i in range(n):
        cols, code = np.unique(paths[:, i:], axis=0, return_inverse=True)
        suffixes.append(cols)
        laws.append(np.bincount(code, weights=mass))
        entry.append(code)
    index = np.cumsum([0]+list(map(len, laws)))
    ids = [slice(index[i], index[i+1]) for i in range(n)]
    pi = np.concatenate(laws)/n
    k = np.eye(len(pi))*.5
    k[ids[0], ids[0]] += np.eye(len(laws[0]))*.25
    k[ids[-1], ids[-1]] += ((1-refresh)*np.eye(len(laws[-1]))+refresh*laws[-1])/4
    for i in range(n-1):
        forget = np.all(suffixes[i][:, None, 1:] == suffixes[i+1][None, :, :], axis=2)
        back = forget.T*laws[i]/laws[i+1][:, None]
        k[ids[i], ids[i+1]] = forget*.25
        k[ids[i+1], ids[i]] = back*.25
    check("sweep-stochastic", k.sum(1), 1.)
    check("sweep-reversible", pi[:, None]*k, pi*k.T)
    eig = np.linalg.eigvalsh(np.sqrt(pi[:, None]/pi)*k)
    le("sweep-spectrum", 0., eig[0])
    check("sweep-spectrum", eig[-1], 1.)
    if refresh:
        le("sweep-spectrum", 1./(1024*n*n), 1.-eig[-2])
    sign = 1.-2*paths[:, 0]
    sources = [np.bincount(key, weights=sign*mass)/law for key, law in zip(entry, laws)]
    t = 16*n*n
    walk = np.linalg.matrix_power(level_kernel(n, 0), t)
    killed = np.linalg.matrix_power(level_kernel(n, refresh), t)
    evolve = np.linalg.matrix_power(k, t)
    sizes = np.array([np.dot(x*x, law) for x, law in zip(sources, laws)])
    # Independently recover the running maximum weights by killing at j+1.
    cumulative = np.zeros((n, n))
    for j in range(n-1):
        cumulative[j, :j+1] = np.diag(
            np.linalg.matrix_power(level_kernel(n, 0)[:j+1, :j+1], t))
    cumulative[-1] = np.diag(killed)
    maximum = np.diff(np.vstack([np.zeros(n), cumulative]), axis=0)
    le("sweep-maximum", 0., maximum)
    corr = []
    for i, source in enumerate(sources):
        a = ((source*laws[i]) @ evolve[ids[i], ids[i]] @ source)/walk[i, i]
        check("sweep-maximum", a, sizes @ maximum[:, i]/walk[i, i])
        corr.append(a)
    v = np.zeros(len(k))
    for i in range(2, 5):
        v[ids[i]] = sources[i]
    resolvent = np.linalg.solve(np.eye(len(k))-k+pi, v)
    # The last coordinate can also encode two bits. Retain only the low bit.
    coarse = projection(suffixes[-1] % 2, laws[-1], [0])
    projected = coarse @ sources[-1]
    retained = (laws[-1]*projected) @ projected
    j0 = k.copy()
    j0[ids[-1], ids[-1]] += (1-refresh)*(coarse-np.eye(len(laws[-1])))/4
    partial = (pi*v) @ np.linalg.matrix_power(j0, t) @ v
    return (np.array(corr), sizes, (pi*v) @ evolve @ v,
            (pi*v) @ resolvent, partial, retained)


def clock_checks(rng):
    for case in range(4):
        paths, mass = finite_chain(rng, case == 3)
        if case % 2:
            paths = np.column_stack([paths[:, :-2], paths[:, -2]*2+paths[:, -1]])
        n = paths.shape[1]
        t = 16*n*n
        a = 1./(128*n)
        corr0, sizes, broad0, res0, part0, retained = suffix_sweep(paths, mass, a)
        corr1, _, broad1, res1, part1, _ = suffix_sweep(paths, mass, 1.)
        prob = np.diag(np.linalg.matrix_power(level_kernel(n, 0), t))
        contrast = np.diag(np.linalg.matrix_power(level_kernel(n, a), t)
                          -np.linalg.matrix_power(level_kernel(n, 1.), t))/prob
        check("clock-contrast", (corr0-corr1)/contrast, sizes[-1])
        diff = np.linalg.matrix_power(level_kernel(n, a), t) - np.linalg.matrix_power(
            level_kernel(n, 1.), t)
        coeff = diff[2:5, 2:5].sum()/n
        check("clock-smeared", broad0-broad1, coeff*sizes[-1])
        check("clock-projection", part0-part1, coeff*retained)
        check("clock-projection", broad0-part0, coeff*(sizes[-1]-retained))
        check("clock-resolvent", (res0-res1)/(4*9/n*(1./a-1.)), sizes[-1])
        le("clock-smeared", .5*(3/n)**2, coeff)
    for n in (2, 3, 4, 8, 12, 16, 24, 36, 48, 60, 90, 120):
        t = 16*n*n
        p = level_kernel(n, 0)
        low = np.diag(np.linalg.matrix_power(p, t))
        check("clock-cosines", np.linalg.eigvalsh(p),
              np.cos(np.pi*np.arange(n-1, -1, -1)/(2*n))**2)
        le("clock-return", 1./n, low)
        le("clock-return", low, 3./n)
        small = np.diag(np.linalg.matrix_power(level_kernel(n, 1./(128*n)), t))/low
        avoid = np.diag(np.linalg.matrix_power(level_kernel(n, 1.), t))/low
        le("clock-avoid", avoid, 3*math.exp(-15./4))
        le("clock-avoid", .75, small)
        le("clock-contrast", .5, small-avoid)
        diff = np.linalg.matrix_power(level_kernel(n, 1./(128*n)), t) - np.linalg.matrix_power(
            level_kernel(n, 1.), t)
        le("clock-smeared", 1/(2*n), diff)
        le("clock-smeared", diff, 2./n)


def controls():
    # Summing over the public signs kills every nonconstant eigenfunction.
    alphabet = np.array(list(product([-1, 1], repeat=3)))
    for k in (4, 8, 16, 32, 64, 128):
        e = k**-5
        public = np.where(
            alphabet[:, None, None, :] * alphabet[None, :, None, :] ==
            alphabet[None, None, :, :], 1-e, e).prod(-1)/len(alphabet)
        free = public.sum(-1)
        check("public-free", free, 1./len(alphabet))
        check("public-free", np.trace(np.linalg.matrix_power(free, k)), 1.)
        pflip = (1.-(1.-2*e)**k)/2
        loss = -pflip*math.log(pflip)-(1-pflip)*math.log1p(-pflip)
        le("public-rate", pflip, k*e)
        le("public-rate", .6, math.log(2.)-loss)
        # Positive weak independent channels can transmit growing information.
        dim = k*k
        x = dim**-.25
        info = dim*((1+x)*math.log1p(x)+(1-x)*math.log1p(-x))/2
        le("weak-product", math.sqrt(dim)/2, info)
        le("weak-product", info, math.sqrt(dim))


def homogeneous_strip():
    # Exact endpoint likelihoods on a two-row Z_2 plaquette strip.
    # Hold the upper row fixed, enumerate the entire lower row.
    letters = np.array([1., -1.])
    for d in (1, 2, 3):
        length = 3*d
        eps = (d+3)**-5
        corr = (1-2*eps)**length
        flip = (1-corr)/2
        expected = math.log(2.)+flip*math.log(flip)+(1-flip)*math.log1p(-flip)
        for top in (np.ones(length), (-1.)**np.arange(length)):
            given = defaultdict(list)
            for report in product(letters, repeat=length):
                matrix = np.eye(2)
                for pair in top*np.asarray(report):
                    factor = np.where(np.outer(letters, letters)*pair > 0., 1-eps, eps)
                    matrix = matrix @ (.5*factor)
                table = matrix/(2.*(.5**length))
                parity = top.prod()*math.prod(report)
                check("strip-product", table, .25*(1+np.outer(letters, letters)*parity*corr))
                check("strip-single", table.sum(0), .5)
                check("strip-single", table.sum(1), .5)
                given[report[:d]+report[2*d:]].append(table)
            for tables in given.values():
                joint = np.array(tables)
                base = joint.mean(0)
                check("strip-endpoints", base, .25)
                actual = (joint*np.log(joint/base)).sum((1, 2)).mean()
                check("strip-joint", actual, expected)


def main():
    rng = np.random.default_rng(236)
    geometry()
    exact_catalogues()
    averaged_catalogues(rng)
    harmonic(rng)
    folded_bridges(rng)
    kinetic(rng)
    clock_checks(rng)
    controls()
    homogeneous_strip()
    for name in sorted(counts):
        print(f"{name:23s} {counts[name]:7d}  {errors[name]:.3g}")
    print(f"NSD checks {sum(counts.values())}. Max error {max(errors.values()):.3g}.")
    if "--lean" in sys.argv:
        lean()


if __name__ == "__main__":
    main()
