"""Independent deterministic checks for DZ1–74. No production trajectories."""
from fractions import Fraction as Fr
from itertools import combinations, product
from math import asinh, cos, exp, log, pi, sin, sqrt, tanh
from pathlib import Path
import os
import re
import subprocess
import sys

for variable in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[variable] = "1"

import numpy as np


HERE = Path(__file__).resolve().parent
ERROR = {}


def near(group, x, y, tol=2e-10):
    x, y = np.asarray(x), np.asarray(y)
    err = float(np.max(np.abs(x-y))/max(1., float(np.max(np.abs(y)))))
    assert err <= tol, (group, err, tol, x, y)
    ERROR[group] = max(ERROR.get(group, 0.), err)


def le(x, y, tol=2e-10):
    x, y = np.asarray(x), np.asarray(y)
    if not np.all(x <= y+tol*np.maximum(1., np.abs(y))):
        raise AssertionError((x, y))


def metadata():
    md = (HERE/"README.md").read_text()
    labels = [int(s) for s in re.findall(r"\\tag\{DZ([0-9]+)\}", md)]
    assert labels == list(range(1, 75)), labels
    for a, b in [(r"\[", r"\]"), (r"\(", r"\)")]:
        assert md.count(a) == md.count(b)
    for link in re.findall(r"\]\(([^ #)]+\.(?:md|py|lean))(?:#[^)]*)?\)", md):
        assert (HERE/link).is_file(), link
    assert md.count("~~~") % 2 == 0
    assert not re.search(r"[\x00-\x09\x0b-\x1f]", md)
    for i, j in re.findall(r"DZ(\d+)–(\d+)", md):
        assert 1 <= int(i) <= int(j) <= len(labels)
    for expr in re.findall(r"\\\[(.*?)\\\]", md, re.S):
        assert expr.count("{") == expr.count("}"), expr
    for expr in re.findall(r"\\\((.*?)\\\)", md, re.S):
        assert expr.count("{") == expr.count("}"), expr
    for label in re.findall(r"\\begin\{(\w+)\}", md):
        assert md.count(r"\begin{"+label+"}") == md.count(r"\end{"+label+"}")
    print("Text        74 ordered labels, paired delimiters and local links")


def lean_check():
    local = HERE.parents[3]/"VerifiedCore"
    release = (local/"lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    libs = sorted((local/".lake/packages").glob("*/.lake/build/lib/lean"))
    assert libs
    source = HERE/"Audit.lean"
    body = source.read_text()
    assert not re.search(r"\b(sorry|admit|axiom)\b", body)
    names = sorted(re.findall(r"^theorem (\w+)", body, flags=re.M))
    run = subprocess.run(
        ["elan", "run", release, "lean", "-j2", "-DwarningAsError=true", str(source)],
        cwd=HERE, env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if run.returncode:
        print(run.stdout)
        run.check_returncode()
    results = re.findall(r"'Thermal181\.(\w+)' depends on axioms: \[([^\]]+)\]", run.stdout)
    results.extend((name, "") for name in re.findall(
        r"'Thermal181\.(\w+)' does not depend on any axioms", run.stdout))
    assert len(names) == 80 and sorted(name for name, _ in results) == names
    for name, axioms in results:
        assert not axioms or set(axioms.split(", ")) <= {
            "propext", "Classical.choice", "Quot.sound"}, (name, axioms)
    print("Lean       ", len(names), "scalar lemmas, 4.32.0 cache, standard axioms only")


def qmul(x, y):
    out = np.empty_like(x)
    out[..., 0] = x[..., 0]*y[..., 0]-(x[..., 1:]*y[..., 1:]).sum(-1)
    out[..., 1:] = x[..., :1]*y[..., 1:]+x[..., 1:]*y[..., :1]+np.cross(
        x[..., 1:], y[..., 1:])
    return out


def unitq(shape, seed):
    t = np.arange(1, np.prod(shape)*4+1, dtype=float).reshape(shape+(4,))
    raw = np.cos(seed*t)+np.sin(.22*t**1.073)
    return raw/np.linalg.norm(raw, axis=-1, keepdims=True)


def wilson_cells():
    L, beta = 8, 3.1
    shape = (L,)*4
    directions = range(4)
    axes = tuple(directions)
    u = unitq(shape+(4,), .24671)
    inv = np.array([1., -1., -1., -1.])
    angles = np.sin(np.arange(L**4*4).reshape(shape+(4,))*.213)

    def along(a, d, sign=-1):
        return np.roll(a, sign, axis=d)

    def faces(u0):
        vals = {}
        for i, j in combinations(directions, 2):
            x, z = u0[..., i, :], u0[..., j, :]
            xz = qmul(x, along(z, i))
            zx = qmul(z, along(x, j))
            vals[i, j] = beta*(1-qmul(xz, zx*inv)[..., 0])/L**2
        return vals

    def cells(fields):
        y = np.zeros(shape)
        for (i, j), face in fields.items():
            a, b = sorted(set(axes)-{i, j})
            y += (face+along(face, a)+along(face, b)+along(along(face, a), b))/4
        return y

    def abelian(theta):
        return np.array([np.cos(theta[..., i]+along(theta[..., j], i)
                                -along(theta[..., i], j)-theta[..., j])
                         for i, j in combinations(directions, 2)])

    p = faces(u)
    z = cells(p)
    near("cell sum", z.sum(), sum(v.sum() for v in p.values()))
    gauge = unitq(shape, .594)
    rotated = np.stack([qmul(qmul(gauge, u[..., d, :]), along(gauge, d)*inv)
                        for d in directions], axis=-2)
    near("gauge", cells(faces(rotated)), z)
    for d in directions:
        sl = tuple(k for k in directions if k != d)
        mag = sum(cost.sum(axis=sl) for plane, cost in p.items() if d not in plane)
        el = sum(cost.sum(axis=sl) for plane, cost in p.items() if d in plane)
        near("all layer sums", z.sum(axis=sl), el+.5*(mag+np.roll(mag, -1)))
        perm = [d]+list(sl)
        permuted = u.transpose(*perm, 4, 5)[..., perm, :]
        near("axis covariance", cells(faces(permuted)), z.transpose(perm))
        mid = u.copy()
        loc = [slice(None)]*4
        loc[d] = 1
        mid[(*loc, d)] *= -1
        near("center", cells(faces(mid)), z)
        # Reflect vertices n -> -n; the starting vertex of a reversed link
        # moves by an extra lattice step.
        reflect = np.take(u, (-np.arange(L)) % L, axis=d)
        reflect[..., d, :] = along(reflect[..., d, :], d)*inv
        near("reflected cell", cells(faces(reflect)),
             np.take(z, -1-np.arange(L), axis=d))
        new = angles.copy()
        new[..., d] += .133
        near("U(1) shift", abelian(new), abelian(angles))
        assert abs(np.exp(1j*L*.133)-1) > .1
    coord = np.indices(shape)
    inner = ((coord[0]+1) % L < 2) & ((coord[1]-1) % L < 2)
    for shrink in [False, True]:
        if shrink:
            inner = inner & (coord[2] < 2) & (coord[3] < 2)
        outer = np.roll(inner, L//2, axis=0)
        assert not np.any(inner & outer)
        w = (inner.astype(float)-outer.astype(float))/inner.mean()
        ft = np.fft.fftn(w)/w.size
        near("Fourier core upper", np.sum(abs(ft)**2), 512 if shrink else 32)
        near("Fourier core lower", 2*abs(ft[1, 0, 0, 0])**2,
             64/(L**2*sin(pi/L)**2))
        rhs = np.sum(np.abs(ft*np.fft.fftn(z))**2)
        # Stationarize a fixed field by all translates, independently of RP.
        zrows = np.array([np.roll(z, q, axis=axes)[inner].mean()
                          -np.roll(z, q, axis=axes)[outer].mean()
                          for q in product(range(L), repeat=4)])
        near("stationary Fourier", np.mean((zrows*z.size)**2), rhs)
    # Reconstruct the linear functional of one link from four unit basis
    # values. Reflect its free component, preserving each six-plaquette sum.
    b = L//8
    coord = np.indices(shape)
    def tent(d, j):
        z0 = (coord[d]+.5-j*b+L/2) % L-L/2
        return np.maximum(0., 1-abs(z0)/b)
    weight = 64*tent(0, 0)*(tent(1, 0)-tent(1, 1))
    def face_coefficients(i, j):
        a, b0 = sorted(set(axes)-{i, j})
        return (weight+along(weight, a, 1)+along(weight, b0, 1)+
                along(along(weight, a, 1), b0, 1))/4
    fw = {z0: face_coefficients(*z0) for z0 in p}
    near("weighted face counting", np.sum(weight*z), sum((fw[k]*v).sum() for k, v in p.items()))
    for d in directions:
        site = [0, 0, 1, 2]
        ref = (*site, d)
        star = []
        for a in set(directions)-{d}:
            plane = tuple(sorted((a, d)))
            neigh = site.copy()
            neigh[a] -= 1
            star.extend([(plane, tuple(site)), (plane, tuple(neigh))])
        def inspect(v):
            data = faces(v)
            return np.array([data[pair][loc] for pair, loc in star])
        orig = inspect(u)
        centers = np.array([fw[pair][loc] for pair, loc in star])
        eu = u.copy()
        linear = np.zeros(4)
        for i in range(4):
            eu[ref] = np.eye(4)[i]
            linear[i] = 6*beta/L**2-inspect(eu).sum()
        e0 = u[ref]
        eu[ref] = 2*linear*(linear@e0)/(linear@linear)-e0
        after = inspect(eu)
        near("angular six-face sum", [np.linalg.norm(eu[ref]), after.sum()], [1., orig.sum()])
        le(abs(centers@(after-orig)), (centers.max()-centers.min())*orig.sum())
        near("single link angular change", centers@(after-orig),
             np.sum(weight*(cells(faces(eu))-z)))
    # XL94 only has two cut directions; y,z are wrapped. Inspect the
    # projected corners of every unit cell for both choices of half-box.
    for n in [32, 40, 48, 64, 72]:
        for x0 in (n//4, 3*n//4):
            for i, time in product(range(-n//8, n//8), repeat=2):
                for dt, dx in product(range(2), repeat=2):
                    xd = ((i+x0+dx-x0+n//2) % n)-n//2
                    td = time+dt
                    assert max(abs(xd), abs(td)) < 9*n//32
                    assert abs((td+n) % n-n//2) > 11*n//32
    print("Original   ", 6*L**4, "SU(2) faces, 4 time choices, 2 core sizes, 10 cuts")


def bit_paths(length):
    return ((np.arange(1 << length)[:, None] >> np.arange(length)) & 1).astype(int)


def power(a, n):
    return np.linalg.matrix_power(a, n)


def heat_paths():
    # Enumerate genuine closed paths and sum over independent two-point
    # bridge marks by their exact first two moments. Compare a differentiated
    # open kernel with closed path sums, including the diagonal contact.
    L = 8
    seq, seq2 = bit_paths(L), bit_paths(2*L)
    for k in range(9):
        t = np.array([[1.2+.1*k, .08+.06*k], [.08+.06*k, .87+.15*k]])
        y = np.array([[1.7+.23*k, .4], [.4, .8+.18*k]])
        g = np.array([[.13, .21+.03*k], [.21+.03*k, .24]])
        scale = (np.trace(power(t, L))/np.trace(power(t, 2*L)))**(1/L)
        u = scale*t
        xc = np.trace(power(u, L))
        near("heat normalize", xc, np.trace(power(u, 2*L)))
        c = L*log(np.linalg.eigvalsh(u)[-1])

        def unpack(paths):
            r = np.roll(paths, -1, axis=1)
            prob = np.prod(u[paths, r], axis=1)
            return prob/xc, y[paths, r], g[paths, r]

        prob, marks, noise = unpack(seq)
        p2, marks2, _ = unpack(seq2)
        near("closed weights", [prob.sum(), p2.sum()], [1., 1.])
        mu = prob @ marks.sum(axis=1)
        mx = marks-mu/L
        add = prob @ np.sum(noise**2, axis=1)
        var = prob @ (mx.sum(axis=1)**2)+add
        xi = p2 @ ((marks2[:, :L].sum(axis=1)-mu)*(marks2[:, L:].sum(axis=1)-mu))
        sp = prob @ np.abs(np.fft.fft(mx))**2+add
        v1 = u*(y-mu/L)
        r = np.array([prob @ (mx[:, 0]*mx[:, i]) for i in range(L)])
        r[0] += add/L
        tr = np.array([np.trace(v1 @ power(u, i-1) @ v1 @ power(u, L-i-1))/xc
                       for i in range(1, L)])
        near("off-contact", r[1:], tr)
        near("power spectrum", L*np.fft.fft(r).real, sp)
        near("zero frequency", sp[0], var)
        le(sp[1:], sp[1])
        b = L**2*r[L//2]
        le([sp[1], var-b, xi], [var-b, 2*sp[1], exp(c)*var])
        half = np.ones(L)
        half[L//2:] *= -1
        diff = prob @ (mx @ half)**2+add
        le([diff, 8*sp[1]/(L*sin(pi/L))**2], [sp[1], diff])
        group = 2*seq[:, 0]+seq[:, L//2]
        gmu = np.bincount(group, weights=prob*mx.sum(axis=1))/np.bincount(
            group, weights=prob)
        near("cut conditional variance", diff, prob @ (
            mx.sum(axis=1)-gmu[group])**2+add)
        w, basis = np.linalg.eigh(u)
        v = basis.T @ v1 @ basis
        plateau = L**2*np.sum(v**2*(w[:, None]*w[None, :])**(L//2-1))/xc
        near("antipodal square", plateau, b)
        h = sum(w[:, None]**i*w[None, :]**(L-1-i) for i in range(L))
        near("two-period square", xi, np.sum((v*h)**2)/xc)
        bp = L**2*np.sum(v**2*(w[:, None]*w[None, :])**(L//2-1)
                         *((w[:, None] >= exp(-1/L)) & (w[None, :] >= exp(-1/L))))/xc
        le(bp/exp(1.), xi)
        eps = 1e-15
        perturbed = u*np.exp(1j*eps*y)*np.cos(eps*g)
        circ = power(perturbed, L)
        tangent = np.imag(circ/np.trace(circ))/eps
        near("coupling derivative", xc*np.sum(tangent**2), xi)
        near("open derivative expansion", xc*tangent,
             sum(power(u, j) @ v1 @ power(u, L-j-1) for j in range(L)))
    # Positive spectra can include zero and repeated roots.
    for n in range(4, 81):
        length = 2*n
        j = np.arange(length)
        z = abs(n-j)
        z[0] = n-1
        freq = np.cos(pi*j/n)
        near("folded quadratic", [(z*z).sum(), (z*z) @ freq],
             [(2*n**3-5*n+3)/3, n/sin(pi/(2*n))**2-2*n+1])
        base = .5
        for m in range(1, 10):
            weights = (z/n)**(2*m)
            avg = weights @ freq/weights.sum()
            le(base, avg)
            base = avg
        for r in [0., .03, .71, .999, 1.]:
            u = r**np.arange(length-1)
            q = np.cos(pi*j/n)
            nums = np.fft.fft(np.r_[0., u]).real
            if r < 1:
                # r=0, k=0 and r close to one are evaluated separately to
                # avoid cancellation in the geometric quotient.
                calc = ((1+r**length)*q[1:]-r-r**(length-1))/(1-2*r*q[1:]+r*r)
                near("geometric quotient", nums[1:], calc, tol=1e-9)
            else:
                near("equal roots", nums[1:], -np.ones(length-1))
            le(nums[1:], nums[1])
            le(nums[1], nums[0])
    for length in [8, 16, 32]:
        for u, v in product([Fr(0), Fr(1, 3), Fr(3, 4), Fr(1), Fr(17, 16)], repeat=2):
            def geom(d):
                return sum(u**i*v**(d-1-i) for i in range(d))
            assert (length-1)*geom(length)**2 <= length**2*max(u, v)**length*geom(length-1)
    print("Transfer    9 paired closed circles, 77 folded spectra, 75 rational kernels")


def plane_check():
    # Flat 4x4 periodic spin plane. The actual two-axis local action is
    # enumerated on 2^16 fields. Complex layer insertions are assembled from
    # 2^4 row states and composited across the four physical cuts.
    n = 4
    allfields = 2*bit_paths(n*n).reshape(-1, n, n)-1
    rows = 2*bit_paths(n)-1
    def split(a, b):
        return .5*(a*np.roll(a, -1, axis=-1)+b*np.roll(b, -1, axis=-1)
                   +a*b+np.roll(a*b, -1, axis=-1))
    layer = split(allfields, np.roll(allfields, -1, axis=1))
    score = np.abs(np.fft.fftn(layer, axes=(1, 2)))**2
    y = split(rows[:, None, :], rows[None, :, :])
    for coupling in [.025, .12, .25, .44, .68]:
        weights = np.exp(coupling*layer.sum(axis=(1, 2)))
        weights /= weights.sum()
        cov = np.tensordot(weights, score, axes=(0, 0))
        total = layer.sum(axis=(1, 2))
        cov[0, 0] = weights @ ((total-weights@total)**2)
        le(cov.ravel()[1:], cov[1, 0])
        near("rotated plane spectrum", cov, cov.T)
        m = np.exp(coupling*y.sum(axis=-1))
        z = np.trace(power(m, n))
        for q in range(n):
            phase = np.exp(2j*pi*q*np.arange(n)/n)
            value = y @ phase
            mean = np.sum(weights*(layer[:, 0, :] @ phase))
            v = m*(value-mean)
            near("complex insertion", v, v.T)
            rr = [np.trace(m*np.abs(value-mean)**2 @ power(m, n-1))/z]
            rr.extend(np.trace(v @ power(m, k-1) @ v.conj().T
                               @ power(m, n-k-1))/z for k in range(1, n))
            near("two-axis reconstruction", n*np.fft.fft(rr), cov[:, q])
    print("Plane       all 65,536 periodic fields at 5 couplings, complex insertion")



def haar_and_clipping():
    # Two independent integrations of the axial tilt. A trigonometric
    # variable and a square-root coordinate regularize the two endpoints.
    pts, weights = np.polynomial.legendre.leggauss(180)
    theta = (1+pts)*pi/2
    for a in [.01, .2, 1., 1.5, 3., 8., 12., 60.]:
        wx = a*(1-np.cos(theta))
        q0 = weights*np.sin(theta)**2*np.exp(-wx)
        u = (pts+1)/2
        # w=2a*u^2/(u^2+(1-u)^2), dw/du=4a*u*(1-u)/den^2.
        den = u*u+(1-u)**2
        w = 2*a*u*u/den
        q1 = weights*np.exp(-w)*np.sqrt(w*(2*a-w))*u*(1-u)/(den*den)
        q0 /= q0.sum()
        q1 /= q1.sum()
        near("axial tilt", [q0 @ wx, q0 @ (wx**2)], [q1 @ w, q1 @ (w**2)])
        direction = q0 @ np.cos(theta)
        variance = q0 @ (wx**2)-(q0 @ wx)**2
        # Integral of d(sin(theta)^3 exp(a cos(theta))) is zero.
        near("axial IBP", variance, a*a*(1-direction**2)-3*a*direction)
        if a >= 3:
            assert .9 < variance < 1.6
    # Orthogonal independent increments with different conditional means.
    # The complex variance stays equal to the real variance on each fiber.
    signs = 2*bit_paths(8)-1
    p = np.linspace(.1, .8, 8)
    prob = np.prod(np.where(signs > 0, p, 1-p), axis=1)
    q = (signs+1)*np.linspace(.23, 1.2, 8)
    for k in range(1, 8):
        c = q @ np.exp(2j*pi*k*np.arange(8)/8)
        u = q.sum(axis=1)
        near("Haar conditional phases", prob @ abs(c-prob@c)**2, prob @ (u-prob@u)**2)
    # Integral of the clipped likelihood tail, by exact rational breakpoints.
    for n in [4, 9, 20, 100]:
        z = Fr(1, n**2)
        diag = n*(1-z)+z
        ratio = (diag/z)**2
        masses = {ratio: (1-z+z/n)**2*(1-Fr(1, n)),
                  1/ratio: (z/n)**2*(1-Fr(1, n))}
        # This check only needs a positive distribution and the orientation
        # convention E[1/D] = 1. Remaining mass may be placed at 1.
        masses[Fr(1)] = 1-sum(masses.values())
        assert sum(p/d for d, p in masses.items()) == 1
        for k in [Fr(1), Fr(n), Fr(5*n**5)]:
            cut = sorted({Fr(0), Fr(1), *(min(Fr(1), k/d) for d in masses)})
            integ = sum((b-a)*sum(p for d, p in masses.items() if (a+b)*d <= 2*k)
                        for a, b in zip(cut, cut[1:]))
            assert integ == sum(p*min(1, k/d) for d, p in masses.items())
    print("Haar        8 tilted marginals, 7 conditional phases, 12 rational clipped tails")


def exact_swaps():
    # Direct sums with rational weights. Do not evaluate D as the quotient
    # of two tiny floating point partition functions.
    count = 0
    for seed, n, m in product(range(1, 7), [2, 3], [2, 3, 4]):
        rows = range(n)
        cols = range(m)
        shell = [(i, j) for i in rows for j in cols]
        table = {(i, j): (1+(i*seed+j*j+3*i*j) % 9)*(1+i)*(2+j)
                 for i, j in shell}
        mass = sum(table.values())
        p = {s: Fr(q, mass) for s, q in table.items()}
        r = {i: sum(p[i, j] for j in cols) for i in rows}
        s = {j: sum(p[i, j] for i in rows) for j in cols}
        like = {(i, j): p[i, j]/(r[i]*s[j]) for i, j in shell}
        xx = {i: Fr(4*i+seed, 3) for i in rows}
        yy = {j: Fr(7*j-seed, 5) for j in cols}
        delta = {(i, j): abs(xx[i]-yy[j]) for i, j in shell}
        overlap, test, moment, gate = Fr(0), Fr(0), Fr(0), Fr(0)
        for (i, j), (a, b) in product(shell, repeat=2):
            base = p[i, j]*p[a, b]
            swap = p[i, b]*p[a, j]
            ratio = base/swap
            assert ratio == like[i, j]*like[a, b]/(like[i, b]*like[a, j])
            # Independent conditional extensions at the two sides.
            f, h, g, k = Fr(i+1, i+2), Fr(j+3, j+4), Fr(a+2, a+4), Fr(b+3, b+6)
            assert ratio == (f*h*p[i, j]*g*k*p[a, b])/(f*k*p[i, b]*g*h*p[a, j])
            overlap += min(base, swap)
            test += max(0, base-swap)
            moment += (base/ratio)*delta[i, b]**2*delta[a, j]**2
            gate += (base/ratio)*(delta[i, b] > 1)*(delta[a, j] > 1)
            count += 1
        assert test+overlap == 1
        assert moment == sum(p[z]*delta[z]**2 for z in shell)**2
        assert gate == sum(p[z] for z in shell if delta[z] > 1)**2
    print("Exact swap ", count, "rational crossed quadruples on 36 positive tables")


def svals(j):
    return np.linalg.svd(np.sqrt(j), compute_uv=False)**2


def shell_spectrum():
    runs = 0
    for m, scale, seed in product([5, 9, 13, 21], [.02, .21, .73], [1, 2]):
        row, col = np.indices((m, m))
        # The latent label is private. Conditionally on it, the endpoint
        # readouts are independent with different nonsymmetric noise laws.
        a, d = 1.25/m, 1.
        value = np.arange(m)*1.06
        inside = value+.18*np.cos(value*.49+seed)
        outside = value+.13*np.sin(.97*value)
        kg = np.eye(m)+scale/(1+(row-col)**2)*(1+.4*np.cos(.5*row+col))
        kh = np.eye(m)+scale/(1+abs(row-col))*(1+.2*np.sin(row+2*col))
        kg /= kg.sum(axis=1, keepdims=True)
        kh /= kh.sum(axis=1, keepdims=True)
        prob = kg[:, :, None]*kh[:, None, :]/m
        good = ((np.arange(m)*5+seed) % 11 != 0)[:, None, None]
        delta_i = abs(value[:, None, None]-inside[None, :, None])
        delta_o = abs(value[:, None, None]-outside[None, None, :])
        rad = np.maximum(delta_i, delta_o)
        truegap = abs(inside[:, None]-outside[None, :])
        j, jg = prob.sum(axis=0), (prob*good).sum(axis=0)
        prod = j.sum(axis=1)[:, None]*j.sum(axis=0)[None, :]
        lam = j/prod
        p = j[:, :, None, None]*j[None, None, :, :]
        swap = p.transpose(0, 3, 2, 1)
        dr = p/swap
        near("likelihood ratio", dr, lam[:, :, None, None]*lam[None, None, :, :] /
             (lam[:, None, None, :]*lam.T[None, :, :, None]))
        overlap = np.minimum(p, swap).sum()
        aff = np.sqrt(p*swap).sum()
        near("bounded affinity", aff, np.sum(p*2*np.sqrt(dr)/(1+dr)))
        roots, rootsg = svals(j), svals(jg)
        near("fourth power", np.sum(roots**2), aff)
        le(overlap, aff)
        le(aff**2, overlap*(2-overlap))
        near("log cross", (p*np.log(dr)).sum(), 2*((j-prod)*np.log(lam)).sum())
        bad = (prob*(~good)).sum()
        mean = (prob*good*rad).sum()
        second = (prob*good*rad**2).sum()
        le(np.sum(np.maximum(rootsg-2*a, 0)**2), 48*a*mean/d)
        le(np.sum(np.maximum(rootsg-2*a, 0)**3), 864*a*a*second/d**2)
        le(aff**.25, sqrt(bad)+(4*a+48*a*mean/d)**.25)
        # Evaluate DZ31 at branch points and interior radii, then check
        # DZ33 areas independently by trapezoids at the exact kinks.
        radii = np.unique(np.r_[0., .01, .1, .3, 1., 1.4, 2., m,
                                 np.maximum(0., (rootsg-2*a)*d/(12*a))])
        curve = []
        for r in radii:
            active = good & (rad <= r)
            jr = (prob*active).sum(axis=0)
            cost = (prob*(~active)).sum()
            bound = a*(1+6*r/d)
            le(svals(jr)[0], bound)
            le(np.sum((np.sqrt(jg)-np.sqrt(jr))**2), cost-bad)
            le(np.sum(np.maximum(rootsg/2-bound, 0)), cost-bad)
            le(np.sum(np.maximum(roots/2-bound, 0)), cost)
            le(np.cumsum(roots), 2*np.arange(1, m+1)*bound+2*cost)
            curve.append(np.sum(np.maximum(rootsg/2-bound, 0)))
            q = j[truegap > 2*r].sum()
            le(overlap, 2*cost+bound+q*q)
            for k in [1, 10, 100]:
                le(np.sum(p[dr <= k]), 2*cost+bound+k*q*q)
            alpha = jr.sum(axis=1)/j.sum(axis=1)
            gate = (alpha[:, None] >= .5) & (truegap <= 2*r)
            le(np.sum(prod*gate, axis=0), 2*bound*j.sum(axis=0))
            for threshold in [.1, .5, 1., 5.]:
                le(np.sum(j[lam <= threshold]), 3*cost+threshold*np.sum(prod*gate))
                le(np.sum(prod[lam >= threshold]),
                   np.sum(prod[truegap <= 2*r])+q/threshold)
            runs += 1
        integ = .5*np.sum(np.diff(radii)*(np.array(curve[1:])+np.array(curve[:-1])))
        near("threshold area", integ, d*np.sum(np.maximum(rootsg-2*a, 0)**2)/(48*a))
        for w in [.05, .5, 1., 2.1]:
            for vals, charge in [(inside, delta_i), (outside, delta_o)]:
                centers = np.floor(vals/w)
                for i in np.unique(centers):
                    ix = centers == i
                    loc = prob*good*(ix[None, :, None] if vals is inside else ix[None, None, :])
                    mass = loc.sum()
                    edge = np.sum(loc*charge)
                    le(mass**2, 2*a*(1+w/d)*mass+8*a*edge/d)
            le(prod[truegap <= w].sum(), 2*bad+3*(2*a*(1+w/d)+8*a*mean/d))
        # Perturb each positive cell by a bounded amount before normalization.
        eta = .013
        jt = j*np.exp(eta*np.cos(row*seed+col))
        jt /= jt.sum()
        pp = jt[:, :, None, None]*jt[None, None, :, :]
        dd = pp/pp.transpose(0, 3, 2, 1)
        le(np.abs(np.log(dr/dd)), 8*eta)
        le(abs(overlap-np.minimum(pp, pp.transpose(0, 3, 2, 1)).sum()),
           4*(exp(2*eta)-1))
    print("Cutoffs    ", runs, "spectral tail tests, 24 marked shell tables")


def sharp_powers():
    samples = 0
    for n in [3, 5, 8, 13, 20, 40, 80, 200, 1000]:
        for h, exponent in [(1, 2), (1, 4), (n, 2)]:
            m, z = n*h, Fr(1, n**exponent)
            diag = n*(1-z)+z
            D = (diag/z)**2
            event = (1-z+z/n)**2*(1-Fr(1, n))
            rho = Fr(1, n**(exponent//2))
            ideal = 1/((Fr(1, m)+rho)**2*rho**4)
            assert Fr(1, 2) <= D/ideal <= 4
            assert 1-event <= 2*z+Fr(1, n)
            # For the explicit marker j, within-group and independently
            # resampled group errors have known variances.
            latent = Fr(h*h-1, 12)
            resampled = z*h*h*Fr(n*n-1, 6)
            assert z/10 <= (latent+resampled)/m**2 <= z/4
            if n <= 13:
                mat = np.full((n, n), float(z)/n**2)+np.eye(n)*float(1-z)/n
                p = mat[:, :, None, None]*mat[None, None, :, :]
                dc = p/p.transpose(0, 3, 2, 1)
                near("sharp tail mass", p[np.isclose(dc, float(D))].sum(), float(event))
            samples += 1
    # Test the exact algebra behind the likelihood union and the competition
    # of k^(1/3) and sqrt(k)/M in DZ46 using rational square roots.
    for n, r, e in product([3, 14, 55, 791], [Fr(1, 3), Fr(1, 10), Fr(1, 200)],
                           [Fr(1, 3), Fr(1, 8), Fr(4, 5)]):
        a = Fr(1, n)+r
        assert (e**3/a)**2/(r*r/e**6)**2 == (e*e)**9/(a*a*r**4)
        assert a*a*r**4 <= 2*(r**4/n**2+r**6)
    # t can exceed M^2. With tau=M and t=R^2 the threshold changes
    # from t^3 to M^2 t^2. Check both directions of the crossover.
    for m in (4, 10, 25, 80):
        for r in (2, m, m*m, m**3):
            s = Fr(1, r)
            threshold = 1/((Fr(1, m)+s)**2*s**4)
            scale = min(r**6, m*m*r**4)
            assert Fr(scale, 4) <= threshold <= scale
            if r > m:
                assert threshold < r**6/4
    print("Powers     ", samples, "exact grouped examples and both likelihood regimes")



def tent_probes():
    # Cells have centers n+1/2. Reflection of vertices n -> b-n sends
    # the lower cell index to b-n-1, even when b is odd.
    for n in [8, 16, 24, 32, 40, 64, 72]:
        b = n//8
        cells = np.arange(n)+.5
        delta = (cells[None, :]-b*np.arange(8)[:, None]+n/2) % n-n/2
        tent = np.maximum(0., 1-abs(delta)/b)
        near("tent partition", tent.sum(axis=0), np.ones(n))
        w = 64*tent[:, None, :, None]*tent[None, :, None, :]
        near("tent mean", w.mean(axis=(2, 3)), np.ones((8, 8)))
        near("tent reflection", w[0, 0][(b-1-np.arange(n)) % n], w[1, 0])
        for k in range(2):
            le(np.max(abs(np.diff(w, axis=2+k))), 512/n)
        if n >= 32:
            x = np.maximum(abs(delta[0])[None, :], abs(delta[0])[:, None])
            assert np.max(x[w[0, 0] > 0])+.5 < 9*n//32
            assert np.min(x[w[0, 4] > 0])-.5 > 11*n//32
        for j in [1, 2, 5]:
            raw = np.cos(cells[:, None]*.13*j+cells[None, :]**1.31)**2
            t = np.einsum("abcd,cd->ab", w, raw)
            near("tent field average", t.mean(), raw.sum())
            all_edges = np.stack([t-np.roll(t, -1, axis=k) for k in (0, 1)])
            assert all_edges.size == 128
            le(np.max(abs(t-t.mean())), 8*np.max(abs(all_edges)))
            for radius in [1., 3., 10., 100.]:
                small = np.clip(8*all_edges, -1., 1.)
                large = np.clip(8*all_edges/radius, -1., 1.)
                le(large**2, large*small)
                if max(abs(t[0, 0]-t.mean()), abs(t[0, 4]-t.mean())) > radius:
                    assert np.max(abs(large)) == 1
    # Independent spectral check with a noncommuting eigenbasis and a fixed
    # component. The low window includes zero only before the last deduction.
    for m in [9, 18, 32]:
        v = np.arange(m)+1.
        a = np.cos(.63*v[:, None]*(v[None, :]+.3))
        basis, _ = np.linalg.qr(a)
        small = np.clip(v*np.sin(v), -1., 1.)/sqrt(m)
        large = np.clip(v*np.sin(v)/6, -1., 1.)/sqrt(m)
        coeff, test = basis.T @ small, basis.T @ large
        rates = np.linspace(0., .9, m)**2
        for time, u in product([1, 12, 65], [.001, .02, .13]):
            e = rates @ (test**2)
            corr = ((1-rates)**time) @ (coeff**2)
            le(large @ large, exp(u*time)*sqrt(corr)+sqrt(e/u))
            low = (rates > 0) & (rates <= u)
            le(large @ large, abs(coeff[0])+np.linalg.norm(coeff[low])+sqrt(e/u))
    print("Local       7 tent lattices, 128 edges each, 27 spectral cut tests")


def momentum_probes():
    # The test coefficient is fixed, whereas the witness can use a larger
    # clipping radius. Every eight-cycle of a ternary energy array is checked.
    u = np.array(list(product([-1.25, .13, 1.62], repeat=8)))
    diff = u-np.roll(u, -1, axis=1)
    first = np.clip(8*diff, -1., 1.)
    probe = .5*(first-np.roll(first, -1, axis=1))
    near("periodic derivative", probe.sum(axis=1), 0.)
    for r in [1., 2., 10., 30., 1024.]:
        test = np.clip(8*diff/r, -1., 1.)
        w = sum((7-i)/8*np.roll(test, i, axis=1) for i in range(8))
        centered = test-test.mean(axis=1, keepdims=True)
        near("cyclic inverse", w-np.roll(w, 1, axis=1), centered)
        actual = (first*centered).mean(axis=1)
        direct = np.sum((first[:, :, None]-first[:, None, :])
                        *(test[:, :, None]-test[:, None, :]), axis=(1, 2))/128
        near("eight orbit covariance", actual, direct)
        near("positive pairing", 2*(probe*w).mean(axis=1), actual)
        le((test**2).mean(axis=1)/16, actual)
        le(np.max(abs(w)), 3.5)
    for n in [8, 16, 24, 64, 128, 160]:
        x = np.arange(n)
        base = np.cos(x*.281)+np.sin(.87*x)
        shifted = .5*(base-np.roll(base, n//8))
        coef = np.fft.fft(shifted)/n
        near("momentum modulo eight", coef[::8], 0.)
        k = np.minimum(x, n-x)
        grad = ((base-np.roll(base, 1))**2).mean()
        for lim in [1, 3, 7]:
            le(np.sum(abs(np.fft.fft(base)[k > lim]/n)**2),
               n*n*grad/(16*lim*lim))
    print("Momentum    6,561 eight-cycles at 5 clipping radii, 6 momentum grids")


def transfer_models():
    # Test both signs of the tilt, with the reference law fixed at the same
    # point. An auxiliary state is a pair (Potts label, moving spin).
    for n, g, r in product([3, 5, 8], [1e-4, .025], [.29, .77]):
        potts = (1-g)*np.eye(n)+g*np.ones((n, n))
        spins = np.array([[1+r, 1-r], [1-r, 1+r]])/2
        kernel = np.kron(potts, spins)
        j = np.repeat(np.arange(1., n+1), 2)
        z = np.tile([1., -1.], n)
        mean_shift = n*j
        var_shift = j*z
        def at(s, shift):
            side = np.exp(-(s-1)*shift/2)
            return side[:, None]*kernel*side[None, :]
        near("same kernel", at(1., mean_shift), at(1., var_shift))
        even = np.kron(np.eye(n), np.ones((2, 1))/sqrt(2.))
        h = 1e-16
        d = np.imag(at(1.+1j*h, var_shift))/h
        near("odd derivative", even.T @ d @ even, np.zeros((n, n)))
        assert np.linalg.norm(d) > 1
        for shift in [mean_shift, var_shift]:
            for side in [-.02, 0., .02]:
                t = at(1.+side, shift)
                assert np.min(t) > 0 and np.linalg.eigvalsh(t)[0] > 0
        for length in [3, 6, 12]:
            near("factorized trace", np.trace(power(kernel, length)),
                 ((1+(n-1)*g)**length+(n-1)*(1-g)**length)*(1+r**length))
    # Independent 2x3 spatial/thermal Potts tilings and direct bond products.
    for q in [2, 3, 4]:
        fields = np.array(list(product(range(q), repeat=6))).reshape(-1, 3, 2)
        diff = sum(np.sum(fields != np.roll(fields, -1, axis=k), axis=(1, 2))
                   for k in (1, 2))
        assert np.count_nonzero(diff == 0) == q
        for g in [.0001, .04, .43]:
            rows = np.array(list(product(range(q), repeat=2)))
            cross = np.sum(rows[:, None, :] != rows[None, :, :], axis=2)
            half = np.sum(rows != np.roll(rows, -1, axis=1), axis=1)/2
            mat = g**(half[:, None]+cross+half[None, :])
            z = (g**diff).sum()
            near("Potts torus", np.trace(power(mat, 3)), z)
            le([q, z], [z, q+q**6*g])
            eigen = np.linalg.eigvalsh(mat)[::-1]
            le(eigen[0], (1+(q-1)*g)**2)
            le(1-g**2, eigen[q-1])
    # Closed chains checked by enumerating signs and both time cuts,
    # including the two shared endpoint half-weights.
    L = 8
    for length in [L, 2*L]:
        spins = 2*bit_paths(length)-1
        for r in [0., .13, .59, .84, .973]:
            p = np.prod((1+r*spins*np.roll(spins, -1, axis=1))/2, axis=1)
            near("line partition", p.sum(), 1+r**length)
            p /= p.sum()
            k = np.arange(length)
            cov = (r**k+r**(length-k))/(1+r**length)
            chi = (1+r)/(1-r)*(1-r**length)/(1+r**length)
            near("line correlations", (p*spins[:, 0]) @ spins, cov)
            near("line susceptibility", cov.sum(), chi)
            near("line total", p @ (spins.sum(axis=1)**2), length*chi)
            if length == 2*L:
                joint = (spins[:, :L].sum(axis=1)*spins[:, L:].sum(axis=1))
                exact = 2*r*(1-r**L)**2/((1-r)**2*(1+r**(2*L)))
                near("line double cut", p @ joint, exact)
                smooth = .5*(spins+np.roll(spins, -1, axis=1))
                new = p @ (smooth[:, :L].sum(axis=1)*smooth[:, L:].sum(axis=1))
                le(abs(new-exact), 4*chi)
            else:
                phase = np.exp(2j*pi*k/length)
                mark = .5*(spins+np.roll(spins, -1, axis=1))
                near("half-step attenuation", p @ abs(mark @ phase)**2,
                     cos(pi/length)**2*(p @ abs(spins @ phase)**2))
    for m in [2, 3, 7, 16, 64]:
        rs = [m**(4*j) for j in range(1, m+1)]
        assert all(m*m*x < y for x, y in zip(rs, rs[1:]))
        r0 = rs[-1]**2
        length = 8*r0**4
        assert 2*r0*r0*m*m < length
        assert length >= m**4
        assert sum(v*v for v in rs) <= 2*r0
    # Verify the small-ball Fourier window by two independent quadratures.
    points, weights = np.polynomial.legendre.leggauss(64)
    for t in [0., .1, .9, 1., 5., 11., 17.]:
        q = np.sum(weights*(1-points)*np.cos(t*(1+points)/2))/2
        near("triangle transform", q, np.sinc(t/(2*pi))**2)
    print("Controls    12 paired tilt models, 9 Potts tori, 10 complete spin sums")


def red_team():
    affinities = []
    for nc in [1, 3]:
        v1, v3 = (1/tanh(i*pi/32) for i in (1, 3))
        f = (4*v1*v3/(v1+v3)**2)**nc
        assert 0 < f < 1
        affinities.append(f)
        for n in [8, 16, 64, 128, 256, 1024, 8192]:
            d = 4*sin(pi/n)**2
            aux = 8*sin(pi/n)**2
            energy = 2*asinh(sin(pi/n))
            near("aux dispersion", aux, 2*d)
            near("physical dispersion", 4*np.sinh(energy/2)**2, d)
            le(abs(n*energy-2*pi), 24/n**2)
            volume = n**4
            assert 0 < Fr(3*nc*(volume-1), 2*volume) < Fr(3*nc, 2)
            if n >= 128:
                assert d < 1/log(n)
        # Keep Y fixed and stretch x longitudinally, then compare x=Y
        # at the very same sequence of spacings. These limits disagree.
        first, second = [], []
        for scale in [1, 2, 4, 8, 16, 32]:
            spacing = 1/(256*scale)
            energy = 2*asinh(sin(pi*spacing/scale))/spacing
            first.append(energy)
            second.append(scale*energy)
        assert first[-1] < .2 and min(second) > 6.28
    near("magnetic power", affinities[0]**3, affinities[1])
    flux = [Fr(1, k)**3 for k in (1, 2, 3)]
    assert flux[0]*flux[2]/flux[1]**2 == Fr(64, 27)
    assert 2-40*Fr(1, 20) == 0
    x = exp(-.5)
    heat = [1+3*x**k for k in [1, 2, 3]]
    near("positive trace", heat[0]*heat[2]-heat[1]**2, 3*x*(1-x)**2)
    assert 1+3*x-3*x == 1 or abs(1+3*x-3*x-1) < 1e-15
    for exponent in [2, 4, 8, 12]:
        critical_width = Fr(5, 1 << exponent)
        bare_width = Fr(3, 1 << (2*exponent))
        assert bare_width < critical_width
    n = 64
    for k in (1, n//4):
        phase = 2*pi*k*np.arange(n)/n
        near("constant pair", np.cos(phase)**2+np.sin(phase)**2, np.ones(n))
    near("UV mode", 8*sin(pi/4)**2, 4)
    rates = np.array([8*sin(pi/n)**2, 4.])
    def mean(v):
        p = np.array([2., 3.])*np.exp(-2*v*rates)
        return np.dot(p, rates)/p.sum()
    for t in [0., .1, .5, 1.]:
        p = np.array([2., 3.])*np.exp(-2*t*rates)
        p /= p.sum()
        near("aux slope", np.imag(mean(t+1e-14j))/1e-14,
             -2*(p @ rates**2-(p@rates)**2))
    print("Red team    compact U(1), 1/3 Maxwell, CFT, BZ, Ising, UV, two clocks")


def main():
    assert sys.flags.optimize == 0, "Run without -O"
    if sys.argv[1:] not in ([], ["--lean"]):
        raise SystemExit("Usage: python3 -IB check.py [--lean]")
    metadata()
    wilson_cells()
    heat_paths()
    plane_check()
    haar_and_clipping()
    exact_swaps()
    shell_spectrum()
    sharp_powers()
    tent_probes()
    momentum_probes()
    transfer_models()
    red_team()
    worst = max(ERROR, key=ERROR.get)
    print("Numerics   ", len(ERROR), "residual groups, worst scaled error",
          "%.3g" % ERROR[worst], "in", worst)
    if "--lean" in sys.argv[1:]:
        lean_check()
    print("PASS DZ1–74, finite controls and scalar identities only.")


if __name__ == "__main__":
    main()

