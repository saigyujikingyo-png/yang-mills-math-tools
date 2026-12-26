"""NK210. Finite identities, deterministic quadrature and tests. No gauge chain."""
import argparse
import itertools
import os
from fractions import Fraction as F
from pathlib import Path
import re
import subprocess

for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[name] = "1"

import numpy as np

HERE = Path(__file__).resolve().parent


def files():
    doc = (HERE / "README.md").read_text()
    tags = re.findall(r"\\tag\{NK(\d+)\}", doc)
    assert tags == list(map(str, range(1, 53))), tags
    assert doc.count(r'\[') == doc.count(r'\]') == len(tags)
    assert doc.count(r'\(') == doc.count(r'\)')
    assert doc.count('{') == doc.count('}')
    assert all(ord(c) >= 32 or c == "\n" for c in doc)
    assert not re.search(r"^m ", doc, re.M)

    links = re.findall(r"\[[^\]]+\]\(([^)]+)\)", doc)
    assert "../physical-readout210/INPUT.md" in links
    for link in links:
        assert (HERE / link).is_file(), link
    print("NK tags", len(tags), "local links", len(links))


def audit():
    core = HERE.parents[3] / "VerifiedCore"
    release = (core / "lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    libs = sorted((core / ".lake/packages").glob("*/.lake/build/lib/lean"))
    assert libs, "Mathlib cache missing"
    path = HERE / "Audit.lean"
    src = path.read_text()
    decls = re.findall(r"^theorem (\w+)", src, re.M)
    assert len(set(decls)) == len(decls) == 52
    assert re.findall(r"^#print axioms (\w+)", src, re.M) == decls
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    proc = subprocess.run(["elan", "run", release, "lean", "-j2",
                           "-DwarningAsError=true", str(path)],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, env=env)
    print(proc.stdout, end="")
    proc.check_returncode()
    ax = re.findall(r"'Layer210\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    ax.extend((s, "") for s in re.findall(
        r"'Layer210\.(\w+)' does not depend on any axioms", proc.stdout))
    assert sorted(k for k, _ in ax) == sorted(decls)
    assert all(not a or set(a.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, a in ax)
    print("Lean", release, "checked", len(ax))


def close(a, b, tol=2.e-9):
    err = np.max(np.abs(np.asarray(a) - np.asarray(b)))
    assert err < tol, (err, tol)
    return err


def unit(rng, *shape):
    x = rng.normal(size=(*shape, 4))
    return x / np.linalg.norm(x, axis=-1, keepdims=True)


def mul(x, y):
    a, c = x[..., :1], x[..., 1:]
    b, d = y[..., :1], y[..., 1:]
    return np.concatenate((a*b - (c*d).sum(-1, keepdims=True),
                            a*d + b*c + np.cross(c, d)), axis=-1)


def imag(x):
    return np.concatenate((np.zeros_like(x[..., :1]), x), axis=-1)


def inv(x):
    return x*np.array([1., -1., -1., -1.])


def prodq(x):
    return mul(mul(x[..., 0, :], x[..., 1, :]),
               mul(x[..., 2, :], x[..., 3, :]))


E4 = np.eye(4)
T4 = prodq(E4[np.indices((4,)*4).transpose(1, 2, 3, 4, 0)])[..., 0]
ROT = np.stack([mul(e, E4).T for e in E4[1:]] +
               [-mul(E4, e).T for e in E4[1:]])
close(np.einsum('kij,lij->kl', ROT, ROT), 4*np.eye(6))


def patch():
    # Signed links in an actual three-dimensional nearest-neighbour patch.
    def edge(base, d):
        return (*map(int, base), d)

    def face(base, i, j):
        b = np.array(base)
        v = np.eye(3, dtype=int)
        return [(edge(b, i), 1), (edge(b+v[i], j), 1),
                (edge(b+v[j], i), -1), (edge(b, j), -1)]

    p = face((0, 0, 0), 0, 1)
    orient = dict(p)
    faces = []
    for b in itertools.product(range(-1, 2), repeat=3):
        for i, j in itertools.combinations(range(3), 2):
            f = face(b, i, j)
            if any(e in orient for e, _ in f):
                faces.append(f)
    assert len(faces) == 13
    faces = [p] + [f for f in faces if f != p]
    links = list(orient)
    tensors = []
    for f in faces:
        t = T4.copy()
        for j, (e, sign) in enumerate(f):
            if e not in links:
                links.append(e)
            if sign != orient.get(e, 1):
                t = np.moveaxis(inv(np.moveaxis(t, j, -1)), -1, j)
        tensors.append((tuple(links.index(e) for e, _ in f), t))
    pairs = [tuple(sorted(e)) for f, _ in tensors for e in itertools.combinations(f, 2)]
    assert len(set(pairs)) == len(pairs)
    return len(links), tensors


def quadrature(c, eps):
    # The identities hold also for finite symmetric measures of full Gram rank.
    x, w = np.polynomial.legendre.leggauss(5)
    t = np.array(list(itertools.product(x, repeat=3)))
    w = np.prod(list(itertools.product(w/2, repeat=3)), axis=1)
    z = t*eps
    arg = np.c_[np.sqrt(1-(z*z).sum(1)), z]
    q = mul(c[:, None], arg[None, :])
    mean = np.einsum("ijk,j->ik", q, w)
    # Work in the local normal frame to avoid subtraction in the radial variance.
    a0 = -(z*z).sum(1)/(1+arg[:, 0])
    centered = np.column_stack([a0-w@a0, z])
    dual = mul(c[:, None], centered / (w @ (centered*centered)))
    dual -= np.einsum("ila,l->ia", dual, w)[:, None]
    close(np.einsum("ija,ijb,j->iab", dual, q, w), E4, 1.e-9)
    close(np.einsum("ija,j->ia", dual, w), 0., 1.e-9)
    alpha = arg[:, 0] @ w
    close(mean, alpha*c)
    # The scaled quadratic frame stays well conditioned as eps -> 0.
    n = (t*t).sum(1)/(1+arg[:, 0])
    basis = np.column_stack([np.ones(len(t)), t] +
                            [t[:, i]*t[:, j] for i in range(3) for j in range(i, 3)]
                            + [t*n[:, None], n*n])
    gram = basis.T @ (w[:, None]*basis)
    assert np.linalg.eigvalsh(gram)[0] > 1.e-4
    return w, q, mean, dual, alpha


def bilinear(tensor, ids, i, j, other):
    # Returns M such that the plaquette contribution is q_i^T M q_j.
    a, b = ids.index(i), ids.index(j)
    u, v = [k for k in range(4) if k not in (a, b)]
    return np.einsum("abcd,c,d->ab", tensor.transpose(a, b, u, v),
                     other[ids[u]], other[ids[v]])


def pair_matrix(face, i, j, means, a_mean):
    # Separate the two terms containing the varied velocities and the other two.
    ids, t = face
    m = bilinear(t, ids, i, j, means)
    n = np.zeros_like(m)
    for k in ids:
        if k not in (i, j):
            changed = means.copy()
            changed[k] = a_mean[k]
            n += bilinear(t, ids, i, j, changed)
    return m, n


def moments(w, q, dual, field):
    return (np.einsum("ila,l->ia", field, w),
            np.einsum("ila,ilb,l->iab", field, dual, w))


def velocity(rng, q):
    # Arbitrary one-link feedback, including a quadratic term before projection.
    count = len(q)
    b, d, g = rng.normal(size=(3, count, 4))
    a = rng.normal(size=(count, 4, 4))
    z = np.einsum("ila,ia->il", q, d)
    raw = b[:, None]+q@a.transpose(0, 2, 1)+z[..., None]**2*g[:, None]
    J = a[:, None]+2*np.einsum("il,ia,ib->ilab", z, g, d)
    dot = (raw*q).sum(-1)
    field = raw-q*dot[..., None]
    jac = (J-dot[..., None, None]*E4-
           np.einsum("ila,ilb->ilab", q,
                     raw+np.einsum("ilab,ila->ilb", J, q)))
    div = np.trace(jac, axis1=-2, axis2=-1)-np.einsum("ila,ilab,ilb->il", q, jac, q)
    check = np.trace(J, axis1=-2, axis2=-1)-np.einsum("ila,ilab,ilb->il", q, J, q)-3*dot
    close(div, check)
    return field, jac, div


def recover(rng, faces, q, w, mean, dual, alpha, field, jac):
    # Compute the mixed q_i / U_j statistic by tensor contraction, then solve
    # the tangent quadratic using only the recovered non-affine part.
    count = len(q)
    m, a = moments(w, q, dual, field)
    shifts, skews, rates = [], [], []
    errors = []
    for i in range(count):
        face = next(f for f in faces if i in f[0])
        j = next(k for k in face[0] if k != i and k < 4)
        O, mixed = pair_matrix(face, i, j, mean, m)
        # Any term lost from the other faces and the nuisance is affine here.
        val = field[i] @ O + q[i] @ (O @ a[j] + mixed)
        val += rng.normal(size=4)+q[i] @ rng.normal(size=(4, 4))
        B = val.T @ (w[:, None]*dual[i])
        rhs = val - w@val - (q[i]-mean[i])@B.T
        errors.append(close(O @ O.T, alpha**4*E4))
        rem = rhs @ O.T / alpha**4
        sym_idx = list(itertools.combinations_with_replacement(range(4), 2))
        basis = np.column_stack([q[i]] + [
            (1 if k == h else 2)*q[i, :, k]*q[i, :, h] for k, h in sym_idx])
        coeff = np.linalg.lstsq(basis*np.sqrt(w[:, None]),
                                -(q[i]*rem).sum(1)*np.sqrt(w), rcond=None)[0]
        S = np.zeros((4, 4))
        for (h, k), u in zip(sym_idx, coeff[4:]):
            S[h, k] = S[k, h] = u
        shifts.append(rem+coeff[:4]+q[i]@S)
        skews.append(a[i]-S)
        # Compare the recovered polynomial derivative to the full Jacobian.
        k_jac = jac[i]-a[i]+S
        rates.append(np.trace(k_jac, axis1=-2, axis2=-1)
                     - np.einsum("ia,iab,ib->i", q[i], k_jac, q[i]))
    skews = np.array(skews)
    shifts = np.array(shifts)
    errors.append(close(shifts+q@skews.transpose(0, 2, 1), field, 3.e-6))
    errors.append(close(skews+skews.transpose(0, 2, 1), 0., 3.e-6))
    return shifts, skews, np.array(rates), max(errors)


def corner_matrix(t, centers):
    # Each cyclic shift gauges the three first centres to identity.
    result = np.zeros((4, 3))
    for shift in range(4):
        ids = [(shift+k) % 4 for k in range(4)]
        frames = [E4[0]]
        for k in ids:
            frames.append(mul(frames[-1], centers[k]))
        rot = [mul(mul(frames[j], E4), inv(frames[j+1])).T for j in range(3)]
        diff = rot[0] @ (t[ids[0], ids[2]] @ rot[2].T -
                         t[ids[0], ids[1]] @ rot[1].T)
        H = frames[-1]
        ops = np.stack([mul(E4[:, None], mul(
            imag(2*np.cross(e, E4[1:, 1:])), H))[..., 0] for e in E4[1:, 1:]])
        close(np.einsum("aij,bij->ab", ops, ops), 8*np.eye(3))
        d = np.einsum("aij,ij->a", ops, diff[:, 1:])/8
        result[ids[2]] = mul(mul(inv(frames[2]), imag(d)), frames[2])[1:]
    return result


def ring_data(h, beta):
    grad = []
    val = np.sqrt(beta)
    z = h/2
    for i in range(4):
        m = np.repeat(z[None], 4, axis=0)
        m[:, i] = E4
        grad.append(val/2*(prodq(m)[:, 1:]@prodq(z)[1:]))
    return beta/2*np.sum(prodq(z)[1:]**2), np.array(grad)


def layer(rng):
    count, faces = patch()
    worst, angles, ward, negative = [], [], [], []
    for trial in range(36):
        beta = (1, 1.5, 2, 3, 4, 6)[trial % 6]
        eps = 1/(8*np.sqrt(1+beta))
        centers = unit(rng, count)
        if trial % 3:
            centers[3] = mul(inv(mul(mul(centers[0], centers[1]), centers[2])),
                             E4[1] if trial % 3 == 1 else -E4[0])
        w, q, mean, dual, alpha = quadrature(centers, eps)
        field, jac, div = velocity(rng, q)
        shift, skew, rates, err = recover(rng, faces, q, w, mean, dual, alpha, field, jac)
        worst.append(err)
        a = field-shift
        m, A = moments(w, q, dual, a)
        u, y = unit(rng, 4), unit(rng, 4)
        v, b = rng.normal(size=(2, 4, 4))
        v -= u*(u*v).sum(1, keepdims=True)
        b -= y*(y*b).sum(1, keepdims=True)
        h = u+y
        first = np.einsum("ilb,ib->il", q[:4], v+b)
        first += np.einsum("ilb,ib->il", a[:4], h)+(div[:4]-rates[:4])/beta
        first = np.einsum("ila,il,l->ia", dual[:4], first, w)
        table = {}
        correction = np.zeros((4, 4))
        for face in faces:
            ids, t = face
            for e in ids:
                if e >= 4:
                    continue
                for f in ids:
                    if f == e:
                        continue
                    O, N = pair_matrix(face, e, f, mean, m)
                    table[e, f] = A[e].T @ O + O @ A[f] + N
                j = next(k for k in ids if k != e)
                O, N = pair_matrix(face, e, j, mean, m)
                first[e] += A[e].T @ O @ mean[j] + O@m[j]+N@mean[j]
                correction[e] += table[e, j] @ mean[j]
        ell = first-correction
        axes = np.einsum("eij,kij->ek", skew[:4], ROT)/4
        d = axes[:, :3]-np.roll(axes[:, 3:], 1, axis=0)
        d_hat = corner_matrix({k: t/alpha**2 for k, t in table.items()}, centers)
        angles.append(close(d_hat, d, 5.e-6))
        angles.append(close(ell, v+b-np.einsum("eij,ej->ei", skew[:4], h), 5.e-6))
        _, L = ring_data(h, beta)
        corrected = ell+mul(imag(d_hat), h)
        ward.append(close((L*corrected).sum(), (L*(v+b)).sum(), 5.e-6))
        negative.append(abs((L*(ell-v-b)).sum()))
        trial_dir = rng.normal(size=(4, 4))
        dt = 1.e-5
        diff = (ring_data(h+dt*trial_dir, beta)[0]-ring_data(h-dt*trial_dir, beta)[0])/(2*dt)
        ward.append(close(diff/np.sqrt(beta), (L*trial_dir).sum(), 1.e-8))
    assert max(negative) > .02
    print("patch", count, "links", len(faces), "faces, 36 trials, nonlinear/skew",
          max(worst), "mixed/axis", max(angles), "Ward", max(ward),
          "omit corner term", max(negative))


def exact():
    # Product-coordinate telescoping with an exact probability vector.
    cases = 0
    for dim in (2, 3, 4, 5):
        for seed in range(12):
            r = np.array([F(1+seed, 6+2*seed), F(2, 6+2*seed),
                          F(3+seed, 6+2*seed)])
            assert r.sum() == 1
            k = np.array([F((17*j*j+seed*j+1) % 13, 1+seed)
                          for j in range(3**dim)]).reshape((3,)*dim)
            k.flat[0] -= k.sum()
            s, total = k.copy(), np.zeros_like(k)
            for i in range(dim):
                shape = [1]*dim
                shape[i] = 3
                new = r.reshape(shape)*s.sum(i, keepdims=True)
                part = s-new
                flux = np.cumsum(part, axis=i)
                assert (np.take(flux, -1, axis=i) == 0).all()
                total += flux - np.roll(flux, 1, axis=i)
                s = new
            assert (total == k).all() and (s == 0).all()
            cases += 1
    for a, b, z in itertools.product(range(-8, 9), range(-5, 6), range(1, 7)):
        t = F(a+b, z)
        assert a+b-z*t == 0 and 2*a*t-z*t*t == F(a*a-b*b, z)
        cases += 1
    print("exact telescoping and projection cases", cases)


def mirror(rng):
    # The q-dependent part of log density on the entire NK4 patch.  Its
    # self-couplings use all 13 interior faces, the other contacts are frozen.
    n, faces = patch()
    errors, ratios = [], []
    k = 0
    for beta in (1, 3, 10, 33, 100, 333, 1000):
        c = unit(rng, n)
        ext = unit(rng, n)+unit(rng, n)
        eps = 1/(8*np.sqrt(1+beta))
        disp = rng.uniform(-1, 1, (48, n, 3))*eps
        q = mul(c, np.concatenate([np.sqrt(1-(disp**2).sum(-1, keepdims=True)),
                                    disp], axis=-1))
        rev = mul(mul(c, inv(q)), c)
        errors.append(close(mul(mul(c, inv(rev)), c), q))

        def val(x):
            out = (x*ext).sum((-1, -2))
            for ids, T in faces:
                out += np.einsum("abcd,...a,...b,...c,...d->...",
                                 T, *(x[..., i, :] for i in ids))
            return beta*out

        diff = 2*val(c)-val(q)-val(rev)
        r2 = (np.arcsin(np.linalg.norm(disp, axis=-1))**2).sum(-1)
        ratios.extend(abs(diff)/(beta*r2))
        # The full four-dimensional Hessian has row sum at most 24.
        assert np.all(abs(diff) <= 24*beta*r2)
        k += len(q)
    print("interior Wilson faces, mirror cases", k, "max Hessian quotient",
          max(ratios), "involution", max(errors))


def weighted(rng):
    # A finite companion to NK23-34. It checks the weight ratio, divergence,
    # orthogonality and costs. The arrays are test measures, not Wilson samples.
    X = np.vstack([E4, -E4])
    grid = np.array(list(itertools.product(range(8), repeat=4)))
    Q = X[grid]
    flat = Q.reshape(-1, 16)
    count = len(grid)
    errors, wrong = [], []
    for run in range(12):
        h = unit(rng, 4)+unit(rng, 4)
        beta = (.4, .7, 1.)[run % 3]
        density = np.exp(beta*((Q*h).sum((1, 2))+prodq(Q)[:, 0]))
        p = density/density.sum()
        # A zero-row-sum dual test on the four discretised link slots.
        K = flat*4/count
        Z = K/p[:, None]/np.sqrt(beta)
        errors.append(close(np.sqrt(beta)*flat.T@(p[:, None]*Z), np.eye(16)))
        errors.append(close(p@Z, 0.))
        wrong.append(np.linalg.norm(np.sqrt(beta)*flat.T@(p[:, None]*K)-np.eye(16)))
        M = Z.T@(p[:, None]*Z)
        assert np.linalg.eigvalsh(M).min() >= 1/(4*beta)-1.e-12
        v, l = rng.normal(size=(2, 16))
        C = np.sqrt(beta)*(flat-p@flat)@v
        errors.append(close(C@(p[:, None]*Z), v))
        t = np.linalg.solve(M, v)
        reduced = C-Z@t
        errors.append(close(reduced@(p[:, None]*Z), 0.))
        errors.append(close((C*C-reduced*reduced)@p, v@t))
        # A disjoint second group is not needed for the local orthogonality.
        # The weighted incidence adjoint is evaluated on four periodic grids.
        start = (K@l).reshape((8,)*4)
        recon = start*0
        state = start.copy()
        for j in range(4):
            projected = np.repeat(state.mean(j, keepdims=True), 8, axis=j)
            current = np.cumsum(projected-state, axis=j)
            recon += np.roll(current, 1, axis=j)-current
            state = projected
        errors.append(close(recon.ravel()/(np.sqrt(beta)*p), Z@l, 1.e-8))
    print("weighted finite adjoint, 12 measures of", count, "points",
          "max error", max(errors), "omit density ratio", min(wrong))


def gaussian():
    errs, vals = [], []
    for n in (5, 8, 12, 18, 32):
        d = 4*np.sin(np.pi*np.arange(n)/n)**2
        x, y, z = np.meshgrid(d, d, d, indexing="ij")
        s = x+y+z
        p = np.array([np.divide(x+y, s+a, where=(s+a)>0, out=np.zeros_like(s))
                      for a in d])
        coeff = np.fft.fft(p.mean((1, 2, 3))).real[:3]/n
        gamma = np.arccosh(1+s/2)
        norm = np.sqrt(s*(4+s))*(-np.expm1(-n*gamma))
        ar = np.array([np.divide((x+y)*(np.exp(-j*gamma)+np.exp(-(n-j)*gamma)),
                                 norm, where=norm>0, out=np.zeros_like(s)).mean()
                       for j in range(3)])
        errs.append(close(ar, coeff, 3.e-13))
        errs.append(close(coeff[0], (1-n**-4)/2))
        assert 0 <= coeff[2] <= coeff[1] <= coeff[0]
        vals.append(coeff)
    # Small deterministic Gauss-Hermite integration of the nine real variables.
    t = np.sqrt(3)*np.array([-1., 0., 1.])
    work = np.array(list(itertools.product(range(3), repeat=9)))
    weights = np.array([1., 4., 1.])[work].prod(1)/6**9
    errs.append(close(weights.sum(), 1.))
    for c, a, b in vals:
        chol = np.linalg.cholesky([[c, a, b], [a, c, a], [b, a, c]])
        Z = np.einsum("ij,ljk->lik", chol, t[work].reshape(-1, 3, 3))
        U, X, Y = Z.transpose(1, 0, 2)
        m = (c+b)/2
        M = (U+Y)/2
        D = 2*(U*M).sum(1)
        A = (U*(X-(a/c)*U)).sum(1)
        B = (M*M).sum(1)/2-3*m/2
        errs.append(close(weights@D, 6*m))
        errs.append(close(weights@(A*A), 3*(c*c-a*a)))
        errs.append(close(weights@(B*B), 3*m*m/2))
        assert weights@D-np.sqrt((weights@(A*A))*(weights@(B*B))) > 1.
    print("Fourier grids", len(vals), "9-dimensional rule", len(work),
          "max error", max(errs), "last kappa", vals[-1])


def mixed_columns():
    # A periodic restriction of the two chosen left-multiplication flows and a
    # third angular coordinate. All matrix products below use the actual weight.
    n, m = 22, 35
    t, u, y = np.meshgrid(2*np.pi*np.arange(n)/n, 2*np.pi*np.arange(n)/n,
                          2*np.pi*np.arange(m)/m, indexing="ij")
    k = np.fft.fftfreq(n, 1/n)
    k[n//2] = 0.

    def differentiate(a, axis, order=1):
        shape = [1]*a.ndim
        shape[axis] = n
        return np.fft.ifft(np.fft.fft(a, axis=axis)*
                           (1j*k.reshape(shape))**order, axis=axis).real

    def cubic(a, axis):
        return differentiate(a, axis, 3)+differentiate(a, axis)

    err, ranks = [], []
    for beta in (.4, .7, 1.):
        p = np.exp(beta*(.4*np.cos(t)+.2*np.sin(u)+.35*np.cos(t+u)
                         +.18*np.sin(t-u)+.22*np.cos(y)+.4*np.cos(y-t)))
        p /= p.sum()
        h = np.cos(2*t+2*u)
        f = h[..., None]*np.cos(y[..., None]*np.arange(16))
        z = p[..., None]*f
        a = cubic(z, 1)
        D = cubic(a, 0)/p[..., None]
        J = -np.sqrt(beta)*(differentiate(a, 0, 2)+a)/p[..., None]
        rhs = -differentiate(p[..., None]*J, 0)/np.sqrt(beta)
        err.append(close(rhs, D*p[..., None]))
        err.append(close(cubic(cubic(h, 1), 0), -36*h, 1.e-8))
        F0 = (np.cos(5*t)*np.sin(u)+np.sin(4*u+3*y)*np.cos(t)
              + np.cos(3*y) + np.sin(t+u))
        root = np.sqrt(p.ravel())[:, None]
        def pack(x):
            return x.reshape(len(root), -1)*root

        X, Y = pack(f), pack(D)
        err.append(close(X.T@Y, -36*X.T@X, 2.e-9))
        err.append(close(Y.T@pack(F0), 0.))
        C = pack(np.stack([np.cos(t), np.sin(t), np.cos(u), np.sin(u)], -1))
        C = np.sqrt(beta)*(C-root@(root.T@C))
        err.append(close(C.T@Y, 0.))
        # QR is a simultaneous change of the scalar and current columns.
        Qd, R = np.linalg.qr(Y, mode="reduced")
        Qj = pack(J)@np.linalg.inv(R)
        err.append(close(Qd.T@Qd, np.eye(16)))
        assert np.linalg.norm(Qj) < 50.
        S = np.vstack((E4, -E4, E4, -E4))
        Z = C @ np.linalg.solve(C.T@C, S.T)
        lifted = Z+Qd
        G = lifted.T@lifted
        err.append(close(G, np.eye(16)+Z.T@Z))
        err.append(close(lifted.T@C, S))
        ranks.append((np.linalg.matrix_rank(Z), np.linalg.matrix_rank(lifted)))
        assert ranks[-1] == (4, 16)
        W = np.linalg.solve(G, S)
        residue = C-lifted@W
        err.append(close(lifted.T@residue, 0.))
        err.append(close(C.T@C-residue.T@residue, S.T@W))
        assert np.linalg.eigvalsh(C.T@C-residue.T@residue).min() > 0.
        step = 1/np.linalg.norm(Z, ord=2)**2
        after = C-step*Z@S
        assert np.linalg.eigvalsh(C.T@C-after.T@after).min() >= 4*step-1.e-10
    print("mixed cubic and simultaneous projection", n*n*m, "grid points, ranks",
          ranks, "max error", max(err))


def audit_previous(rng):
    # The cutoff comparison, the divergence-square identity, and both useful
    # orders of limits in the free oscillator control.
    errs = []
    count = 0
    for r in (7, 14, 19, 34):
        delta = (np.eye(r)-np.eye(r, k=1))[:-1]
        h = rng.normal(size=r)
        for m in (1, 2, 5, 11, 34):
            x = np.linalg.solve(np.eye(r)+m*m*(delta.T@delta), h)
            a = np.linalg.norm(h-x)**2+m*m*np.linalg.norm(delta@x)**2
            b = delta@h @ np.linalg.solve(delta@delta.T+np.eye(r-1)/(m*m), delta@h)
            errs.append(close(a, b))
            count += 1
    x = np.arange(2048)*np.pi/1024
    for a, beta in itertools.product((.2, .7, 1.1, 1.7), (1., 3., 6., 12., 24.)):
        p = np.exp(beta*np.cos(x))
        p = p/p.sum()
        d, first = np.sin(x)+a*np.cos(3*x), np.cos(x)-3*a*np.sin(3*x)
        errs.append(close((p@(first-beta*d*np.sin(x))**2)/beta,
                          p@(first**2+beta*np.cos(x)*d*d)/beta))
        count += 1
    for n, mass in itertools.product((8, 16, 32, 64, 128), (0., .001, .2, 1., 3.)):
        gamma = 2*np.arcsinh(mass/2)
        x = np.arange(1, n)
        w = (n-x)/n if gamma == 0 else np.sinh((n-x)*gamma)/np.sinh(n*gamma)
        A = (2+mass**2)*np.eye(n-1)-np.eye(n-1, k=1)-np.eye(n-1, k=-1)
        errs.append(close(A@w, (x == 1)*1.))
        assert w@w <= n
        count += 1
    n = 2**16
    wave = lambda length: 2*n*np.arcsinh(np.sin(np.pi/(length*n)))
    print("NJ cost checks and Maxwell", count, "max error", max(errs),
          "two limit controls", wave(1), wave(n))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--lean", action="store_true")
    args = parser.parse_args()
    rng = np.random.default_rng(210)
    files()
    exact()
    layer(rng)
    mirror(rng)
    weighted(rng)
    gaussian()
    mixed_columns()
    audit_previous(rng)
    if args.lean:
        audit()
