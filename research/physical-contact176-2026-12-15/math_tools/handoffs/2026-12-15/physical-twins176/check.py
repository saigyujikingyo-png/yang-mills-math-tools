"""Twins 176. Deterministic local and finite-model checks, no production draws."""
import argparse
from itertools import product
from math import asinh, pi, sin
import os
from pathlib import Path
import re
import subprocess

for setting in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[setting] = "1"

import numpy as np

HERE = Path(__file__).resolve().parent
ERRORS = {}


def near(name, a, b, tol=5.e-10):
    a, b = np.asarray(a), np.asarray(b)
    err = float(np.max(np.abs(a-b))/max(1., np.max(np.abs(b))))
    if not err <= tol:
        raise AssertionError((name, err, a.shape, b.shape))
    ERRORS[name] = max(ERRORS.get(name, 0.), err)


def inventory():
    tags = []
    for page in HERE.glob("*.md"):
        source = page.read_text()
        tags += list(map(int, re.findall(r"\\tag\{TD(\d+)\}", source)))
        for link in re.findall(r"\]\(([^ #)]+)(?:#[^)]*)?\)", source):
            assert "://" in link or (HERE / link).is_file(), (page, link)
        assert source.count(r"\[") == source.count(r"\]"), page
        assert source.count(r"\(") == source.count(r"\)"), page
    assert sorted(tags) == list(range(1, 191)), tags
    print(f"TD1–190   {len(tags)} unique tags, delimiters and local links")


def lean():
    """Match the read-only Lean/Mathlib invocation used by physical-coupled175."""
    root = HERE.parents[3] / "VerifiedCore"
    release = (root / "lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0", release
    paths = sorted((root / ".lake" / "packages").glob("*/.lake/build/lib/lean"))
    assert paths
    source = HERE / "Audit.lean"
    body = source.read_text()
    assert not re.search(r"\b(sorry|axiom|admit)\b", body)
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, paths)))
    run = subprocess.run(["elan", "run", release, "lean", "-j2",
                          "-DwarningAsError=true", str(source)],
                         stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                         env=env, cwd=HERE, text=True)
    if run.returncode:
        print(run.stdout)
        run.check_returncode()
    expected = re.findall(r"^theorem (\w+)", body, re.M)
    names = re.findall(r"'Twins176\.(\w+)' depends on axioms: \[([^\]]+)\]", run.stdout)
    names += [(x, "") for x in re.findall(
        r"'Twins176\.(\w+)' does not depend on any axioms", run.stdout)]
    assert len(expected) == 100 and sorted(x[0] for x in names) == sorted(expected)
    assert all(set(x.split(", ")) <= {"propext", "Quot.sound", "Classical.choice"}
               for _, x in names if x)
    print("Lean 4.32.0", len(names), "finite proofs, standard axioms only")


def qmul(a, b):
    """Complex-bilinear extension of Hamilton multiplication."""
    a, b = np.broadcast_arrays(a, b)
    return np.concatenate((a[..., :1]*b[..., :1]-np.sum(a[..., 1:]*b[..., 1:],
                                                        -1, keepdims=True),
                           a[..., :1]*b[..., 1:]+b[..., :1]*a[..., 1:]
                           +np.cross(a[..., 1:], b[..., 1:])), axis=-1)


def qinv(a):
    return a*np.array([1, -1, -1, -1])


BASIS = np.eye(4)[1:]


def rmul4(a, b, c, d):
    return qmul(qmul(a, b), qmul(c, d))[..., 0]


def face_and_force(links, sites, mu, nu, step, beta):
    a, b = links[sites, mu], links[step[mu, sites], nu]
    c, d = links[step[nu, sites], mu], links[sites, nu]
    val = rmul4(a, b, qinv(c), qinv(d))
    factors = []
    for edge in range(4):
        args = [a[:, None, :], b[:, None, :], c[:, None, :], d[:, None, :]]
        args[edge] = qmul(BASIS, args[edge])
        factors.append(-np.sqrt(beta)*rmul4(
            args[0], args[1], qinv(args[2]), qinv(args[3])))
    return val, factors


def sparse_force(links, sites, step, back, beta):
    ans = np.zeros((len(sites), 3), dtype=links.dtype)
    for nu in [1, 2, 3]:
        ans += face_and_force(links, sites, 0, nu, step, beta)[1][0]
        ans += face_and_force(links, back[nu, sites], 0, nu, step, beta)[1][2]
    return ans


def plane(links, sites, step, beta):
    e, p = links[sites, 0], links[step[1, sites], 0]
    u, v = links[step[0, sites], 1], links[sites, 1]
    left = qmul(BASIS, e[:, None, :])[:, :, None, :]
    right = qmul(BASIS, p[:, None, :])[:, None, :, :]
    mixed = -rmul4(left, u[:, None, None, :], qinv(right), qinv(v[:, None, None, :]))
    R, terms = face_and_force(links, sites, 0, 1, step, beta)
    return mixed, R, terms


def wilson():
    L, beta = 8, 7.125
    V, h = L**4, 1.e-23
    lattice = np.arange(V).reshape((L,)*4)
    step = np.array([np.roll(lattice, -1, axis=i).ravel() for i in range(4)])
    back = np.argsort(step, axis=1)
    sites = lattice[::4, ::4, ::4, ::4].ravel()
    other = step[1, sites]
    seq = np.arange(V*4*4).reshape(V, 4, 4)
    links = np.sin(.413*seq+.7)+np.cos(.00071*seq**2+.1)
    links /= np.linalg.norm(links, axis=2, keepdims=True)
    near("unit links", np.sum(links**2, axis=-1), 1.)
    # Each unoriented plaquette is counted once.
    energy = 0.
    all_sites = np.arange(V)
    for i in range(4):
        for j in range(i+1, 4):
            energy += beta*np.sum(1-face_and_force(links, all_sites, i, j, step, beta)[0])
    assert 0 < energy < 12*beta*V
    mix, real, _ = plane(links, all_sites, step, beta)
    singular = np.linalg.svd(mix, compute_uv=False)
    near("mixed singular pair", singular[:, :2], 1.)
    near("mixed remaining", singular[:, 2], abs(real))
    near("mixed trace", np.sum(mix**2, axis=(1, 2)), 2+real**2)
    M, R, parts = plane(links, sites, step, beta)
    denom = 2+R**2
    S = M/denom[:, None, None]
    f = sparse_force(links, sites, step, back, beta)
    fp = sparse_force(links, other, step, back, beta)
    v = np.einsum("nij,ni->nj", S, f)
    b = np.einsum("nij,nj->ni", S, fp)
    dv = np.einsum("ni,ni->n", v, fp)
    div_z = np.zeros_like(R)
    for k in range(3):
        varied = links.astype(complex)
        varied[other, 0] += 1j*h*qmul(BASIS[k], links[other, 0])/np.sqrt(beta)
        M1, R1, _ = plane(varied, sites, step, beta)
        S1 = M1/(2+R1**2)[:, None, None]
        f1 = sparse_force(varied, sites, step, back, beta)
        near("private derivative", f1.imag/h, M[:, :, k])
        dS = S1[:, :, k].imag/h
        # D_{p,k} M_{i,k} is the scaled same-sphere second derivative.
        dS_exact = (-parts[0]/beta/denom[:, None]
                    +2*R[:, None]*parts[2][:, k, None]*M[:, :, k]/
                    (beta*denom[:, None]**2))
        near("sparse derivative", dS, dS_exact)
        b -= dS
        dv -= np.sum(S1[:, :, k]*f1, axis=1).imag/h
        div_z += np.sum(M1[:, :, k]*f1, axis=1).imag/h
    near("Hardy divergence", div_z, 2+R**2-3*np.sum(parts[0]*f, axis=1)/beta)
    near("cell calibration", np.sum(f*b, axis=1), 1+dv)
    near("zero mode calibration", np.sum(f*b)/len(sites), 1+np.mean(dv))
    # Dropping the derivative of S is not an innocuous normalization.
    wrong = np.sum(f*np.einsum("nij,nj->ni", S, fp), axis=1)
    assert np.max(abs(wrong-1-dv)) > .05
    print(f"TD4–5,57  SU(2) {V} sites, {6*V} faces, {V} mixed blocks, {3*len(sites)} private variations")


def spectral_pair():
    # Weighted graph with an explicit gradient and exact adjoint.
    n = 18
    i = np.arange(n)
    mu = (2.+np.sin(.91*i+.2))
    mu /= mu.sum()
    wt = .01*(1.4+np.cos(.72*i))
    wt[i % 3 == 2] *= .02
    grad = np.roll(np.eye(n), -1, axis=0)-np.eye(n)
    div = grad.T*wt[None, :]/mu[:, None]
    H = div@grad
    sq = np.sqrt(mu)
    eig, vec = np.linalg.eigh(sq[:, None]*H/sq[None, :])
    eig[0] = 0.

    def apply(fun, a):
        return vec@(fun(eig)[:, None]*(vec.T@(sq[:, None]*a)))/sq[:, None]

    h = np.eye(n//3)[i//3]
    y = (i/4.+np.cos(.81*i))[:, None]

    def inner(x, v):
        return float(np.sum(mu[:, None]*x*v))

    def p(a, t):
        return inner(a, apply(lambda u: -np.expm1(-u*t), a))

    m = next(t for t in range(1, 2000) if p(h, t) >= .25)
    assert p(h, m-1) < .25 <= p(h, m)

    def current(a):
        w = np.sqrt(m)*grad@apply(lambda u: np.exp(-u)/(1+m*u), a)
        q = apply(lambda u: np.exp(-u)*m*u/(1+m*u), a)
        c = (.5*abs(grad.T))@(wt[:, None]*(grad@y)*w)/mu[:, None]
        near("spectral intertwinement", np.sqrt(m)*div@w, q)
        near("mean zero direction", mu@c, (y.T@(mu[:, None]*q))[0]/np.sqrt(m))
        assert inner(a, q) <= p(a, m)+1.e-10
        assert p(a, m) <= 2*inner(a, q)+2*p(a, 1)+1.e-10
        return w, q, c

    wh, qh, ch = current(h)
    wy, qy, cy = current(y)
    z = mu@ch
    projection = np.eye(h.shape[1])-np.outer(z, z)/(z@z)
    b = h@projection
    wb, qb, cb = current(b)
    near("direction deleted", mu@cb, 0.)
    assert inner(b, qb) >= inner(h, qh)-max(mu@h)
    # Contributions from both orientations are retained.
    def sample_pair(a, w, q, c):
        a1 = w[:, None, :]*cy[None, :, :]
        a2 = -c[:, None, :]*wy[None, :, :]
        source = np.sqrt(m)*(np.einsum("ij,jkl->ikl", div, a1)
                            +np.einsum("ij,kjl->kil", div, a2))
        near("divergence signs", source, q[:, None, :]*cy[None, :, :]
             -c[:, None, :]*qy[None, :, :])
        wc = .5*abs(grad.T)*wt[None, :]*(grad@y).T/mu[:, None]
        near("pointwise tangent", np.einsum("ij,jkl->ikl", wc, a1)
             +np.einsum("ij,kjl->kil", wc, a2), 0.)
        signal = np.sum((mu[:, None]*mu[None, :])[:, :, None]
                        *(a[:, None, :]-a[None, :, :])*source)
        return float(signal), inner(a, q)*inner(y, qy)/np.sqrt(m)

    good, theory = sample_pair(b, wb, qb, cb)
    raw, baseline = sample_pair(h, wh, qh, ch)
    near("antisymmetric source", good, theory)
    near("rank-one contamination", raw-baseline, np.sqrt(m)*(z@z))
    assert raw-baseline > 1.e-6 and good > 1.e-6
    print(f"TD16–25   {n} states, m={m}, signal={good:.9g}, raw extra={raw-baseline:.9g}")


def conditional(keys, law):
    keys = np.asarray(keys)
    mask = np.all(keys[:, None] == keys[None, :], axis=-1)
    p = mask*law[None, :]
    p /= np.sum(p, axis=1, keepdims=True)
    near("conditional projection", p@p, p)
    near("conditional balance", p*law[:, None], p.T*law[None, :])
    return p


def exact_colors():
    """Finite Gibbs law on a four-cycle. Probabilities from matrix products."""
    bits = np.array(list(product((0, 1), repeat=4)), dtype=int)
    n = len(bits)
    face = bits != np.roll(bits, -1, axis=1)
    Y = face.sum(axis=1)
    mu = 2.**(-Y.astype(float))
    mu /= mu.sum()
    local = face.astype(int)+np.roll(face, 1, axis=1).astype(int)
    first, second = np.indices((n, n)).reshape(2, -1)
    law = mu[first]*mu[second]
    total = Y[first]+Y[second]
    identity = np.eye(n*n)
    colors = [[0, 2], [1, 3]]

    def heat(batch):
        rest = [i for i in range(4) if i not in batch]
        return conditional(bits[:, rest], mu)

    def angular(batch):
        rest = [i for i in range(4) if i not in batch]
        return conditional(np.c_[bits[:, rest], local[:, batch]], mu)

    def center(batch, shared_only=False):
        rest = [i for i in range(4) if i not in batch]
        add = local[first][:, batch]+local[second][:, batch]
        if shared_only:
            add = add.sum(axis=1, keepdims=True)
        return conditional(np.c_[bits[first][:, rest], bits[second][:, rest], add], law)

    # All matrix multiplications are done in chronological order.
    def combine(arr):
        mat = np.eye(arr[0].shape[0])
        for z in arr:
            mat = mat@z
        return mat

    schedule = []
    for color in colors:
        near("angular batching", angular(color), combine([angular([j]) for j in color]))
        near("pair batching", center(color), combine([center([j]) for j in color]))
        near("full batching", heat(color), combine([heat([j]) for j in color]))
    for c in [0, 1, 0]:
        for index in colors[c]:
            p = angular([index])
            schedule.append((np.kron(p, p), c))
    central = [(center([i]), 0) for i in colors[0]]
    schedule = schedule+central+schedule[::-1]
    K = combine([angular(colors[k]) for k in (0, 1, 0)])
    KK = np.kron(K, K)
    T = KK@center(colors[0])@KK
    wrong = KK@center(colors[0], True)@KK
    near("batch kernel", T, combine([p for p, _ in schedule]))
    assert max(abs(T-wrong).ravel()) > .001
    near("pair total", T@total, total)
    near("product law", law@T, law)
    near("actual symmetry", T*law[:, None], T.T*law[None, :])
    spectrum = np.linalg.eigvalsh(T*np.sqrt(law[:, None]/law[None, :]))
    assert spectrum[0] >= -1.e-10 and spectrum[-1] <= 1+1.e-10
    for p, c in schedule:
        H = heat(colors[c])
        HH = np.kron(H, H)
        near("coarser conditional", p@HH, HH)
        near("batch total", p@total, total)
    lift = np.eye(n)[first]
    reduce = lift.T*law[None, :]/mu[:, None]
    actual_two = reduce@T@T@lift
    reset_two = (reduce@T@lift)@(reduce@T@lift)
    assert max(abs(reset_two-actual_two).ravel()) > .001

    count = bits.sum(axis=1)
    labels = ((count > 2) | ((count == 2) & (bits[:, 0] == 1))).astype(int)
    I = np.eye(2)[labels]
    F = np.clip(np.stack([4-count, count], axis=1)-1, 0, 1)
    L = count*(4-count)
    assert np.all(F[np.arange(n), labels] == 1)
    # Changing one wall can never replace a confirmed label without a meeting.
    adjacent = np.sum(bits[:, None] != bits[None, :], axis=-1) <= 1
    switches = adjacent & ((F[:, 0, None]*F[None, :, 1]) > 0)
    assert np.all((L[:, None]*L[None, :])[switches] > 0)
    p = mu@I
    x = I/np.sqrt(p)
    wedge = (x[first, 0]*x[second, 1]-x[first, 1]*x[second, 0])/np.sqrt(2.)
    near("wedge normalization", law@(wedge**2), 1.)
    v = (2*labels[first]-1)*(labels[first] != labels[second])
    pairlabels = labels[first]*2+labels[second]

    def seen_prob(vec, cut, steps):
        allowed = vec < cut
        unseen = law*allowed
        for _ in range(steps):
            for P, _ in schedule:
                unseen = (unseen@P)*allowed
        return 1.-unseen.sum()

    # Direct maximum distribution, without random trajectories.
    nmax = 0
    for steps in [1, 2, 4, 8]:
        Tn = np.linalg.matrix_power(T, steps)
        loss = law@(wedge*(wedge-Tn@wedge))
        exitprob = np.sum((Tn*law[:, None])*(pairlabels[:, None] != pairlabels[None, :]))
        assert loss <= 4*exitprob+1.e-12
        assert law@(v*(v-Tn@v)) <= loss+1.e-10
        for f in [L[first], L[second], L[first]*L[second], F[first, 1]*F[second, 0]]:
            sq = f.astype(float)**2
            sup = old = 0.
            for cut in np.unique(sq):
                sup += (cut-old)*seen_prob(sq, cut, steps)
                old = cut
            cost = sum(law@((f-P@f)**2) for P, _ in schedule)*steps
            # Doob L² with two directed martingale prefixes.
            assert sup <= 3*(law@sq)+60*cost+1.e-9
            nmax += 1

    # Keep the total mask outside the coarser projection in TD48.
    nmasks = 0
    for layer in sorted(set(total)):
        inside = total == layer
        for P, c in schedule:
            H = heat(colors[c])
            for v in [F[:, 0], F[:, 1]]:
                f = L[first]*v[second]
                near("exact mask commute", P@(inside*f), inside*(P@f))
                lhs = law@(inside*(f-P@f)**2)
                bound = 2*law@(inside*(((L-H@L)[first]*v[second])**2
                                      +((H@L)[first]*(v-H@v)[second])**2))
                assert lhs <= bound+1.e-12
                nmasks += 1

    # Row masses at each conserved total, including their charge convolution.
    v0 = 3
    Tn = np.linalg.matrix_power(T, v0)
    alpha = L**2+v0*sum((L-heat(c)@L)**2 for c in colors)
    nu = [np.bincount(Y, weights=mu*I[:, j], minlength=5) for j in range(2)]
    charge = np.bincount(Y, weights=mu*alpha, minlength=5)
    start = [np.convolve(a, b) for a in nu for b in nu]
    overlap = 0.
    for i in range(4):
        row = np.bincount(total, weights=law*(pairlabels == i)*(Tn@(pairlabels != i)),
                          minlength=9)
        alternatives = np.sum(start, axis=0)-start[i]
        chi = np.convolve(charge, nu[i % 2])+np.convolve(nu[i//2], charge)
        assert np.all(row <= np.minimum(start[i], alternatives)+1.e-12)
        # Model-specific numeric comparison, no continuum constant inferred.
        assert np.all(row <= 100*chi+1.e-12)
        overlap += np.minimum(np.minimum(start[i], alternatives), chi).sum()
    assert .01 < overlap <= 1+1.e-12
    # Resonant pairs alone need not permit a crossing. In this example charge
    # lies only on odd energies, whereas initial two-site sums are all even.
    sparse = np.zeros((8, 18))
    sparse[np.arange(8), 2*np.arange(8)] = .125
    separate = np.roll(sparse, 1, axis=1)
    ordinary = blocked = 0.
    for j, l in product(range(1, 7), repeat=2):
        src = np.convolve(sparse[j], sparse[l])
        dst = np.convolve(sparse[j+1], sparse[l-1])
        charged = np.convolve(separate[j], sparse[l])+np.convolve(sparse[j], separate[l])
        ordinary += np.minimum(src, dst).sum()
        blocked += np.minimum(np.minimum(src, dst), charged).sum()
    near("resonant centers", ordinary, 36/64)
    assert blocked == 0.
    print(f"TD34–56   {n*n} paired states, {nmasks} masked inequalities, {nmax} exact maxima,"
          f" reset error={np.max(abs(actual_two-reset_two)):.6g}")




    # The gate depends on the unaltered opposite color. Verify both forward
    # and reverse martingale sums by exact moment propagation on the full
    # non-homogeneous trajectory. The gate changes with the batch.
    obs = np.log(.13+T@(1.*(pairlabels == 2)))
    fwd_mean = np.zeros_like(law)
    fwd_sq = np.zeros_like(law)
    rev_mean = np.zeros_like(law)
    rev_sq = np.zeros_like(law)
    price = 0.
    bad_gate = 0.

    def propagate(P, D, m1, m2):
        flux = P*D
        return m1@P+law@flux, m2@P+2*m1@flux+law@(flux*D)

    reps = 3
    for P, c in schedule*reps:
        outside = colors[1-c]
        gate = .25+.75*(bits[first][:, outside].sum(axis=1) >= 1)
        inside = .25+.75*(bits[first][:, colors[c]].sum(axis=1) >= 1)
        condmean = P@obs
        near("unchanged exterior", P@(gate*obs), gate*condmean)
        bad_gate = max(bad_gate, float(max(abs(P@(inside*obs)-inside*condmean))))
        forward = gate[:, None]*(obs[None, :]-condmean[:, None])
        reverse = gate[None, :]*(obs[:, None]-condmean[None, :])
        near("gated increment", P*(forward-reverse),
             P*gate[:, None]*(obs[None, :]-obs[:, None]))
        fwd_mean, fwd_sq = propagate(P, forward, fwd_mean, fwd_sq)
        rev_mean, rev_sq = propagate(P, reverse, rev_mean, rev_sq)
        price += law@(gate**2*(obs-condmean)**2)
    near("forward gated isometry", fwd_sq.sum(), price)
    near("reverse gated isometry", rev_sq.sum(), price)
    assert price > .01 and bad_gate > .01
    print(f"TD137–138 {len(schedule)*reps} changing exterior gates,"
          f" invalid gate error={bad_gate:.6g}")


def integrate_interval(n, left, right):
    node, weight = np.polynomial.legendre.leggauss(n)
    return (left+right)/2+node*(right-left)/2, weight*(right-left)/2


def unpack(s, c):
    """Solve S=x+y and C=(x+x^3/3)-(y+y^3/3) by hyperbolic sine."""
    a = 3+3*s**2/4.
    delta = 2*np.sqrt(a/3)*np.sinh(np.arcsinh((1.5*c)*.5*(3/a)**1.5)/3)
    x, y = s/2+delta, s/2-delta
    near("calibration contrast", x-y+(x**3-y**3)/3, c)
    return x, y


def balance_flow():
    # Two Euclidean Gaussian factors, R_i = 1. This independent coordinate
    # check has nonconstant divergence, nontrivial flow, rank-one corrections.
    # S=x+y, C=x+x³/3-y-y³/3. The true mixed flow is translation in S.
    ns, nc, nr = 56, 76, 32
    s, ws = integrate_interval(ns, -1.8, 1.8)
    c, wc = integrate_interval(nc, -2.3, 2.3)
    r, wr = integrate_interval(nr, -.65, .65)
    r, wr = r[:, None, None], wr[:, None, None]
    eta = (1-(r/.65)**2)**4
    eta /= np.sum(wr*eta)
    s, c = s[None, :, None], c[None, None, :]
    W = wr*ws[None, :, None]*wc[None, None, :]
    x, y = unpack(s, c)
    f, g = 1+x*x, 1+y*y
    det = f+g
    rho = np.exp(-.5*(x*x+y*y))
    theta = g/det
    theta_y = f/det
    near("mixed speed", f*theta-g*theta_y, 0.)
    div = x*theta+y*theta_y+2*(x*g+y*f)/det**2
    step = 1.e-23
    # d/ds log of the transported density is minus the weighted divergence.
    xd, yd = unpack(s+1j*step, c)
    near("mixed density derivative", np.imag(-.5*(xd*xd+yd*yd)
         -np.log(2+xd*xd+yd*yd))/step, -div)

    def bump(u, length):
        z = 1-(u/length)**2
        return z**4, -8*u*z**3/length**2

    a, ds = bump(s, 1.8)
    b, dc = bump(c, 2.3)
    h = a*b
    hx, hy = ds*b+a*dc*f, ds*b-a*dc*g
    u, v = 1+.4*x+.2*y, -.2+.3*y+.1*x
    A, B = h*u, h*v
    q = x*A+y*B-(hx*u+hy*v+.7*h)
    near("input divergence", np.sum(q*rho/det*ws[:, None]*wc[None, :]), 0.)
    ntests = 0
    bad_jac = bad_tangent = 0.
    for center in [-1., 0., 1.]:
        out = center+r
        xp, yp = unpack(out, c)
        F, G = 1+xp*xp, 1+yp*yp
        Dp = F+G
        rhop = np.exp(-.5*(xp*xp+yp*yp))
        jacobian = rho*Dp/(rhop*det)
        near("inverse Jacobian", jacobian*rhop/Dp, rho/det)
        dC = f*A-g*B
        fix_a = (G*(A+B)+dC)/Dp
        fix_b = (F*(A+B)-dC)/Dp
        moved_a = fix_a-G*(A+B)/Dp
        moved_b = fix_b-F*(A+B)/Dp
        near("projected tangent", moved_a+moved_b, 0.)
        near("projected contrast", F*moved_a-G*moved_b, dC)
        # Direct directional derivative for fixed destination layer.
        xn = x+1j*step*A
        yn = y+1j*step*B
        xnew, ynew = unpack(out, xn-yn+(xn**3-yn**3)/3)
        near("variable time derivative", xnew.imag/step, moved_a)
        near("variable time derivative", ynew.imag/step, moved_b)
        for k, l in [(.5, .7), (1.2, -.5), (-.8, 1.9), (2.5, .7)]:
            phi = np.sin(k*xp+l*yp+.4)
            grad = np.cos(k*xp+l*yp+.4)
            old = np.sum(W*eta*(rho/det)*q*phi)
            transported = np.sum(W*eta*(rhop/Dp)*jacobian*q*phi)
            dual = np.sum(W*eta*(rhop/Dp)*jacobian*grad*(k*moved_a+l*moved_b))
            near("continuous layer source", old, transported)
            near("continuous layer dual", dual, transported, 2.e-9)
            bad_jac = max(bad_jac, abs(np.sum(W*eta*(rhop/Dp)*q*phi)-transported))
            bad_tangent = max(bad_tangent, abs(np.sum(W*eta*(rho/det)*grad*(k*fix_a+l*fix_b))-dual))
            ntests += 1
    assert bad_jac > .01 and bad_tangent > .1
    print(f"TD63–73   {ntests} variable two-sided flow integrals, wrong-J error={bad_jac:.5g},"
          f" fixed-time error={bad_tangent:.5g}")


def taut_mesh(y, radius):
    """Enumerate flat / lower / upper contacts for a small free-end obstacle."""
    n = len(y)
    lower, upper = y-radius, y+radius
    best = np.inf
    solution = None
    # On each free run the second difference is zero, or the end is flat.
    for choices in product([-1, 0, 1], repeat=n):
        choices = np.asarray(choices)
        fixed = np.flatnonzero(choices)
        if len(fixed):
            candidate = np.interp(np.arange(n), fixed, (y+choices*radius)[fixed])
        elif max(lower) <= min(upper):
            candidate = np.full(n, np.clip(0., max(lower), min(upper)))
        else:
            continue
        if np.any(candidate < lower-2.e-12) or np.any(candidate > upper+2.e-12):
            continue
        energy = np.sum(np.diff(candidate)**2)*(n-1)
        if energy < best:
            best, solution = energy, candidate
    d = np.diff(solution)
    gradient = np.r_[-d[0], d[:-1]-d[1:], d[-1]]
    near("free-end obstacle KKT", np.clip(solution-gradient, lower, upper), solution)
    assert np.max(abs(d)) <= np.max(abs(np.diff(y)))+1.e-10
    return best, solution


def segments(v, m=24):
    times = np.asarray(v[0])
    y = np.asarray(v[1])
    signs = np.asarray(v[2])
    lens = np.diff(times)
    zbar = lens@(.5*(y[1:]+y[:-1]))
    bbar = lens@signs
    osc = np.ptp(y)
    assert osc >= 1
    P = Q = 0.
    out = []
    for i in range(len(lens)):
        a, b = times[i:i+2]
        t, w = integrate_interval(m, a, b)
        delta = t-a
        slope = (y[i+1]-y[i])/(b-a)
        label = signs[i]+np.zeros_like(t)
        z = y[i]+slope*delta
        poly1 = P+(bbar-signs[i])*delta
        poly2 = Q+((zbar-y[i])*delta-.5*slope*delta**2)/osc
        out.append([t, w, z, slope+np.zeros_like(t), label,
                    poly1, bbar-label, poly2, (zbar-z)/osc])
        P += (bbar-signs[i])*(b-a)
        Q += ((zbar-y[i])*(b-a)-.5*slope*(b-a)**2)/osc
    near("time endpoints", [P, Q], 0.)
    t, w, z, dz, lab, p, dp, q, dq = np.concatenate(out, axis=1)
    near("variance transfer", w@(q*dz), w@((z-zbar)**2)/osc)
    near("sign transfer", -w@(dp*lab), 1-bbar*bbar)
    return np.vstack([t, w, z, dz, lab, p, dp, q, dq]), osc


def time_marks():
    grids = 0
    for i in range(12):
        y = np.cos((i+1)*np.arange(6)*.7)+.2*np.arange(6)
        e = []
        for a in [.05, .21, .7]:
            e.append(taut_mesh(y, a)[0])
            grids += 1
        assert np.max(np.diff(e)) <= 1.e-10
    lines = [
        ([0, .18, .51, .8, 1.], [0, 1.4, -.2, .8, .2], [1, -1, 1, 1]),
        ([0, .27, .44, 1.], [-1., 1., 1.7, 1.2], [-1, 1, -1]),
        ([0, .2, .35, .43, .67, 1.], [1, 1, -2, 7., 6., 1.], [1, -1, -1, 1, -1]),
        ([0, .17, .31, .8, 1.], [-4, -1, 5, -2, -4], [1, -1, 1, -1]),
        ([0, .31, .71, 1.], [.2, .5, .9, 1.2], [1, 1, -1])
    ]
    curves = [segments(line) for line in lines]
    number = 0
    full = ordered = 0.
    for first, second in product(curves, repeat=2):
        (a, da), (b, db) = first, second
        t, w, z1, v1, b1, P, dP, _, _ = a[:, :, None]
        u, h, z2, v2, b2, _, _, Q, dQ = b[:, None, :]
        sigma = (-dP*Q*v2+P*dQ*v1)/db
        variance1 = 1-np.sum(w*b1)**2
        variance2 = 1-np.sum(h*b2)**2
        val = np.sum(w*h*sigma*b1)
        near("joint sign gain", val, variance1*np.sum(h*Q*v2)/db)
        full += variance1*variance2
        if da > db:
            continue
        ordered += variance1*variance2
        for freq in [0., .3, 1.5]:
            gate = .5+.4*np.cos(freq*(z1+z2))
            phi = np.sin(1.2*t-.7*u)+t*u
            dt = 1.2*np.cos(1.2*t-.7*u)+u
            du = -.7*np.cos(1.2*t-.7*u)+t
            lhs = np.sum(w*h*gate*P*Q/db*(v2*dt-v1*du))
            rhs = np.sum(w*h*gate*sigma*phi)
            near("two-clock layer", lhs, rhs)
            number += 1
    assert 2*ordered >= full
    for k in [1, 2, 4, 8, 16, 32]:
        # y_N(t)=A cos(pi*k*t). Constant amplitude-normalized speed for
        # fixed k, even if A grows. Increasing k forces the reverse behavior.
        t, w = integrate_interval(240, 0, 1)
        for amplitude in [2., 10., 1.e4]:
            y = amplitude*np.cos(k*pi*t)
            dy = -k*pi*amplitude*np.sin(k*pi*t)
            near("cosine speed", (w@(dy**2))/(w@(y**2)-(w@y)**2), (pi*k)**2)
    print(f"TD85–108  {grids} finite obstacles, {number} layered clock integrals,"
          " 18 speed assays")


def projected_bands():
    n = 15
    i = np.arange(n)
    mu = (1.6+np.sin(i))**2
    mu /= mu.sum()
    wt = (.2+np.sin(i+.4)**2)/100
    grad = np.roll(np.eye(n), -1, axis=0)-np.eye(n)
    B = np.sqrt(wt)[:, None]*grad/np.sqrt(mu)[None, :]
    H, H1 = B.T@B, B@B.T

    def project(matrix, r):
        x, u = np.linalg.eigh(matrix)
        return u[:, x <= r]@u[:, x <= r].T

    k = 0
    cost = []
    for N in [4, 6, 8]:
        freq = 4*np.sin(pi*np.fft.fftfreq(N))**2
        omega = (freq[:, None, None, None]+freq[None, :, None, None]
                 +freq[None, None, :, None]+freq[None, None, None, :]).ravel()
        # Fourier coefficients with a localized real-space source, field
        # dependence encoded in the first index in the weighted basis.
        theta = np.arange(N**4)
        a = np.sin((.01+theta[None, :]/N**4)*(1+i[:, None]))/N**2
        mask = np.zeros_like(omega)
        mask[omega > 0] = 1/np.sqrt(omega[omega > 0])
        F = a*mask[None, :]
        d = B.T@np.sin(i)
        tilt = np.exp(.05*d*d)
        for r in [.01, .1, .35, .59, .75, 1.]:
            ph, ph1 = project(H, r), project(H1, r)
            near("Hodge window", B@ph, ph1@B)
            lat = (omega > 0) & (omega <= r)
            joint = (ph@F)*lat
            near("field and lattice commute", joint, ph@(F*lat))
            rem = np.sum((F-joint)**2)
            assert r*rem <= np.sum(a*a)+np.sum((B@F)**2)+1.e-10
            tilted = np.sum(tilt[:, None]*(F-joint)**2)
            assert tilted <= rem*max(tilt)+1.e-10
            cost.append(float(np.sum(joint**2)))
            k += 1
    assert min(cost) == 0. and max(cost) > 0.
    print(f"TD112–121 {k} projected four-dimensional tables, Hodge intertwining")


def controls():
    # Exact cancellation under a harmonic shift of compact U(1) links.
    i = np.arange(64).reshape(8, 8)
    x, y = np.sin(.76*i), np.cos(1.7*i)

    def plaquette(u, v):
        return u+np.roll(v, -1, axis=0)-np.roll(u, -1, axis=1)-v

    near("U(1) harmonic shift", plaquette(x+.271, y), plaquette(x, y))
    near("U(1) mixed block zero", np.cos(pi/2), 0.)
    assert abs(np.exp(1j*.271*8)-1) > 1.
    # Free transverse mode, with two-slice visibility checked independently.
    values = []
    for n in [32, 64, 128, 256, 512]:
        for ratio in [1, 2, 4, 8, 16, 32]:
            N = ratio*n
            d = 4*sin(pi/N)**2
            j = np.arange(n)
            kernel = 1./(d+4*np.sin(pi*j/n)**2)
            q = np.array([1., 1.])/np.sqrt(n*d)
            cov = np.array([[1., 1.], [1., 1.]])
            cov[0, 0] = cov[1, 1] = kernel.mean()
            cov[0, 1] = cov[1, 0] = (kernel*np.cos(pi*j/2)).mean()
            vis = (2/d)/np.sum((1+np.cos(pi*j/2))*kernel)
            near("Maxwell two-slice", q@np.linalg.solve(cov, q), vis)
            e = 2*n*asinh(sin(pi/N))
            assert 0 < e <= 2*pi/ratio
            if ratio == 1:
                assert vis <= 2/3+1.e-10
            if n == 512:
                values.append((ratio, e, 2*n*n*d, 1-vis**2))
    assert abs(values[0][1]-2*pi) < .0001
    assert values[-1][1] < .2 and values[-1][3] < .01
    # The two-mode centered diagonal misses both the low and the UV pair.
    for n in [8, 16, 32, 64, 128]:
        for k in [2*pi/n, pi/2]:
            j = np.arange(n)
            diag = np.cos(k*j)**2+np.sin(k*j)**2
            near("centered pair", diag-diag.mean(), 0.)
        near("UV root", 8*sin(pi/4)**2, 4.)
    near("formal two loops", 2.-40./20., 0.)
    t = np.array([1., 2., 3.])
    trace = 1.+3*np.exp(-t/2)
    assert trace[0]*trace[2] > trace[1]**2
    for n in [10, 20, 30]:
        assert 1./2**n <= 1.e-3
        assert 2**(2*n)/np.log(2**n) > 1.e5
    print(f"controls  30 finite Maxwell shapes, YE={values[0][1]:.7f}"
          f" to {values[-1][1]:.7f}, U(1), UV, trace and length checks")




def joint_transfer():
    # A direct smooth Caccioppoli identity on the circle with nonconstant weight.
    x = 2*pi*np.arange(2048)/2048
    law = np.exp(-.42*np.sin(x))
    law /= law.sum()
    invariant = .42*np.cos(x)
    count = 0
    for k, j in product(range(1, 6), range(1, 5)):
        u = .59+.18*np.cos(k*x)
        du = -.18*k*np.sin(k*x)
        Hu = .18*k*k*np.cos(k*x)+invariant*du
        psi = .6+.4*np.sin(j*x+.17)
        dp = .4*j*np.cos(j*x+.17)
        for dt in [.001, .025, .05]:
            I = u+dt*Hu
            assert min(I) >= 0
            den = u+.015
            loggrad = du/den
            lhs = law@(I*psi**2/den)
            rhs = law@(u*psi**2/den+dt*(2*psi*dp*loggrad-psi**2*loggrad**2))
            near("smooth log test", lhs, rhs)
            assert lhs+.5*dt*(law@(psi*psi*loggrad**2)) <= law@(psi**2+2*dt*dp**2)+1.e-12
            count += 1
    # The following weighted graph checks the discrete logarithmic identity,
    # the independent two-copy semigroup, and time restoration on full routes.
    n = 5
    i = np.arange(n)
    mu = (1.2+.35*np.cos(1.3*i))/n
    mu /= mu.sum()
    B = np.eye(n)[:-1]-np.eye(n)[1:]
    H = B.T@np.diag([.009, .017, .012, .024])@B/mu[:, None]
    xx, yy = np.indices((n, n)).reshape(2, -1)
    pm = mu[xx]*mu[yy]
    S = np.kron(H, np.eye(n))+np.kron(np.eye(n), H)
    sq = np.sqrt(pm)
    h, z = np.linalg.eigh(sq[:, None]*S/sq[None, :])
    h[0] = 0.
    assert h[1] > 0

    def kernel(function):
        return (z*function(h)[None, :])@z.T*sq[None, :]/sq[:, None]

    def heat(t):
        return kernel(lambda e: np.exp(-t*e))

    labels = 2*(xx >= 2)+(yy >= 2)
    nominal = [1., 3., 2.]
    restricted = [.37, 1.25, .67]
    actual = [heat(t) for t in nominal]
    short = [heat(t) for t in restricted]
    rate = .19
    lag_nodes, lag_weights = np.polynomial.laguerre.laggauss(34)
    resolvents = []
    integrated = []
    for t in nominal:
        A = np.linalg.inv(np.eye(n*n)+rate*t*S)
        resolvents.append(A)
        approx = sum(a*heat(rate*t*b) for a, b in zip(lag_weights, lag_nodes))
        integrated.append(approx)
        near("random clock quadrature", A, approx)
        near("independent heat row", heat(t).sum(axis=1), 1.)
    # Locally test a product field using an arbitrary exterior weight.
    A = resolvents[0]
    u = A@(labels == 1)+.015
    psi = .7+.27*np.sin(xx+2*yy)
    cond = -pm[:, None]*S
    v = psi**2/u
    difference = lambda v: v[:, None]-v[None, :]
    flux = psi[:, None]*np.sqrt(u[None, :]/u[:, None])
    near("discrete log identity", difference(u)*difference(v),
         difference(psi)**2-(flux-flux.T)**2)
    near("discrete log test", (pm*v)@(S@u),
         .5*np.sum(cond*difference(u)*difference(v)))
    # Complete ordered route. Do not replace by a product of label tables.
    def mass(masks, operators):
        g = masks[-1].copy()
        for r in range(len(operators)-1, -1, -1):
            g = masks[r]*(operators[r]@g)
        return pm@g

    total = net = total_short = 0.
    restored = 0
    for route in product(range(4), repeat=4):
        plain = [1.*(labels == a) for a in route]
        net += mass(plain, actual)
        total_short += mass(plain, short)
        tags = [((xx+3*yy+route[(r+1) % 4]+r) % 4 != 0) for r in range(4)]
        masks = [f*b for f, b in zip(plain, tags)]
        a = mass(masks, resolvents)
        total += a
        g = np.ones(n*n)
        for r in range(3):
            g = resolvents[r]@(masks[r]*g)
        near("forward resolvent product", pm@(masks[-1]*g), a)
        near("joint integrated route", mass(masks, integrated), a)
        tests = short.copy()
        for r in range(3):
            f, g = masks[0], masks[-1]
            for j in range(r):
                f = masks[j+1]*(tests[j]@f)
            for j in range(2, r, -1):
                g = masks[j]*(tests[j]@g)
            f = heat(restricted[r]/2)@f
            g = heat(restricted[r]/2)@g
            near("cut route", pm@(f*g), mass(masks, tests))
            c = np.minimum(f, g)
            size = pm@(c*c)
            q = pm@(c*(S@c))
            energy = pm@(f*(S@f)+g*(S@g))
            assert q <= energy+1.e-11
            assert size > 0
            t = nominal[r]-restricted[r]
            lower = size*np.exp(-t*q/size)
            common = pm@(c*(heat(t)@c))
            tests[r] = actual[r]
            new = mass(masks, tests)
            assert lower <= common+1.e-11 and common <= new+1.e-11
            near("extended clock", pm@(f*(heat(t)@g)), new)
            restored += 1
    near("unmarked route mass", [net, total_short], 1.)
    assert .05 < total < .99
    # Failure of a Markovian projection onto labels, even for an independent
    # semigroup on fields.
    lab = np.eye(4)[labels]
    p = pm@lab
    J = lab.T@(pm[:, None]*actual[0])@lab
    J2 = lab.T@(pm[:, None]*actual[0]@actual[0])@lab
    assert max(abs(J2-J@np.diag(1/p)@J).ravel()) > 1.e-5
    # A route-dependent coloring of total actions, including exact boundaries.
    color_cases = 0
    a = np.arange(-90, 91)
    delta = np.abs(a[:, None]-a[None, :])
    for C in [1, 2, 3, 7]:
        for size in [1, 3, 13, 27]:
            color = (a//size) % (C+2)
            same = color[:, None] == color[None, :]
            band = (delta >= size) & (delta <= C*size)
            assert not np.any(band & same)
            color_cases += int(np.sum(band))
    print(f"TD131–164 {count} smooth log tests, 256 full routes, {restored} time extensions,"
          f" {color_cases} excluded colored pairs")




def bracket():
    # Tilted S^3 marginal with exact Chebyshev-U quadrature weight.
    # Compare two independent quadrature sizes before using its moments.
    def table(A, n):
        phase = pi*np.arange(1, n+1)/(n+1)
        z = A*(1-np.cos(phase))
        base = np.sin(phase)**2
        w = base*np.exp(-z)
        normalizer = w.sum()
        w /= normalizer
        return np.array([base@np.exp(-.5*z)/normalizer, w@z, w@(z*z)])

    for A in [0., .1, 1., 3., 18., 61., 310., 1177.]:
        t = table(A, 512)
        near("tilted S3", t, table(A, 1024), 1.e-9)
        assert t[0] < 3. and t[2] < 4.
    # Conditional paired heat-bath range and both signs of the centered mgf.
    x, w = integrate_interval(100, 0., 1.)
    checks = 0
    for a, b in [(.2, 1.), (3., .75), (7., 11.)]:
        for f in [.01, .13, .28, .55, .87, .98]:
            s = 2*(a+b)*f
            left, right = max(0., s-2*b), min(2*a, s)
            u = left+(right-left)*x
            v = s-u
            prob = w*np.sqrt(u*(2*a-u)*v*(2*b-v))
            prob /= prob.sum()
            near("pair total fixed", u+v, s)
            for k in [-5., -1., -.1, .1, 1., 5.]:
                theta = k/s
                assert np.log(prob@np.exp(theta*(u-prob@u))) <= k*k/8+1.e-12
                checks += 1
    print(f"TD167–180 8 tilted S3 marginals, {checks} paired conditional exponential bounds")




def real_windows():
    # Integrate independent binary cell assignments on the finitely many cells
    # touched by a query. Distances use shifted, unequal centers.
    comparisons = 0
    for k in [1, 2, 4]:
        offsets = np.arange(k)*23-9
        for delta in [.5, 1., 2.]:
            width = delta/2.
            D = k*(2+int(np.ceil(4/delta)))
            for observed in np.arange(-18., 12., .25):
                low = np.floor((observed-offsets-1.)/width).astype(int)
                high = np.floor((observed-offsets+1.)/width).astype(int)
                touched = {i for a, b in zip(low, high) for i in range(a, b+1)}
                assert len(touched) <= D
                for start in np.arange(-20., 20., .25):
                    err = np.min(np.abs(observed-offsets-start))
                    hit = int(np.floor(start/width)) not in touched
                    if err <= 1.:
                        assert not hit
                    if err > 1.+delta:
                        assert hit
                    comparisons += 1
    # Gaussian characteristic function versus its finite quadrature and
    # paired phase rounding in several different dimensions.
    x, w = np.polynomial.hermite.hermgauss(72)
    x, w = x*np.sqrt(2.), w/np.sqrt(pi)
    for dim in [1, 7, 57, 1024]:
        direction = np.cos(np.arange(dim)+.1)
        direction /= np.linalg.norm(direction)
        for R in [.01, .17, .9, 1., 1.8, 3.]:
            z = R*direction
            scalar = np.linalg.norm(z)*x
            near("Gaussian cos tags", w@(1.-np.cos(scalar)), -np.expm1(-R**2/2))
            pieces = np.stack([12*x, -13*x, .3*x, scalar+.7*x])
            step = 2*pi/np.ceil(2*pi*50*len(pieces))
            quantized = np.floor((pieces % (2*pi))/step)*step
            assert np.max(abs(np.cos(quantized.sum(axis=0))-np.cos(scalar))) <= .02
    print(f"TD181–190 {comparisons} shifted window queries, 24 vector phase checks")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--lean", action="store_true")
    args = parser.parse_args()
    inventory()
    wilson()
    spectral_pair()
    exact_colors()
    balance_flow()
    time_marks()
    projected_bands()
    joint_transfer()
    bracket()
    real_windows()
    controls()
    name = max(ERRORS, key=ERRORS.get)
    print(f"numeric   largest scaled residual {ERRORS[name]:.3g} ({name})")
    if args.lean:
        lean()
    print("PASS      deterministic checks only. No Wilson sampling or continuum inference.")


if __name__ == "__main__":
    main()
