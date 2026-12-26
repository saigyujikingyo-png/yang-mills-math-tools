"""NB206. Deterministic algebra and quadrature only, offline, no chain generation."""
import argparse
from fractions import Fraction as F
from itertools import combinations, product
import math
import os
from pathlib import Path
import re
import subprocess
import sys

for _thread_flag in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[_thread_flag] = "1"

import numpy as np


def audit():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / "VerifiedCore"
    release = (core / "lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    libs = sorted((core / ".lake" / "packages").glob("*/.lake/build/lib/lean"))
    assert libs, "Lean -- Mathlib cache missing"
    path = here / "Audit.lean"
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    proc = subprocess.run(["elan", "run", release, "lean", "-j2",
                           "-DwarningAsError=true", str(path)],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, env=env)
    print(proc.stdout, end="")
    proc.check_returncode()
    axioms = re.findall(r"'Source206\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    axioms.extend((key, "") for key in re.findall(
        r"'Source206\.(\w+)' does not depend on any axioms", proc.stdout))
    src = path.read_text()
    declarations = re.findall(r"^theorem (\w+)", src, flags=re.MULTILINE)
    prints = re.findall(r"^#print axioms (\w+)", src, flags=re.MULTILINE)
    assert len(set(declarations)) == len(declarations) == len(axioms) == 70
    assert declarations == prints
    assert sorted(declarations) == sorted(k for k, _ in axioms)
    assert all(not ax or set(ax.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, ax in axioms)
    print("Lean 4.32.0 checked declarations", len(axioms))


def close(a, b, tol=2.e-9):
    assert np.allclose(a, b, rtol=tol, atol=tol), np.max(abs(np.asarray(a)-np.asarray(b)))


def positive(a, tol=1.e-9):
    close(a, a.T, tol)
    assert np.linalg.eigvalsh(a)[0] >= -tol


def exact_balances():
    # Noncommuting choices are tested separately below. Rational identities here
    # use a scalar mode projected to a horizontal and a perpendicular component.
    counts = {"prefixes": 0, "modes": 0, "windows": 0, "limits": 0}
    worst = F(0)
    for N, shift, scale in product((8, 16, 24, 56), range(1, 15), (1, 3, 5)):
        h, t = N // 2, F(1, N)
        p, g, d, qs, ks, prefix = [F(1)], [F(0)], [], [], [], []
        err = F(0)
        for j in range(1, h+1):
            l = F(((shift*j) % 13)+1, scale)
            b2 = p[-1] * F((shift+j) % 7+1, 8) / l
            q, k = b2, b2/(l+t)
            w2, r2 = l*b2/(l+t)**2, t**2*b2/(l+t)**2
            assert k == w2+N*r2
            assert q <= p[-1]+w2+r2
            raw = k-l*q/(1+t)
            assert raw == q*(1-l)*(1+l+t)/((l+t)*(1+t))
            assert raw*(1-l) >= 0
            counts["modes"] += 1
            p.append(w2 * F((shift+j) % 8, 8))
            g.append(w2-p[-1])
            d.append(r2)
            qs.append(q)
            ks.append(k)
            gamma = p[-1]+sum(g)+N*sum(d)
            assert gamma == 1+sum(ks)-sum(p[:-1])
            prefix.append(gamma)
            counts["prefixes"] += 1
            a = F(h-j, h)
            err += q*(F(1, h) + a*t/(l+t))**2
            counts["windows"] += 1
            assert q**2 <= k*(p[-2]+t*q)
            if l >= 1:
                assert k <= p[-2]/(1+t)
        G = sum(prefix)/h
        assert G == 1+sum(F(h-j, h)*(k-p[j]) for j, k in enumerate(ks))
        assert sum(p[1:])+sum(g[1:]) <= h*G
        assert sum(qs) <= 1+(2*h+F(h,N))*G
        assert N*err <= F(8,N)+(10+F(4,N))*G
        worst = max(worst, N*err/(F(8,N)+(10+F(4,N))*G))
        counts["limits"] += 1
    for k in range(1, 301):
        t, l = F(1, 2*k+4), F(1, k+2)
        q = 1/l
        kernel = q/(l+t)
        assert kernel == q*q/(1+t*q)
        counts["windows"] += 1
    print("Exact rational budgets", counts, "largest normalized error cost", float(worst))


def gaussian_blocks():
    # Independent precision matrix vs. sequential conditional innovations.
    # Real pinned oscillators, no gauge modes. All forces and fields are linear.
    rng = np.random.default_rng(26020617)
    Mnorm, Wcost, rel, wrong = [], [], [], []
    solves = 0
    riccati_errors = []
    for N, dim, scale in product((8, 12, 20, 36), (1, 2, 4), (0., .017, .26, 1.1)):
        h, t = N//2, 1./N
        eye = np.eye(dim)
        A = np.kron(2*np.eye(N-1)-np.eye(N-1, k=1)-np.eye(N-1, k=-1), eye)
        slot = lambda j: slice((j-1)*dim, j*dim)
        for j in range(1, h+1):
            raw = rng.standard_normal((dim, dim))
            for k in {j, N-j}:
                A[slot(k), slot(k)] += scale * raw.T @ raw / dim
        cov = np.linalg.inv(A)
        I = np.eye(len(A))
        start = I[:, slot(1)]
        M = cov[slot(1), slot(N-1)]
        cross = cov[slot(1), slot(h)]
        close(M, cross @ np.linalg.solve(cov[slot(h), slot(h)], cross.T))
        Mnorm.append(N*np.linalg.norm(M, 2))
        inv = [None]*(N+1)
        inv[N] = np.zeros_like(eye)
        for j in range(N-1, 0, -1):
            inv[j] = np.linalg.inv(A[slot(j), slot(j)]-inv[j+1])
            positive(eye-inv[j])
        # Backward variance recursion. Avoid inverting a possibly tiny value.
        # The variational optimizer is a linear function on a Gaussian bridge.
        ric = inv[h]
        for j in range(h-1, 0, -1):
            B = inv[j]
            ric = B @ ric @ np.linalg.solve(eye+B@ric, B)
        close(ric, M, 1.e-11)
        riccati_errors.append(np.linalg.norm(ric-M, 2))
        W = np.zeros_like(start)
        s = np.zeros_like(start)
        step = eye.copy()
        prior = eye.copy()
        cum = np.zeros_like(eye)
        G = np.zeros_like(eye)
        sharp = np.zeros_like(eye)
        last = eye.copy()
        innovations = []
        for j in range(1, h+1):
            B = inv[j]
            e = I[:, slot(j)].copy()
            if j > 1:
                e -= I[:, slot(j-1)] @ B
            close(e.T @ cov @ e, B)
            for previous in innovations:
                close(previous.T @ cov @ e, np.zeros_like(eye))
            innovations.append(e)
            X = e @ step
            curr = np.linalg.solve(np.linalg.inv(B)+t*eye, step)
            R = t * e @ curr
            K = step.T @ B @ curr
            q = X.T @ cov @ X
            d = R.T @ cov @ R
            P = curr.T @ curr
            close(K, P+N*d)
            positive(prior + P + d - q)
            positive(prior/(1+t)-K)
            last += K-prior
            cum += N*d
            close(last, P+cum)
            sharp += N*d+q/N
            G += last/h
            a = 1-j/h
            W[slot(j)] = a * curr
            s += X/h + a*R
            prior, step = P, curr
            solves += 1
        close(start-A @ W, s)
        close(cov[slot(h)] @ s, cov[slot(h)] @ start)
        R2 = s.T @ cov @ s
        C2 = W.T @ W
        positive(R2-M)
        positive(8/N*eye+(10+4/N)*G-N*R2)
        positive(G/2-C2/N)
        positive(5*(sharp+prior)-N*M)
        positive(eye-G)
        opt = start.T @ np.linalg.solve(I+N*N*A, cov @ start)
        budget = R2+C2/N**2
        positive(budget-opt)
        Wcost.append(N*np.linalg.norm(budget, 2))
        rel.append(np.linalg.norm(s-(start-A@W), 2))
        wrong.append(np.linalg.norm(start-A@W-sum(
            innovations[j] @ eye/h for j in range(h)), 2))
    print("Pinned Gaussian bridges", len(rel), "one-step solves", solves,
          "max N||M||, certificate", max(Mnorm), max(Wcost),
          "max telescoping error", max(rel), "omitting response terms", max(wrong))
    assert max(wrong) > .01
    print("Backward variance, Gaussian max absolute error", max(riccati_errors))


def circular_row(m, beta, N, coupling, index):
    # Independent nonlinear angular chain. Solve equations only on a single
    # circular slice and propagate weighted moments, not a sampled trajectory.
    h, t = N//2, 1/N
    y = 2*np.pi*np.arange(m)/m
    z = y[None, :]-y[:, None]
    mag = np.exp(beta*(coupling*np.cos(2*y)+.13*np.sin(y)))
    mp = -2*coupling*np.sin(2*y)+.13*np.cos(y)
    E = np.exp(beta*(np.cos(z)-1))
    K = E*mag[None, :]
    S = E*np.sqrt(mag[:, None]*mag[None, :])
    S /= np.linalg.norm(S, 2)
    dt = np.fft.fftfreq(m, 1/m)
    D = np.fft.ifft(1j*dt[:, None]*np.fft.fft(np.eye(m), axis=0), axis=0).real/np.sqrt(beta)
    close(D @ np.sin(y), np.cos(y)/np.sqrt(beta))
    source = np.sqrt(beta)*np.sin(z)
    rows = [E[:, index]]
    for _ in range(N-1):
        next_row = K@rows[-1]
        rows.append(next_row/next_row.max())
    p = np.eye(m)[index]
    u, v = p.copy(), p.copy()
    start = np.zeros(m)
    err = np.zeros(m)
    variance = naive = G = dsum = full_cost = 0.
    prefix = 1.
    max_ward = 0.
    rows_ric = []
    for j in range(1, h+1):
        prob = K*rows[N-j-1][None, :]
        prob /= prob.sum(1, keepdims=True)
        xi = source - np.sum(prob*source, axis=1, keepdims=True)
        rows_ric.append((prob, xi))
        A = (D.T @ (prob[:, :, None]*D[None, :, :])) / prob[:, :, None]
        f = np.linalg.solve(A+t*np.eye(m)[None, :, :], xi[..., None])[..., 0]
        w = f @ D.T
        r = t*f
        close((prob*r).sum(1), 0.)
        b = (prob*xi*f).sum(1)
        close(b, (prob*(w*w+N*r*r)).sum(1))
        v_prev = v.sum()
        q = v@((prob*xi**2).sum(1))
        d = v@((prob*r**2).sum(1))
        nw = v @ (prob*w*w)
        close(v @ b, nw.sum()+N*d)
        assert q <= v_prev+nw.sum()+d+1.e-10
        # Independent check with the logarithmic derivative of the original
        # two neighbouring links and magnetic potential at a fixed next point.
        j2 = (index+3*j) % m
        next_prob = K*rows[N-j-2][None, :]
        next_prob /= next_prob.sum(1, keepdims=True)
        xi_next = source[:,j2]-(next_prob*source).sum(1)
        direct = -w @ D.T - w*(-source+np.sqrt(beta)*mp+source[:,j2])
        defect = np.max(np.abs(direct+w*xi_next+r-xi))
        max_ward = max(max_ward, defect)
        a = 1-j/h
        delta = xi/h+a*r
        variance += v@((prob*delta**2).sum(1))
        naive += q/h**2+a*a*d
        full_cost += a*a*nw.sum()/N**2
        prefix += v@b - v_prev
        dsum += d
        close(prefix, nw.sum()+N*dsum)
        G += prefix/h
        if j == 1:
            start = p @ (prob*xi)
        else:
            start = start @ prob
        err = err @ prob + u @ (prob*delta)
        u = u @ (prob*w)
        p = p @ prob
        v = nw
    close(p.sum(), 1.)
    close(start, err)
    M = (start*start/p).sum()
    assert M <= variance+1.e-12
    assert N*variance <= 8/N+(10+4/N)*G+1.e-10
    assert N*full_cost <= G/2+1.e-12
    mat = np.linalg.matrix_power(S, h)
    row = mat[index]
    close(row**2/(row@row), p)
    raw = (S[index]*source[index]) @ np.linalg.matrix_power(S, h-1)
    df = (raw-row*(row@raw)/(row@row))/np.linalg.norm(row)
    close(M, df@df)
    ric = None
    for prob, xi in reversed(rows_ric):
        if ric is None:
            ric = (prob*xi**2).sum(1)
            continue
        # Stiff centered variational equation. Quotient by constants before
        # solving, retaining the rank-one correction to the variance.
        assert np.all(ric > 0)
        form = D.T @ ((prob/ric)[:, :, None]*D[None, :, :])
        form += np.eye(m)[None, :, :]*prob[:, :, None]-prob[:, :, None]*prob[:, None, :]
        load = (prob*xi)[:, :-1]
        out = np.linalg.solve(form[:, :-1, :-1], load[..., None])[..., 0]
        ric = (out*load).sum(1)
    rb = ric[index]
    assert M <= rb+1.e-10 and rb <= variance+1.e-10
    return np.array([M, G, N*(full_cost+variance), N*(variance-naive),
                     N*rb, N*variance]), max_ward


def angles():
    defect, costs, dropped = [], [], []
    ratios, margins = [], []
    for beta, N, c, a in product((.65, 1.25, 1.8), (8, 16), (.0, .45), (0, 1, 2)):
        # Both odd grids contain the three start angles.
        c1, _ = circular_row(45, beta, N, c, 15*a)
        c2, gap = circular_row(75, beta, N, c, 25*a)
        close(c1, c2, 2.e-8)
        defect.append(gap)
        costs.append(c2[2])
        dropped.append(c2[3])
        ratios.append(c2[4]/c2[5])
        margins.append(c2[4]-N*c2[0])
    assert max(defect) < 1.e-7
    print("Backward variance, angular ratio range", min(ratios), max(ratios),
          "max excess over N*M", max(margins))
    assert max(dropped) > .001
    print("Nonlinear angular checks", len(costs), "max Ward error", max(defect),
          "max cost", max(costs), "omitting same-step cross", max(dropped))



def mul(x, y):
    x, y = np.asarray(x), np.asarray(y)
    a, v = x[..., :1], x[..., 1:]
    b, w = y[..., :1], y[..., 1:]
    return np.concatenate([a*b-(v*w).sum(axis=-1, keepdims=True),
                           a*w + b*v + np.cross(v, w)], axis=-1)


def conj(x):
    return x*np.array([1., -1., -1., -1.])


def random_unit(rng, n):
    x = rng.standard_normal((n, 4))
    return x/np.linalg.norm(x, axis=-1, keepdims=True)


def exp3(v):
    radius = np.linalg.norm(v, axis=-1, keepdims=True)
    return np.concatenate([np.cos(radius), v*np.sinc(radius/np.pi)], axis=-1)


def rotate(x, r):
    return mul(mul(x, np.concatenate([np.zeros_like(r[..., :1]), r], axis=-1)), conj(x))[..., 1:]


def lattice(side):
    sites = list(product(range(side), repeat=3))
    ix = {site: j for j, site in enumerate(sites)}
    def shift(a, i):
        w = list(a)
        w[i] = (w[i]+1) % side
        return tuple(w)
    starts, ends, signs, faces = [], [], [], []
    for node, a in enumerate(sites):
        for i in range(3):
            starts.append(node)
            ends.append(ix[shift(a, i)])
            signs.append((-1)**sum(a[:i]))
            for j in range(i+1, 3):
                faces.append([3*node+i, 3*ix[shift(a, i)]+j,
                              3*ix[shift(a, j)]+i, 3*node+j])
    return tuple(map(np.array, (starts, ends, signs, faces)))


def magnet(y, faces):
    a, b, c, d = faces.T
    return mul(mul(y[a], y[b]), conj(mul(y[d], y[c])))


def gauss(x, head, tail):
    A = np.concatenate([rotate(x, np.broadcast_to(r, (len(x), 3)))[:, :, None]
                        for r in np.eye(3)], axis=2)
    G = np.zeros((len(x), 3, max(head)+1, 3))
    edge = np.arange(len(x))
    G[edge, :, head, :] = np.eye(3)
    G[edge, :, tail, :] = -A
    return G.reshape(3*len(x), -1)


def parity_spins():
    head, tail, sign, _ = lattice(2)
    mat = np.zeros((3, 8, 8))
    mat[np.arange(len(sign)) % 3, head, tail] = sign
    for i, j in product(range(3), repeat=2):
        close(mat[i]@mat[j]+mat[j]@mat[i], (2 if i == j else 0)*np.eye(8))
    P = (np.eye(8)+mat.sum(0)/math.sqrt(3))/2
    close(P@P, P)
    vals, vec = np.linalg.eigh(P)
    assert np.count_nonzero(vals > .5) == 4
    k = np.sqrt(2)*vec[:, -4:]
    close(k@k.T, 2*P)
    return k


def center_count():
    head, tail, sign, faces = lattice(2)
    n = len(head)
    mask = [0]*n
    for i, face in enumerate(faces):
        for e in face:
            mask[e] |= 1 << i
    assert all(q.bit_count() == 4 for q in mask)
    tested = 0
    least = n
    for d in range(7):
        for support in combinations(range(n), d):
            t = (1 << n)-1
            for e in support:
                t ^= mask[e]
            f = t.bit_count()
            assert n <= 4*d+f
            assert 2*(f+d) >= n//2
            least = min(least, 2*(f+d))
            tested += 1
    # d>=7 gives 2*d>n/2 with no need to list its masks.
    print("Parity cell center assignments", tested, "least cost tested", least,
          "universal bound", n/2, "noncentral", n*(1-1/math.sqrt(3)))


def wilson_geometry():
    rng = np.random.default_rng(20306)
    k = parity_spins()
    count = 0
    ward_err = []
    for side in (2, 4, 6):
        start, end, signs, face = lattice(side)
        coords = np.array(list(product(range(side), repeat=3)))
        spin = k[(coords%2)@np.array([4, 2, 1])]
        sharp = np.outer(signs, [1., 0., 0., 0.])
        ground = mul(spin[start], conj(spin[end]))
        close(magnet(ground, face), np.array([1., 0., 0., 0.]))
        close(magnet(sharp, face), np.array([-1., 0., 0., 0.]))
        close((sharp*ground).sum(1), np.ones(len(signs))/math.sqrt(3))
        for _ in range(24):
            edge = random_unit(rng, len(end))
            key = random_unit(rng, len(coords))
            z = rng.standard_normal((len(coords), 3))
            y = mul(mul(key[start], edge), conj(key[end]))
            x = random_unit(rng, len(end))
            # Exact product rule with a time-key variation. Check sign by
            # separately differentiating all incident electric plaquettes.
            def electric(u, g):
                return (u*mul(mul(g[start], edge), conj(g[end]))).sum()
            eps = 2.e-6
            lhs = (electric(x, mul(exp3(eps*z), key))
                   -electric(x, mul(exp3(-eps*z), key)))/(2*eps)
            xdot = z[start]-rotate(x, z[end])
            rhs = -(mul(np.column_stack([np.zeros(len(end)), xdot]), x)*y).sum()
            ward_err.append(abs(lhs-rhs))
            close(lhs, rhs, 3.e-8)
            close(magnet(edge, face)[:, 0], magnet(y, face)[:, 0])
            # Alternate small perturbations off the center with general edges.
            for test in (y, mul(sharp, exp3(0.004*xdot))):
                e = len(end)-(sharp*test).sum()
                d = len(face)-magnet(test, face)[:, 0].sum()
                Q = (test[:, 1:]**2).sum()
                assert e+d >= len(face)/2-5*np.sqrt(2*len(end)*Q)-1.e-10
                count += 1
        if side == 4:
            G = gauss(sharp, start, end)
            lam = np.linalg.eigvalsh(G.T@G)
            momenta = 4*(np.sin(np.pi*coords/side)**2).sum(1)
            close(lam, np.sort(np.repeat(momenta, 3)))
            trace = 3*np.sum(1/momenta[1:])
            close(trace, np.sum(1/lam[3:]))
            # NB40a. Move the initial field to the regular stratum.
            D = G[::3, ::3]
            basis = np.linalg.svd(D, full_matrices=True)[0][:, -3:]
            B = basis @ np.array([[0., 0., 0.], [1., 0., 0.], [0., 1., 0.]])
            v = np.outer(basis[:, 0], [0., 0., 1.]).reshape(-1)
            close(G.T@v, 0.)
            errors = []
            for e in (.03, .003, .0003, .00003):
                W = gauss(mul(exp3(e*B), sharp), start, end)
                assert np.linalg.matrix_rank(W) == W.shape[1]
                projection = W@np.linalg.lstsq(W, v, rcond=None)[0]
                errors.append(np.linalg.norm(projection))
            assert errors[-1] < .002*errors[0] and max(errors) < .1
            print("4^3 true edge geometry, inverse trace, longitudinal overlap", trace, errors)
    print("Original plaquette inequalities", count, "max time-key Ward error", max(ward_err))
    center_count()



def loop_response(m, cutoff, beta, N, xinit):
    # True SU(2) spatial square with four separate simultaneous vertex gauge
    # rotations. The stationary class density of a plaquette is semicircular.
    th = np.arange(1, m+1)*np.pi/(m+1)
    z = np.cos(th)
    weight = 2/(m+1)*np.sin(th)**2
    rank = np.arange(1, cutoff+1, dtype=float)
    U = np.sin(th[:, None]*rank)/np.sin(th[:, None])
    close(U.T @ (weight[:, None]*U), np.eye(cutoff))
    e = np.exp(beta*(z-1.))
    coeff = ((weight*e) @ U)/rank
    dcoeff = ((weight*e*z) @ U)/rank  # derivative ignoring common exp(-beta)
    ker = coeff**4
    scaled = ker/ker[0]
    ex = rank*(-1.)**(rank-1)
    dex = -ex*(rank**2-1)/3
    endpoint = rank*xinit**(rank-1)
    right = U @ (scaled*endpoint)
    su = np.sqrt(weight*e)
    S = (su[:, None]*U*scaled) @ (su[:, None]*U).T
    # Keep the full arc from the incoming neighbouring sheet back to xinit.
    lograt = []
    rnorm = np.linalg.norm(right*su)
    for _ in range(N-2):
        new = U @ (scaled*(U.T @ (weight*e*right)))
        nextnorm = np.linalg.norm(new*su)
        lograt.append(nextnorm/rnorm)
        rnorm = nextnorm
        right = new
    assert min(np.diff(lograt)) > -1.e-10
    close(right*su, np.linalg.matrix_power(S, N-2) @ (su*(U @ (scaled*endpoint))), 1.e-11)
    col = U.T@(weight*e*right)
    q1 = dex @ (ker*col)
    q2 = ex @ ((4*coeff**3*dcoeff)*col)
    den = ex @ (ker*col)
    assert den > 0
    # Body direction v_i=axis*x_i/2. Holonomy is -cos(2*t) at time t.
    self_var = (4*q1/beta+.25*q2)/den
    # Independent finite-difference Hessian along the holonomy curve.
    def logrow(time):
        s = 2*time
        basis = ex if s == 0 else (-1.)**(rank-1)*np.sin(rank*s)/np.sin(s)
        return np.log(basis@(ker*col))
    h = .0017
    fd2 = (-2*logrow(2*h)+32*logrow(h)-30*logrow(0))/(12*h*h)
    fd_var = fd2/beta+.25*q2/den
    close(fd_var, self_var, 5.e-6)
    # Sign symmetry of the true future derivative at xinit=-1 is also exact.
    return self_var, q2/den, lograt[-1]


def square_check():
    rows = []
    for beta, N, end in product((.5, 1., 2., 4., 6., 9.), (8, 16), (-1., 1.)):
        u = loop_response(56, 30, beta, N, end)
        v = loop_response(98, 50, beta, N, end)
        close(np.array(u), np.array(v), 5.e-8)
        assert 0 < v[0] < 4*beta and abs(v[1]) <= 4
        if end == -1 and N == 16:
            rows.append((beta, v[0], v[0]**2/(1+v[0]/N)))
    print("SU(2) single-square quadratures", 24, "N=16 (beta, q, K lower bound)")
    for row in rows:
        print(" ", *(f"{x:.9g}" for x in row))


def projected_gram():
    # Form compression to a closed subspace which need not commute with A.
    # The finite matrices here act on centered functions only.
    rng = np.random.default_rng(20641)
    diagonal_lo = diagonal_hi = 0
    margin = 0.
    correction = 0.
    counts = 0
    for n, N, rank in product((6, 13, 25), (8, 24, 80, 1024), (2, 4, 5)):
        for _ in range(7):
            low = n//2
            t, a = 1/N, 1+1/N
            lam = np.r_[10**rng.uniform(-6, -.01, low),
                        10**rng.uniform(.01, 2., n-low)]
            V = np.linalg.qr(rng.standard_normal((n, rank)))[0]
            raw = rng.standard_normal((n, 3))
            ctrl = raw/np.sqrt(np.sum(lam[:, None]*raw**2, axis=0))
            obs = V.T @ ctrl
            Q = obs.T @ obs
            K = ctrl.T @ (ctrl/(lam[:, None]+t))
            Abar = V.T @ (lam[:, None]*V)
            obar = obs.T @ np.linalg.solve(Abar+t*np.eye(rank), obs)
            positive(K-obar)
            B = V[:low].T
            T = B.T @ B
            F = a*np.diag(1/(1-lam[:low]))-T
            c = B.T @ obs
            rhs = (1/a+t)*Q + c.T @ np.linalg.solve(F, c)/a
            direct = (V.T * (np.minimum(lam, 1)+t)) @ V
            close(rhs, obs.T @ np.linalg.solve(direct, obs)+t*Q, 1.e-8)
            positive(rhs-obar-t*Q)
            positive((N+t)*Q-rhs, 1.e-7)
            diag = (1/a+t)*Q + c.T @ np.linalg.solve(np.diag(np.diag(F)), c)/a
            vals = np.linalg.eigvalsh(diag-rhs)
            correction = max(correction, max(abs(vals)))
            diagonal_lo += int(min(vals)<-1.e-7)
            diagonal_hi += int(max(vals)>1.e-7)
            margin = max(margin, np.linalg.norm(rhs-obar-t*Q, 2))
            counts += 1
    assert diagonal_hi > counts//2 and diagonal_lo > counts//2
    print("Compressed low-root matrices", counts, "diag-only below / above", diagonal_lo,
          diagonal_hi, "max diag-only distortion", correction,
          "max compression margin", margin)


def posterior_score():
    # Finite positive quadrature checks the sign of the two endpoint
    # derivatives, not convergence of any high-dimensional Haar integral.
    rng = np.random.default_rng(20668)
    errs, omitted, flipped = [], [], []
    for side, beta in product((2, 4), (.4, 1.1, 3.2)):
        i, j, _, _ = lattice(side)
        n, count = len(i), 23
        for _ in range(12):
            x, y = random_unit(rng, n), random_unit(rng, n)
            k = random_unit(rng, count*side**3).reshape(count, side**3, 4)
            g, r = k[:, i], conj(k[:, j])
            a, b = rng.normal(size=(2, n, 3))/np.sqrt(3*n)
            s = mul(np.column_stack([np.zeros(n), a]), x)
            w = mul(np.column_stack([np.zeros(n), b]), y)
            def align(z):
                return mul(mul(g, z), r)
            def logposterior(t):
                e = beta*(mul(exp3(t*a), x)*align(mul(exp3(t*b), y))).sum((1, 2))
                return e-np.logaddexp.reduce(e)
            p = np.exp(logposterior(0.))
            close(p.sum(), 1.)
            h1 = np.sqrt(beta)*(s*align(y)).sum((1, 2))
            h2 = np.sqrt(beta)*(x*align(w)).sum((1, 2))
            h1 -= p@h1
            h2 -= p@h2
            eps = 2.e-5
            fd = (logposterior(eps)-logposterior(-eps))/(2*eps*np.sqrt(beta))
            errs.append(max(abs(fd-h1-h2)))
            omitted.append(max(abs(fd-h1)))
            flipped.append(max(abs(fd-h1+h2)))
    assert max(errs) < 2.e-8 and min(omitted) > .01 and min(flipped) > .01
    print("Temporal electric score", len(errs), "max error", max(errs),
          "omitting receiver term", max(omitted), "flipping sign", max(flipped))


def temporal_pair():
    # One raw transition plus its nonconstant temporal-key modes. The first
    # block consists of key-independent scalar and spatial fields. Spatial
    # derivatives preserve that subspace but their adjoints need not.
    rng = np.random.default_rng(20664)
    count = 0
    upper = lower = max_omitted = 0.
    for m, k, r, h in product((3, 5), (2, 4), (2, 3), (2, 4, 8)):
        data = []
        for j in range(h):
            S = rng.normal(size=(m+k, r))/np.sqrt(m)
            Dbar = rng.normal(size=(r, m))/np.sqrt(m)
            dkey = rng.normal(size=(k, k))/np.sqrt(k)
            # Uniformly invertible on the nonconstant block at fixed size.
            dkey = dkey.T @ dkey + .15*np.eye(k)
            D = np.block([[Dbar, rng.normal(size=(r, k))/np.sqrt(k)],
                          [np.zeros((r, m)), rng.normal(size=(r, k))/np.sqrt(k)]])
            data.append((S, D, dkey))
        previous = 1.e9*np.eye(r)
        for N in (4, 8, 32, 128, 512):
            nu = N**(-2)
            exact = red = extra = None
            for S, D, key in reversed(data):
                U = np.eye(m+k)
                U[m:, m:] += key.T @ key/nu
                V = np.eye(m)
                if red is None:
                    H = S[m:, :]
                    extra = np.zeros((r, r))
                else:
                    B = exact+nu*np.eye(r)
                    mat = np.kron(np.eye(2), B)
                    U += D.T @ np.linalg.solve(mat, D)
                    small = D[:r, :m]
                    W0 = np.linalg.solve(red+nu*np.eye(r), small)
                    V += small.T @ W0
                    W = W0 @ np.linalg.solve(V, S[:m, :])
                    extra = W.T @ extra @ W
                    H = S[m:, :] - D[:r, m:].T @ W
                exact = S.T @ np.linalg.solve(U, S)
                red = S[:m, :].T @ np.linalg.solve(V, S[:m, :])
                E = key.T @ key+nu*np.eye(k)
                Z = key @ np.linalg.solve(E, H)
                err = H-key.T@Z
                lift = nu * H.T @ np.linalg.solve(E, H)
                close(lift, err.T@err+nu*Z.T@Z, 1.e-10)
                extra += lift
                positive(exact-red, 1.e-7)
                positive(red+extra-exact, 1.e-7)
                lower = max(lower, np.linalg.norm(exact-red, 2))
                upper = max(upper, np.linalg.norm(red+extra-exact, 2))
                count += 1
            positive(previous-exact, 1.e-7)
            previous = exact
            max_omitted = max(max_omitted, N*np.linalg.norm(exact-red, 2))
    assert min(upper, lower) > .01
    print("Temporal posterior, projected <= pair <= lifted", count,
          "max margins", lower, upper, "max N times omitted", max_omitted)


def tilt_and_tails():
    stats = []
    for m in (88, 132):
        th = np.arange(1, m+1)*np.pi/(m+1)
        z = np.cos(th)
        gw = 2/(m+1)*np.sin(th)**2
        sums = []
        for t in np.linspace(0., 90., 31):
            x = gw*np.exp(t*(z-1))
            x /= x.sum()
            for a in np.linspace(0., 1., 9):
                # Integrate out the two remaining angular variables exactly.
                r2 = a*a*z*z+(1-a*a)*(1-z*z)/3
                tilt = t*a*a*(x@z)
                tr = t*(x@(z*r2))
                close(4*(x@r2), 1+tilt-tr)
                assert x@r2 >= 1/(4+t)-2.e-14
                sums.append((4+t)*(x@r2))
        stats.append(sums)
    close(np.array(stats[0]), np.array(stats[1]))
    rational = 0
    for N, j in product((8, 16, 32, 128, 2048), range(1, 82)):
        assert F(N)**(16+13*(j-1)-20*j) <= F(N)**(-4*j)
        # NB48 uses 13/2-12 for the cost of the conditional exceptional term.
        assert F(N)**(8+13-24) == F(N)**(-3)
        rational += 1
    print("Tilted-sphere checks", len(stats[0]), "least angular ratio", min(stats[0]),
          "exact rare-exponent checks", rational)


def local_center():
    # Every matrix coefficient is a sum of small integers. Check all ordered
    # face pairs and actual second variations with both electric neighbours.
    start, end, sign, face = lattice(6)
    n = len(face)
    B = np.zeros((n, n))
    B[np.arange(n)[:, None], face] = [1., 1., -1., -1.]
    L = B @ B.T
    R = L @ L
    close(np.diag(R), 28.)
    p, q = np.where(abs(L) == 1)
    assert len(p) == n*12
    coplanar = (p%3 == q%3)
    close(L[p, q]*R[p, q], np.where(coplanar, 10, 8))
    ids = np.arange(n).reshape(6, 6, 6, 3)
    triples = 0
    for i, ax in enumerate((2, 1, 0)):
        cur = ids[..., i].reshape(-1)
        pre = np.roll(ids[..., i], 1, axis=ax).reshape(-1)
        cap = np.roll(ids[..., i], -1, axis=ax).reshape(-1)
        assert np.all(R[cur, pre] == -4) and np.all(R[cur, cap] == -4)
        assert np.all(R[pre, cap] == 0)
        triples += len(cur)
    rng = np.random.default_rng(206510)
    cur = 0
    cases = []
    for cop in (False, True):
        tar = q[(p == cur) & (coplanar == cop)][0]
        e = list(set(face[tar]) & set(face[cur]))[0]
        s = np.ones(n)
        s[e] = -1.
        cases.append((s, B[cur] + L[cur, tar]*B[tar], (cur, tar), -4 if cop else -8))
    s = np.ones(n)
    s[ids[0, 1:4, :, 0].ravel()] = -1
    group = ids[0, 0, [5, 0, 1], 0]
    cases.append((s, B[group].sum(axis=0), group, -4))
    min_gain = 1.e8
    fd_error = 0.
    total = 0
    for s, w, picked, cap in cases:
        fsign = s[face].prod(axis=1)
        assert all(fsign[r] == -1 for r in picked)
        base = np.outer(s, [1., 0., 0., 0.])
        angle = np.outer(w, [.36, .48, .8])
        curv_m = fsign @ (B@w)**2
        worst = curv_m + 2*(w@w)
        assert worst <= cap
        for seed in range(16):
            x, z = (base, base) if seed == 0 else (random_unit(rng, n), random_unit(rng, n))
            def inc(t):
                y = mul(exp3(t*angle), base)
                return np.sum((base-y)*(x+z)) + np.sum(fsign-magnet(y, face)[:, 0])
            d = .0003
            numeric = (inc(d)+inc(-d))/d**2
            exact = curv_m+np.sum((w**2)[:, None]*base*(x+z))
            fd_error = max(fd_error, abs(numeric-exact))
            close(numeric, exact, 3.e-5)
            min_gain = min(min_gain, -min(inc(.01), inc(-.01)))
            total += 1
    assert min_gain >= .0001
    b = 64
    m = 3*b*b*(b-1)
    f = 3*b*(b-1)**2
    slack = F(f, 2) - (1-F(15, 26))*m - 12*b*b
    assert slack > b*b
    print("Local signed plaquette Hessians", len(p), "adjacent,", triples,
          "triples,", total, "field tests, max finite-difference error", fd_error,
          "least descent", min_gain, "cube margin >", float(slack))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--lean", action="store_true")
    args = parser.parse_args()
    if sys.flags.optimize:
        raise RuntimeError("This audit needs assertions enabled.")
    exact_balances()
    gaussian_blocks()
    wilson_geometry()
    local_center()
    square_check()
    angles()
    projected_gram()
    temporal_pair()
    posterior_score()
    tilt_and_tails()
    if args.lean:
        audit()
    print("NB finite checks passed. No production sampling.")
