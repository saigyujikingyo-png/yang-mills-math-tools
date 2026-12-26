"""DC independent finite checks on synthetic data. No writes, downloads or production runs."""
import os
os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
                  MKL_NUM_THREADS="1")
from fractions import Fraction as Fr
from itertools import product, permutations
import math
from pathlib import Path
import re
import subprocess
import sys
import numpy as np

base = Path(__file__).resolve().parent
rng = np.random.default_rng(2181226)


def audit():
    core = base.parents[3] / "VerifiedCore"
    toolchain = (core / "lean-toolchain").read_text().strip()
    assert toolchain == "leanprover/lean4:v4.32.0"
    pkgs = sorted((core / ".lake/packages").glob("*/.lake/build/lib/lean"))
    assert any((p / "Mathlib").is_dir() for p in pkgs)
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, pkgs)))
    src = base / "Audit.lean"
    code = src.read_text()
    assert not re.search(r"\b(?:admit|sorry|axiom|unsafe|partial)\b", code)
    names = re.findall(r"^theorem (\w+)", code, re.M)
    reports = re.findall(r"^#print axioms (\w+)", code, re.M)
    assert names and len(names) == len(set(names))
    assert sorted(names) == sorted(reports)
    job = subprocess.run(["elan", "run", toolchain, "lean", "-j2",
                          "-DwarningAsError=true", str(src)], env=env,
                         text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    print(job.stdout, end="")
    job.check_returncode()
    listed = re.findall(r"'Cardinal218\.(\w+)' depends on axioms: \[([^\]]+)\]",
                        job.stdout)
    listed += [(x, "") for x in re.findall(
        r"'Cardinal218\.(\w+)' does not depend on any axioms", job.stdout)]
    assert sorted(x for x, _ in listed) == sorted(names)
    for name, ax in listed:
        assert not ax or set(ax.split(", ")) <= {
            "propext", "Classical.choice", "Quot.sound"}, (name, ax)
    print(toolchain, len(listed), "theorems individually checked")


def close(a, b, tol=3e-10):
    if not np.allclose(a, b, atol=tol, rtol=tol):
        raise AssertionError((np.max(np.abs(np.asarray(a)-b)), tol))


def le(a, b, tol=3e-10):
    if not np.all(np.asarray(a) <= np.asarray(b)+tol*(1+np.abs(b))):
        raise AssertionError(np.max(np.asarray(a)-b))


def pos(*shape):
    return np.exp(rng.uniform(-2.6, 2.6, size=shape))


def norm(x, axis=None):
    return x/x.sum(axis=axis, keepdims=True)


def spectrum(a):
    return np.linalg.svd(a, compute_uv=False)


def mm(seq):
    p = seq[0]
    for x in seq[1:]:
        p = p @ x
    return p


def lifted(a, g, h):
    return g.T @ a @ h


def inc(labels):
    return np.eye(max(labels) + 1)[labels]


def ht(a, p, q):
    return a / np.sqrt(np.outer(p, q))


def neg(t, p, q, b):
    z = np.block([[t*np.diag(p), -b], [-b.T, t*np.diag(q)]])
    return np.count_nonzero(np.linalg.eigvalsh(z) < -2.e-12)


def posindex(a):
    return np.count_nonzero(np.linalg.eigvalsh(a) > 2.e-11)


def root(a):
    e, v = np.linalg.eigh(a)
    le(0., e)
    return (v * np.sqrt(np.maximum(e, 0))) @ v.T


def array_rates(spec, heat, length, cap):
    # spec has m rows and equal lengths, padded with zeros if necessary.
    m = len(spec)
    assert m >= 2 and m % 2 == 0
    z = np.arange(1, length+1)
    prices = 2.**(-z)
    taus = 2.**(-z/m)
    ranks = (spec[None, :, :] > taus[:, None, None]).sum(2)
    ords = (heat[None, :] > prices[:, None]).sum(1)
    med = np.sort(ranks, axis=1)[:, m//2-1]
    excess = prices @ np.maximum(0., med-ords)
    trial = np.prod(spec, axis=0)**2
    le((trial[None, :] > prices[:, None]*(1+5.e-13)).sum(1), med)
    le(trial.sum(), cap*2.**(-length)+prices@med)
    le(prices @ ords, 2*heat.sum())
    le(trial.sum(), cap*2.**(-length)+2*heat.sum()+excess)
    return excess, ranks, ords, taus


def confirm_chains():
    # A finite two-element gauge group acts simultaneously on row and hidden state.
    # The uncovered step and its gauge-projected step are kept distinct.
    count = masks = forms = features = subwords = points = 0
    gap = markov_error = bound_residual = 0.
    for n, d, coupling in product((4, 6, 8), (4, 6), (.4, 1.65)):
        h = rng.normal(size=(d//2, 4))
        h /= np.linalg.norm(h, axis=1)[:, None]
        h = np.vstack((h, -h))
        v0 = rng.normal(scale=.28, size=d//2)
        v = np.r_[v0, v0]
        r = np.array([-1., 1.])
        K = np.exp(coupling*h @ h.T)
        E = np.exp(coupling*np.outer(r, r))
        D = np.exp(v[None, :]+.87*coupling*np.outer(r, h[:, 0])).ravel()
        full = np.arange(2*d)
        obs = np.repeat([0, 1], d)
        hid = full % d
        flip = np.eye(2*d)[(1-obs)*d+(hid+d//2) % d]
        P = (np.eye(2*d)+flip)/2
        K0 = np.outer(D, D)*np.kron(E, K)
        lam = np.linalg.eigvalsh(K0)[-1]
        U = K0/lam
        S = P @ U @ P
        close(U @ P, S)
        close(S, S.T)
        powm = np.linalg.matrix_power
        Sn = powm(S, n)
        Ut = powm(U, n)
        gap = max(gap, np.trace(Ut-Sn))
        c = np.sqrt(S.diagonal())
        N, Z = c @ Sn @ c, np.sum(Sn**2)
        gamma = N/Z
        Zheat = np.trace(Sn)
        le(1, gamma)
        le(N, np.trace(S))
        heat = np.maximum(np.linalg.eigvalsh(S), 0.)[::-1]**n
        close(heat.sum(), Zheat)
        # The feature operator has exactly the physical positive eigenvalues.
        R, W = root(E), root(K)
        C = P @ (D[:, None]*np.kron(R, W))/np.sqrt(lam)
        close(C @ C.T, S)
        ev, zvec = np.linalg.eigh(C.T @ C)
        zvec = zvec[:, ::-1]
        close(ev[::-1]**n, heat)
        sum_open = np.zeros_like(S)
        sum_p = sum_q = 0.
        for f in product(range(2), repeat=n-1):
            states = [full] + [full[obs == x] for x in f] + [full]
            A = [U[np.ix_(a, b)] for a, b in zip(states, states[1:])]
            p0 = mm(A)
            sum_open += p0
            q0 = c[:, None]*p0*c[None, :]
            pf, qf = (Sn*p0).sum()/Z, q0.sum()/N
            sum_p += pf
            sum_q += qf
            Q = norm(q0)
            true = norm(Sn*p0)
            le(true, gamma*qf/pf*Q)
            w = true/np.outer(true.sum(1), true.sum(0))
            # Adjacent edge tables under the full observed word.
            l = [c]
            for a in A:
                l.append(l[-1] @ a)
            b = [c]
            for a in A[::-1]:
                b.insert(0, a @ b[0])
            mass = l[-1] @ c
            close(mass, q0.sum())
            edge = [l[j][:, None]*a*b[j+1][None, :]/mass for j, a in enumerate(A)]
            rho = [x*y/mass for x, y in zip(l, b)]
            # Coarse cells contain neighbours on the quaternion sphere.
            labels = np.arange(d)
            pair = np.unravel_index(np.argmax(h@h.T-3*np.eye(d)), (d, d))
            labels[pair[0]] = pair[1]
            labels = np.unique(labels, return_inverse=True)[1]
            diameter = np.linalg.norm(h[pair[0]]-h[pair[1]])
            parts = [inc(labels[hid[t]]+(d-1)*obs[t]) if len(t) == 2*d
                     else inc(labels) for t in states]
            if count % 2 == 0:
                parts = [np.eye(len(s)) for s in states]
                diameter = 0.
            eta = 0.
            tables = []
            mus = [r0@g for r0, g in zip(rho, parts)]
            for j, a in enumerate(edge):
                p = lifted(a, parts[j], parts[j+1])
                close(p.sum(1), mus[j])
                close(p.sum(0), mus[j+1])
                tables.append(p)
                raw = a/np.outer(rho[j], rho[j+1])
                tab = p/np.outer(mus[j], mus[j+1])
                error = abs(np.log(raw/(parts[j]@tab@parts[j+1].T))).max()
                le(error, 4*coupling*diameter)
                eta += error
                points += a.size
            markov_error = max(markov_error, eta)
            prod = mm([ht(p, mus[j], mus[j+1]) for j, p in enumerate(tables)])
            cr = prod / np.sqrt(np.outer(mus[0], mus[-1]))
            Qbar = np.outer(rho[0], rho[-1]) * (parts[0]@cr@parts[-1].T)
            close(Qbar.sum(), 1)
            le(Q, math.exp(eta)*Qbar)
            le(Qbar, math.exp(eta)*Q)
            for case in range(3):
                if case == 0:
                    Bs = tables
                elif case == 1:
                    Bs = [p*(1-rng.uniform(size=p.shape)*.07/n) for p in tables]
                else:
                    Bs = [np.minimum(p, 1.26*np.outer(mus[j], mus[j+1]))
                          for j, p in enumerate(tables)]
                Ts = [ht(p, mus[j], mus[j+1]) for j, p in enumerate(Bs)]
                H = [g @ (q/p) @ k.T for p, q, g, k in zip(tables, Bs, parts, parts[1:])]
                real_open = mm([a*mask for a, mask in zip(A, H)])
                pstar = Sn*real_open/(Z*pf)
                target = mm(Ts)
                prices = target/np.sqrt(np.outer(mus[0], mus[-1]))
                qstar = np.outer(rho[0], rho[-1])*(parts[0]@prices@parts[-1].T)
                κ = gamma*math.exp(eta)*qf/pf
                le(pstar, κ*qstar)
                le(pstar, true)
                lost = sum(1-x.sum() for x in Bs)
                le(1-qstar.sum(), lost)
                le(1-pstar.sum(), κ*lost)
                hs = np.sum(target**2)
                close(hs, np.sum(qstar**2/np.outer(rho[0], rho[-1])))
                le(np.sum(pstar*np.cbrt(w))**3, κ**2*hs)
                sp = [spectrum(t) for t in Ts]
                le(max(a[0] for a in sp), 1)
                cap = min(map(len, mus))
                spec = np.array([a[:cap] for a in sp])
                # If neighbouring dimensions vary, local counts use all singular values.
                assert all(len(x) == cap for x in sp)
                L = math.ceil(math.log2(cap))+1
                defect, counts, dord, taus = array_rates(spec, heat, L, cap)
                sv_end = spectrum(target)
                le(np.cumprod(sv_end[:cap]), np.cumprod(np.prod(spec, axis=0)))
                le(hs, np.sum(np.prod(spec, axis=0)**2))
                for k, t in enumerate(taus):
                    for j in range(n):
                        i0 = neg(t, mus[j], mus[j+1], Bs[j])
                        assert i0 == counts[k, j]
                        forms += 1
                    if case == 0:
                        j = 1+count % (n-2)
                        # Independent left and right feature columns at a physical crossing.
                        rr = R[f[j-1]]/np.linalg.norm(R[f[j-1]])
                        Ji = np.kron(rr[:, None], W)
                        alpha = l[j]*D[states[j]]
                        beta = b[j+1]*D[states[j+1]]*E[f[j-1], f[j]]/(lam*mass)
                        X = Ji @ (alpha[:, None]*parts[j])
                        Y = Ji @ (beta[:, None]*parts[j+1])
                        close(X.T@Y, Bs[j])
                        a0 = math.sqrt(np.linalg.norm(Y)/np.linalg.norm(X))
                        X, Y = a0*X, Y/a0
                        e = dord[k]
                        r0 = zvec[:, e:].T
                        T0 = r0@X
                        T1 = r0@Y
                        ex = posindex(T0.T@T0-t*np.diag(mus[j]))
                        ey = posindex(T1.T@T1-t*np.diag(mus[j+1]))
                        joins = np.hstack((T0, T1))
                        ej = posindex(joins.T@joins-2*t*np.diag(np.r_[mus[j], mus[j+1]]))
                        assert counts[k, j] <= e+ej <= e+ex+ey
                        # Low heat coordinate moments are ordinary arm integrals.
                        close(X.T@(C.T@C)@Y, (C@X).T@(C@Y))
                        close(X.T@np.linalg.matrix_power(C.T@C, 3)@Y,
                              (C@X).T@(S@S)@(C@Y))
                        features += 1
                if case == 2:
                    le(hs, 1.26)
                hmax = 1+2*Zheat+defect
                for u in (1.05, 1.4, 2.5, 8.):
                    rem = true[w > u].sum()-κ*lost-(κ**2*hmax/u)**(1/3)
                    le(rem, 0)
                    bound_residual = max(bound_residual, rem)
                masks += 1
            if n >= 6 and count % 9 == 0:
                # The middle word with all outside observations, and as a short open word.
                i, j = 1, n-1
                kernel = mm(A[i:j])
                mid = l[i][:, None]*kernel*b[j][None, :]/mass
                E0 = [full]+states[i+1:j]+[full]
                short = mm([U[np.ix_(x, y)] for x, y in zip(E0, E0[1:])])
                short = norm(short*np.outer(c, c))
                z = short[np.ix_(states[i], states[j])]
                # With the two cut observations already known, the change is a row-column tilt.
                ratio = mid/z
                close(np.outer(ratio[:, 0], ratio[0, :]), ratio[0, 0]*ratio)
                subwords += 1
            count += 1
        close(sum_p, 1)
        close(sum_q, 1)
        close(sum_open, Ut)
        close(sum_open@P, Sn)
    assert gap > 1.e-4 and markov_error > 1.e-3
    print("whole words", count, "cell entries", points, "retentions", masks,
          "inertias", forms, "heat features", features, "subwords", subwords)
    print("largest omitted gauge trace", gap, "largest cell log bound", markov_error,
          "tail positive residual", bound_residual)

def balanced_features():
    forms = exact = 0
    for a, b, r in product((3, 5, 13), (2, 7, 15), (1, 2, 5)):
        p = norm(pos(a, r)@pos(r, b))
        u, v = p.sum(1), p.sum(0)
        c = p * np.minimum(1., 2*np.outer(u, v)/p)
        U, s, V = np.linalg.svd(ht(c, u, v), full_matrices=False)
        xb = np.sqrt(s)[:, None]*(U.T*np.sqrt(u))
        yb = np.sqrt(s)[:, None]*(V*np.sqrt(v))
        close(xb.T@yb, c)
        heat = np.exp(-np.r_[0., rng.uniform(.04, 2.5, len(s)-1)])
        heat = np.sort(heat)[::-1]
        for it in range(9):
            if it == 0:
                X, Y = xb, yb
            else:
                W = rng.normal(size=(len(s), len(s)))
                G = root(W@W.T + .8*np.eye(len(s)))
                O, _ = np.linalg.qr(W)
                X = O @ G @ xb
                Y = O @ np.linalg.solve(G, yb)
            close(X.T@Y, c)
            for h in range(1, 10):
                price = 2.**(-h)
                d = (heat>price).sum()
                t = price**.25
                q = neg(t, u, v, c)
                j = np.hstack((X[d:], Y[d:]))
                num = posindex(j.T@j-2*t*np.diag(np.r_[u, v]))
                x = posindex(X[d:].T@X[d:]-t*np.diag(u))
                y = posindex(Y[d:].T@Y[d:]-t*np.diag(v))
                assert q <= d+num <= d+x+y
                if it == 0:
                    assert num == max(0, q-d) == x == y
                    exact += 1
                forms += 1
    print("residual inertia", forms, "simultaneous exact cases", exact)


def rational():
    # Exact finite shell and threshold counts with an even number of factors.
    checks = edges = 0
    for m, top in ((2, 12), (4, 7), (6, 4)):
        for row in product(range(1, top+1), repeat=m):
            sr = [Fr(a, top)**m for a in row]
            x = math.prod(Fr(a, top)**2 for a in row)
            phi = Fr()
            for j in range(1, 12):
                price = Fr(1, 2**j)
                median = sum(a>price for a in sr)>m//2
                assert not (x>price) or median
                if median:
                    phi += price
                checks += 1
            assert x <= phi+Fr(1, 2048)
            edges += 1
    for j in range(8):
        for n in range(1, 50):
            x = Fr(j, n)
            total = sum(Fr(1, 2**l) for l in range(1, 36) if x>Fr(1, 2**l))
            assert min(1, x)-Fr(1, 2**35) <= total <= 2*x
    print("exact dyadic comparisons", checks, "ordered words", edges,
          "heat sums", 8*49)


def rare_and_rotating():
    for n in (8, 32, 128, 512):
        # A positive table with rare matches. Its two sides have the same marginal.
        e = 1/math.sqrt(n)
        m = np.r_[1-e, np.full(n, e/n)]
        raw = (1-e)*np.diag(m)+e*np.outer(m, m)
        s = ht(raw, m, m)
        close((s*s).sum(), 1+n*(1-e)**2)
        b = raw.copy()
        b[1:, 1:] -= (1-e)*np.diag(m[1:])
        close(1-b.sum(), e*(1-e))
        le((ht(b, m, m)**2).sum(), 1.)
        le(raw[raw > 4*np.outer(m, m)].sum(), e)
    for t in range(1, 85):
        r, R = 2**(3*t), 2**(12*t)
        # Two copies of each of two positive Markov kernels sharing the stationary law.
        # On the first r-1 centred coordinates only, all four can transmit.
        hs = Fr(1)+Fr(r-1, 2**(5*t))
        med_price = 1+Fr(r-1, 2**(4*t))
        assert hs <= med_price <= 1+Fr(1, 2**t)
        assert 1+Fr(r-1, 2**(2*t)) >= 2**t
        assert 1+Fr(R-1, 2**(8*t)) >= 2**(4*t)
    # Small instances: use the invariant subspaces, without building an R by R array.
    for t, a, b in product((1, 2, 3), (1, 2, 4), (2, 3, 6)):
        r, R = 2**a, 2**(a+b)
        pi = np.full((R, R), 1/R)
        pr = np.kron(np.eye(r), np.full((R//r, R//r), r/R))
        T = pi+2**(-t/4)*(pr-pi)
        L = pi+2**(-t)*(np.eye(R)-pi)
        close(np.sum(mm([T, T, L, L])**2), 1+(r-1)*2.**(-5*t))
    print("positive rare tables", 4, "moving rank formulas", 84, "explicit products", 27)


def compact():
    comparisons = 0
    for N in (4, 9, 17, 37):
        k = N**4
        for delta in (-.25, -.1, .09, .25):
            g = np.arange(N)
            raw = np.exp(-k*((g[:, None]+delta)/N+np.arange(-2, 3))**2/4)
            mass = norm(raw.sum(1))
            e = np.sum(mass[1:])
            # Absolute bounds are deliberately loose at N=4.
            w = math.exp(-N*N/8)
            le(e, 2*w/(1-w))
            row = mass[(g[None, :]-g[:, None]) % N]
            q = row/N
            s = spectrum(row)
            le(1-2*e, s)
            for m in (4, 2*k-2):
                for keep in (1., .98, .85):
                    B = q.copy()
                    lost = (1-keep)/m
                    B[np.diag_indices(N)] *= 1-lost
                    deleted = 1-B.sum()
                    count = neg(2.**(-1/m), q.sum(0), q.sum(1), B)
                    le(N-count, 2*m*N*(e+deleted), tol=1.e-7)
                    comparisons += 1
    heat = 1+2*sum(math.exp(-4*math.pi**2*j*j*.5) for j in range(1, 50))
    le(heat, 1.00000001)
    print("compact shift and clipped counts", comparisons, "periodic trace", heat)


def maxwell():
    # Real orthogonal t coordinates. Orthogonal changes preserve every test below.
    modes = arms = cross = 0
    for k in (3, 4, 7, 10, 18):
        length = 4*k
        j = np.arange(length)
        periodic = 4*np.sin(np.pi*j/length)**2
        periodic = np.sort(periodic)
        dl = 4*np.sin(np.pi*j/(2*length))**2
        for iy, iz in ((0, 0), (0, 1), (2, 4), (4*k, 16*k)):
            m2 = 4*np.sin(np.pi*iy/(8*k))**2+4*np.sin(np.pi*iz/(32*k))**2
            for kind in (0, 1):
                start = int(kind == 0 or m2 == 0)
                mu2 = dl[start:]+m2
                nu2 = periodic[int(m2 == 0):][:len(mu2)]+m2
                theta = 2*np.arcsinh(.5*np.sqrt(mu2))
                psi = 2*np.arcsinh(.5*np.sqrt(nu2))
                le(psi/2, theta)
                modes += len(theta)
                kap = np.ones_like(theta) if start else 1/mu2
                d = len(theta)
                K = np.diag(kap)
                A = np.diag(kap*np.cosh(theta))
                H = np.diag(kap*np.sinh(theta))
                for n in (2*k-2, 4*k):
                    m = n//2
                    # Interior trial. End precision matrices need not align with K.
                    def traverse(p, count):
                        for _ in range(count):
                            p = A-K@np.linalg.solve(A+p, K)
                        return p
                    for side in (m, n-m-1):
                        theory = H*np.tanh(side*theta)
                        close(traverse(np.zeros_like(K), side), theory, tol=2.e-8)
                        arms += 1
                    R = rng.normal(size=(d, d))
                    L = rng.normal(size=(d, d))
                    a = A+traverse(R@R.T, m)
                    b = A+traverse(L@L.T, n-m-1)
                    exact = spectrum(np.linalg.solve(np.linalg.cholesky(a), K) @
                                     np.linalg.inv(np.linalg.cholesky(b).T))
                    tau = np.tanh(min(m, n-m-1)*theta[0])
                    le(exact, np.exp(-tau*theta), tol=5.e-8)
                    le(exact, np.exp(-tau*psi/2), tol=5.e-8)
                    joint = np.block([[a, -K], [-K, b]])
                    inv = np.linalg.inv(joint)
                    actual = spectrum(np.linalg.solve(np.linalg.cholesky(inv[:d, :d]),
                                                    inv[:d, d:]) @
                                      np.linalg.inv(np.linalg.cholesky(inv[d:, d:]).T))
                    close(exact, actual, tol=5.e-8)
                    for t in (1, 2, 6):
                        before = -np.log1p(-exact**(t*n)).sum()
                        after = -np.log1p(-np.exp(-tau*psi/2*t*n)).sum()
                        le(before, after, tol=2.e-7)
                        cross += 1
    print("Maxwell real modes", modes, "free arm eliminations", arms,
          "oscillator products", cross)


def scales():
    for k in (8, 12, 24, 40, 92, 512):
        # Continuum box and subsequently elongated tubes.
        for scale in (1, 2, 4, 32, 256):
            e = 2*k*math.asinh(math.sin(math.pi/(k*scale)))
            le(e, 2*math.pi/scale)
            le(abs(e*scale-2*math.pi), 2*math.pi**3/(k**2*scale**2))
            le(1., (-math.expm1(-e))**-6)
        close(8*math.sin(math.pi/4)**2, 4)
        for j in range(8):
            u = 2**j
            close(math.exp(-u*(.5/u)), math.exp(-.5))
            le(1/u, 1.)
            a, b, v = pos(3)
            h = float(rng.uniform(0, 2))
            x, y = a*math.exp(-h*v), b*math.exp(-h*(v+1))
            close((x+y)*(x*v*v+y*(v+1)**2)-(x*v+y*(v+1))**2, x*y)
    print("box and tube frequencies", 30, "conformal and two-mode scales", 48)


def block_inertia(H, X, Y, p, q):
    V = np.hstack((X/np.sqrt(p), Y/np.sqrt(q)))
    D = np.diag(np.r_[p, q])
    U = np.hstack((X, Y))
    j = posindex(-np.block([[2*H, U], [U.T, D]]))
    assert j == posindex(V@V.T-2*H)
    return j


def matching():
    cases = 0
    for a, b, rank in product((2, 6, 8), (3, 5, 11), (1, 2, 3, 7)):
        p0 = norm(pos(a, b))
        p, q = p0.sum(1), p0.sum(0)
        T = np.minimum(p0, 2.5*np.outer(p, q))
        U, sv, V = np.linalg.svd(ht(T, p, q), full_matrices=False)
        d = len(sv)
        size = d+rank
        for z in range(8):
            w = np.zeros(size)
            w[:rank] = np.sort(rng.uniform(.01, 1., rank))[::-1]
            if z == 0:
                w[:min(d, rank)] = sv[:min(d, rank)]
                w[min(d, rank):] = 0
            H = np.diag(w)
            budget = max([0]+[int(np.sum(sv>t)-np.sum(w>t))
                              for t in np.r_[w, sv, 0.]])
            G = np.roll(np.eye(size)[:, :d], -budget, axis=0)
            X = G @ ((np.sqrt(sv)[:, None]*U.T)*np.sqrt(p))
            Y = G @ ((np.sqrt(sv)[:, None]*V)*np.sqrt(q))
            close(X.T@Y, T)
            assert block_inertia(H, X, Y, p, q) == budget
            O, _ = np.linalg.qr(rng.normal(size=(size, size)))
            assert block_inertia(H, O@X, O@Y, p, q) >= budget
            cases += 1
    print("minimum unmatched directions", cases)


def gauge_columns():
    cases = mixed = 0
    entangled = 1.
    for d, coupling, j in product((2, 4, 6), (.4, .8, 1.5), range(8)):
        # The sign acts on the row and all hidden spins. Positive electric Gram bases.
        spin = np.array([-1., 1.])
        vec = np.array([np.cos(2*np.pi*np.arange(d)/d), np.sin(2*np.pi*np.arange(d)/d)])
        E = np.exp(coupling*np.outer(spin, spin))
        K = np.exp(coupling*(vec.T@vec))
        D = np.exp(.5*coupling*np.outer(spin, vec[0])).ravel()
        CC = np.kron(root(E), root(K))*D[:, None]
        lam = spectrum(CC)[0]**2
        C0 = CC/np.sqrt(lam)
        h = C0.T@C0
        ev, vecs = np.linalg.eigh(h)
        close(ev[-1], 1.)
        entangled = min(entangled, spectrum(vecs[:, -1].reshape(2, d))[1])
        flip = np.kron(np.eye(2)[::-1], np.roll(np.eye(d), d//2, axis=0))
        P = (np.eye(2*d)+flip)/2
        hg = C0.T@P@C0
        close(h@hg, hg@hg)
        d2 = (D**2).reshape(2, d)
        close(d2[0, d//2]*d2[1, 0]/(d2[0, 0]*d2[1, d//2]), math.exp(4*coupling))
        labels = np.arange(d) % (1+j % d)
        cells = inc(labels)
        u, v = pos(d), pos(d)
        u /= u @ K @ v
        A = cells.T @ (np.outer(u, v)*K) @ cells
        p, q = A.sum(1), A.sum(0)
        chi = pos(2)
        chi /= np.sqrt(chi @ E @ chi)
        X0 = np.sqrt(lam)*np.kron(chi[:, None], u[:, None]*cells)/D[:, None]
        Y0 = np.sqrt(lam)*np.kron(chi[:, None], v[:, None]*cells)/D[:, None]
        X, Y = C0.T@X0, C0.T@Y0
        close(X.T@Y, A)
        for s in (1., 1.2, 3.):
            a = block_inertia(s*h, X, Y, p, q)
            b = block_inertia(s*hg, X, Y, p, q)
            assert a <= b
            if s == 1.:
                assert a >= 1
            small = 0
            for i in range(len(p)):
                cols = np.column_stack((X0[:, i], Y0[:, i]))
                small += posindex(cols.T@cols-2*s*np.diag([p[i], q[i]]))
            assert a == small
            cases += 1
        # Single auxiliary row and a different convex mixture at every site.
        phi = vecs[:, -1].reshape(2, d)
        Delta = (1-spectrum(phi)[0]**2)*(1-ev[-2])
        z = np.ones(len(p))
        w = X@z+Y@z
        w = w/np.linalg.norm(w)
        le(w@h@w, 1-Delta)
        le(2., np.sum((X.T@w)**2/p)+np.sum((Y.T@w)**2/q))
        W = root(K)
        rt = root(E)
        tsv = spectrum(ht(A, p, q))
        fourth = []
        budgets = []
        for a0 in (0., .3, .5, .8):
            xi = rt@chi
            alternate = np.array([-xi[1], xi[0]])
            H = (1-a0)*np.outer(xi, xi)+a0*np.outer(alternate, alternate)
            weight = np.diag(rt@H@rt) @ (D.reshape(2, d)**2)
            gram = W@np.diag(weight/lam)@W
            evg = np.linalg.eigvalsh(gram)[::-1]
            le(max(evg), 1-Delta)
            le(np.sum(evg**4), (1-Delta)**2*np.sum(ev**2))
            le(np.sum(evg**8), (1-Delta)**4*np.sum(ev**4))
            fourth.append(np.sum(evg**8))
            if a0 == 0.:
                le(1/weight, (chi**2) @ (1./D.reshape(2, d)**2))
            XX, YY = W@(u[:, None]*cells), W@(v[:, None]*cells)
            close(XX.T@YY, A)
            for s in (1., 1.3, 4.):
                rank = block_inertia(s*gram, XX, YY, p, q)
                charge = 0
                for a in range(len(p)):
                    arr = np.column_stack([u*cells[:, a], v*cells[:, a]])
                    price = lam*arr.T@np.diag(1/weight)@arr
                    charge += posindex(price-2*s*np.diag([p[a], q[a]]))
                assert rank == charge
                if s == 1.:
                    assert charge >= 1
                if s == 1.3:
                    budgets.append(charge)
                le(tsv[charge:], s*evg[:max(0, len(tsv)-charge)])
                mixed += 1
        le(np.sum(tsv**8), max(budgets)+1.3**8*math.prod(fourth)**.25)
    print("mixed one-wall weights", mixed, "eight-step trace bounds", mixed//12)
    assert entangled > 1.e-5
    print("one-column thermal tests", cases, "minimum second Schmidt value", entangled)


def converse():
    counts = 0
    for _ in range(80):
        A = norm(pos(6, 5))
        L = norm(pos(4, 6), axis=0)
        R = norm(pos(5, 3), axis=1)
        p = L[:, :, None, None]*A[None, :, :, None]*R[None, None, :, :]
        D = lambda *coords: p.sum(axis=tuple(i for i in range(4) if i not in coords),
                                   keepdims=True)
        left = D(0, 2)/(D(0)*D(2))
        right = D(0, 1, 3)*D(0)/(D(0, 1)*D(0, 3))
        full = p*D(0, 3)/(D(0, 1, 3)*D(0, 2, 3))
        init = D(1, 2)/(D(1)*D(2))
        close(np.log(full), np.log(init)-np.log(left)-np.log(right))
        close((p/left).sum(), 1.)
        close((p/right).sum(), 1.)
        counts += p.size
    print("four-variable information atoms", counts)


def return_gap():
    # Two outer columns and two pinned inner columns, including the troublesome zero mode.
    count = 0
    min_gap = 1.
    for k, bmult in product((3, 5, 9, 14), (2, 4, 10)):
        L, n, b = 4*k, 2*k-2, bmult*k
        D = np.eye(L)-np.roll(np.eye(L), 1, axis=0)
        J = np.eye(L)[:, 1:]
        D0 = D@J
        def endpoints(M, length):
            e, O = np.linalg.eigh(M)
            t = 2*np.arcsinh(.5*np.sqrt(np.maximum(e, 0.)))
            a, c = np.full(len(e), 1./length), np.full(len(e), 1./length)
            w = e>1.e-11
            a[w] = np.sinh(t[w])/np.tanh(length*t[w])
            c[w] = np.sinh(t[w])/np.sinh(length*t[w])
            return (O*a)@O.T, (O*c)@O.T
        X, Y = endpoints(D.T@D, b)
        U, V = endpoints(D0.T@D0, n)
        step = np.eye(L)+.5*(D.T@D)
        side = np.block([[X+step, -J], [-J.T, U+J.T@step@J]])
        cross = np.zeros_like(side)
        cross[L:, L:] = V
        A = np.block([[side, -cross], [-cross.T, side]])
        cross[L:, L:] = 0
        cross[:L, :L] = Y
        G = np.block([[np.zeros_like(side), cross], [cross.T, np.zeros_like(side)]])
        C = np.linalg.inv(np.linalg.cholesky(A))
        s = np.linalg.eigvalsh(C@G@C.T)
        min_gap = min(min_gap, 1-abs(s).max())
        le(s@s, 2*np.sum((spectrum(np.linalg.solve(X, Y)))**2))
        d = .5*(1/abs(s).max()-1)
        logmoment = ((1+d)*np.log1p(-s)-np.log1p(-(1+d)*s)).sum()/2
        logdet = lambda a: np.linalg.slogdet(a)[1]
        close(logmoment, ((1+d)*logdet(A-G)-logdet(A-(1+d)*G)-d*logdet(A))/2)
        le(0., logmoment)
        count += 1
    assert min_gap > 0
    print("Gaussian return determinants", count, "minimum two-sided gap", min_gap)


def reassign():
    # Explicit sums over the observed endpoint slots and every original permutation.
    words = events = 0
    for n, s, z in product((2, 3, 4), (1, 2), (0, 1)):
        law = norm(pos(2, 2))
        marked = law if z == 1 else law*rng.uniform(.15, 1, size=law.shape)
        u, v = norm(pos(2)), norm(pos(2))
        B = np.sum(marked**2/np.outer(u, v))
        perm = np.array(list(permutations(range(n))))
        total = np.zeros(n+1)
        for left, right in product(product(range(2), repeat=n), repeat=2):
            x = np.array(left)
            y = np.array(right)[perm]
            arr = law[x[None, :], y]
            weight = np.prod(arr, axis=1)/len(perm)
            marginal = np.einsum('k,kij->ij', weight, np.eye(n)[perm])
            hit = np.argsort(-marginal, axis=1)[:, :s]
            flags = (perm[:, :, None] == hit[None, :, :]).any(2)
            probs = flags*marked[x[None, :], y]/arr
            polys = weight[:, None]
            for j in range(n):
                polys = np.pad(polys, ((0, 0), (0, 1))) + np.pad(
                    probs[:, j:j+1]*polys, ((0, 0), (1, 0)))
            total += polys.sum(0)
            words += 1
            events += len(perm)
        close(total[0], 1)
        for k in range(1, n+1):
            le(total[k]**2, math.comb(n, k)**2*(s*B)**k/math.factorial(k))
        for t in (.4, 1., 3.):
            le(math.log(np.dot(total, t**np.arange(n+1))), 1.5*(n*t*math.sqrt(s*B))**(2/3))
    for j in range(2, 35):
        n, r, e = j**3, j**2, Fr(1, j)
        assert 4*(1-e)**2+4*r*e**2 <= 8
        assert e*(1-e/r)**(n-1)-Fr(2, n**2) >= e/4
    print("permutation observations", words, "labelled assignments", events,
          "exact rare-group lower bounds", 33)


if __name__ == "__main__":
    assert sys.argv[1:] in ([], ["--lean"])
    confirm_chains()
    balanced_features()
    matching()
    gauge_columns()
    converse()
    return_gap()
    rational()
    rare_and_rotating()
    compact()
    maxwell()
    scales()
    reassign()
    if sys.argv[1:]:
        audit()
