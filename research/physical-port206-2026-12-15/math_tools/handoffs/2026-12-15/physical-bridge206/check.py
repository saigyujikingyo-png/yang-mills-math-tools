"""DP. Deterministic finite remeasurements, exact integer circles and Gaussian checks."""
from fractions import Fraction as F
from functools import reduce
from itertools import product
from pathlib import Path
import math
import os
import re
import subprocess
import sys

# Keep the small, dense test matrices single-threaded.
for name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[name] = "1"

import numpy as np

HERE = Path(__file__).resolve().parent


def lean():
    core = HERE.parents[3] / "VerifiedCore"
    release = (core / "lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    libs = sorted((core / ".lake/packages").glob("*/.lake/build/lib/lean"))
    assert libs
    src = HERE / "Audit.lean"
    result = subprocess.run(
        ["elan", "run", release, "lean", "-j2", "-DwarningAsError=true", str(src)],
        env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
        text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    print(result.stdout, end="")
    result.check_returncode()
    deps = re.findall(r"'Bridge206\.(\w+)' depends on axioms: \[([^\]]+)\]", result.stdout)
    deps.extend((n, "") for n in re.findall(
        r"'Bridge206\.(\w+)' does not depend on any axioms", result.stdout))
    expected = re.findall(r"^theorem (\w+)", src.read_text(), re.MULTILINE)
    printed = re.findall(r"^#print axioms (\w+)", src.read_text(), re.MULTILINE)
    assert len(deps) == len(set(expected)) == 57
    assert sorted(n for n, _ in deps) == sorted(expected) == sorted(printed)
    assert all(not d or set(d.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, d in deps)
    print("Lean declarations and axiom lists", len(deps))


def structure():
    doc = (HERE / "README.md").read_text()
    eqs = [int(n) for n in re.findall(r"\\tag\{DP(\d+)\}", doc)]
    assert eqs == list(range(1, 51)), eqs
    for a, b in ((r'\[', r'\]'), (r'\(', r'\)'), (r'\begin{split}', r'\end{split}'),
                 (r'\begin{gathered}', r'\end{gathered}')):
        assert doc.count(a) == doc.count(b), (a, b)
    links = set(re.findall(r'\]\(([^)]+)\)', doc))
    assert all((HERE / path).is_file() for path in links)
    return len(eqs), len(links)


def close(a, b, tol=4.e-9):
    assert np.allclose(a, b, rtol=tol, atol=tol), (a, b)


def le(a, b, tol=4.e-9):
    assert a <= b + tol*(1+abs(b)), (a, b)


def cost(pxy, v):
    # pxy has total mass one. v can be vector valued.
    return float(np.sum(pxy.sum(1)[:, None]*v*v)
                 - np.sum((pxy.T@v)**2/pxy.sum(0)[:, None]))


def pair_kernel(p):
    """Resample the column coordinate twice, given the row coordinate."""
    q = p.sum(1)
    y = p.sum(0)
    exterior = (p.T/q)@p
    close(exterior.sum(1), y)
    return exterior/np.sqrt(np.outer(y, y))


def tensor(blocks):
    return reduce(np.kron, blocks)


def smoothing(rng):
    total = noncommuting = 0
    for q in range(1, 5):
        eye = np.eye(3**q)
        for _ in range(27):
            marg = rng.dirichlet([2.]*3, size=q)
            channels = [[pair_kernel((mu[:, None]*rng.dirichlet([.3]*3, size=3)).T)
                         for mu in marg] for _side in range(2)]
            noncommuting += sum(np.linalg.norm(a@b-b@a) > 1.e-9
                                for a, b in zip(*channels))
            ps = [(a+b)/2 for a, b in zip(*channels)]
            P = tensor(ps)
            A = tensor(channels[0])
            B = tensor(channels[1])
            # The pointwise operator bound for every front/back selection.
            for mask in product((0, 1), repeat=q):
                S = tensor([channels[j][i] for i, j in enumerate(mask)])
                le(0, np.linalg.eigvalsh(eye+S-A-B)[0])
            f = rng.normal(size=(3**q, 2))*np.sqrt(tensor(marg))[:, None]
            u = P@f
            e = np.sum(f*((eye-P)@f))
            le(np.sum((f-u)**2), e)
            joint = 0.
            for row in channels:
                for i, b in enumerate(row):
                    Q = np.kron(np.kron(np.eye(3**i), b), np.eye(3**(q-1-i)))
                    joint += np.sum(u*((eye-Q)@u))
            le(joint, 2*e)
            total += 1
    assert noncommuting == 270
    return total, int(noncommuting)


def corr2(joint):
    # Exact squared correlation for two binary variables.
    (a, b), (c, d) = joint.tolist()
    return F((a*d-b*c)**2, (a+b)*(c+d)*(a+c)*(b+d))


def exact_cost(pair):
    return 4*sum(F(a*b, a+b) for a, b in pair.T.tolist())/int(pair.sum())


def fractions_and_posterior(rng):
    """Every one of 4^10 closed paths. Integer products fit signed 64-bit."""
    blocks = [np.array([[3, 1], [1, 1]]), np.array([[1, 1], [1, 4]])]
    S = np.block([[(1+int(i == j))*a@b for j, b in enumerate(blocks)]
                   for i, a in enumerate(blocks)])
    assert np.linalg.eigvalsh(S)[0] > 0
    n = 10
    # For each fixed wall there are at most 2^10 words.
    assert int(S.max())**n*2**n < 2**63
    states = np.array(list(product((0, 1), repeat=n)), dtype=np.int64)
    roots = 2*states[:, -3]+states[:, 3]
    ends = 2*states[:, -2]+states[:, 2]
    x = states[:, 0]
    signed = [[x, states[:, side], states[:, 2*side]] for side in (1, -1)]
    g, h = F(5, 8), F(2, 5)
    poly = math.ceil(1/(g*h))
    direct = np.zeros((2, 2, 2))
    weighted = np.zeros_like(direct)
    wrong = np.zeros_like(direct)
    wrong_wt = np.zeros_like(direct)
    certified = tested = total = 0
    for w in states:
        vals = 2*w[None, :]+states
        wt = np.prod(S[vals, np.roll(vals, -1, axis=1)], axis=1)
        total += int(wt.sum())
        cp = np.zeros((4, 4, 2), dtype=np.int64)
        np.add.at(cp, (roots, ends, x), wt)
        whole = cp.sum(axis=0)
        weighted_wall = F()
        wall = F()
        for j in range(4):
            mask = roots == j
            lo = []
            gains = []
            for axes in signed:
                triple = np.zeros((2, 2, 2), dtype=np.int64)
                np.add.at(triple, tuple(b[mask] for b in axes), wt[mask])
                xy, yz, xz = (triple.sum(axis=k) for k in (2, 0, 1))
                u, v = corr2(xy), corr2(yz)
                assert corr2(xz) == u*v
                p, q = xy.sum(axis=1).tolist()
                var = F(4*p*q, (p+q)**2)
                l1, l2 = exact_cost(xy), exact_cost(xz)
                assert l2 == l1+var*u*(1-v)
                assert l1-var*u*(1-u) == var*(1-u)**2
                geom = sum(u**i for i in range(poly))
                assert (1-u+g*h)*geom >= 1
                chi = abs(u-v)*geom
                assert l2/(2*h)+g <= (1+chi/2)*(l1/h+g)
                gains.append(1+chi/2)
                lo.append(l1)
                certified += 1
            score = 1/min(gains)
            rootwt = int(cp[j].sum())
            xi = exact_cost(cp[j].T)
            assert score*xi <= 2*h*((lo[0]+lo[1])/h+g)
            for b in range(4):
                # Two ways to integrate the common middle conditional.
                both = int(cp[j, b].sum())
                bottom = int(whole[b].sum())
                for i, l in product(range(2), repeat=2):
                    a = F(int(cp[j, b, i])*int(cp[j, b, l]), both)
                    anew = F(both*int(whole[b, i])*int(whole[b, l]), bottom**2)
                    assert a == anew
                    wall += a
                    if i != l:
                        weighted_wall += 2*a
                    idx = (w[0], i, l)
                    direct[idx] += float(a)
                    weighted[idx] += float(a*score)
                    # Incorrect denominator, on purpose.
                    wrong[idx] += float(a*bottom)
                    wrong_wt[idx] += float(a*score*bottom)
                    tested += 1
            assert rootwt == int(wt[mask].sum())
        assert wall == int(wt.sum())
        assert weighted_wall/wall == exact_cost(whole.T)
    mp = np.linalg.matrix_power
    assert total == int(np.trace(mp(S.astype(object), n)))
    psi = weighted/direct
    damaged = int(np.count_nonzero(abs(psi-wrong_wt/wrong) > 1.e-7))
    assert damaged == 8
    direct /= total
    close(direct.sum(), 1)
    p = np.asarray(S*mp(S.astype(object), n-1), float)/total
    close(direct.sum(2).ravel(), p.sum(0))
    # The two common-root copies retain the same zero-slice wall bit.
    for _ in range(72):
        v = rng.uniform(-1., 1., size=(2, 2))
        omega = (v[:, :, None]-v[:, None, :])**2/2
        near = cost(p, v.reshape(-1, 1))
        le(np.sum(direct*omega*psi), float(2*h)*(2*near/float(h)+float(g)))
        for l in (1, 2, 11, 57):
            powloss = np.sum(direct*(1-psi)**l)
            le(np.sum(direct*omega), l*np.sum(direct*omega*psi)+2*powloss)
    return 4**n, certified, tested, damaged, 72*4


def true_transfer(rng):
    steps = 0
    for n in (12, 18, 30):
        for _ in range(24):
            Q = rng.uniform(.02, 1., size=(4, 6))
            S = Q@Q.T + np.diag(rng.uniform(.05, 4., size=4))
            S /= np.linalg.eigvalsh(S)[-1]
            w, U = np.linalg.eigh(S)
            v = rng.uniform(-1., 1., size=(4, 3))
            reps = np.einsum("ix,iy,ij->xyj", U, U, v)
            tr = np.sum(w**n)
            c = []
            vcost = []
            for j in range(n//2+1):
                joint = np.linalg.matrix_power(S, j)*np.linalg.matrix_power(S, n-j)/tr
                K = joint/np.sqrt(np.outer(joint.sum(0), joint.sum(1)))
                le(0., np.linalg.eigvalsh(K)[0])
                signed = np.sum(v*(joint@v))
                close(signed, np.sum((reps**2).sum(-1)*np.outer(w**j, w**(n-j)))/tr)
                c.append(signed)
                vcost.append(cost(joint, v))
                le(c[0]-signed, vcost[-1])
            le(0, min(np.diff(c, 2)))
            for j in range(1, n//4):
                D = n//4
                le(c[0]-c[D], D*(c[0]-c[j])/j)
                le(vcost[D], 2*D*vcost[j]/j)
                steps += 1
    return steps


def check_triple(xy, yz, xz, f, eta, k):
    """Compare the two conditional variances with a signed trace polynomial."""
    mu = xy.sum(0)
    close(mu, yz.sum(1))
    close((xy/mu)@yz, xz)
    B, Q = pair_kernel(xy), pair_kernel(yz.T)
    I = np.eye(len(mu))
    mu0 = xy.sum(1)
    P = xy/np.sqrt(np.outer(mu0, mu))
    close(B, P.T@P)
    a = P.T@(f*np.sqrt(mu0)[:, None])
    L1, L2 = cost(xy, f), cost(xz, f)
    close(L1+np.sum(a*((I-Q)@a)), L2)
    close(L1-np.sum(a*((I-B)@a)), np.sum((f*np.sqrt(mu0)[:, None]-P@a)**2))
    n = math.ceil(1/eta)
    R = I.copy()
    for j in range(1, n):
        R = I+B@R
    eig, U = np.linalg.eigh((R+R.T)/2)
    root = (U*np.sqrt(eig))@U.T
    C = root@(B-Q)@root
    ev = np.linalg.eigvalsh(C)
    le(-1, ev[0])
    moment = np.sum(ev**2*(1+ev)**(2*k))
    raw = (B-Q)@R
    # Independently close the products, without taking any square root of R.
    expanded = sum(math.comb(2*k, j)*np.trace(np.linalg.matrix_power(raw, 2+j))
                   for j in range(2*k+1))
    close(expanded, moment, 1.e-8)
    lo, hi = 0., math.sqrt(max(moment, 0.))
    for _ in range(55):
        t = (lo+hi)/2
        if t*t*(1+t)**(2*k) < moment:
            lo = t
        else:
            hi = t
    chi = hi
    le(ev[-1], chi)
    le(0, np.linalg.eigvalsh(chi*(I-B+eta*I)-(B-Q))[0])
    le(L2+2*eta, (2+chi)*(L1+eta))
    return 1+chi/2, np.linalg.norm(B@Q-Q@B)


def anchored_cycles(rng):
    nc = triples = roots = radial = broken = 0
    d, n, E, D = 3, 20, 6, 4
    p = list(product(range(d), repeat=2))
    for it in range(30):
        trans = np.exp(rng.uniform(-2., 2., size=(n, d, d)))
        f = rng.normal(size=(d, 2))
        f /= np.maximum(np.linalg.norm(f, axis=1)[:, None], 1.)
        g = rng.uniform(.24, .75)
        k = it % 3
        memo = {}
        def arc(a, b):
            key = (a, b)
            if key not in memo:
                P = np.eye(d)
                for j in range((b-a) % n):
                    P = P@trans[(a+j) % n]
                memo[key] = P
            return memo[key]
        def radial_xy(r):
            x = np.einsum("ix,xj,ji->xij", arc(-r, 0), arc(0, r), arc(r, -r))
            return x.reshape(d, -1)/x.sum()
        def radial_yz(r):
            a = np.einsum("ai,ij,jb,ba->ijab", arc(-2*r, -r), arc(-r, r),
                          arc(r, 2*r), arc(2*r, -2*r))
            return a.reshape(d*d, -1)/a.sum()
        for r in (1, 2):
            xy, yz, xz = radial_xy(r), radial_yz(r), radial_xy(2*r)
            check_triple(xy, yz, xz, f, g*r/5, k)
            # On the uncut single side, the complementary route is still present.
            pair = lambda a, b: arc(a, b)*arc(b, a).T
            X, Y, Z = [v/v.sum() for v in (pair(0, r), pair(r, 2*r), pair(0, 2*r))]
            broken += int(np.linalg.norm((X/X.sum(0))@Y-Z) > 1.e-12)
            radial += 1
        rootlaw = arc(-E, E)*arc(E, -E).T
        rootlaw /= rootlaw.sum()
        vmean = 0.
        for l, u in p:
            def joint(a, b):
                if a > b:
                    return joint(b, a).T
                ab = arc(-E, a)[l, :, None]*arc(a, b)*arc(b, E)[None, :, u]
                return ab/ab.sum()
            # The target still has the two true endpoints, given both roots.
            zz = np.einsum("i,ix,xj,j->xij", arc(-E, -D)[l], arc(-D, 0),
                           arc(0, D), arc(D, E)[:, u])
            xi = cost(zz.reshape(d, -1)/zz.sum(), f)
            vmean += rootlaw[l, u]*xi
            coeffs, near = [], []
            for side in (-1, 1):
                amp = 1.
                near.append(cost(joint(0, side), f))
                for r in (side, 2*side):
                    coef, comm = check_triple(joint(0, r), joint(r, 2*r),
                                              joint(0, 2*r), f, g*abs(r)/5, k)
                    amp *= coef
                    nc += int(comm > 1.e-10)
                    triples += 1
                le(xi, cost(joint(0, side*D), f))
                coeffs.append(amp)
            le(xi/min(coeffs), (D/5)*(sum(near)*5+g))
            roots += 1
        close(vmean, cost(radial_xy(D), f))
    assert nc > triples*9//10 and broken > 0
    return triples, nc, roots, radial, broken


def wall_step(t):
    t = math.exp(-2*t)
    return .5*np.array([[1+t, 1-t], [1-t, 1+t]])


def closed_factors():
    traces = moment = 0
    for n, T, tau in product((6, 8, 10), (2., 4., 8.), (.2, .51, .87)):
        walls = np.array(list(product((0, 1), repeat=n)))
        g = T**(-1/3)
        lam = np.array([g, T])
        dt = tau/T
        W = wall_step(tau)
        rate = lam[walls]
        weights = np.prod(W[walls, np.roll(walls, -1, 1)], axis=1)
        L = dt*rate.sum(1)
        tr = np.sum(weights/(-np.expm1(-L)))
        assert tr > weights.sum()
        series = 0.
        cutoff = math.ceil(32/(g*n*dt))
        for j in range(cutoff):
            D = np.diag(np.exp(-j*dt*lam/2))
            series += np.trace(np.linalg.matrix_power(D@W@D, n))
            if j == 1:
                le(tau/36, np.linalg.eigvalsh(np.eye(2)-D@W@D)[0])
        close(series, tr, 1.e-11)
        le(tr, 1+math.exp(-2*tau*n)+2*math.exp(-tau*n/36)/(-math.expm1(-g*dt*n)))
        traces += 1
        for first in range(2):
            # No closure here. Sum all open paths from the chosen endpoint.
            e = walls[:, 0] == first
            prob = np.prod(W[walls[e, :-1], walls[e, 1:]], axis=1)
            len_eff = dt*(rate[e].sum(1)-(rate[e, 0]+rate[e, -1])/2)
            close(prob.sum(), 1)
            D = np.diag(np.exp(-dt*lam/2))
            folded = (np.linalg.matrix_power(D@W@D, n-1)@np.ones(2))[first]
            close(prob@np.exp(-len_eff), folded)
            le(folded, math.sqrt(2)*math.exp(-tau*(n-1)/36))
            moment += 1
    return traces, moment


def switch_ou(rng):
    cases = near = remote = pressure = spectra = 0
    for m, ell in product((2, 3, 4), (2, 4)):
        T, g = m**3, 1/m
        n, dt = 4*T*ell, 1/(T*ell)
        a = np.arange(n)
        r = np.minimum(a, n-a)
        for sample in range(3):
            c = (np.zeros_like(a) if sample == 0 else
                 np.ones_like(a) if sample == 1 else rng.integers(0, 2, size=n))
            c[r <= ell] = 0
            c[(2*ell <= r) & (r <= 3*ell)] = 1
            lam = np.where(c, T, g)
            theta = dt*(lam+np.roll(lam, -1))/2
            # Full Euclidean-coordinate Hessian, assembled from OU increments.
            B = -np.diag(np.exp(-theta))
            B[a, (a+1) % n] += 1
            B *= np.sqrt(lam)[None, :]/np.sqrt(-np.expm1(-2*theta))[:, None]
            P = dt*(B.T@B)
            diag = dt*lam*(1/np.tanh(theta)+1/np.tanh(np.roll(theta, 1)))/2
            close(np.diag(P), diag)
            le(max(diag), 4)
            off = -dt*np.sqrt(lam*np.roll(lam, -1))/(2*np.sinh(theta))
            close(P[a, (a+1) % n], off)
            le(max(abs(off)), 1)
            inner = np.arange(-3*ell+1, 3*ell)
            lb = n*n*np.linalg.eigvalsh(P[np.ix_(inner, inner)])[0]
            le(8*T*g/3, lb)
            eig, U = np.linalg.eigh(P)
            coeff = dt*lam[0]*U[0]**2/eig
            C = np.sqrt(np.outer(lam, lam))*np.linalg.inv(P)*dt
            L = theta.sum()
            s = np.r_[0., theta.cumsum()[:-1]]
            close(C[0], (np.exp(-s)+np.exp(-(L-s)))/(-np.expm1(-L)), 3.e-8)
            close(coeff.sum(), C[0, 0], 3.e-8)
            C0 = C[0, 0]
            def loss(cov):
                return math.exp(-C0)*(math.sinh(C0)-math.sinh(cov))
            for j in range(1, ell+1):
                vals = [loss(C[0, i]**2/C[i, i]) for i in (j, -j)]
                le(sum(vals), 4*g*j*dt)
                near += 1
            for j in sorted({1, ell, 2*ell, 3*ell, n//8}):
                cuts = [-j, j]
                pred = C[0, cuts]@np.linalg.solve(C[np.ix_(cuts, cuts)], C[cuts, 0])
                cond = 2/(1/math.tanh(s[j])+1/math.tanh(L-s[-j]))
                close(C0-pred, cond, 1.e-8)
                le(math.exp(-2)*cond, loss(pred))
                if j >= 3*ell:
                    le(.5, cond)
                remote += 1
            for aux in (.005, .05, .32, 2.):
                speed = n*n*eig
                cov = coeff@np.exp(-aux*speed)
                # Exact sin covariance, independently from the Dirichlet bound.
                a_s = loss(cov)
                lower = (8*T*g/3)*aux
                le(lower/(1+lower)*math.exp(-2)/2, a_s)
                b = .0001/(T*g)
                le(loss(coeff@np.exp(-b*speed)), 4*g/T+32*b*T*g)
                spectra += 1
            # The correctly normalized lower bound for the cylinder event.
            W = wall_step(1/ell)
            raw = W[0, 0]**(4*ell)*np.linalg.matrix_power(W, ell)[0, 1]**2
            raw *= np.linalg.matrix_power(W, n-6*ell)[1, 1]
            le(math.exp(-4)*(1-math.exp(-2))**2/16, raw/2)
            pressure += 1
            cases += 1
    return cases, near, remote, spectra, pressure


def bridge_gaussian(rng):
    bounds = density = 0
    for _ in range(288):
        # Left anchor, three observations, right anchor.
        a, b, c, d = rng.uniform(.09, 3.2, size=4)
        t = np.array([a, a+b, a+b+c, a+b+c+d])
        # OU started at the left anchor. Schur complement fixes the right one.
        S = np.exp(-abs(t[None, :]-t[:, None]))-np.exp(-t[:, None]-t[None, :])
        H = S[:3, :3]-np.outer(S[:3, 3], S[3, :3])/S[-1, -1]
        rho = H/np.sqrt(np.outer(np.diag(H), np.diag(H)))
        def rem(x):
            return -math.expm1(-2*x)
        for i, (l, gap, r) in enumerate(((a, b, c+d), (a+b, c, d))):
            calc = math.exp(-gap)*math.sqrt(rem(l)*rem(r)/(rem(l+gap)*rem(r+gap)))
            close(calc, rho[i, i+1])
            le(calc, math.exp(-gap))
        ell = int(rng.integers(1, 200))
        u = rho[0, 1]**(2*np.arange(1, 256))
        v = rho[1, 2]**(2*np.arange(1, 256))
        close(u@u, u[0]**2/(1-u[0]**2))
        chi = np.linalg.norm((u-v)*(1-u**ell)/(1-u))
        z = math.exp(-2*min(b, c))
        le(chi, 2*z/((1-z)*math.sqrt(1-z*z)))
        bounds += 1
        # Common-root posterior: density of a pair, with a hidden discrete wall.
        mass = rng.dirichlet([3.]*9)
        scores = rng.uniform(.05, 1., size=9)
        amp = rng.uniform(.05, 32., size=(9, 2))
        var = 1/np.tanh(amp.sum(1)/2)
        vv = 2/(1/np.tanh(amp)).sum(1)
        axes = np.column_stack((vv, 2*var-vv))
        box = rng.uniform(-1., 1., size=(2, 2))
        for x, y in box:
            z = np.array([x-y, x+y])/math.sqrt(2)
            p = np.exp(-.5*(z*z/axes).sum(1))/(2*math.pi*np.sqrt(axes.prod(1)))
            posterior = mass*p/(mass@p)
            close((mass@p)*(posterior@scores), mass@(p*scores))
            good = np.min(amp, 1) > 1.
            if good.any():
                le(.5, axes[good].min())
                le(axes[good].max(), 4)
                le(math.exp(-2)/(8*math.pi), p[good].min())
            density += 1
    return bounds, density


def noisy_extension(rng):
    lifted = samples = latent = edges = 0
    for d in range(2, 8):
        H = rng.uniform(.05, 1., size=(2*d, 2*d))
        S = H@H.T
        J = np.zeros((4*d, 2*d))
        for j in range(2*d):
            prob = (.75, .25) if j < d else (.25, .75)
            J[2*j:2*j+2, j] = np.sqrt(prob)
        close(J.T@J, np.eye(2*d))
        ev = np.linalg.eigvalsh(J@S@J.T)
        close(ev[:2*d], 0)
        close(ev[2*d:], np.linalg.eigvalsh(S))
        lifted += 1
    for M in range(1, 7):
        h = F(1, 17)
        step = 2*h/M
        words = list(product((0, 1), repeat=M))
        for c in words:
            mass = first = second = F()
            target = step*sum(c)
            for z in words:
                matches = sum(x == y for x, y in zip(c, z))
                w = F(3**matches, 4**M)
                estimate = step*(2*sum(z)-F(M, 2))
                mass += w
                first += w*estimate
                second += w*(estimate-target)**2
                samples += 1
            assert mass == 1 and first == target and second == 3*h*h/M
            latent += 1
    for length in range(1, 10):
        for c in product((0, 1), repeat=length+1):
            trap = F(c[0]+c[-1]+2*sum(c[1:-1]), 2*length)
            assert abs(trap-c[0]) <= sum(x != y for x, y in zip(c, c[1:]))
            edges += 1
    # Verify the prescribed physical menu makes the normalized bound decay.
    scores = []
    for m in (2, 4, 8, 16, 32, 64, 128, 256):
        T, g = m**3, 1/m
        h, M = .5/T, 2*T**4
        eps = math.sqrt(3)*h/math.sqrt(M)+8*T*h*h/(M*(-math.expm1(-4*g)))
        scores.append(T*eps/(g*h))
    assert min(-np.diff(scores)) > 0 and scores[-1] < 1.e-4
    return lifted, samples, latent, edges, len(scores)


def strip_exchange():
    """Shared retained word. The left/right likelihoods factor, the priors do not."""
    branches = active = swaps = exchanged = 0
    axes = list(product((0, 1), repeat=2))
    pair = list(product(axes, repeat=2))
    for trial in range(24):
        tables = []
        for y in range(3):
            strength = 8+5*trial+7*y
            def edge(j, x, m):
                return (strength+2*j if x[j] == m[j] else 1+y+j)
            raw = {}
            for x, m in pair:
                out = F(3+x[0]*x[1]+y, 2+sum(x))
                inside = F(6+m[1]+2*m[0]*m[1], 2+sum(m)+y)**2
                raw[x, m] = out*inside*edge(0, x, m)*edge(1, x, m)
            total = sum(raw.values())
            probs = {a: z/total for a, z in raw.items()}
            score = {m: F(1, 2000) if m == (1, 1) else F(3+y, 5) for m in axes}
            px = {x: sum(probs[x, m] for m in axes) for x in axes}
            psi = {x: sum(probs[x, m]*score[m] for m in axes)/px[x] for x in axes}
            hidden = sum(psi[x]*px[x] for x in axes)
            big = {t: F(0) for t in (1, 2, 3, 5)}
            lhs, rhs = dict.fromkeys(axes, F(0)), dict.fromkeys(axes, F(0))
            for (x, m), (y2, z) in product(pair, repeat=2):
                joint = probs[x, m]*probs[y2, z]
                swapped = probs[x, z]*probs[y2, m]
                left, right = (F(edge(j, x, m)*edge(j, y2, z),
                                 edge(j, x, z)*edge(j, y2, m)) for j in (0, 1))
                assert joint == left*right*swapped
                lhs[x] += joint*score[z]
                rhs[x] += swapped*score[z]
                for t in big:
                    if max(left, right) > t:
                        big[t] += joint
                swaps += 1
            for x in axes:
                assert lhs[x] == px[x]*hidden
                assert rhs[x] == px[x]*psi[x]
                exchanged += 1
            tables.append((F(1+y, 6), psi, px, hidden, big))
        for t, w in product((F(1, 5), F(2, 5), F(7, 10)), (1, 2, 3, 5)):
            gate = t/(2*w*w)
            p = sum(q*sum(px[x] for x in axes if psi[x] <= gate)
                    for q, psi, px, _, _ in tables)
            small = sum(q for q, _, _, hi, _ in tables if hi < t)
            tail = sum(q*big[w] for q, _, _, _, big in tables)
            assert tail >= (t-gate*w*w)*max(0, p-small)
            assert small >= p/2 or tail >= t*p/4
            active += int(p > small)
            branches += 1
    assert active > 0
    return swaps, exchanged, branches, active


def red_team():
    winding = maxwell = shape = 0
    image_grid = np.arange(-68, 69)
    for t, x in product((.01, .06, .4, 2., 6.), (0., .13, .38, .49)):
        # Compact holonomy needs all winding lifts.
        lifted = np.exp(-(x+image_grid)**2/(4*t)).sum()/math.sqrt(4*math.pi*t)
        dual = np.cos(2*math.pi*image_grid*x)@np.exp(-4*math.pi**2*t*image_grid**2)
        close(lifted, dual, 1.e-12)
        winding += 1
    for n, ratio, beta in product((16, 32, 64), (1., 4., 12., 25.), (1., 3.)):
        # Y/a = n, x/Y = ratio, three colour copies, two transverse polarizations.
        mu = 2*math.sin(math.pi/(ratio*n))
        nu = 2*math.asinh(mu/2)
        A = (2+mu*mu)*np.eye(n)-np.roll(np.eye(n), 1, 1)-np.roll(np.eye(n), -1, 1)
        cov = np.linalg.inv(beta*A)
        c = np.cosh((n/2-np.arange(n))*nu)/(2*beta*math.sinh(nu)*math.sinh(n*nu/2))
        close(cov[0], c)
        close(np.trace(np.kron(np.eye(6), cov)), 6*n*c[0])
        j = n//8
        pred = c[0]-c[1]*c[1]/c[0]
        cond = c[0]-2*c[j]*c[j]/(c[0]+c[2*j])
        le(cond, 2*j*pred)
        maxwell += 1
    for ratio in (1., 8., 128., 2048.):
        n = 1_000_000
        close(2*n*math.asinh(math.sin(math.pi/(ratio*n))), 2*math.pi/ratio)
        shape += 1
    k = math.pi/2
    close(np.sin(k*image_grid)**2+np.cos(k*image_grid)**2, 1)
    close(8*math.sin(k/2)**2, 4)
    assert 4*math.sin(math.pi/10000)**2 < 1/10000
    # Only scale identities. No interacting model is simulated.
    for m in range(1, 25):
        unit = 2**m
        assert F(4*unit, unit) == 4
        assert F(1, unit) == F(1, 2)*F(1, unit//2)
        assert F(2*unit, 4*unit) == F(1, 2)
        shape += 1
    return winding, maxwell, shape


def main():
    assert sys.flags.optimize == 0
    assert sys.argv[1:] in ([], ["--lean"])
    if "--lean" in sys.argv:
        lean()
    rng = np.random.default_rng(20261226206)
    print("DP6 smoothing, noncommuting pairs", smoothing(rng))
    print("DP8 convex full-slice comparisons", true_transfer(rng))
    print("DP9-22 paths, exact triples, exact remeasurements, altered posterior bins, repeats",
          fractions_and_posterior(rng))
    print("DP9-15/23 triples, noncommuting, paired roots, radial, invalid uncut triples",
          anchored_cycles(rng))
    print("DP25-28/40 tilted traces and open moments", closed_factors())
    print("DP29-34 Hessians, near, far, OU bounds, wall events", switch_ou(rng))
    print("DP37-43 root correlations/trace bounds and pair densities", bridge_gaussian(rng))
    print("DP44-45 lifts, exact observations, latent words, trapezoids, scales",
          noisy_extension(rng))
    print("DP46-50 exact swaps, score changes, dichotomies, positive bounds", strip_exchange())
    print("U(1) winding, Maxwell and scale checks", red_team())
    print("Equation sequence and local links", structure())


if __name__ == "__main__":
    main()

