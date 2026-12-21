#!/usr/bin/env python3
"""NFA. Independent finite checks of exact projections, responses and controls."""
import argparse
from fractions import Fraction as Q
from itertools import product
from math import asinh, cosh, exp, log, pi, sin, sinh, sqrt, tanh
import os
from pathlib import Path
import re
import subprocess

for key in ("OPENBLAS_NUM_THREADS", "BLIS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np

HERE = Path(__file__).resolve().parent


def close(a, b, tol=1.e-10):
    np.testing.assert_allclose(*np.broadcast_arrays(a, b), atol=tol, rtol=tol)


def manifest():
    doc = (HERE / "README.md").read_text()
    tags = re.findall(r"\\tag\{NFA(\d+)\}", doc)
    assert list(map(int, tags)) == list(range(1, 122))
    assert doc.count(r"\[") == doc.count(r"\]") == len(tags)
    assert doc.count(r"\(") == doc.count(r"\)")
    for block in re.findall(r"\\\[(.*?)\\\]", doc, re.S):
        assert block.count("{") == block.count("}")
        assert block.count(r"\begin") == block.count(r"\end")
    links = re.findall(r"\]\(([^)]+)\)", doc)
    assert all(s.startswith(("../", "./")) and (HERE/s).is_file() for s in links)
    src = (HERE/"Audit.lean").read_text()
    names = re.findall(r"^theorem (\w+)", src, re.M)
    assert len(names) == 156 and names == re.findall(r"^#print axioms (\w+)", src, re.M)
    assert len(names) == len(set(names))
    assert not re.search(r"\b(sorry|admit|unsafe|axiom|opaque|sorryAx)\b", src)
    print("Manifest ", len(tags), "equations,", len(links), "links,", len(names), "Lean theorems")
    return names


def lean(names):
    core = HERE.parents[3]/"VerifiedCore"
    toolchain = (core/"lean-toolchain").read_text().strip()
    assert toolchain == "leanprover/lean4:v4.32.0"
    libs = sorted((core/".lake"/"packages").glob("*/.lake/build/lib/lean"))
    assert any("mathlib" in str(p) for p in libs)
    result = subprocess.run(["elan", "run", toolchain, "lean", "-j2",
                             "-DwarningAsError=true", "Audit.lean"],
                            cwd=HERE, env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if result.returncode:
        print(result.stdout)
    result.check_returncode()
    dep = re.findall(r"'Far201\.(\w+)' depends on axioms: \[([^\]]+)\]", result.stdout)
    dep.extend((n, "") for n in re.findall(
        r"'Far201\.(\w+)' does not depend on any axioms", result.stdout))
    assert sorted(n for n, _ in dep) == sorted(names)
    assert all(not a or set(a.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, a in dep)
    assert "warning:" not in result.stdout
    print("Lean      4.32.0, standard axioms only, zero warnings")


def normal(v):
    return v/np.linalg.norm(v, axis=-1, keepdims=True)


def quat(*args):
    """Ordered multiplication in real quaternion coordinates."""
    x = args[0]
    for y in args[1:]:
        a, b = x[..., :1], y[..., :1]
        u, v = x[..., 1:], y[..., 1:]
        x = np.concatenate((a*b-(u*v).sum(axis=-1, keepdims=True),
                            a*v+b*u+np.cross(u, v)), axis=-1)
    return x


def inv(x):
    return x*np.array([1., -1., -1., -1.])


def oriented_geometry():
    """Count every term in actual strips. Check two cuts and both assignments."""
    total, mixed, hidden = 0, 0, 0
    for r, nt, side in ((36, 4, 4), (48, 5, 4), (60, 7, 4)):
        R, width = r//3, 2
        cuts = (r//6, r//4)

        def level(e):
            t, x, _, _, i = e
            if not 0 < t < nt:
                return -1
            return max(abs(x), abs(x+1)) if i == 0 else abs(x)

        def regime(e, kind):
            t, x, _, _, i = e
            if t in (0, nt):
                hit = any(abs(abs(a)-r//2) <= width for a in (x, x+(i == 0)))
                return "B" if kind == 0 and hit else "Z"
            if i and abs(x) == r:
                return "B" if kind == 1 else "Z"
            return "private"

        def step(e, j, direction):
            t, x, y, z, _ = e
            return (t, x+(j == 0), (y+(j == 1)) % side, (z+(j == 2)) % side, direction)

        def terms():
            for t, x, y, z, i in product(range(nt+1), range(-r, r+1),
                                         range(side), range(side), range(3)):
                if x == r and i == 0:
                    continue
                e = (t, x, y, z, i)
                if t < nt:
                    yield (e, (t+1, x, y, z, i))
                for j in range(i+1, 3):
                    yield (e, step(e, i, j), step(e, j, i), (t, x, y, z, j))

        incidence, uses, scopes = {}, [{}, {}], [set(), set()]
        B = [set(), set()]
        for cell in terms():
            total += 1
            colors = {(e[4], *(a % 2 for a in e[:4])) for e in cell}
            assert len(colors) == len(cell)
            for kind in (0, 1):
                ro = [regime(e, kind) for e in cell]
                actual = [e for e, tag in zip(cell, ro) if tag == "B"]
                B[kind].update(actual)
                if "private" in ro and actual:
                    assert len(actual) == 1 and len(cell) == (4 if kind else 2)
                    e = actual[0]
                    others = [v for v in cell if v != e]
                    assert all(regime(v, kind) == "private" for v in others)
                    assert min(map(level, others)) > R+1
                    counterpart, = [v for v in others if v[4] == e[4]]
                    assert e not in uses[kind]
                    uses[kind][e] = counterpart
            radii = [level(e) for e in cell if level(e) >= 0]
            if not radii:
                continue
            for j, k in enumerate(cuts):
                if min(radii) <= k < max(radii):
                    mixed += 1
                    assert len(cell) == 4
                    inside, = [e for e in cell if level(e) <= k]
                    assert inside[4] in (1, 2)
                    for e in cell:
                        incidence[e] = incidence.get(e, 0)+1
                        scopes[j].add(e)
        assert max(incidence.values()) == 4 and not scopes[0].intersection(scopes[1])
        for k in (0, 1):
            assert set(uses[k]) == B[k]
            assert len(set(uses[k].values())) == len(uses[k])
            hidden += len(uses[k])
    rng = np.random.default_rng(555)
    u, v, t, s, l, r, a, b, g, h = normal(rng.normal(size=(10, 37, 4)))
    direct = quat(u, s, inv(v), inv(t))[..., 0]
    old = quat(l, u, inv(r))
    new = quat(l, t, v, inv(s), inv(r))
    close((old*new).sum(-1), direct)
    close((u*quat(t, v, inv(s))).sum(-1), direct)
    assert np.max(abs((u*quat(v, t, inv(s))).sum(-1)-direct)) > .4
    tangent = normal(np.column_stack((np.zeros(len(g)), g[:, 1:])))
    d = 2.e-6
    e = np.cos(d)*np.array([1., 0., 0., 0.])+np.sin(d)*tangent
    close((inv(quat(e, u))-inv(quat(inv(e), u)))/(2*d),
          -quat(inv(u), tangent), 2.e-9)
    close((quat(t, a, inv(s))*quat(t, b, inv(s))).sum(-1), (a*b).sum(-1))
    close(1-(u*h).sum(-1)**2, ((h-u*(u*h).sum(-1, keepdims=True))**2).sum(-1))
    print("Wilson   ", total, "terms,", mixed, "mixed plaquettes,", hidden,
          "hidden edges, ordered rotations and inverse differential")


def exact_pairing():
    """Completely rational pair laws with unequal normalizers, common reweighting."""
    raw = [[Q(x) for x in row] for row in ((14, 7, 2, 3, 1, 2),
                                            (1, 1, 9, 11, 2, 3),
                                            (5, 2, 4, 1, 20, 19))]
    z = list(map(sum, raw))
    obs = [0, 0, 1, 1, 2, 2]
    moment, posterior, failures = Q(0), 0, 0
    for a, b in product(range(3), repeat=2):
        cells = list(product(range(6), repeat=2))
        plus = {(i, j): raw[a][i]*raw[b][j] for i, j in cells}
        minus = {(i, j): raw[b][i]*raw[a][j] for i, j in cells}
        assert sum(plus.values()) == sum(minus.values()) == z[a]*z[b]
        weight = {x: (plus[x]+minus[x])/(2*z[a]*z[b]) for x in cells}
        M = {x: (plus[x]-minus[x])/(plus[x]+minus[x]) for x in cells}
        assert sum(weight.values()) == 1
        T = {}
        for h, k in product(range(3), repeat=2):
            group = [(i, j) for i, j in cells if (obs[i], obs[j]) == (h, k)]
            v = sum(weight[x]*M[x] for x in group)/sum(weight[x] for x in group)
            T.update(dict.fromkeys(group, v))
            odds = sum(plus[x] for x in group)/sum(minus[x] for x in group)
            assert v == (odds-1)/(odds+1)
        h = Q(1, 101)
        w = {x: h/(h+1-T[x]**2) for x in cells}
        for x in cells:
            plus_prob = (1+T[x])/2
            stop = h/(h+2)+(2/(h+2))*2*plus_prob*(1-plus_prob)
            assert (h/(h+2))/stop == w[x]
        tau = sum(weight[x]*w[x] for x in cells)
        assert sum(plus[x]*w[x] for x in cells) == tau*z[a]*z[b]
        assert sum(minus[x]*w[x] for x in cells) == tau*z[a]*z[b]
        law = {x: weight[x]*w[x]/tau for x in cells}
        assert sum(law.values()) == 1
        assert sum(law[x]*M[x] for x in cells) == sum(law[x]*T[x] for x in cells) == 0
        cost = sum(law[x]*(1-T[x]**2) for x in cells)
        assert cost <= h/tau
        assert sum(law[x]*(1-M[x]**2) for x in cells) <= cost
        assert sum(law[x]*(M[x]-T[x])**2 for x in cells) == sum(
            law[x]*(M[x]**2-T[x]**2) for x in cells)
        moment += tau
        failures += int(cost != sum(weight[x]*(1-T[x]**2) for x in cells))
        posterior += len(cells)
    assert failures == 6
    print("Pair law ", posterior, "exact posteriors. Nontrivial reweightings", failures,
          "mean gate", round(float(moment/9), 6))


def color_experiment():
    """Exact finite-state enumeration. Decoupled dormant projections are free."""
    n = 7
    sites = np.arange(1+2*n)
    key = np.arange(2**len(sites), dtype=np.int64)
    vals = 2*((key[:, None] >> sites) & 1)-1
    sigma = vals[:, 0].astype(float)
    x = vals[:, 1:].reshape(len(vals), n, 2)
    sites_x = sites[1:].reshape(n, 2)
    coupling = np.array([2.7, 3.1, 3.3, 2.9, 3., 3.2])
    energy = (x[:, :-1]*x[:, 1:]*coupling[:, None]).sum(axis=(1, 2))
    energy += 3.4*sigma*(x[:, 0, 0]-x[:, 0, 1])+.015*x.sum(axis=(1, 2))
    base = np.exp(energy-energy.max())
    base /= base.sum()

    def project(p, keep, vector):
        mask = int(np.sum(1 << np.array(keep).ravel()))
        g = key & mask
        return (np.bincount(g, weights=p*vector)[g]/np.bincount(g, weights=p)[g])

    def P(p, remove, v):
        return project(p, np.setdiff1d(sites, remove), v)

    target = project(base, sites_x[-1], sigma)
    M = P(base, [0], sigma)
    close(M, np.tanh(3.4*(x[:, 0, 0]-x[:, 0, 1])))
    for gate in (False, True):
        p = base*(.005/(.005+1-target**2) if gate else 1.)
        tau = p.sum()
        p /= tau
        dot = lambda a, b: np.dot(a*p, b)
        norm2 = lambda a: dot(a, a)
        eta = 1-norm2(target)
        close(p@sigma, 0.)
        close(project(p, sites_x[-1], sigma), target)
        close(P(p, [0], sigma), M)
        if gate:
            assert eta <= .005/tau+1.e-12
        exterior = [0, *sites_x[0]]
        MR = P(p, exterior, sigma)
        close(MR, project(p, sites_x[1], M))
        assert norm2(sigma-MR) <= eta+1.e-12
        layers = [1, 3, 5]
        m = len(layers)
        f = [project(p, sites_x[j], sigma) for j in layers]+[target]
        for j in range(m):
            close(norm2(f[j]-f[j+1]), norm2(f[j])-norm2(f[j+1]))
        F = sum(f[:-1])/m
        assert norm2(sigma-F) <= eta+1.e-12
        even, odd = (sites_x[k::2].ravel() for k in (0, 1))
        seq = [exterior, odd, even, [0], exterior, even, odd,
               sites_x[[1, 5]].ravel(), exterior, even, odd, exterior]
        v, y, charged, sq_loss, defect, telescoped = F.copy(), sigma.copy(), 0, 0., 0., 0.
        for group in seq:
            dF = F-P(p, group, F)
            dv = v-P(p, group, v)
            assert norm2(dF) <= eta/m**2+2.e-12
            if 0 in group:
                close(dF, 0.)
            else:
                charged += 1
            sq_loss += norm2(dv)
            defect += norm2(dF)
            telescoped += dot(dF, dv)
            v, y = P(p, group, v), P(p, group, y)
        D = norm2(F)-dot(v, F)
        close(sq_loss, norm2(F)-norm2(v))
        close(telescoped, D)
        assert D**2 <= defect*sq_loss+1.e-12
        assert sq_loss <= 2*D+1.e-11
        failure = (1-dot(sigma, y))/2
        assert failure <= 3*eta*(1+charged/m**2)+1.e-11
        close(failure, p[sigma > 0]@(1-y[sigma > 0]))
        print("Colors   ", len(p), "states, gate", gate, "eta", round(eta, 8),
              "swap error", round(failure, 8))


def quadrature_extension():
    """Exact two-state conditional means with Gaussian observation integrals."""
    z, w = np.polynomial.hermite.hermgauss(144)
    z, w = z*np.sqrt(2.), w/np.sqrt(np.pi)
    ts, wt = np.polynomial.legendre.leggauss(26)
    ts, wt = (ts+1)/2, wt/2
    samples, max_err = 0, 0.
    for beta in (.13, .27, .41):
        root = np.sqrt(beta)
        x, y = np.array(list(product((-1., 1.), repeat=2))).T
        for hp, hq in ((-.7, .14), (.8, -.65), (-.21, .9)):
            p = np.exp(beta*x*y+hp*x+hq*y)
            p /= p.sum()
            # A single Gaussian suffices after taking the sum X + Y_t.
            def evaluate(t, inner=x, outer=y):
                signal = beta*(inner+(1+t)*outer)
                h = np.tanh(hq+signal[:, None]+root*np.sqrt(1+t)*z[None, :])
                b = root*(1-h*h)
                return h@w, p@((h*h)@w), p@((b*b)@w), b@w
            t0 = .43
            dt = 5.e-5
            predicted = evaluate(t0)[2]
            slope = (evaluate(t0+dt)[1]-evaluate(t0-dt)[1])/(2*dt)
            close(predicted, slope, 7.e-9)
            max_err = max(max_err, abs(slope-predicted))
            G, dP, dQ = np.zeros((3, len(p)))
            v1 = v2 = 0.
            for t, c in zip(ts, wt):
                val, second, cost, B = evaluate(t)
                derivative1 = (evaluate(t, x+dt)[0]-evaluate(t, x-dt)[0])/(2*dt)
                derivative2 = (evaluate(t, x, y+dt)[0]-evaluate(t, x, y-dt)[0])/(2*dt)
                close(derivative1, root*B, 1.e-8)
                close(derivative2, root*(1+t)*B, 1.e-8)
                for group in (x == 1, x == -1):
                    close(p[group]@val[group], p[group]@y[group], 3.e-9)
                G += 2*c*t*val
                dP += 2*c*t*derivative1
                dQ += 2*c*t*derivative2
                v1 += 2*c*t*second
                v2 += c*t*t*cost
                samples += 1
            close(v1+v2, evaluate(1.)[1], 3.e-8)
            assert p@(dP*dP+dQ*dQ)/beta <= 196*(1-p@(G*G))+1.e-10
    print("Splitter ", samples, "quadratures. Worst heat derivative error", f"{max_err:.2e}")


def spectral(x, fun):
    w, u = np.linalg.eigh((x+x.T)/2)
    return (u*fun(w))@u.T


def root(x):
    return spectral(x, np.sqrt)


def invroot(x):
    return spectral(x, lambda a: 1/np.sqrt(a))


def psd(x, tol=2.e-10):
    assert np.linalg.eigvalsh((x+x.T)/2).min() >= -tol


def sv(x):
    return np.linalg.svd(x, compute_uv=False)


def n2(x):
    return np.sum(x*x)


def hodge_chain():
    """A noncommuting vector Markov chain. All first-chaos operators are exact."""
    rng = np.random.default_rng(201)
    ts, wt = np.polynomial.legendre.leggauss(38)
    ts, wt = (ts+1)/2, wt/2
    tests, ratios = 0, []
    for d, m, beta in ((2, 3, .9), (3, 4, 1.2), (4, 5, 2.7)):
        n = 3*m+3
        cell = lambda i: slice(i*d, (i+1)*d)
        # A prior for the outer label B and n core cells, with nearest interactions.
        H = np.zeros(((n+1)*d, (n+1)*d))
        for i in range(n+1):
            u = rng.normal(size=(d, d))
            block = .0015*u@u.T+.005*np.eye(d)
            H[cell(i), cell(i)] = beta*block
            if i > 0:
                a, b = cell(i-1), cell(i)
                H[a, a] += beta*np.eye(d)
                H[b, b] += beta*np.eye(d)
                H[a, b] = H[b, a] = -beta*np.eye(d)
        assert np.linalg.eigvalsh(H).min() > 0
        cov = np.linalg.inv(H)
        C, B, Y = cov[d:, d:], cov[:d, :d], cov[-d:, -d:]
        Jc, Jb, Jy = invroot(C), invroot(B), invroot(Y)
        D = Jc/np.sqrt(beta)
        G = D.T@D
        A = Jc@cov[d:, :d]@Jb
        K = Jy@cov[-d:, :d]@Jb
        source = D@A
        close(source[d:], 0.)
        close(source[:d], np.sqrt(beta)*np.linalg.inv(H[:d, :d])@Jb)
        close(Jc@Jc, H[d:, d:]-H[d:, :d]@np.linalg.solve(H[:d, :d], H[:d, d:]))
        # Predictor of the inner label at one cell, as a normalized coefficient.
        predict = lambda j: np.linalg.solve(C[cell(j), cell(j)], C[cell(j), -d:])@Jy
        energy = np.zeros((d, d))
        loss = np.zeros_like(energy)
        coeffs, used, vs = [], [], []
        for k in range(m):
            j = n-3-3*k
            iP, iQ = cell(j), cell(j+1)
            S = np.zeros((n*d, d))
            for t, c in zip(ts, wt):
                # Given X,Y_t, all inner weights disappear here.
                mat = H[(j+2)*d:, (j+2)*d:].copy()
                mat[:d, :d] += (1+t)*beta*np.eye(d)
                DQ = beta*np.linalg.inv(mat)[:d, -d:]@Jy
                S[iP] += c*2*t*DQ
                S[iQ] += c*2*t*(1+t)*DQ
            used.extend(range(j*d, (j+2)*d))
            close(C[:(j+1)*d]@S, C[:(j+1)*d, -d:]@Jy)
            vs.append(predict(j+1).T@C[iQ, iQ]@predict(j+1))
            cost = S.T@S/beta
            spent = vs[-1]-S.T@C@S
            psd(spent)
            psd(196*spent-cost)
            energy += cost
            loss += spent
            coeffs.append(S)
        assert len(set(used)) == 2*m*d
        psd(np.eye(d)-K@K.T-loss)
        weights = np.arange(m, 0, -1, dtype=float)
        weights /= weights.sum()
        close(weights.sum(), 1.)
        assert np.all(weights**2 <= 4*np.cumsum(weights[::-1])[::-1]/m**2)
        raw = sum(a*c for a, c in zip(weights, coeffs))
        F = root(C)@raw
        close(F.T@A, K)
        close(D@F, raw/np.sqrt(beta))
        close((D@F).T@(D@F), sum(a*a*c.T@c/beta for a, c in zip(weights, coeffs)))
        psd(np.eye(d)-F.T@F-(m*m/784)*(D@F).T@(D@F))
        # NFA36, with A playing the role of the outer observation projection.
        psd(A.T@np.linalg.solve(np.eye(len(C))+m*m*G/784, A)-K.T@K)
        psd(196*(np.eye(d)-K@K.T)-energy)
        # Independently integrate in the one-form eigenbasis and in the scalar basis.
        basis = np.eye(len(C))[used]
        Pi = basis.T@basis
        G1 = D@D.T
        for time in (0., .7, m**2, 70*m**2, np.inf):
            heat = np.zeros_like(G) if np.isinf(time) else spectral(G, lambda v: np.exp(-time*v))
            Ht = np.linalg.inv(G1) if np.isinf(time) else spectral(G1, lambda v: -np.expm1(-time*v)/v)
            T = Pi@Ht@source
            close(T, Pi@D@np.linalg.solve(G, A-heat@A))
            close(K, F.T@heat@A+(D@F).T@T)
            assert n2(T) <= min(time, 1/np.linalg.eigvalsh(G)[0])*n2(A)+1.e-8
            if time == 0.:
                close(T, 0.)
            if np.isinf(time):
                ratios.append(n2(T)/m**2)
            for l0, l1 in product(range(d+1), repeat=2):
                lhs = np.sum(sv(K)[l0+l1:]**2)
                rhs = np.sum(sv(heat@A)[l0:]**2)+784/m**2*np.sum(sv(T)[l1:]**2)
                assert lhs <= rhs+5.e-9
                tests += 1
        eigen = np.linalg.eigvalsh(G)
        for p in range(1, m+1):
            product_bound = np.cumsum(np.log1p((m//p)**2*eigen[:d]/784))
            assert np.all(sv(K)**2 <= np.exp(-p*product_bound/np.arange(1, d+1))+1.e-9)
    print("Hodge    ", tests, "truncated response inequalities, nonzero total",
          [round(x, 5) for x in ratios])


def discrete_sign_response():
    """An exactly enumerated Gibbs chain where the low-window response is large."""
    n, beta = 8, 5.15
    key = np.arange(2**n)
    x = 2*((key[:, None] >> np.arange(n)) & 1)-1.
    p = np.exp(beta*(x[:, :-1]*x[:, 1:]).sum(1))
    p /= p.sum()
    t = tanh(beta)
    MR, T = t*x[:, 0], t**n*x[:, -1]
    eta = 1-p@(T*T)
    assert 0 < eta < 1/256
    sections = np.arange(2, 6)
    m = len(sections)
    f = np.column_stack([t**(j+1)*x[:, j] for j in sections])
    F = f.mean(1)
    assert p@((F-MR)**2) <= 4*eta
    # Matrix of the discrete derivative in orthonormal coordinates.
    D = np.zeros((n*len(key)//2, len(key)))
    which = np.repeat(np.arange(n), len(key)//2)
    for j in range(n):
        a = key[(key & (1 << j)) == 0]
        b = a+(1 << j)
        w = np.sqrt(p[a]*p[b]/(p[a]+p[b])/beta)
        rows = np.flatnonzero(which == j)
        D[rows, b] = w/np.sqrt(p[b])
        D[rows, a] = -w/np.sqrt(p[a])
    M, F, f = np.sqrt(p)*MR, np.sqrt(p)*F, np.sqrt(p)[:, None]*f
    close((D@M)[which != 0], 0.)
    band = np.isin(which, sections)
    close((D@F)[~band], 0.)
    assert n2(D@F) <= 784*eta/m**2
    w, v = np.linalg.eigh(D.T@D)
    close(w[0], 0.)
    assert w[1] > 1.e-8
    w, v = w[1:], v[:, 1:]
    coeff = v.T@M
    data = D@v
    cut = 112**2*eta/m**2
    V = data@(coeff/w)
    Vlow = data@((coeff/w)*(w <= cut))
    close((D@F)@V, F@M, 4.e-9)
    close((D@F)@Vlow, F@v@(coeff*(w <= cut)), 4.e-9)
    for W in (V, Vlow):
        assert np.linalg.norm(W[band]) >= m/(56*sqrt(eta))
    harmonic = sum(1/n2(V[which == j]) for j in sections)
    assert (1-eta-2*sqrt(eta))**2*harmonic <= 196*eta
    lo, hi = 0., 2/w.min()
    for _ in range(60):
        s = (lo+hi)/2
        if (coeff**2)@np.exp(-s*w) > .5:
            lo = s
        else:
            hi = s
    for s in (m**2, (lo+hi)/2):
        r = np.exp(-s*w)
        W = data@(coeff*(1-r)/w)
        close((D@F)@W, F@v@(coeff*(1-r)), 4.e-9)
        integrated = np.sum((coeff**2)*(-np.expm1(-2*s*w)))/2
        assert n2(W[band]) <= s*integrated+1.e-8
        assert 2*integrated <= (2+28*sqrt(2*s)/m)**2*eta
    close((coeff**2)@np.exp(-s*w), .5)
    assert np.linalg.norm(W[band]) >= m/(112*sqrt(eta))
    print("Low modes", "eta", round(eta, 7), "half time / m^2", round(s/m**2, 2),
          "low window / m", round(np.linalg.norm(Vlow[band])/m, 3))


def menu():
    """Explicit ambient labels, with unique symbols, erasures and contamination."""
    n = 8
    M = 10**12
    threshold = n**8
    delta = Q(1, 2000)
    a = [Q(1+j, 100000) for j in range(n)]
    # Rare contamination is spread uniformly on the M labels.
    # Extra columns stand for all unlisted visible symbols, and the erasure symbol.
    k = np.array([[float((1-delta-a[i])*(j == i)+delta/M) for j in range(n)]
                  +[float(delta*(M-n)/M), float(a[i])] for i in range(n)])
    q = np.array([float((1-a[i])/M) for i in range(n)])
    D = k[:, :n] >= threshold*q[None, :]
    assert np.array_equal(D, np.eye(n, dtype=bool))
    close(k.sum(1), 1.)
    eps = max(float(x+delta) for x in a)
    b = float(delta*n*(n-1)/M)
    assert b <= threshold**(-.5)
    for gated in (True, False):
        kk = k[:, :n] if gated else k
        w = kk.sum(1)
        prior = w/w.sum()
        if gated:
            assert np.ptp(prior) > 1.e-7
        joint = kk/w.sum()
        close(joint.sum(1), prior)
        y = np.zeros((kk.shape[1], n))
        y[:n] = np.eye(n)
        loss = np.zeros((n, n))
        best = np.zeros_like(loss)
        posterior = joint.T/joint.sum(0)[:, None]
        for i, j in product(range(n), range(kk.shape[1])):
            v = np.eye(n)[i]-y[j]
            u = np.eye(n)[i]-posterior[j]
            loss += joint[i, j]*np.outer(v, v)
            best += joint[i, j]*np.outer(u, u)
        psd(loss-best)
        bound = 4*b/w.min() if gated else eps+5*b
        assert np.linalg.eigvalsh(loss/np.sqrt(np.outer(prior, prior))).max() <= bound+1.e-25
        if not gated:
            assert n*np.trace(best) <= (1-np.diag(kk[:, :n])).sum()+2*b+1.e-13
    print("Menu     ", n, "distinct labels from", M, "ambient symbols, cross cost", f"{b:.2e}")


def sphere():
    """Haar polar quadrature and the field Hessian of the one-link law."""
    z = np.arange(1., 769)*pi/769
    xx, ww = np.cos(z), 2*np.sin(z)**2/769
    close(ww.sum(), 1.)
    close(ww@(xx**2), .25)

    def polar(h):
        p = ww*np.exp(h*(xx-1))
        logz = h+log(p.sum())
        p /= p.sum()
        a = p@xx
        return logz, a, p@((xx-a)**2), p@(1-xx**2)/3

    for h in [0., 1.e-3, .25, 1., 5., 10., 32., 90., 250., 600.]:
        z0, a, va, vt = polar(h)
        close(a, h*vt, 2.e-10)
        assert .1 < va*(1+h)**2 < 4.
        assert .1 < vt*(1+h) < 2.
        assert .1 < exp(z0-h)*(1+h)**1.5 < 3.
        if h > .05:
            step = h*1.e-4
            close((polar(h+step)[1]-polar(h-step)[1])/(2*step), va, 5.e-9)
    rng = np.random.default_rng(63)
    for beta in (.025, .2, 1., 12., 70.):
        for _ in range(40):
            s, t = 6*beta*normal(rng.normal(size=(2, 4)))
            ratio = (polar(np.linalg.norm((s+t)/2))[0]
                     -(polar(np.linalg.norm(s))[0]+polar(np.linalg.norm(t))[0])/2)
            assert ratio <= -.01*n2(s-t)/(1+6*beta)**2
    # A sharp elementary check of the single-neighbour Dobrushin envelope.
    for beta in (.001, .02, .05):
        r = exp(2*beta)
        a = np.linspace(1/r**2, 1, 5001)
        upper = (1-a)*(r*r*a-1)/((r*r-1)*a)
        assert upper.max() <= tanh(beta)+1.e-15
        close((1-1/r)*(r-1)/(r-1/r), tanh(beta))
        assert 18*tanh(beta) < 1 and 2/beta-20 > 0
    print("Sphere    200 affinity checks, polar Hessian up to 600, TV envelope")


def maxwell():
    """Eliminate all crossing variables and test longitudinal/transverse blocks."""
    cases = 0
    for n, j, ell, k in product((7, 12, 24), (1, 3), (6, 13), (0., .44, 1.92)):
        mu = 2*sin(pi*j/(2*n))
        lam = mu*mu+k*k
        gamma = 2*asinh(sqrt(lam)/2)
        for longitudinal in (False, True):
            # Order endpoints first, then intermediate vertices and crossing edges.
            size = 2*ell+1
            V = np.eye(size)
            ux = V[[0, *range(2, ell+1), 1]]
            edge = V[ell+1:]
            grad = np.diff(ux, axis=0)
            mass = mu**2 if longitudinal else lam
            mat = (grad-k*edge if longitudinal else grad)
            H = mat.T@mat+mu**2*edge.T@edge
            H += mass*ux.T@np.diag([.5]+[1.]*(ell-1)+[.5])@ux
            raw = H[:2, :2]-H[:2, 2:]@np.linalg.solve(H[2:, 2:], H[2:, :2])
            c = mu*mu/lam if longitudinal else 1.
            coeff = c*sinh(gamma)/tanh(ell*gamma)
            rr = 1/cosh(ell*gamma)
            close(raw, coeff*np.array([[1., -rr], [-rr, 1.]]))
            cov = np.array([[1., rr], [rr, 1.]])
            sq = 1/(np.linalg.det(cov)*np.sqrt(np.linalg.det(2*np.linalg.inv(cov)-np.eye(2))))
            close(sq, 1/(1-rr*rr))
            cases += 1
    vg = [1/tanh(pi*j/32) for j in (1, 3)]
    ratio = 4*vg[0]*vg[1]/sum(vg)**2
    assert 0 < ratio**3 < ratio < 1
    close((2**2/3)**3, 64/27)
    assert 4*pi < 32
    nx = 10**7
    close(2*nx*asinh(sin(pi/nx)), 2*pi)
    assert 2*1234*asinh(sin(pi/nx)) < .001
    close(8*sin(pi/4)**2, 4.)
    for x, y, p, q in product([Q(1, 7), Q(3, 4), Q(1)], repeat=4):
        assert (p*x+q*y)*(p*x**3+q*y**3)-(p*x*x+q*y*y)**2 == p*q*x*y*(x-y)**2
    print("Controls ", cases, "explicit Schur complements, compact bound", round(ratio, 6),
          "three flux ratio", 64/27)


def lag_response():
    """Three actual signs, independent redraws and all-time disjoint lag bins."""
    n = 4
    key = np.arange(2**(1+2*n))
    cells = np.arange(1, 1+2*n).reshape(n, 2)
    val = 2*((key[:, None] >> np.arange(1+2*n)) & 1)-1.
    sign = val[:, 0]
    x = val[:, 1:].reshape(len(key), n, 2)
    action = 1.6*(x[:, 1:]*x[:, :-1]).sum((1, 2))
    action += 1.85*sign*(x[:, 0, 0]-x[:, 0, 1])+.03*x.sum((1, 2))
    prob = np.exp(action-action.max())
    prob /= prob.sum()

    def projector(p, keep):
        mask = int(np.sum(1 << np.array(keep).ravel()))
        g = key & mask
        ratio = np.sqrt(p/np.bincount(g, weights=p)[g])
        return (g[:, None] == g[None, :])*np.outer(ratio, ratio)

    anchored = projector(prob, cells[-1])
    mean = (anchored@(np.sqrt(prob)*sign))/np.sqrt(prob)
    for gate in (False, True):
        p = prob*(.015/(.015+1-mean**2) if gate else 1.)
        p /= p.sum()
        q0 = projector(p, cells[1:])
        q1 = projector(p, [0, *cells[1::2].ravel()])
        q2 = projector(p, [0, *cells[::2].ravel()])
        terminal = projector(p, cells[-1])
        P = .5*q0+.25*(q1+q2)
        s = np.sqrt(p)*sign
        v = terminal@s
        close(v/np.sqrt(p), mean)
        close(q0@q0, q0)
        close(q1@q1, q1)
        assert n2(q1@q2-q2@q1) > .01
        prior = .5*(s-q0@s)
        close(prior, s-P@s)
        close(prior@v, 0.)
        l, U = np.linalg.eigh(P)
        assert l.min() > -1.e-12 and l[-2] < 1-1.e-9
        close(l[-1], 1.)
        l = np.maximum(0., l[:-1])
        U = U[:, :-1]
        a, b = U.T@s, U.T@v
        g, r = [], []
        stops = list(range(16))+[2**i for i in range(4, 29)]+[np.inf]
        for left, right in zip(stops, stops[1:]):
            multiplier = l**left-(l**right if np.isfinite(right) else 0.)
            g.append((multiplier*a)@a)
            r.append((multiplier*a)@b)
        g, r = np.array(g), np.array(r)
        y0, y1 = s, v
        for k in range(15):
            close(g[k], prior@y0)
            close(r[k], prior@y1)
            y0, y1 = P@y0, P@y1
        close(r[:3], 0.)
        assert g[0] > 0 and r[3] > 1.e-13
        active = g > 1.e-100
        g, r = g[active], r[active]
        close(g.sum(), 1.)
        close(r.sum(), n2(v))
        eta = 1-n2(v)
        assert np.sum((r-g)**2/g) <= eta+1.e-9
        assert n2(v)**2-1.e-9 <= np.sum(r*r/g) <= n2(v)+1.e-9
        assert np.maximum(0., -r).sum() <= eta/4+1.e-10
        close(.5*(s-q0@s)@s, g[0])
        # Check the second schedule, now grouping entire radial levels.
        # Block zero contains both the hidden sign and the two exterior bits.
        odd_levels = projector(p, [0, *cells[0], *cells[2::2].ravel()])
        even_levels = projector(p, [0, *cells[0], *cells[1::2].ravel()])
        Q = (q0+odd_levels+even_levels)/3
        close(Q@s, s-(s-q0@s)/3)
        J = 2*1.6
        ell, U = np.linalg.eigh(Q)
        assert 1-ell[-2] >= exp(-12*J)/(3*n*n)-1.e-13
        for block in range(n):
            shift = 0 if block == 0 else 1+2*block
            inner = (1 << shift)-1
            swapped = np.bitwise_or((key[:, None] & inner), (key[None, :] & ~inner))
            density = np.log(p)
            table = density[swapped]
            log_ratio = table+table.T-density[:, None]-density[None, :]
            assert np.max(abs(log_ratio)) <= 4*J+1.e-11
            ix = (np.array([0, *cells[0]]) if block == 0 else cells[block])
            bits = np.sum(1 << ix)
            group = key & ~bits
            assigned = key & bits
            cond = p/np.bincount(group, weights=p)[group]
            marginal = np.bincount(assigned, weights=p)[assigned]
            assert np.max(abs(np.log(cond/marginal))) <= 8*J+1.e-11
        c0, c1 = s@U[:, :-1], v@U[:, :-1]
        for lag in (0, 1, 5, 11, 200, 400):
            tail = c0*(ell[:-1]**lag)@c1
            direct = s@(np.linalg.matrix_power(Q, lag)@v)
            close(tail, direct, 1.e-9)
            assert abs(tail) <= (ell[-2]**lag)+1.e-9
        print("Three-bit", len(key), "states, gate", gate, "strict zeros at 0,1,2,",
              "total", round(r.sum(), 8), "negative", round(np.maximum(0., -r).sum(), 9))


def phase_boxes():
    """Independent normalized finite tables. Count intersections of phase indices."""
    rng = np.random.default_rng(291)
    boxes, swapped, tight = 0, 0, 0
    for beta in (8., 61., 400.):
        h = 1/sqrt(beta)
        y = normal(rng.normal(size=(64, 3)))*rng.uniform(.01, .53, (64, 1))
        Qv = normal(rng.normal(size=(78, 4)))
        if beta == 400.:
            # Several different P boxes contribute to exactly one phase index.
            a = np.arange(-2, 3)
            ya = (a+.25)*h
            target_slope = h*(-9*a+.31)
            angle = np.arcsin(target_slope*np.sqrt(1-ya**2))+np.arcsin(ya)
            zeros = np.zeros_like(ya)
            y = np.vstack((np.column_stack((ya, zeros, zeros)), y))
            Qv = np.vstack((np.column_stack((np.sin(angle), zeros, zeros, np.cos(angle))), Qv))
        P = np.column_stack((y, np.sqrt(1-(y*y).sum(1))))
        assert np.all(P[:, -1] >= abs(y).max(1))
        logM = beta*P@Qv.T+rng.normal(size=(len(P), 1))+rng.normal(size=(1, len(Qv)))
        lrow, lcol = np.logaddexp.reduce(logM, axis=1), np.logaddexp.reduce(logM, axis=0)
        logH = logM-(lrow[:, None]+lcol[None, :])/2
        H = np.exp(logH)
        close(sv(H)[0], 1.)
        assert np.all(sv(H) <= 1+1.e-10)
        coords, marks = np.unique(np.floor(y/h).astype(int), axis=0, return_inverse=True)
        registry = {}
        for i, a in enumerate(coords):
            rows = np.flatnonzero(marks == i)
            y0 = y[rows[0]]
            n0 = P[rows[0], -1]
            ambient_w = Qv[:, :3]-Qv[:, 3:]*y0[None, :]/n0
            labels, codes = np.unique(np.floor(ambient_w/h).astype(int), axis=0, return_inverse=True)
            for j, b in enumerate(labels):
                boxes += 1
                cols = np.flatnonzero(codes == j)
                dy = y[rows]-y0
                tangent = ambient_w[cols]-h*b
                normal_rem = P[rows, -1]-n0+dy@y0/n0
                correction = beta*(dy@tangent.T+np.outer(normal_rem, Qv[cols, 3]))
                assert abs(correction).max() <= 15.+1.e-12
                logres = logH[np.ix_(rows, cols)]-correction
                close(logres-logres[:1]-logres[:, :1]+logres[0, 0], 0.)
                # A separable positive exponential on the block.
                s = sv(H[np.ix_(rows, cols)])
                assert s.sum() <= exp(30)*s[0]+1.e-150
                pair = tuple(9*a+b)
                registry.setdefault(pair, []).append((a, rows, cols, s[0]))
        for cell in registry.values():
            if len(cell) == 1:
                continue
            for i, j in product(range(len(cell)), repeat=2):
                if i <= j:
                    continue
                swapped += 1
                a, rows, cols, s = cell[i]
                b, rx, cx, t = cell[j]
                maxgain = -np.inf
                for ia, ib, ja, jb in product(rows, rx, cols, cx):
                    dP, dQ = P[ia]-P[ib], Qv[ja]-Qv[jb]
                    dw = (dQ[:3]-Qv[ja, 3]*y[ia]/P[ia, 3]
                          +Qv[jb, 3]*y[ib]/P[ib, 3])
                    dy = y[ia]-y[ib]
                    dz = dw+9*dy
                    val = beta*(dP@dQ)
                    close(val, logH[ia, ja]+logH[ib, jb]-logH[ia, jb]-logH[ib, ja])
                    assert val <= beta*(dy@dw+8*n2(dy))+1.e-10
                    assert val <= beta*(n2(dz)-n2(dy))/2+1.e-10
                    assert val <= 1946-n2(a-b)/4
                    maxgain = max(maxgain, val)
                if s*t > 1.e-280:
                    assert log(s*t) <= maxgain+1.e-8
                tight += int(maxgain < -1.)
    assert swapped > 3 and tight > 0
    # Check the clipped singular-value argument against signed rank-one sums.
    for size in (5, 9, 17):
        a, b = rng.normal(size=(2, size, size+7))
        c = np.linalg.norm(a, axis=0)*np.linalg.norm(b, axis=0)
        s = sv(a@b.T)
        for k in np.geomspace(.001, 300, 120):
            assert np.minimum(s, k).sum() <= np.minimum(c, k).sum()+1.e-8
        for p in (.04, .16, .33, .82, 1.):
            assert (s**p).sum() <= (c**p).sum()+1.e-8
    # Verify both truncation choices on the logarithmic scale.
    for beta in (1., 1.e3, 1.e9):
        p = 1/log(np.e+beta)
        for count in (1, 2, 17, 109):
            log_gamma = count*(1200-5.5*log(p)+1.5*np.log1p(beta))
            log_j = log_gamma*2/(2-p)
            close(log_j+(log_gamma-log_j)*2/p, 0., 1.e-8)
    print("Charts   ", boxes, "rectangles,", swapped, "nontrivial swaps,", tight,
          "with negative exchange exponent below -1")


def raw_bridge():
    """One missing horizontal wall pair in the untransformed four-dimensional bridge."""
    nt, side, length, r = 10, 4, 88, 24
    groups = set()
    pair_count = 0
    for hidden_times in ((3,), (3, 7)):
        incidence, occurrences, B = {}, {}, set()

        def step(v, i):
            y = list(v)
            y[i] += 1
            if i == 1:
                y[i] = (y[i]+length//2) % length-length//2
            if i in (2, 3):
                y[i] %= side
            return tuple(y)

        def role(e):
            v, i = e
            t, x = v[:2]
            q = step(v, i)
            if i == 0:
                return "free"
            if t in (0, nt):
                return "wall"
            if t in (3, 7) and max(abs(x), abs(q[1])) <= r:
                if t in hidden_times and any(abs(abs(a)-r//2) <= 1 for a in (x, q[1])):
                    return "B"
                return "wall"
            return "free"

        def layer(e):
            v, i = e
            return max(min(abs(a-c) for c in (-r, 0, r)) for a in (v[1], step(v, i)[1]))

        for v in product(range(nt+1), range(-length//2, length//2), range(side), range(side)):
            for i, j in product(range(4), repeat=2):
                if i >= j or (i == 0 and v[0] == nt):
                    continue
                cell = ((v, i), (step(v, i), j), (step(v, j), i), (v, j))
                assert len({(d, *(t % 2 for t in a)) for a, d in cell}) == 4
                tags = [role(e) for e in cell]
                B.update(e for e, label in zip(cell, tags) if label == "B")
                if "B" in tags and "free" in tags:
                    assert i == 0
                    e, = [e for e in cell if role(e) == "B"]
                    assert len([s for s in tags if s == "free"]) == 3
                    occurrences[e] = occurrences.get(e, 0)+1
                levels = [layer(e) for e in cell if role(e) == "free"]
                if levels and min(levels) <= 4 < max(levels):
                    assert 1 in (i, j)
                    inside, = [e for e in cell if layer(e) <= 4 and role(e) == "free"]
                    assert inside[1] != 1
                    groups.add(inside[0][1])
                    for e in cell:
                        if role(e) == "free" and e[1] == 1:
                            incidence[e] = incidence.get(e, 0)+1
        assert max(incidence.values()) == 6
        assert set(occurrences) == B
        assert set(occurrences.values()) == {2}
        pair_count += len(B)
    assert len(groups) == 6
    rng = np.random.default_rng(103)
    p, u, v, w, a, b, c, d = normal(rng.normal(size=(8, 217, 4)))
    face = quat(p, u, inv(v), inv(w))[:, 0]
    # Vertices 0,1,2,3. Edges have orientations 01, 12, 32 and 03.
    inside = quat(a, p, inv(b))
    path = quat(quat(a, w, inv(d)), quat(d, v, inv(c)), inv(quat(b, u, inv(c))))
    close(face, (inside*path).sum(1))
    print("Raw      ", pair_count, "hidden raw edges, two time plaquettes each,",
          len(groups), "separating faces, maximum incidence 6")


def common_wall():
    """Four coupled outer pairs. Do not replace the true wall law by products."""
    rng = np.random.default_rng(114)
    L = np.exp(rng.normal(size=(4, 2, 5)))
    R = np.exp(rng.normal(size=(4, 5, 2)))
    M = L@R
    for l, r, m in zip(L, R, M):
        b = np.einsum("is,sj->ijs", l, r)/m[..., None]
        close(b.sum(-1), 1.)
        for i, j, k, h in product(range(2), repeat=4):
            delta = log(m[i, j]*m[k, h]/(m[i, h]*m[k, j]))
            affinity = np.sqrt(b[i, j]*b[k, h]).sum()
            swapped = np.sqrt(b[i, h]*b[k, j]).sum()
            close(affinity, exp(-delta/2)*swapped)
            assert affinity**2 <= exp(-delta)+1.e-12
        # The tensor-square projection bound for a genuinely factorable joint.
        joint = m*np.exp(rng.normal(size=(2, 1))+rng.normal(size=(1, 2)))
        joint /= joint.sum()
        base = np.outer(joint.sum(1), joint.sum(0))
        amp = np.sqrt(b.reshape(4, 5))
        vectors = np.einsum("ic,id->icd", amp, amp).reshape(4, -1)
        mass = (joint*joint/base).ravel()
        assert sv(vectors*np.sqrt(mass)[:, None])[0] <= 1.+1.e-10
        # An arbitrary joint retention changes the reference law.
        raw = np.exp(rng.normal(size=(2, 2)))
        raw /= raw.sum()
        retain = rng.random(size=(2, 2))**3
        tau = (raw*retain).sum()
        q = np.einsum("ij,ijs->s", raw, b)
        qret = np.einsum("ij,ijs->s", raw*retain/tau, b)
        assert np.all(tau*qret <= q+1.e-12)
        assert np.linalg.norm(qret-q) > 1.e-4
    states = np.array(list(product(range(2), repeat=4)))
    left = np.exp(.8*(states[:, 0] == states[:, 3])+.9*states[:, 1]*states[:, 2])
    right = np.exp(1.3*(states[:, 0] == states[:, 2])+1.2*states[:, 1]*states[:, 3])
    weight = left[:, None]*right[None, :]
    for k in range(4):
        idx = states[:, k]
        weight *= M[k, idx[:, None], idx[None, :]]
    joint = weight/weight.sum()
    info = lambda p: np.log(p/np.outer(p.sum(1), p.sum(0)))
    gamma = .003
    factor = 1+.002*rng.uniform(-1, 1, size=(4, 16, 16))
    likelihood = factor.prod(0)
    after = joint*likelihood
    after /= after.sum()
    assert np.max(np.abs(info(after)-info(joint))) < 16*gamma
    # The visible posterior of a pair of inner slices has a different factor
    # from a prescription using four free endpoints.
    allL = L[0]
    allR = R[0]
    for k in range(1, 4):
        allL = np.kron(allL, L[k])
        allR = np.kron(allR, R[k])
    terminal = allR@right
    rows = allL*terminal[None, :]
    z = rows.sum(axis=1)
    close(z, weight.sum(1)/left)
    ia, ib = 5, 12
    tr = rows/z[:, None]
    plus = np.outer(tr[ia], tr[ib])
    minus = np.outer(tr[ib], tr[ia])
    ratio = np.log(plus/minus)
    close(ratio, np.subtract.outer(np.log(allL[ia]/allL[ib]), np.log(allL[ia]/allL[ib])))
    incorrect = allR@np.ones_like(right)
    assert np.linalg.norm(tr[ia]-allL[ia]*incorrect/(allL[ia]@incorrect)) > 1.e-4
    # Analytic derivative after integrating a hidden finite magnetic variable.
    beta = .71
    x1, x2 = states[ia], states[ib]
    y1, y2 = rng.normal(size=(2, 4))
    field = rng.normal(size=(4, 5))
    def posterior(t):
        def h(x, y):
            return (L[np.arange(4), x]*np.exp(beta*y[:, None]*field)).sum(1)
        log_odds = np.log(h(x1, t)*h(x2, y2)/(h(x2, t)*h(x1, y2))).sum()
        return np.tanh(log_odds/2)
    def forces(x):
        a = L[np.arange(4), x]*np.exp(beta*y1[:, None]*field)
        return (a*field).sum(1)/a.sum(1)
    analytic = beta*(1-posterior(y1)**2)*(forces(x1)-forces(x2))/2
    dt = 1.e-5
    fd = np.array([(posterior(y1+dt*unit)-posterior(y1-dt*unit))/(2*dt)
                   for unit in np.eye(4)])
    close(analytic, fd)
    print("Common    4 joint strips, 16 endpoint vectors, 625 slices, exact overlap",
          "and conditional force derivative")


def finite_weights():
    for m in (1, 2, 3, 4, 5, 7, 32, 81, 129):
        a = [Q(2*(m-k), m*(m+1)) for k in range(m)]
        losses = [Q(1+k*k, m*m+1) for k in range(m)]
        assert sum(a) == 1
        for k in range(m):
            assert a[k]*a[k] <= Q(4, m*m)*sum(a[k:])
        assert Q(m*m, 4)*sum(u*u*w for u, w in zip(a, losses)) <= sum(
            a[k]*sum(losses[:k+1]) for k in range(m))
    for nt in range(2, 1000):
        assert 6*nt+2*(nt-1) <= 16*(nt-1)
    print("Area      exact prefix sums and layer counts through 999 time steps")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--lean", action="store_true")
    args = ap.parse_args()
    names = manifest()
    oriented_geometry()
    exact_pairing()
    color_experiment()
    quadrature_extension()
    hodge_chain()
    discrete_sign_response()
    menu()
    sphere()
    maxwell()
    lag_response()
    phase_boxes()
    raw_bridge()
    common_wall()
    finite_weights()
    if args.lean:
        lean(names)
    print("NFA offline checks passed. No production lattice or physical conclusion.")


if __name__ == "__main__":
    main()
