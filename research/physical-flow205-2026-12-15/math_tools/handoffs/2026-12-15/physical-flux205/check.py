"""Deterministic finite tests for NF. No production samples or output files."""
from fractions import Fraction as Q
from itertools import combinations, product
import math
import os
from pathlib import Path
import re
import subprocess
import sys

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np

HERE = Path(__file__).resolve().parent


def lean():
    core = HERE.parents[3] / "VerifiedCore"
    release = (core / "lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    paths = sorted((core / ".lake" / "packages").glob("*/.lake/build/lib/lean"))
    assert paths, "Mathlib cache required"
    source = HERE / "Audit.lean"
    proc = subprocess.run(
        ["elan", "run", release, "lean", "-j2", "-DwarningAsError=true", str(source)],
        env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, paths))),
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    print(proc.stdout, end="")
    proc.check_returncode()
    names = re.findall(r"^theorem (\w+)", source.read_text(), re.MULTILINE)
    deps = re.findall(r"'Flux205\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    deps += [(name, "") for name in re.findall(
        r"'Flux205\.(\w+)' does not depend on any axioms", proc.stdout)]
    assert len(names) == len(set(names)) == len(deps) == THEOREMS
    assert sorted(names) == sorted(name for name, _ in deps)
    assert all(not ax or set(ax.split(", ")) <=
               {"propext", "Classical.choice", "Quot.sound"} for _, ax in deps)
    assert not re.search(r"\b(sorry|admit|axiom|unsafe)\b", source.read_text())


def close(a, b, tol=3e-9):
    if not np.allclose(a, b, atol=tol, rtol=tol):
        raise AssertionError((np.max(np.abs(a-b)), np.shape(a), np.shape(b)))


def metadata():
    report = (HERE / "README.md").read_text()
    assert re.findall(r"\\tag\{NF(\d+)\}", report) == [str(i) for i in range(1, 35)]
    for ref in re.findall(r"\]\(([^)]+)\)", report):
        if "://" not in ref:
            assert (HERE / ref.split("#")[0]).is_file(), ref


def schedules():
    """Rational joint multipliers, including singular one-frequency modes."""
    n = failed = 0
    for L, k, a, lam in product(range(1, 10), (1, 3, 9, 31, 123, 571),
                                 (Q(1, 1000), Q(1, 32), Q(3)),
                                 (Q(1, 99), Q(5), Q(797), Q(2**28))):
        first = Q(1, 2**(L+1))
        hs = [first * 2**l for l in range(L)]
        rows = [(1-h)**k for h in hs]
        b0 = sum(rows) / L
        b = sum(s / (1+a*lam/h) for s, h in zip(rows, hs)) / L
        assert k * lam * b*b * a * L*L <= 16
        assert k * (b0-b)**2 * first * L*L <= 64
        # Omitting the extra block makes the corresponding bound non-uniform.
        failed += (k * lam * b0*b0 * a * L*L > 16)
        n += 1
    assert failed
    # Zero gain for a low-degree, high-frequency mode under ordinary rare redraw.
    for j in range(2, 45):
        h = Q(1, 2**j)
        lam = h**-3
        assert 1-(1-h) == h and (1-h)/(1+lam*h) < h*h
    # A small spectral tail does not bound the first moment in NF32.
    for j in range(2, 45):
        assert Q(j**3, j) == j*j
        assert Q(1, j)*Q(j**3, 1+j**3) < Q(1, j)
    lower = 0
    for nbox in range(1, 10):
        H = [Q(3, 4*2**i) for i in range(1,nbox+1)]
        weights = [Q(2*i, nbox*(nbox+1)) for i in range(1,nbox+1)]
        for a, phase in product((Q(1, 97), Q(7, 5)), (Q(1, 2), Q(3, 5), Q(1))):
            h = [phase*x for x in H]
            idx = weights.index(max(weights))
            k = int(1/(2*H[idx]))
            lam = H[idx]/(2*a)
            b = sum(w*(1-x)**k/(1+a*lam/x) for w,x in zip(weights,h))
            assert b >= Q(1,4*nbox)
            assert k*lam*b*b >= 1/(128*a*nbox*nbox)
            lower += 1
    return n, int(failed), lower


def axis_apply(m, a, i):
    return np.moveaxis(np.moveaxis(a, i, -1) @ m.T, -1, i)


def circle(q, n, scale, v, noisy_order=56):
    """Periodic Fourier collocation of q angles, one hidden sign, true likelihood score."""
    x = 2*np.pi*np.arange(n)/n
    th = x[:, None] - x[None, :]
    d0 = np.arange(n)[:, None]-np.arange(n)[None, :]
    der = .5*(-1.)**d0 / np.where(d0 == 0, 1., np.sin(th/2))
    np.fill_diagonal(der, 0.)
    close(der@np.cos(x), -np.sin(x))
    amp = np.linspace(.23, .39, q)
    w = [a*np.cos(x-.35*i) for i, a in enumerate(amp)]
    dw = [der@u for u in w]
    grid = [slice(None)] + [None]*(q-1)
    col = lambda b, i: np.moveaxis(b[tuple(grid)], 0, i)
    score = sum(col(w[i], i) for i in range(q))
    prior = .15
    pi = np.cosh(prior+score)
    pi /= pi.sum()
    mean = np.tanh(prior+score)
    z = .31*np.sin(score+.1) + .26*np.sin(sum(
        col(x, i) for i in range(q))+.32) + .09*np.cos(col(x, 0))
    u, j = [], []
    eta = 0.
    for i in range(q):
        p = np.moveaxis(pi, i, -1)
        adj = der.T * p[..., None, :] / p[..., :, None]
        m = np.eye(n) + scale*(adj @ der)
        ui = np.moveaxis(np.linalg.solve(m, np.moveaxis(z, i, -1)[..., None])[..., 0],
                         -1, i)
        u.append(ui)
        eta += np.sum(pi*z*(z-ui))/q
        j.append(math.sqrt(scale)*axis_apply(der, ui, i))
    energy = sum(np.sum(pi*ji**2) for ji in j)
    assert energy <= q/4
    tzero, hzero, L = .23, .055, 4
    hs = [hzero * 2**l for l in range(L)]
    ts = [tzero/2**l for l in range(L)]
    a = tzero*hzero
    exact = loss = err1 = err2 = rem = emax = zcross = 0.
    exact_first = noisy = errtotal = 0.
    nodes, weights = np.polynomial.hermite.hermgauss(noisy_order)
    norm2 = amp@amp
    for sign in (-1., 1.):
        law = pi * (1+sign*mean)/2
        weight = np.sqrt(law)
        ip = lambda b, c: float(np.sum(law*b*c))
        f = z - sign*.75
        loss += ip(f, f)
        logit = prior+score + v*sign*norm2
        ehat, e2 = np.zeros_like(z), np.zeros_like(z)
        for p, node in zip(weights/math.sqrt(np.pi), nodes):
            pred = np.tanh(logit + math.sqrt(2*v*norm2)*node)
            ehat += p*pred
            e2 += p*(sign-pred)**2
        errtotal += ip(e2, sum(j[i]*col(dw[i], i) for i in range(q))**2)
        # True posterior expectation over Gaussian noise, preserving the same sign.
        assert np.max(np.abs(ehat)) <= 1+1.e-10
        eigs, change, gen, piop = [], [], [], []
        for wi in w:
            cond = np.exp(sign*wi)
            cond /= cond.sum()
            mat = (der.T * cond[None, :] / cond[:, None]) @ der
            root = np.sqrt(cond)
            ev, matq = np.linalg.eigh(mat*root[:, None]/root[None, :])
            assert abs(ev[0]) < 2.e-9 and ev[1] > 0
            ev[0] = 0
            eigs.append(ev)
            change.append(matq.T)
            gen.append(mat)
            piop.append(np.tile(cond, (n, 1)))
        def basis(vec):
            c = weight * vec
            for l0 in range(q):
                c = axis_apply(change[l0], c, l0)
            return c
        degree = sum(col((np.arange(n)>0).astype(int), i) for i in range(q))
        ef = basis(f)
        b0 = sum((1-h)**degree for h in hs)/L
        b1, b2 = np.zeros_like(z), np.zeros_like(z)
        for i in range(q):
            af = col(eigs[i], i)
            dtrue = math.sqrt(scale)*axis_apply(gen[i], u[i], i)
            c = j[i]*(sign-mean)*col(dw[i], i)
            chat = j[i]*(ehat-mean)*col(dw[i], i)
            local = (z-u[i])/math.sqrt(scale)
            emax = max(emax, math.sqrt(ip(dtrue-local+c, dtrue-local+c)))
            close(axis_apply(piop[i], dtrue, i), 0.)
            exact += math.sqrt(scale)*ip(f, dtrue)/q
            bi = sum((1-h)**degree/(1+t*af) for h, t in zip(hs, ts))/L
            b1 += af*bi**2
            b2 += (b0-bi)**2
            rem += math.sqrt(scale)*float(np.sum(ef*bi*basis(dtrue)))/q
            est = -math.sqrt(scale)*float(np.sum(ef*(1-bi)*basis(chat)))/q
            noisy += est
            exact_first += -math.sqrt(scale)*float(np.sum(ef*(1-bi)*basis(c)))/q
            err1 += ip(e2, (j[i]*col(dw[i], i))**2)
            # Directly integrate both ends of the pair, one redraw and one resolvent.
            def step(b):
                total = np.zeros_like(b)
                for h, t in zip(hs, ts):
                    y = b
                    for l0 in range(q):
                        y = (1-h)*y+h*axis_apply(piop[l0], y, l0)
                    total += axis_apply(np.linalg.inv(np.eye(n)+t*gen[i]), y, i)/L
                return total
            pair = 2*ip(z, chat)-ip(step(z), chat)-ip(z, step(chat))
            close(est, -math.sqrt(scale)*pair/(2*q))
            # Centered, coincident updated endpoint uses a fresh posterior at U'.
            zcross += pair
        assert b1.max() <= 16/(a*L**2) and b2.max() <= 64/(hzero*L**2)
        err2 += np.sum(b1*ef**2)
    rho = scale*loss/(4*q)
    close(exact, eta)
    close(noisy, -math.sqrt(scale)*zcross/(2*q))
    assert rem**2 <= scale*err2/(4*q)+1.e-9
    assert max(err1, errtotal) <= q/(4*v)+1.e-9
    assert abs(eta-rem-exact_first) <= math.sqrt(loss)+emax*math.sqrt(scale*loss)+1.e-9
    assert abs(exact_first-noisy) <= math.sqrt(rho/v)*(1+8/(L*math.sqrt(hzero)))+1.e-9
    assert emax < 5e-8, (q, n, scale, emax)
    return emax, eta, noisy


def subset_data(q):
    return [tuple(i for i in range(q) if m & (1 << i)) for m in range(1 << q)]


def power_product(values, mask):
    return math.prod(values[i] for i in mask)


def gram_columns(rng):
    """Three distinct quaternion slots. Exact subset jets and a separate two-arm sum."""
    count = fail = 0
    q, r = 3, 13
    subsets = subset_data(q)
    for beta, N in product((.3, .9, 1.6), (4, 8, 14)):
        states = rng.normal(size=(r, q, 4))
        states /= np.linalg.norm(states, axis=2, keepdims=True)
        s = np.exp(beta*np.einsum("ijk,ljk->il", states, states))
        s /= np.linalg.eigvalsh(s)[-1]
        power = lambda m: np.linalg.matrix_power(s, m)
        arm = power(N//2-1)
        mid = power(N-2)
        ring = power(N)
        for i in range(r):
            x = states[i]
            # Tangents by an SVD independent of the transfer expansion.
            tang = np.stack([np.linalg.svd(row[None, :])[2][1:] for row in x])
            force = math.sqrt(beta)*np.einsum("ijk,ljk->lji", tang.transpose(1, 0, 2),
                                              states).reshape(r, 3*q)
            # Two electric face forces, both conditioned on the same old sheet.
            yz = s[i, :, None]*mid*s[None, :, i]/ring[i, i]
            close(yz.sum(), 1.)
            ave = yz.sum(1)@force
            gamma = force.T@yz@force - np.outer(ave, ave)
            column = power(N//2)[i]
            f = column/np.linalg.norm(column)
            raw = ((s[i, :, None]*force).T@arm)/np.linalg.norm(column)
            jac = raw-np.outer(raw@f, f)
            close(jac@jac.T, gamma)
            assert np.linalg.eigvalsh(gamma)[0] > -1.e-10
            xx = force[:, ::3]
            rjets = [s[i]*power_product(xx.T, sub)@arm for sub in subsets]
            # Derivatives of the square norm and normalized column via Leibniz.
            g, d, col = [], [], []
            for mask in range(8):
                choices = [j for j in range(mask+1) if not j & ~mask]
                g.append(sum(rjets[j]@rjets[mask^j] for j in choices))
                if not mask:
                    d.append(math.sqrt(g[0]))
                else:
                    d.append((g[mask]-sum(d[j]*d[mask^j] for j in choices[1:-1]))/(2*d[0]))
                col.append((rjets[mask]-sum(d[j]*col[mask^j] for j in choices[1:]))/d[0])
            jointx = (xx[:, None, :]+xx[None, :, :]).reshape(-1, q)
            def cumul(vals, prob):
                # Independently enumerate partitions up to degree three.
                m = [prob @ np.prod(vals[:, sub], axis=1) for sub in subsets]
                return [0, m[1], m[2], m[3]-m[1]*m[2], m[4], m[5]-m[1]*m[4],
                        m[6]-m[2]*m[4],
                        m[7]-m[1]*m[6]-m[2]*m[5]-m[4]*m[3]+2*m[1]*m[2]*m[4]]
            both = np.array(cumul(jointx, yz.ravel()))
            for v in range(r):
                p = s[i]*arm[:, v]/column[v]
                k = np.array(cumul(xx, p))-.5*both
                close(col[1][v], f[v]*k[1])
                close(col[3][v], f[v]*(k[3]+k[1]*k[2]))
                all3 = k[7]+k[1]*k[6]+k[2]*k[5]+k[4]*k[3]+k[1]*k[2]*k[4]
                close(col[7][v], f[v]*all3)
                fail += int(abs(col[7][v]-f[v]*k[7]) > 1.e-8)
                count += 1
    assert fail > 0
    return count, fail



def tensor(mats):
    out = np.ones((1, 1))
    for m in mats:
        out = np.kron(out, m)
    return out


def corners(q, mask, bitrows, law, vals, joint):
    """Direct sum over all old and new bit patterns; unused bits are unchanged."""
    code = (2**np.arange(q-1, -1, -1)).astype(int)
    old_id = np.arange(2**q)
    s = np.zeros((len(law), len(law)))
    for sub in subset_data(len(mask)):
        active = np.zeros(q)
        active[[mask[i] for i in sub]] = 1.
        part = (bitrows*active)@code
        corners0 = (old_id-part).astype(int)[:, None] + part.astype(int)[None, :]
        s += (-1.)**len(sub)*vals[corners0]
    return np.sum(law[:, None]*joint*s**2)/2**len(mask)


def binary(rng, q, rep):
    bits = np.array(list(product((0, 1), repeat=q)))
    p = rng.uniform(.09, .91, (3, q))
    prior = rng.dirichlet([1., 2., 1.])
    law = prior[:, None]*np.prod(np.where(bits[None, :, :], p[:, None, :],
                                          1-p[:, None, :]), axis=2)
    pi = law.sum(0)
    lam = rng.lognormal(0, 1.8, (3, q))
    rates = bits[None, :, :]*lam[:, None, :]
    z = np.tanh(rng.normal(size=len(pi)))
    y = law@z/prior
    d = np.sum(law*(z-y[:, None])**2)
    eye = np.eye(len(pi))
    qop = lambda b: np.array([[1-b, b], [1-b, b]])
    unit = np.eye(2)
    ops = np.array([[lam[h, i]*(eye - tensor(
        [qop(w) if l == i else unit for l, w in enumerate(p[h])]))
                     for i in range(q)] for h in range(3)])
    apr = np.sum(ops*law[:, None, :, None], axis=0)/pi[None, :, None]
    scale = [.21, 2., 27., .003][rep % 4]
    alpha = scale/q
    t = (.17, 1.2, .05)[rep % 3]
    u = np.linalg.solve(eye+alpha*apr.sum(0), z)
    eta = np.mean([np.dot(pi*z, z-np.linalg.solve(eye+scale*m, z)) for m in apr])
    eta0 = np.dot(pi*z, z-u)
    assert eta <= eta0+1.e-9
    lift = math.sqrt(alpha)*ops@u
    gd = np.einsum("hix,hjx,hx->ij", lift, lift, law)
    assert gd.min() >= -1.e-9
    close(eta0, math.sqrt(alpha)*np.sum(law*(z-y[:, None])*lift.sum(1)))
    assert eta0**2 <= alpha*d*gd.sum()+1.e-9
    def orth(w):
        return np.array([[math.sqrt(1-w), math.sqrt(w)],
                         [-math.sqrt(w), math.sqrt(1-w)]])
    basis = np.stack([tensor([orth(w) for w in row]) for row in p])
    def spectrum(f):
        return np.einsum("hij,hj->hi", basis, np.sqrt(law)*f)**2
    em, um = spectrum(z - y[:, None]), spectrum(u)
    close(gd, alpha*np.einsum("hxi,hxj,hx->ij", rates, rates, um))
    total = rates.sum(2)
    assert alpha*np.sum(um*total) <= .25+1.e-9
    close(em.sum(), d)
    w = alpha*np.sum(em*total)
    close(w, alpha*np.sum(pi*z*(apr.sum(0)@z)))
    assert w >= eta-1.e-9
    rr = rates/(1+t*rates)
    psi = alpha*np.sum(em*(rates-rr).sum(2))
    stay = np.zeros_like(lam)
    for h, i in product(range(3), range(q)):
        coef = t*lam[h, i]/(1+t*lam[h, i])
        stay[h, i] = 1.-coef
        trans = np.linalg.inv(eye+t*ops[h, i])
        diff = (z[:, None]-z[None, :])**2
        w -= .5*alpha/t*np.sum(law[h, :, None]*diff*trans)
    close(w, psi)
    nc = nm = 0
    idx = np.arange(q)
    dist = abs(idx[:, None]-idx[None, :])
    dist = np.minimum(dist, q-dist)
    for radius in (0, 1):
        forbidden = dist <= radius
        b = max(forbidden.sum(0))
        near = gd[dist <= 2*radius].sum()
        for m in range(2, min(4, q)+1):
            bm = xi = theta = 0.
            for ids in combinations(range(q), m):
                if any(forbidden[i, j] for i, j in combinations(ids, 2)):
                    continue
                wm = np.prod(rates[:, :, ids], axis=2)
                we = np.prod(rr[:, :, ids], axis=2)
                bm += math.factorial(m)*alpha*np.sum(um*wm)
                xi += math.factorial(m)*alpha*np.sum(em*we)
                theta += math.factorial(m)*np.sum(em*(we > 0))
                if (rep % 4 == 0) and radius == 0:
                    for h in range(3):
                        for shutter in (0, 1):
                            trans = tensor([
                                unit if i not in ids else
                                (1-shutter*stay[h, i])*qop(a)+shutter*stay[h, i]*unit
                                for i, a in enumerate(p[h])])
                            val = corners(q, ids, bits, law[h], z, trans)
                            close(val, np.dot(em[h], t**m*we[h] if shutter else (we[h]>0)))
                            nc += 1
            assert xi <= alpha*theta/t**m + 1.e-6
            for L in (2*b*(m-1)/t, 10*b*m/t):
                assert eta <= psi + alpha*d*L + (2/L)**(m-1)*xi + 1.e-9
                bound = L/4 + 4*(m-1)*near + 2**(m-1)*bm/L**(m-2)
                assert eta0**2 <= alpha*d*bound+1.e-9
                nm += 1
    return nc, nm


def combinatorial(rng):
    """Exercise the non-vacuous high-frequency branch of NF23 and NF30 separately."""
    count = 0
    for q, radius in product((8, 15, 29, 53, 89), (0, 1, 2)):
        pos = np.arange(q)
        dist = abs(pos[:, None]-pos[None, :])
        dist = np.minimum(dist, q-dist)
        for _ in range(35):
            lam = rng.lognormal(0, rng.uniform(.03, 2.5), q)
            cut = rng.random()*2
            r = lam/(1+cut*lam)
            p = np.sum(np.outer(lam, lam)[dist <= 2*radius])
            # m=3 ordered distinct triples, with the physical exclusion radius.
            ok = (dist > radius).astype(float)
            for vec in (lam, r):
                adj = ok*vec[None, :]
                tri = np.trace(adj@adj@adj)
                total = vec.sum()
                if vec is lam and 8*p < total**2:
                    assert tri >= total**3/4
                    count += 1
                if vec is r and 4*(2*radius+1) <= cut*total:
                    assert tri >= total**3/4
                    count += 1
    assert count
    return count


def oscillator():
    count = 0
    for N, omega in product((4, 6, 10, 24, 52), (.0007, .021, .17, .4, 1.4)):
        nu = 2*math.asinh(omega/2)
        shift = np.roll(np.eye(N), 1, axis=1)
        h = (2+omega*omega)*np.eye(N)-shift-shift.T
        inv = np.linalg.inv(h[1:, 1:])
        close(inv[0, -1], math.sinh(nu)/math.sinh(N*nu))
        cov = np.linalg.inv(h)
        t = [1, N-1]
        v = cov[np.ix_(t, t)]-np.outer(cov[t, 0], cov[t, 0])/cov[0, 0]
        close(v[0, 1], inv[0, -1])
        assert -1.e-9 <= inv[0, -1] <= 1/N+1.e-9
        count += 1
    return count


def audit():
    metadata()
    rng = np.random.default_rng(205193)
    print("multipliers, uncorrected failures, dyadic reversals", schedules())
    models = []
    for q, scale, v in product((2, 3), (.2, 1., 5.), (.03, .41)):
        coarse = circle(q, 23, scale, v, 36)
        fine = circle(q, 29, scale, v)
        close(np.array(coarse[1:]), np.array(fine[1:]))
        models.extend([coarse, fine])
    print("circle laws, maximum score residual", len(models), max(x[0] for x in models))
    print("quaternion conditional columns, bare-cumulant failures", gram_columns(rng))
    res = [binary(rng, q, rep) for q in (3, 4, 5, 6) for rep in range(8)]
    print("common resolvents, corner sums, tests", len(res), *np.sum(res, axis=0))
    print("spread triplets", combinatorial(rng), "oscillators", oscillator())


THEOREMS = 49

if __name__ == "__main__":
    if sys.argv[1:] not in ([], ["--lean"]):
        raise SystemExit("usage: python3 -IB check.py [--lean]")
    audit()
    if sys.argv[1:]:
        lean()

