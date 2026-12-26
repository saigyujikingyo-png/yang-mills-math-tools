"""DI independent finite checks on synthetic data. No writes, downloads or production runs."""
import os
os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
                  MKL_NUM_THREADS="1")
from fractions import Fraction as Fr
from itertools import product
import math
from pathlib import Path
import re
import subprocess
import sys
import numpy as np

base = Path(__file__).resolve().parent
rng = np.random.default_rng(2170427)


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
    listed = re.findall(r"'Instrument217\.(\w+)' depends on axioms: \[([^\]]+)\]",
                        job.stdout)
    listed += [(x, "") for x in re.findall(
        r"'Instrument217\.(\w+)' does not depend on any axioms", job.stdout)]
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


def powm(x, n):
    return np.linalg.matrix_power(x, n)


def hs2(x):
    return np.sum(x*x)


def compose(seq):
    result = seq[0]
    for factor in seq[1:]:
        result = result @ factor
    return result


def density(p):
    return p*p.sum()/np.outer(p.sum(1), p.sum(0))


def mul(a, b):
    x, y = a[..., :1], b[..., :1]
    u, v = a[..., 1:], b[..., 1:]
    return np.concatenate((x*y-(u*v).sum(-1, keepdims=True),
                           x*v+y*u+np.cross(u, v)), axis=-1)


def inv(a):
    return a*np.array([1., -1., -1., -1.])


def field_geometry():
    # x,t,y,z. Verify the actual link transformation before doing the split.
    for group in (2, 1):
        count = 0
        for n in (3, 4, 5, 7):
            dims = n+4, 4, 3, 5
            u = rng.normal(size=(4,)+dims+(4,))
            if group == 1:
                u[..., 2:] = 0.
            u /= np.linalg.norm(u, axis=-1, keepdims=True)
            g = np.zeros(dims+(4,))
            g[..., 0] = 1.
            for j in range(n):
                g[j+1, 0] = mul(g[j, 0], u[0, j, 0])
            v = np.stack([mul(mul(g, u[a]), inv(np.roll(g, -1, a)))
                          for a in range(4)])
            close(v[0, :n, 0], np.array([1., 0., 0., 0.]))
            direct, inside = 0., 0.
            for a in range(4):
                for b in range(a+1, 4):
                    def plaquettes(w):
                        q = mul(w[a], np.roll(w[b], -1, a))
                        r = mul(w[b], np.roll(w[a], -1, b))
                        return mul(q, inv(r))[..., 0]
                    p = plaquettes(u)
                    close(p, plaquettes(v))
                    count += p.size
                    if a == 0:
                        direct += p[:n].sum()
                        # The t=0 y,z brackets see only the two reported rows.
                        if b in (2, 3):
                            row = (v[b, :n, 0]*v[b, 1:n+1, 0]).sum(-1)
                            close(row, p[:n, 0])
                            inside += row.sum()+p[:n, 1:].sum()
                        else:
                            inside += p[:n].sum()
                    else:
                        direct += p[1:n].sum()+(p[0].sum()+p[n].sum())/2
                        inside += sum((p[j].sum()+p[j+1].sum())/2
                                      for j in range(n))
            close(inside, direct)
        print(("SU(2)" if group == 2 else "U(1)"), "plaquettes", count)


def gram_transfer(h):
    # Includes very weakly communicating sectors.
    a = pos(h, h)
    if rng.integers(2):
        u = np.arange(h)
        a[u[:, None]//2 != u[None, :]//2] *= 10.**(-rng.integers(1, 12))
    s = a @ a.T
    return s/np.linalg.eigvalsh(s)[-1]


def heat():
    pairs = rows = nodes = 0
    for h in range(3, 10):
        for _ in range(4):
            s = gram_transfer(h)
            for n, m in [(33, 41), (44, 132), (64, 147), (92, 44),
                         (201, 98), (153, 150), (93, 33)]:
                a = 2*(min(n, m)//16)
                c = np.sqrt(np.diag(powm(s, a)))
                cc = np.outer(c, c)
                def z(k):
                    return powm(s, k)/cc
                close(np.diag(z(a)), 1.)
                le(z(m), 1.)
                le(z(n), 1.)
                pairs += h*h
                for u, v in [(min(n, m), max(n, m))]:
                    j = (u-a)//2
                    p = max(1., (v-u)/(2*j))
                    left = powm(s, u//2)/c[:, None]
                    right = powm(s, u-u//2)/c[:, None]
                    f = np.sqrt(left[:, None, :]*right[None, :, :])
                    delta = np.sum(f*f, axis=-1)
                    close(delta, z(u))
                    le(delta**2, hs_rows(f @ powm(s, j)))
                    overlap = np.sum((f @ powm(s, v-u))*f, axis=-1)
                    le(delta**(1+p), overlap)
                    le(overlap, z(v))
                    rows += h*h
                if n <= m:
                    continue
                for order in (1, 2, 4, 8):
                    if m < 16*order:
                        continue
                    d = m//(8*order)
                    l = (n-(m+1)//2)//d
                    b = n-l*d
                    assert m/2 <= b and b+order*d <= 3*m/4
                    assert l*m <= 16*order*n
                    for j in range(order+1):
                        le(z(b+j*d)**3, z(m))
                        nodes += 1
                    le(z(n), 7.**order*z(m)**(1/3)+
                       2*math.exp(-order*m/(16*n)))
    print("heat endpoint pairs", pairs, "smoothing", rows, "real nodes", nodes)


def hs_rows(x):
    return np.sum(x*x, axis=-1)


def shifted():
    x = np.linspace(0., 1., 2049)
    polys = [[1], [-1, 2]]
    for j in range(2, 29):
        p, q = polys[-1], polys[-2]
        now = [0]*(j+1)
        for i, c in enumerate(p):
            now[i] -= 2*c
            now[i+1] += 4*c
        for i, c in enumerate(q):
            now[i] -= c
        polys.append(now)
    for j, p in enumerate(polys):
        assert sum(abs(t) for t in p) <= 7**j
    z = np.arccos(2*x-1.)
    checks = 0
    for n in (5, 17, 31, 63, 116, 204):
        weights = [Fr(math.comb(2*n, n+j)*(2 if j else 1), 4**n)
                   for j in range(n+1)]
        assert sum(weights) == 1
        for order in (1, 3, 7, 13, 20, 28):
            coeffs = [Fr(0)]*(order+1)
            approx = np.zeros_like(x)
            for j, w in enumerate(weights[:order+1]):
                for i, c in enumerate(polys[j]):
                    coeffs[i] += w*c
                approx += float(w)*np.cos(z*j)
            assert sum(abs(t) for t in coeffs) <= 7**order
            tail = float(sum(weights[order+1:]))
            le(np.max(abs(x**n-approx)), tail, 1.e-12)
            le(tail, 2*math.exp(-order**2/n), 2.e-15)
            checks += 1
    print("shifted Chebyshev truncations", checks, "grid values", len(x)*checks)


def gram_power(g, p):
    if int(p) == p:
        return powm(g, int(p))
    vals, vecs = np.linalg.eigh(g)
    return (vecs*np.maximum(0., vals)**p) @ vecs.T


def smooth_matrices(factors, c):
    left = [c]
    for k in factors:
        left.append(left[-1] @ k)
    right = [c]
    for k in factors[::-1]:
        right.append(k @ right[-1])
    right.reverse()
    marginal = [norm(a*b) for a, b in zip(left, right)]
    ts = []
    for j, k in enumerate(factors):
        raw = norm(left[j][:, None]*k*right[j+1])
        t = raw/np.sqrt(np.outer(marginal[j], marginal[j+1]))
        close(t @ np.sqrt(marginal[j+1]), np.sqrt(marginal[j]))
        close(t.T @ np.sqrt(marginal[j]), np.sqrt(marginal[j+1]))
        close(np.linalg.svd(t, compute_uv=False)[0], 1.)
        ts.append(t)
    return ts, marginal


def overlap_budget(ts, monodromy):
    n = len(ts)
    cost = hs2(monodromy)
    checked = 0
    for m in [p for p in range(1, n) if p == 1 or p % 2 == 0]:
        powers, subpowers = [], []
        for u, v in zip(ts, ts[1:]):
            r, l = u.T @ u, v @ v.T
            alpha = gram_power(r, m/2)
            beta = gram_power(l, m/2)
            b = np.sum(alpha*beta)
            # Direct check from singular overlaps in independent bases.
            _, su, vu = np.linalg.svd(u, full_matrices=False)
            uv, sv, _ = np.linalg.svd(v, full_matrices=False)
            ang = (vu @ uv)**2
            close(b, su**m @ ang @ sv**m, 1.e-7)
            le(b*b, np.trace(powm(r, m))*np.trace(powm(l, m)), 1.e-7)
            if m > 1:
                close(2*b+hs2(alpha-beta), hs2(alpha)+hs2(beta))
            s = gram_power(r, .25) @ gram_power(l, .25)
            # Tiny nonzero numerical eigenvalues at zero require a looser
            # tolerance here only. The even powers above use plain products.
            sub = np.trace(powm(s @ s.T, m))
            le(sub, b, 1.e-7)
            powers.append(b)
            subpowers.append(sub)
        le(cost, np.prod(sorted(powers)[:m])**(1/m), 1.e-7)
        le(cost, np.prod(sorted(subpowers)[:m])**(1/m), 1.e-7)
        checked += len(powers)
    return checked


def dual_test(v, mu, t):
    # Optimal randomized endpoint test and dual price on every actual row.
    order = np.argsort(-v, axis=1)
    m = np.take_along_axis(np.broadcast_to(mu, v.shape), order, axis=1)
    ratios = np.take_along_axis(v, order, axis=1)
    u = np.clip((t-np.cumsum(m, axis=1)+m)/m, 0., 1.)
    ix = np.argmax(np.cumsum(m, axis=1) >= t, axis=1)
    threshold = ratios[np.arange(len(v)), ix]
    close((m*u).sum(1), t)
    opt = np.sum(m*u*ratios, axis=1)
    close(opt, np.maximum(v-threshold[:, None], 0.) @ mu+t*threshold)
    return opt


def enumerate_reports(n, s, spl, m):
    d = len(s)
    c = np.sqrt(np.diag(powm(s, 2)))
    ret = powm(s, m)
    z = np.trace(powm(s, n+m))
    tail = [powm(s, n-j) @ c for j in range(n+1)]
    total = c @ tail[0]
    kappa = total/z
    le(ret, np.outer(c, c))
    le(1., kappa)
    h0 = norm(c*tail[0])
    perms = [np.arange(d), np.arange(d//2), np.arange(d//2, d)]
    active = list(product((1, 2), repeat=n-1))
    options = list(product(range(2), repeat=n))
    reports = paths = angles = duals = 0
    sum_p = sum_q = budget = 0.
    coupled = np.zeros(7)
    totals = np.zeros((3, 3))
    cap_mass = np.zeros(n+1)
    cap_removal = np.zeros(n)
    ov_mass = np.zeros(n)
    hcost = np.zeros((n, d))
    hinit = np.zeros(d)
    ps, ts = [], []
    survived_q = 0.
    for rows in active:
        ids = [perms[i] for i in (0,)+rows+(0,)]
        sites = np.array(list(product(*(range(len(ii)) for ii in ids))))
        at = sites.T
        for gs in options:
            factors = [spl[g][np.ix_(ids[i], ids[i+1])]
                       for i, g in enumerate(gs)]
            raw = compose(factors)
            i0, i1 = at[0], at[-1]
            point = np.ones(len(sites))
            for i, k in enumerate(factors):
                point *= k[at[i], at[i+1]]
            raw_test = np.zeros((d, d))
            np.add.at(raw_test, (i0, i1), point)
            close(raw, raw_test)
            p = raw*ret/z
            q = raw*np.outer(c, c)/total
            pfield = point*ret[i0, i1]/z
            qfield = point*c[i0]*c[i1]/total
            close(p.sum(), pfield.sum())
            close(q.sum(), qfield.sum())
            ps.append(p)
            w, jgain = density(p), density(q)
            le(p, kappa*q)
            sum_p += p.sum()
            sum_q += q.sum()
            ax, ay = p.sum(1)/q.sum(1), p.sum(0)/q.sum(0)
            close(w/jgain, (p/q)*p.sum()/q.sum()/np.outer(ax, ay))
            coupled[0] += np.sum(p*np.sqrt(w/jgain))
            coupled[1] += np.sum(p*np.sqrt(jgain/w))
            coupled[2] += np.sum(p*np.log(w/jgain))
            coupled[3] += np.sum(p*np.log(p/q))
            coupled[4] += np.sum(p*np.log(w))
            coupled[5] += np.sum(q*np.log(jgain))
            sm, marg = smooth_matrices(factors, c)
            mat = compose(sm)
            close(mat, jgain*np.sqrt(np.outer(marg[0], marg[-1])))
            close(hs2(mat), np.sum(norm(q)*jgain))
            angles += overlap_budget(sm, mat)
            mu = h0.copy()
            prob = 1.
            g = np.diag(1/mu)
            residue = g.copy()
            surv = np.ones(len(sites))
            envelope = np.zeros(d)
            harmonic = np.zeros(len(sites))
            cap_mass[0] += q.sum()
            # b_i = a_i*m_i uses only the observed prefix and the surviving
            # unnormalised measure at the previous step.
            weights = np.linspace(.27, .93, n)
            t = .17
            prodlam = np.ones(d)
            for i, k in enumerate(factors):
                hz, hy = tail[i][ids[i]], tail[i+1][ids[i+1]]
                forward = k * hy / hz[:, None]
                pz = mu @ forward
                zprob = pz.sum()
                prob *= zprob
                post = norm(pz)
                a = mu[:, None]*forward/pz
                close(a.sum(0), 1.)
                gt = g @ a
                rr = residue @ a
                like = gt @ post
                chi = np.sqrt((gt/like[:, None]-1.)**2 @ post)
                if i == 0:
                    hinit += q.sum()*h0*like*chi
                else:
                    # Reconstruct the entire one-step output instrument by
                    # summing over new reports only, with no suffix observations.
                    hi = g/(g @ mu)[:, None]-1.
                    predicted = np.zeros(d)
                    square = np.zeros(d)
                    extra = np.zeros(d)
                    gb = np.zeros((len(mu), len(mu)))
                    for rrid in ((1, 2) if i+1 < n else (0,)):
                        jj = perms[rrid]
                        for zz in range(2):
                            e = spl[zz][np.ix_(ids[i], jj)]*tail[i+1][jj]/hz[:, None]
                            pred = mu @ e
                            prob_z = pred.sum()
                            nu = norm(pred)
                            lin = mu[:, None]*e/pred
                            centre = lin-(lin @ nu)[:, None]
                            incr = hi @ lin @ nu
                            xx = np.sqrt((hi @ centre)**2 @ nu)
                            xnext = (hi+1) @ lin
                            normed = xnext/(1+incr)[:, None]-1.
                            close(normed*(1+incr)[:, None], hi @ centre)
                            predicted += prob_z*(1+incr)*np.sqrt(normed**2 @ nu)
                            square += prob_z*xx**2
                            extra += prob_z*incr**2
                            op = centre*np.sqrt(nu)/np.sqrt(mu[:, None])
                            gb += prob_z*(op @ op.T)
                    size = np.sqrt(hi**2 @ mu)
                    le(predicted**2, square)
                    le(square+extra, size**2)
                    le(np.linalg.eigvalsh(gb)[-1], 1.)
                    close(np.sum(((hi*np.sqrt(mu)) @ gb)*(hi*np.sqrt(mu)), axis=1),
                          square)
                    lam = predicted/size
                    prodlam *= lam
                    hcost[i] += q.sum()*h0*like*chi/prodlam
                mass = rr @ post
                cap = weights[i]*mass
                budget += q.sum()*(h0 @ cap)
                cap_mass[i+1] += q.sum()*(h0 @ mass)
                overlap = np.minimum(rr, mass[:, None]) @ post
                ov_mass[i] += q.sum()*(h0 @ overlap)
                residue = np.maximum(rr-cap[:, None], 0.)
                removed = mass-residue @ post
                cap_removal[i] += q.sum()*(h0 @ removed)
                le(weights[i]*overlap, removed)
                envelope += cap
                le(residue, gt)
                le(gt, residue+envelope[:, None])
                ii = at[i+1]
                active_ratio = rr[i0, ii]
                survive_step = np.maximum(1.-np.divide(cap[i0], active_ratio,
                    out=np.ones_like(active_ratio), where=active_ratio > 0), 0.)
                surv *= survive_step
                harmonic += cap[i0]/gt[i0, ii]
                le(surv, np.exp(-harmonic))
                g, mu = gt, post
            close(prob, q.sum())
            close(mu, marg[-1])
            close(q, prob*np.outer(h0, mu)*g)
            close(g, like[:, None]*jgain)
            close(prob*(h0 @ (residue @ mu)), surv @ qfield)
            direct_surv = np.zeros((d, d))
            np.add.at(direct_surv, (i0, i1), surv*qfield)
            close(direct_surv, prob*np.outer(h0, mu)*residue)
            direct_true = np.zeros((d, d))
            np.add.at(direct_true, (i0, i1), surv*pfield)
            close(direct_true, p*residue/g)
            coupled[6] += np.sum((p-direct_true)*np.sqrt(w))
            le(np.sum((p-direct_true)*np.sqrt(w))**2,
               p.sum()*kappa*prob*(h0 @ envelope))
            qterminal = np.sum(np.maximum(g-t**-1*like[:, None], 0.)*np.outer(h0, mu))
            close(qterminal, np.sum(norm(q)*np.maximum(1.-t**-1/jgain, 0.)))
            for ti, lev in enumerate((.008, .055, .33)):
                vals = dual_test(g, mu, lev)
                le(vals, residue @ mu+lev*envelope)
                totals[ti, 0] += np.sum(q*(jgain > 1/lev))
                totals[ti, 1] += prob*(h0 @ vals)
                totals[ti, 2] += np.sum(q*(jgain > 1/math.sqrt(lev)))
                duals += len(h0)
            ts.append(surv @ pfield)
            survived_q += surv @ qfield
            paths += len(sites)
            reports += 1
    close(sum_p, 1.)
    close(sum_q, 1.)
    close(cap_mass[1], 1.)
    close(cap_mass[1:-1]-cap_removal[:-1], cap_mass[2:])
    remaining = cap_mass[-1]-cap_removal[-1]
    close(remaining, survived_q)
    le(remaining, math.exp(-np.sum(weights*ov_mass/cap_mass[1:])))
    le(budget, weights.sum())
    le(totals[:, 0], totals[:, 1])
    le(totals[:, 1], totals[:, 2]+np.sqrt([.008, .055, .33]))
    for cost in hcost[1:]:
        close(cost, hinit, 1.e-7)
    le(coupled[:2], math.sqrt(kappa))
    le(abs(coupled[2]), coupled[3])
    le(coupled[3], math.log(kappa))
    le(coupled[6]**2, kappa*budget)
    for threshold in (.5, 1., 3., 10., 100.):
        actual = sum(np.sum(p*(density(p) > threshold)) for p in ps)
        le(actual, sum(ts)+math.sqrt(kappa*budget/threshold))
        le(actual, kappa*remaining+math.sqrt(kappa*budget/threshold))
    return np.array([reports, paths, angles, duals])


def instruments():
    counts = np.zeros(4, dtype=int)
    for length in (3, 4):
        for _ in range(12):
            a = pos(4, 4)
            s = a @ a.T
            s /= np.linalg.eigvalsh(s)[-1]
            spl = s*norm(pos(2, 4, 4), axis=0)
            counts += enumerate_reports(length, s, spl, int(rng.integers(2, 9)))
    print("positive tables 24, reports, paths, joins, price duals", counts.tolist())


def lifted_instrument():
    # Complete state (row, hidden). Test each ordered fibre and then integrate
    # it using a genuinely correlated complementary arc.
    joins = cases = 0
    largest = 0.
    for _ in range(24):
        r, h = 3, 4
        e = gram_transfer(r)+np.ones((r, r))*.05
        l = gram_transfer(h)+np.ones((h, h))*.06
        d = pos(r, h)
        full = np.kron(e, l)*np.outer(d.ravel(), d.ravel())
        ev = np.linalg.eigvalsh(full)[-1]
        full /= ev
        n = 4
        c = np.sqrt(np.diag(powm(full, 2)))
        complement = powm(full, int(rng.integers(2, 6)))
        z = np.sum(powm(full, n)*complement)
        total = c @ powm(full, n) @ c
        bound = total/z
        u = gram_power(l, .5)
        aa = [(u*row**2) @ u for row in d]
        for a in aa:
            le(0., np.linalg.eigvalsh(a)[0])
            close(a, a.T)
        change, moment, inverse, lim = 0., 0., 0., 0.
        for row in product(range(r), repeat=n-1):
            ids = [np.arange(r*h)]+[np.arange(i*h, i*h+h) for i in row]+[np.arange(r*h)]
            raw = compose([full[np.ix_(i, j)] for i, j in zip(ids, ids[1:])])
            chain = compose([u]+[aa[i] for i in row]+[u])
            largest = max(largest, np.max(abs(chain-chain.T))/np.max(chain))
            left = e[:, row[0], None]*d
            right = e[row[-1], :, None]*d
            const = math.prod(e[a, b] for a, b in zip(row, row[1:]))/ev**n
            rebuilt = np.kron(np.ones((r, r)), chain)*np.outer(left.ravel(), right.ravel())*const
            close(raw, rebuilt)
            q = raw*np.outer(c, c)/total
            p = raw*complement/z
            qt = q.reshape(r, h, r, h).sum((0, 2))
            pt = p.reshape(r, h, r, h).sum((0, 2))
            close(density(q), np.tile(density(qt), (r, r)))
            jdiff = density(p)/np.tile(density(pt), (r, r))
            change += np.sum(p*np.log(jdiff))
            moment += np.sum(p*jdiff**(1/3))
            inverse += np.sum(p/jdiff)
            lim += np.sum(p*np.log(p/q))
            joins += 1
        le(0., change)
        le(change, lim)
        le(lim, math.log(bound))
        le(moment, bound**(1/3))
        close(inverse, 1.)
        cases += 1
    assert largest > .1
    print("hidden PSD systems", cases, "words", joins, "max asymmetry %.6g" % largest)


def rational_checks():
    # Exact threshold and cap checks on a finite family, including tied scores.
    rows = 0
    for masses in product((1, 2, 5), repeat=3):
        p = [Fr(x, sum(masses)) for x in masses]
        for values in product((1, 4, 6), repeat=3):
            x = list(map(Fr, values))
            for t in (Fr(1, 11), Fr(2, 5), Fr(3, 4), Fr(1)):
                rem = t
                primal = Fr(0)
                for i in sorted(range(3), key=lambda i: -x[i]):
                    q = min(rem, p[i])
                    primal += q*x[i]
                    rem -= q
                assert rem == 0
                prices = [t*a+sum(u*max(y-a, 0) for u, y in zip(p, x))
                          for a in [Fr(0)]+x]
                assert primal == min(prices)
                rows += 1
    print("rational duals", rows)


def counterexamples():
    for q in [2, 3, 5, 7, 11]:
        unit = np.eye(q)
        flat = np.ones((q, q))/q
        p = np.kron(flat, flat)
        e = q**-2
        left = (1-e)*np.kron(unit, flat)+e*p
        right = (1-e)*np.kron(flat, unit)+e*p
        close(left @ right, p)
        close(np.sum(powm(left, 2*q)*powm(right, 2*q)), 1.)
        close(np.trace(powm(left, 4*q)), 1+(q-1)*(1-e)**(4*q))
        close(powm(left, 2*q), p+(1-e)**(2*q)*(np.kron(unit, flat)-p))
    for n in [16, 256, 65536, 2**40]:
        for power in [1, 3, 8]:
            # T=P+eps(I-P). Aggregate the diagonal and the off-diagonal.
            eps = n**(-.5 if power == 1 else -.25)
            x, y = 1+(n-1)*eps, 1-eps
            a, b = 1+(n-1)*eps**power, 1-eps**power
            z = 1+(n-1)*eps**(power+1)
            close(x*a+(n-1)*y*b, n*z)
            mass = x*a/(n*z)
            if power in (1, 3):
                le(.5, mass)
            else:
                le(mass, 3*eps)
            close((x*x+(n-1)*y*y)/n, 1+(n-1)*eps**2)
            close((x-1)/n, (1-1/n)*eps)
    print("matched/misaligned positive pairs 5, two-entry circular tests 12")


def scales():
    # Compact heat rotor with unit winding multiplicities. This is a
    # one-factor check, not a statement about a 4D Coulomb phase.
    for n in (2, 7, 50, 160):
        l = np.arange(-n, n+1)
        vals = np.exp(-(l/n)**2)
        le((2*n+1)*math.exp(-1.), vals.sum())
    for k in (8, 16, 256, 4096, 131072):
        square = 2*k*math.asinh(math.sin(math.pi/k))
        le(square, 2*math.pi)
        for aspect in (1, 4, 80, 1024):
            e = 2*k*math.asinh(math.sin(math.pi/(k*aspect)))
            close(math.sinh(e/(2*k))**2, math.sin(math.pi/(k*aspect))**2)
            le(abs(2*math.pi/aspect-e), 3*math.pi**3/(k*k*aspect**3))
            a = math.exp(-e)
            close((1-a)**-6, ((1-a)**-2)**3)
        le(4*math.sin(math.pi/k)**2, 4*math.pi**2/k**2)
        close(8*math.sin(math.pi/4)**2, 4.)
    for _ in range(128):
        a, b, x, y, u = pos(5)
        a, b = a*math.exp(-x*u), b*math.exp(-y*u)
        close((a+b)*(a*x*x+b*y*y)-(a*x+b*y)**2, a*b*(x-y)**2)
    print("rotors 4, Maxwell dispersion/three colours 20, two-mode slopes 128")


def schatten(x, p):
    return np.sum(np.linalg.svd(x, compute_uv=False)**p)


def metric_cost(blocks, p):
    # Exact minimizers for full-rank square examples by recursively balancing
    # the midpoint. The recursion returns the already transformed factors.
    n = len(blocks)
    if n == 1:
        return blocks
    j = n//2
    left, right = blocks[:j], blocks[j:]
    a, b = compose(left), compose(right)
    c, d = a.T @ a, b @ b.T
    sq, invsq = gram_power(d, .5), gram_power(d, -.5)
    g = invsq @ gram_power(sq @ c @ sq, .5) @ invsq
    close(g @ d @ g, c, 1.e-8)
    left[-1] = left[-1] @ gram_power(g, -.5)
    right[0] = gram_power(g, .5) @ right[0]
    close(schatten(compose(left), 2*p), schatten(a @ b, p), 2.e-8)
    close(schatten(compose(right), 2*p), schatten(a @ b, p), 2.e-8)
    return metric_cost(left, 2*p)+metric_cost(right, 2*p)


def balanced():
    regular = joins = scales = 0
    for h in (2, 3, 5, 7):
        for l in (2, 4, 8):
            for p in (1, 2):
                for _ in range(6):
                    def matrix():
                        a = np.linalg.qr(rng.normal(size=(h, h)))[0]
                        return a*rng.uniform(.60, .94, size=h)
                    blocks = [matrix() for j in range(l)]
                    p0 = compose(blocks)
                    t = metric_cost(blocks, p)
                    close(compose(t), p0, 1.e-8)
                    for a, b in zip(t, t[1:]):
                        close(a.T @ a, b @ b.T, 1.e-8)
                        joins += 1
                    val = schatten(p0, p)
                    close(val, np.mean([schatten(x, p*l) for x in t]), 2.e-8)
                    regular += 1
                    # Independent positive changes of inner metric, leaving
                    # the product fixed while disturbing local equalities.
                    shift = [np.eye(h)]+[np.diag(np.exp(rng.uniform(-.06, .06, h)))
                                          for j in range(l-1)]+[np.eye(h)]
                    v = [shift[i] @ a @ np.linalg.inv(shift[i+1])
                         for i, a in enumerate(t)]
                    price = 0.
                    for i, (a, b) in enumerate(zip(v, v[1:])):
                        r = gram_power(a.T @ a, -.5)
                        delta = np.max(np.abs(np.log(np.linalg.eigvalsh(
                            r @ b @ b.T @ r))))
                        price += (l-i-1)*delta
                    close(compose(v), p0, 1.e-8)
                    le(val, np.mean([schatten(x, p*l) for x in v]))
                    le(abs(math.log(val/schatten(v[0], p*l))), p*price/2)
                    sx = np.linalg.svd(v[0], compute_uv=False)
                    sp = np.linalg.svd(p0, compute_uv=False)
                    le(sx**l*math.exp(-price/2), sp)
                    scales += h
    print("balanced products", regular, "joins", joins, "perturbed rank bounds", scales)


def dtn(weight, mass, d):
    # End precision for a homogeneous chain. 'mass' is the squared coefficient.
    alpha = 2*math.asinh(math.sqrt(mass/weight)/2)
    if alpha == 0:
        return weight/d, weight/d
    scale = weight*math.sinh(alpha)
    return scale/math.tanh(d*alpha), scale/math.sinh(d*alpha)


def operators(kinetic, mass, steps):
    size = len(kinetic)
    invsq = gram_power(kinetic, -.5)
    sq = gram_power(kinetic, .5)
    lam, v = np.linalg.eigh(invsq @ mass @ invsq)
    lam[abs(lam) < 5.e-13] = 0.
    pairs = np.array([dtn(1., z, steps) for z in lam])
    return [sq @ (v*z) @ v.T @ sq for z in pairs.T]


def schur(a, keep):
    other = np.setdiff1d(np.arange(len(a)), keep)
    x = a[np.ix_(keep, other)]
    return a[np.ix_(keep, keep)]-x @ np.linalg.solve(a[np.ix_(other, other)], x.T)


def gaussian_info(k, n):
    x, y = k[:n, :n], k[n:, n:]
    b = k[:n, n:]
    r = gram_power(x, -.5) @ b @ gram_power(y, -.5)
    s = np.linalg.svd(r, compute_uv=False)
    assert s[0] < 1
    val = -.5*np.log1p(-s*s).sum()
    logdet = lambda a: np.linalg.slogdet(a)[1]
    close(val, .5*(logdet(x)+logdet(y)-logdet(k)), 2.e-9)
    return val, s[0], hs2(r)


def gaussian_block(t, n, b, m, edge):
    # Assemble unfactored real two-dimensional scalar and edge precision,
    # then eliminate all private variables in one Schur complement.
    length = n+b
    tx = t*length
    delta = np.roll(np.eye(t), -1, 0)-np.eye(t)
    dx = np.roll(np.eye(length), -1, 0)-np.eye(length)
    sep = np.kron(dx, np.eye(t))
    if edge:
        curl = np.column_stack((sep, -np.kron(np.eye(length), delta)))
        whole = np.eye(2*tx)+curl.T @ curl/(m*m)
        obs = tx+np.arange(1, n-1)*t
        mid = np.arange(t)
        in_k = np.linalg.inv(m*m*np.eye(t)+delta[:, 1:] @ delta[:, 1:].T)
        out_k = np.linalg.inv(m*m*np.eye(t)+delta @ delta.T)
        in_d = out_d = np.eye(t)
    else:
        whole = np.kron(np.eye(length), delta.T @ delta+m*m*np.eye(t))+sep.T @ sep
        obs = np.arange(1, n)*t
        mid = np.arange(1, t)
        in_k, out_k = np.eye(t-1), np.eye(t)
        out_d = delta.T @ delta+m*m*np.eye(t)
        in_d = out_d[1:, 1:]
    keep = np.concatenate((np.arange(t), t+mid, n*t+np.arange(t), (n-1)*t+mid))
    useful = np.setdiff1d(np.arange(len(whole)), obs)
    base = whole[np.ix_(useful, useful)]
    reduced = schur(base, np.searchsorted(useful, keep))
    # Independently reassemble the two positive arcs and the two collars.
    a, e = operators(out_k, out_d, b)
    d, f = operators(in_k, in_d, n-2)
    dim = len(mid)+t
    endpoint = np.zeros((dim, dim))
    endpoint[:t, :t] = a
    endpoint[t:, t:] = d
    cross = np.zeros_like(endpoint)
    cross[:t, :t] = e
    cross[t:, t:] = f
    insert = np.eye(t)[:, mid]
    diff = np.column_stack((np.eye(t), -insert))
    collar = diff.T @ out_k @ diff
    collar[:t, :t] += out_d/2
    collar[t:, t:] += in_d/2
    endpoint += collar
    reconstructed = np.block([[endpoint, -cross], [-cross, endpoint]])
    close(reconstructed, reduced, 4.e-9)
    enlarged, rho, full = gaussian_info(reduced, dim)
    if edge:
        # Keep both previously integrated x-directed collar columns in full.
        # Given the two respective t-columns, each adds only a private noise.
        outer = np.r_[keep[:dim], tx+np.arange(t), keep[dim:],
                      tx+(n-1)*t+np.arange(t)]
        augmented = schur(base, np.searchsorted(useful, outer))
        close(gaussian_info(augmented, dim+t), (enlarged, rho, full), 2.e-8)
        labels = np.r_[np.arange(t), dim, dim+t+np.arange(t), 2*dim+t]
        private = gaussian_info(schur(augmented, labels), t+1)
        le(private[0], enlarged)
        le(private[1], rho)
        le(private[2], full)
    corners = np.r_[np.arange(t), dim+np.arange(t)]
    ordinary, *_ = gaussian_info(schur(reduced, corners), t)
    le(ordinary, enlarged)
    h = gram_power(a, -.5)
    outside = h @ e @ h
    h = gram_power(d, -.5)
    inside = h @ f @ h
    le(full, hs2(outside)+hs2(inside))
    le(rho, max(np.linalg.norm(outside, 2), np.linalg.norm(inside, 2)))
    if not edge and not m:
        # Upper bound on the constant return mode from the inner pin
        # and one step in the adjacent collar.
        lp = np.linalg.eigvalsh(d)[0]
        v = 2*max(1., 1/lp)/b
        other = max(np.linalg.eigvalsh(outside)[-2], np.linalg.norm(inside, 2))
        le(rho, 1-(1-other)/(1+v))
    return rho


def gaussian():
    rho = []
    for t in (4, 5, 7, 8):
        for n, b in [(4, 3), (6, 7), (5, 13)]:
            for m in (0., .07, .5, 1.7):
                for edge in ([False, True] if m else [False]):
                    rho.append(gaussian_block(t, n, b, m, edge))
    print("Maxwell Schur pairs", len(rho), "36 extended collars, max sampled correlation %.7g" % max(rho))


def centred():
    # Under a sequence of arbitrary Markov kernels, keep the actual endpoint
    # marginals. Remove the transported unit vector at every intermediate cut.
    count = changes = 0
    for n in (3, 5, 9):
        for _ in range(32):
            d = rng.integers(3, 10, n+1)
            mu0 = mu = norm(pos(d[0]))
            ts, ds = [], []
            for h in d[1:]:
                raw = mu[:, None]*norm(pos(len(mu), h), axis=1)
                nu = raw.sum(0)
                base = np.sqrt(np.outer(mu, nu))
                ts.append(raw/base)
                ds.append(ts[-1]-base)
                close(ds[-1] @ np.sqrt(nu), 0.)
                close(np.sqrt(mu) @ ds[-1], 0.)
                mu = nu
            u = compose(ts)
            z = compose(ds)
            base = np.sqrt(np.outer(mu0, mu))
            close(u, z+base)
            root = u*base
            complement = pos(*root.shape)
            complement /= complement.max()
            gamma = 1./np.sum(root*complement)
            law = gamma*root*complement
            w = density(law)
            for p in (1, 2):
                cost = schatten(z, p)
                close(schatten(u, p), 1+cost)
                le(np.sum(law*(w/(1+cost))**(1/(1+p))), gamma**(p/(1+p)))
                changes += 1
                for m in (1, 2, 4, 8):
                    r = 2*m//p
                    if r >= n:
                        continue
                    values = []
                    for left, right in zip(ds, ds[1:]):
                        _, x, a = np.linalg.svd(left, full_matrices=False)
                        b, y, _ = np.linalg.svd(right, full_matrices=False)
                        val = x**m @ ((a @ b)**2) @ y**m
                        values.append(val)
                    le(cost, np.prod(sorted(values)[:r])**(1/r))
                    count += 1
    print("centred adjacent powers", count, "true Schmidt bounds", changes)


def exchange():
    tests = pairs = 0
    for _ in range(96):
        x, y = rng.integers(2, 10, 2)
        p = norm(pos(x, y)*pos(x, y))
        direct = p[:, :, None, None]*p[None, None, :, :]
        ratio = direct.swapaxes(1, 3)/direct
        accept = np.minimum(ratio, 1.)
        close((p[None, None, :, :]*ratio).sum((2, 3)), 1/density(p))
        le((p[None, None, :, :]*accept).sum((2, 3)), 1/density(p))
        le(np.sum(direct*accept*density(p)[:, :, None, None]), 1.)
        tests += 1
        pairs += direct.size
    print("two-arc swaps", tests, "pairs", pairs)


def trimmed_root():
    # Direct norm and product-envelope inequalities with arbitrary endpoint
    # tilts. An independent exact optimizer for circular arrays follows.
    count = exact = 0
    for _ in range(96):
        x, y = rng.integers(2, 14, 2)
        q = norm(pos(x, y))
        f = np.sqrt(q)
        p = norm(q*pos(x, y))
        k = np.max(p/q)
        mask = rng.random((x, y)) < .67
        u, v = norm(pos(x)), norm(pos(y))
        r = np.sqrt(np.outer(u, v))
        cost = float(pos(1)[0])
        for t in (.06, .2, .5, .94):
            high = (density(p) > 1/t**2) & mask
            l = f*mask
            b = p*high/(k*f)
            le(b, l)
            le(np.linalg.norm(b, 2), t)
            close(k*np.sum(l*b), p[high].sum())
            price = np.sum(l*np.maximum(l-cost*r, 0.))+t*cost
            le(np.sum(l*b), price)
            a = norm(pos(x, y))
            a = np.minimum(t*a/np.linalg.norm(a, 2), l)
            le(np.sum(l*a), price)
            le(np.sum(l*a), q[(density(q) > 1/t) & mask].sum()+math.sqrt(t))
            count += 1
    for n in (2, 3, 5, 9, 23, 47):
        indices = (np.arange(n)[None, :]-np.arange(n)[:, None]) % n
        for r in (np.ones(n), pos(n)**3, np.geomspace(1., 1.e-6, n)):
            f = np.sqrt(norm(r)/n)
            table = f[indices]
            for t in (.001, .08, .25, .64, .88, .997):
                # Fill the permitted row sum in decreasing order of f.
                idx = np.argsort(-f)
                y = f[idx]
                b = np.zeros_like(f)
                b[idx] = np.clip(t-y.cumsum()+y, 0., y)
                opt = np.sum(table*b[indices])
                le(np.linalg.norm(b[indices], 2), t)
                val = min(t*n*h+np.sum(table*np.maximum(table-h, 0.))
                          for h in [0., *y])
                close(opt, val)
                q = table**2
                # For a circulant law every marginal is uniform and the
                # same false-alarm threshold is optimal on every row.
                hit = np.clip(n*t*t-np.arange(n), 0., 1.)
                row = np.zeros(n)
                row[idx] = hit
                test = row[indices]
                close(test.mean(1), t*t)
                power = (test*q).sum()
                le(np.linalg.norm(table*test, 2), t)
                le(power, opt)
                le(opt, power+math.sqrt(power))
                le(q[density(q) > 1/t**2].sum(), opt)
                le(opt, q[density(q) > 1/t].sum()+math.sqrt(t))
                exact += 1
    print("root norm and envelope", count, "exact circulant optima", exact)


def anchored():
    count = 0
    for n, x, y in product((4, 9, 15), (1, 3, 8, 16), (1, 8, 80, 800)):
        s = np.array([x, x+n], dtype=float)
        cov = np.minimum.outer(s, s)-np.outer(s, s)/(n+x+y)
        ratio = cov[0, 1]/np.sqrt(cov[0, 0]*cov[1, 1])
        close(ratio**2, x*y/((n+x)*(n+y)))
        if x <= n:
            le(ratio**2, .5)
        count += 1
    print("reference bridge geometries", count)


if __name__ == "__main__":
    assert sys.argv[1:] in ([], ["--lean"])
    field_geometry()
    heat()
    shifted()
    instruments()
    lifted_instrument()
    rational_checks()
    counterexamples()
    balanced()
    gaussian()
    scales()
    centred()
    exchange()
    trimmed_root()
    anchored()
    if sys.argv[1:]:
        audit()
