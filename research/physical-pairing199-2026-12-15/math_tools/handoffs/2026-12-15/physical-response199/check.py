#!/usr/bin/env python3
"""NRX finite, algebraic and quadrature checks. No external data or field sampling."""
from fractions import Fraction as Q
from itertools import product
from math import asinh, exp, log, pi, sin, sqrt, tanh
from pathlib import Path
import argparse
import os
import re
import subprocess

for key in ("OPENBLAS_NUM_THREADS", "BLIS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np


HERE = Path(__file__).resolve().parent
TOL = 3e-10


def close(a, b, tol=TOL):
    np.testing.assert_allclose(*np.broadcast_arrays(a, b), atol=tol, rtol=tol)


def prob(a, axis=None):
    return a/a.sum(axis=axis, keepdims=True)


def marg(a, inds):
    return a.sum(axis=tuple(i for i in range(a.ndim) if i not in inds), keepdims=True)


def info(p, x, y, c=()):
    return np.log(marg(p, c+x+y)*marg(p, c)/(marg(p, c+x)*marg(p, c+y)))


def manifest():
    doc = (HERE/"README.md").read_text()
    tags = re.findall(r"\\tag\{NRX(\d+)\}", doc)
    assert list(map(int, tags)) == list(range(1, 129))
    assert doc.count(r"\[") == doc.count(r"\]") == len(tags)
    assert doc.count(r"\(") == doc.count(r"\)")
    links = re.findall(r"\]\(([^)]+)\)", doc)
    assert all(s.startswith(("../", "./")) and (HERE/s).is_file() for s in links)
    src = (HERE/"Audit.lean").read_text()
    names = re.findall(r"^theorem (\w+)", src, re.M)
    assert names and names == re.findall(r"^#print axioms (\w+)", src, re.M)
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
    dep = re.findall(r"'Response199\.(\w+)' depends on axioms: \[([^\]]+)\]", result.stdout)
    dep.extend((n, "") for n in re.findall(
        r"'Response199\.(\w+)' does not depend on any axioms", result.stdout))
    assert sorted(n for n, _ in dep) == sorted(names)
    assert all(not a or set(a.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, a in dep)
    assert "warning:" not in result.stdout
    print("Lean      4.32.0, standard axioms only, zero warnings")



def sinkhorn_marginal(j, m):
    """Symmetric scaling on a strictly positive PSD finite table."""
    b = np.ones(m.size)
    for _ in range(1000):
        prod0 = b*(j@b)
        if np.max(abs(prod0/m-1.)) < 3.e-14:
            return b
        b *= np.sqrt(m/prod0)
    raise AssertionError("symmetric scaling")


def balance_cap(k, r, m):
    a = np.ones(r.size)
    for _ in range(30000):
        b = np.minimum(1., 1./(k.T@(a*r)))
        d = np.minimum(1., 1./(k@(b*m)))
        assert np.all(d <= a+1.e-13)
        if np.max(abs(d/a-1.)) < 3.e-12:
            return d, b
        a = d
    raise AssertionError("downward scaling")


def entropy_value(x):
    x = np.asarray(x)
    y = np.maximum(0., (4*x-1.)/8)
    f = np.where(x <= .25, x, .5*np.log((1.+4*x)/2)+.25)
    close(f, .5*np.log1p(4*y)+(x-y)/(1+4*y))
    assert np.all(f <= np.minimum(x, .5*np.log1p(4*x))+TOL)
    return f


def mi_matrix(mat):
    x, y = mat.sum(axis=1), mat.sum(axis=0)
    return np.sum(mat*(np.log(mat)-np.log(x[:, None])-np.log(y[None, :])))


def weighted_svd(h, x, y):
    hc = h-(x@h)[None, :]-(h@y)[:, None]+(x@h@y)
    scale = np.sqrt(x[:, None]*y[None, :])
    u, s, v = np.linalg.svd(hc*scale, full_matrices=False)
    close((u*s)@v/scale, hc, 2.e-8)
    return hc, s


def reflection_and_capacity():
    """NRX4–13, 23–39, 44–56 on positive Gram exteriors."""
    rng = np.random.default_rng(199001)
    tables = threshold = tests = masks = caps = rows = 0
    for ng, nz in ((3, 4), (4, 3), (6, 7), (8, 9)):
        for rep in range(20):
            tables += 1
            l = np.exp(rng.uniform(-.6, .6, ng))
            v = np.exp(rng.uniform(-1., 1., (ng, nz)))
            if rep % 2:
                v[np.arange(min(ng, nz)), np.arange(min(ng, nz))] *= 130
            k = np.sqrt(l[:, None])*v
            j0 = rng.uniform(.02, 1., (nz, 4))
            j = j0@j0.T + rng.uniform(0., 40.)*np.eye(nz)
            zz = k.T@k
            j /= np.sum(zz*j)
            p = k[:, :, None]*k[:, None, :]*j
            close(p.sum(), 1.)
            r, m = p.sum((1, 2)), p.sum((0, 2))
            p1 = p.sum(axis=2)
            row = p1/(r[:, None]*m)
            k2 = p/p.sum(axis=0)
            b = sinkhorn_marginal(j, m)
            t = (k/np.sqrt(r[:, None]))/b
            p0 = b[:, None]*j*b[None, :]/m[:, None]
            pt = t@p0.T
            close(p0.sum(axis=1), 1.)
            close(row, t*pt)
            assert (t@m <= 1+TOL).all()
            assert (pt**2@m <= 1+TOL).all()
            close((row**2/t**2)@m, (pt**2)@m)
            for _ in range(3):
                threshold += 1
                ell = rng.uniform(-.5, 1.5)
                bad = t < np.exp(ell)
                pr2 = np.sum(p*bad[:, :, None]*bad[:, None, :])
                assert np.sum(p1*bad)**2 <= pr2+TOL
                assert pr2 <= np.sum(p*((t[:, :, None]*t[:, None, :]) <
                                         np.exp(2*ell)))+TOL
            # Cross ratios, all matched and cross pairs, plus the two mean-one bounds.
            def cross(x):
                return x[:, :, None, None]*x[None, None, :, :]/(
                    x[:, None, None, :]*x.T[None, :, :, None])
            close(cross(t), cross(v))
            pairs = p1[:, :, None, None]*p1[None, None, :, :]
            assert np.sum(pairs*t[:, None, None, :]) <= 1+TOL
            assert np.sum(pairs*t.T[None, :, :, None]) <= 1+TOL
            tests += pairs.size
            # An arbitrary normalized anchor, a free arm, a pinned arm and an envelope.
            norm = np.linalg.norm(k, axis=0)
            phi = k/norm
            gamma = phi.T@phi
            gram = j*(norm[:, None]*norm[None, :])
            close(gram*gamma, p.sum(axis=0))
            close((phi@m)@(phi@m), m@gamma@m)
            us = np.array([np.sqrt(prob(rng.uniform(.2, 2., ng))),
                           np.sqrt(prob(k.sum(axis=1)**2)),
                           phi[:, rep % nz],
                           (phi@m)/np.linalg.norm(phi@m)])
            env = np.sqrt(np.mean(us**2, axis=0))
            env_y = k/(env[:, None]*(env@k))
            for n, u in enumerate([*us, env]):
                a = u@k
                y = k/(u[:, None]*a)
                assert np.all(y+TOL >= env_y/len(us))
                cor = a[:, None]*a/zz
                close(k2/u[:, None, None]**2, y[:, :, None]*y[:, None, :]*cor)
                close((u**2)@y, 1.)
                close((a@j@a), (cor*p.sum(axis=0)).sum())
                assert a@j@a <= 1+TOL
                if n == 1:
                    close(y, v/v.sum(axis=1, keepdims=True)*zz.sum()/zz.sum(axis=0))
                az = u@phi
                for ell in (-1., -.2, .2, 1., 3.):
                    e = y < exp(ell)
                    f = u@(phi*e)
                    assert np.all(az <= f+exp(-ell/2)+TOL)
                    pr = (p1*e).sum()
                    a1 = (m@f)**2
                    a2 = f@(gram*gamma)@f
                    a3 = f@gram@f
                    a4 = (gram*((phi*e).T@(phi*e))).sum()
                    assert max(a1-a2, a2-a3, a3-a4, a4-pr) <= TOL
                    assert m@az <= sqrt(pr)+exp(-ell/2)+TOL
                    rows += 1
            # A genuinely asymmetric exterior. Only the DLR law enters the upper bound.
            q = prob(p*np.exp(rng.uniform(-1.5, 1.5, (nz, nz))))
            mu, mp, mm = q.sum((1, 2)), q.sum((0, 2)), q.sum((0, 1))
            w = q/(mu[:, None, None]*q.sum(axis=0))
            for mode in (0, 1, 2):
                masks += 1
                a0, a1, a2 = np.ones(ng), np.ones(nz), np.ones(nz)
                if mode == 1:
                    a2 = np.minimum(1., mp/mm)
                if mode == 2:
                    a0 = rng.uniform(.1, 1., ng)
                    a1, a2 = rng.uniform(.02, 1., (2, nz))
                kept = q*a0[:, None, None]*a1[None, :, None]*a2[None, None, :]
                tau = kept.sum()
                kept /= tau
                wc = kept/(kept.sum((1, 2))[:, None, None]*kept.sum(axis=0))
                assert (wc >= tau*w*(1-1.e-12)).all()
                m0 = mp if mode == 1 else (mp+mm)/2
                c0 = mu if mode != 2 else prob(a0*mu)
                cg = np.max(a0*mu/c0)/tau
                cz = np.max((a1*mp+a2*mm)/(2*m0))/tau
                if mode == 1:
                    close(tau, 1.-np.sum(abs(mp-mm))/2)
                hc, sv = weighted_svd(np.log(v), c0, m0)
                close(hc, weighted_svd(np.log(k*norm), c0, m0)[0])
                x = 2*sv*sqrt(cg*cz)
                mi = (kept*np.log(wc)).sum()
                assert mi <= entropy_value(x).sum()+TOL
                # Recover the same matrix from mixed discrete differences with
                # weighted divergence on a connected chain on each state set.
                def gradient(vals):
                    D = np.diff(np.eye(vals.size), axis=0)
                    W = D/np.sqrt(vals)[None, :]
                    A = np.linalg.pinv(W).T
                    close(A.T@W, np.eye(vals.size)-np.sqrt(vals[:, None]*vals))
                    return D, A
                dg, ag = gradient(c0)
                dz, az = gradient(m0)
                close(ag.T@dg@np.log(v)@dz.T@az, np.sqrt(c0[:, None]*m0)*hc)
            # Downward scaling, a deterministic safe cut and a true-margin correction.
            for copies in (() if rep % 2 else (3, 4, 5)):
                caps += 1
                cut = rng.uniform(-1., 3.)
                raw = t**copies*exp(-cut)
                left, right = balance_cap(raw, r, m)
                xi = left[:, None]*right[None, :]*raw
                d0 = xi*(r[:, None]*m)
                assert np.all(d0.sum(axis=1) <= r+TOL)
                assert np.all(d0.sum(axis=0) <= m+TOL)
                saturated = (left[:, None] < 1)|(right < 1)
                assert 2*d0.sum() >= p1[saturated].sum()-TOL
                x = .5
                assert d0[np.log(t) > np.log(xi)+x].sum() <= exp(-x)+TOL
                assert d0[np.log(xi) < (cut-copies*x)/(copies-1)].sum() <= exp(-x)+TOL
                gfix = np.minimum(1., mu/r)
                zfix = np.minimum(1., mp/m)
                d1 = d0*gfix[:, None]*zfix
                assert d0.sum()-d1.sum() <= .5*(abs(mu-r).sum()+abs(mp-m).sum())+TOL
                close(d1/(mu[:, None]*mp),
                      xi*np.minimum(1., r/mu)[:, None]*np.minimum(1., m/mp))
                assert mi_matrix(prob(d1)) <= entropy_value(
                    copies*weighted_svd(np.log(v), mu, mp)[1]/d1.sum()).sum()+TOL
    print("NRX4–13,23–56", tables, "Gram tables,", threshold, "paired tails,",
          tests, "cross entries,", rows, "anchor cuts,", masks, "spectra,", caps, "caps")


def gaussian_entropy():
    """Exact finite MI plus Gauss–Hermite verification of the residual Gibbs identity."""
    rng = np.random.default_rng(199002)
    samples = 0
    for ng, nb in ((3, 5), (4, 4), (7, 6)):
        for rep in range(10):
            u = rng.uniform(-1., 1., ng)[:, None]
            w = rng.uniform(-1., 1., nb)[None, :]
            x = rng.uniform(.01, 1.5)
            logw = rng.uniform(-1., 1., (ng, 1))+rng.uniform(-1., 1., (1, nb))+x*u*w
            joint = prob(np.exp(logw))
            for y in (0., x*.3, x, max(0., (4*x-1)/8)):
                nodes, weights = np.polynomial.hermite.hermgauss(52)
                c = sqrt(1+4*y)*sqrt(2.)*nodes
                z = c[:, None, None]-sqrt(y)*(u+w)[None, :, :]
                # Use the wider centered Gaussian as the integrating law.
                lr = np.exp(-.5*z*z+(nodes**2)[:, None, None])*sqrt(1+4*y)
                law = lr*joint
                m = law.sum((1, 2))
                post = law/m[:, None, None]
                p, q = post.sum(axis=2), post.sum(axis=1)
                prod0 = p[:, :, None]*q[:, None, :]
                lift = np.log(post)-np.log(prod0)
                cov = np.sum((post-prod0)*u*w, axis=(1, 2))
                cond = np.sum(post*lift, axis=(1, 2))
                rev = -np.sum(prod0*lift, axis=(1, 2))
                close(cond+rev, (x-y)*cov, 3.e-11)
                wt = weights*m/sqrt(pi)
                close(wt.sum(), 1., 2.e-6)
                inf = wt@np.sum(post*(np.log(lr)-np.log(m)[:, None, None]), axis=(1, 2))
                assert inf <= .5*log(1+4*y)+3.e-6
                assert wt@cov <= 1/(1+4*y)+3.e-6
                assert mi_matrix(joint) <= inf+wt@cond+3.e-6
                assert mi_matrix(joint) <= float(entropy_value(x))+TOL
                samples += 1
    x = np.geomspace(1.e-6, 1.e9, 1201)
    val = entropy_value(x)
    for a in np.linspace(0, 1, 81):
        y = a*x
        assert np.all(val <= .5*np.log1p(4*y)+(x-y)/(1+4*y)+TOL)
    # Positive rank-one log table. Never take log of an underflowed entry.
    rates = []
    for n in (4, 8, 16, 32, 64, 128):
        i = np.arange(n)
        h = -2*log(n)*(i[:, None]-i)**2
        v = np.exp(h)
        mu = prob(v.sum(axis=1)**2)
        nu = prob(v.T@v.sum(axis=1))
        _, s = weighted_svd(h, mu, nu)
        si = 4*log(n)*(mu@(i-mu@i)**2* (nu@(i-nu@i)**2))**.5
        close(s[0], si)
        assert np.sum(s[1:]) < 1.e-7
        rates.append(log(n)/log(s[0]))
    print("NRX28–39", samples, "Gaussian channels,", len(x)*81, "minimum checks,",
          len(rates), "rank-one tables")


def unit_quaternion_product(a, b):
    return np.r_[a[0]*b[0]-a[1:]@b[1:],
                 a[0]*b[1:]+b[0]*a[1:]+np.cross(a[1:], b[1:])]


def wilson_plaquette():
    """Two plaquettes with one internal SU(2) link. All side links are fixed to I."""
    rng = np.random.default_rng(199003)
    th = np.arange(1., 101.)*pi/101.
    coord = np.cos(th)
    weights = 2*np.sin(th)**2/101.
    close(weights.sum(), 1.)
    close(weights@coord**2, .25)
    def source(t, a, beta, g, e, z, f):
        gg = g*np.cos(t)+e*np.sin(t)
        zz = z*np.cos(a)+f*np.sin(a)
        r = beta*np.linalg.norm(gg+zz)
        return log(weights@np.exp(r*coord))
    checks = 0
    for beta in (.01, .5, 2., 6., 18.):
        for _ in range(12):
            g, z = rng.standard_normal((2, 4))
            g /= np.linalg.norm(g)
            z /= np.linalg.norm(z)
            e = unit_quaternion_product(np.eye(4)[1], g)
            f = unit_quaternion_product(np.eye(4)[2], z)
            close((e@g, f@z), (0., 0.))
            d = (g+z)/np.linalg.norm(g+z)
            r = beta*np.linalg.norm(g+z)
            probw = prob(weights*np.exp(r*coord))
            l = (d@e)*(d@f)
            c1, c2 = probw@coord, probw@coord**2
            cov = beta**2*((c2-c1*c1)*l+(1.-c2)*(e@f-l)/3)
            # Fourth-order mixed differences in the two distinct SU(2) tangents.
            st = [(-2, 1), (-1, -8), (1, 8), (2, -1)]
            h = .00075
            diff = sum(w0*w1*source(i*h, j*h, beta, g, e, z, f)
                       for i, w0 in st for j, w1 in st)/(144*h*h)
            close(diff, cov, 2.e-7)
            checks += 1
    print("NRX40", checks, "continuous SU(2) two-plaquette responses")


def finite_disk():
    """Q8 subgroup, Haar single-face Wilson disk. One bottom link, fixed R left/right."""
    q8 = np.r_[np.eye(4), -np.eye(4)]
    def multiply(i, j):
        xy = unit_quaternion_product(q8[i], q8[j])
        return int(np.argmax(q8@xy))
    table = np.array([[multiply(i, j) for j in range(8)] for i in range(8)])
    assert table[1, 2] != table[2, 1]
    assert all(table[table[i, j], k] == table[i, table[j, k]]
               for i, j, k in product(range(8), repeat=3))
    a, b = 1, 2
    perm = table[table[a, :], b]
    dot = q8@q8.T
    beta = log(128.)
    def transfer(t, n):
        f = np.exp(beta*t*(dot-1))/8
        df = beta*(dot-1)*f
        return np.linalg.matrix_power(f, n), n*df@np.linalg.matrix_power(f, n-1)
    # Width 7 height 3. Central bottom A = 1. Top and side B = 11. The rest = 9.
    na, nb, nc = 1, 11, 9
    rest = transfer(1., nc)[0]
    def interior(t, s):
        u, ut = transfer(t, na)
        v, vs = transfer(s, nb)
        return [(x@y@rest)[perm, :] for x, y in ((u, v), (ut, v), (u, vs), (ut, vs))]
    def rd(logparts, axis):
        z, x, y, w = [m.sum(axis=axis, keepdims=True) for m in logparts]
        return w/z-x*y/z**2
    full = interior(1., 1.)[0]
    closed = full.T@full
    star = full.sum(axis=1)
    target = np.log(full*closed.sum()/(star[:, None]*closed.sum(axis=0)))
    # Independently count integer Q8 products with unscaled weights 128,1/128,1.
    count = np.array([[16384 if x == 1 else 1 if x == -1 else 128
                       for x in row] for row in dot], dtype=object)
    exact = np.linalg.matrix_power(count, na+nb+nc)
    assert all(sum(row) == (16384+1+6*128)**(na+nb+nc) for row in exact)
    close(full, np.array(exact[perm], dtype=float)/(8.*16384)**(na+nb+nc), 1.e-28)
    # A corner-safe reflected gluing experiment at values of s on both arms.
    op = interior(1., 0.)[0]
    fid = (full.T@op)/np.sqrt(np.diag(full.T@full)[:, None]*np.diag(op.T@op))
    paired = (full.T@full)/np.sqrt(np.diag(full.T@full)[:, None]*np.diag(full.T@full))
    target2 = -np.log(fid)
    # Gluing, including unequal fixed and free boundary conditions.
    def ratio_all(t):
        v, _, d, _ = interior(1., t)
        return v, d
    zeta, w = np.polynomial.legendre.leggauss(36)
    nodes = list(zip((1+zeta)/2, w/2))
    total = np.zeros_like(full)
    total2 = np.zeros_like(full)
    countq = 0
    for t, wt in nodes:
        p, pt = ratio_all(t)
        for u, wu in nodes:
            q, qu = ratio_all(u)
            arr = [m*star[:, None] for m in interior(t, u)]
            total += wt*wu*(rd(arr, ())-rd(arr, 0)-rd(arr, 1)+rd(arr, (0, 1)))
            z, x, y, xy = p.T@q, pt.T@q, p.T@qu, pt.T@qu
            total2 += wt*wu*.5*(xy/z-x*y/z**2)
            countq += 1
    close(total, target, 1.e-11)
    close(np.diag(total2), np.diag(target2), 1.e-11)
    close(np.diag(paired), 1.)
    # Equivalently test all z,z' with the missing log(fidelity) term restored.
    expected2 = .5*np.log((full.T@full)*(op.T@op)/((full.T@op)*(op.T@full)))
    close(total2, expected2, 1.e-11)
    # Opposite-side mixed derivative can have either sign at unequal sources.
    assert total2.min() < 0 < total2.max()
    print("NRX14–18,49 Q8", countq, "two-parameter nodes and 64 exact integer entries,",
          "errors", "%.2g" % abs(total-target).max(), "%.2g" % abs(total2-expected2).max())


def raw_edge_responses():
    """NRX19–22 in a finite binary factor system with no direct G--Z interaction."""
    rng = np.random.default_rng(199004)
    ng, nz, nh = 3, 4, 4
    g, z, h = [2*np.array(list(product((0, 1), repeat=n)))-1 for n in (ng, nz, nh)]
    tests = paths = 0
    for _ in range(16):
        # Each three-letter feature can be made into a four-letter face by fixing one sign.
        ing = rng.uniform(-.9, .9, (ng, nh))
        inz = rng.uniform(-.9, .9, (nz, nh))
        lg = g@ing@(h*np.roll(h, 1, axis=1)).T
        lz = z@inz@(h*np.roll(h, 2, axis=1)).T
        wg, wz = np.exp(lg), np.exp(lz)
        law = prob(wg[:, None, :]*wz[None, :, :]*rng.uniform(.2, 2., len(h)))
        base = law.sum(axis=2)
        rows, cols = base.sum(1), base.sum(0)
        ratios = base/rows[:, None]/cols
        prodlike = np.ones_like(base)
        dvals = np.zeros((ng, *base.shape))
        for i in range(ng):
            flipg = np.arange(g.shape[0]) ^ (1 << (ng-1-i))
            hg = wg/(wg+wg[flipg])
            for j in range(nz):
                flipz = np.arange(z.shape[0]) ^ (1 << (nz-1-j))
                hz = wz/(wz+wz[flipz])
                for gi, zi in product(range(len(g)), range(len(z))):
                    gx = np.all(g[:, :i] == g[gi, :i], axis=1)
                    zx = np.all(z[:, :j] == z[zi, :j], axis=1)
                    pp = prob(law*gx[:, None, None]*zx[None, :, None])
                    ui = np.where(g[:, i, None] == g[gi, i], hg, 1.-hg)
                    vj = np.where(z[:, j, None] == z[zi, j], hz, 1.-hz)
                    e0 = np.sum(pp*ui[:, None, :])
                    e1 = np.sum(pp*vj[None, :, :])
                    e2 = np.sum(pp*ui[:, None, :]*vj[None, :, :])
                    gt = g[:, i] == g[gi, i]
                    zt = z[:, j] == z[zi, j]
                    assert abs(e2-pp[gt][:, zt].sum()) < TOL
                    cov = e2-e0*e1
                    prodlike[gi, zi] *= 1.+cov/(e0*e1)
                    dvals[i, gi, zi] += cov/e1
                    tests += 1
        close(prodlike, ratios)
        # Each true outer law may differ from the free one. Conditional G rows stay fixed.
        predprod = np.ones_like(base)
        for i in range(ng):
            for prefix in product((-1, 1), repeat=i):
                sl = np.all(g[:, :i] == prefix, axis=1)
                pb, qb = base[sl], rows[sl]
                signs = g[sl, i]
                pp = prob(np.array([pb[signs == z0].sum(axis=0) for z0 in (-1, 1)]), axis=0)
                qq = prob(np.array([qb[signs == z0].sum() for z0 in (-1, 1)]))
                n = 1+(np.square(pp-qq[:, None])/qq[:, None]).sum(axis=0)
                close(n, np.sum(pp**2/qq[:, None], axis=0))
                idx = ((signs+1)//2).astype(int)
                close(dvals[i, sl, :], pp[idx]-qq[idx, None])
                predprod[sl, :] *= n
        cond = base/cols
        close(np.sum(cond*ratios/predprod, axis=0), 1.)
        paths += base.size
    print("NRX19–22", tests, "single-edge conditional covariances and", paths, "predictable paths")


def wilson_geometry():
    """Classify every link and plaquette. The transverse periodic lengths can be unequal."""
    from collections import defaultdict, deque
    n_geom = count = checks = 0
    for H, v, ny, nz in product((3, 4, 5), (1, 2, 3), (3, 4), (3, 5)):
        N = 2*(v+H)
        sizes = (H+1, N+1, ny, nz)
        vertices = list(product(*map(range, sizes)))
        def has(vtx, axis):
            return axis > 1 or vtx[axis]+1 < sizes[axis]
        def forward(vtx, axis):
            q = list(vtx)
            q[axis] = (q[axis]+1) % sizes[axis]
            return tuple(q)
        def family(vtx, axis):
            t, x = vtx[:2]
            if axis != 0 and t == 0:
                # The x link just to the left of the closed segment also belongs to G.
                return "G" if H-int(axis == 1) <= x <= N-H else "R"
            if (axis != 0 and t == H) or (axis != 1 and x in (0, N)):
                return "Z"
            return "F"
        edges = {(vtx, a): family(vtx, a) for vtx in vertices for a in range(4)
                 if has(vtx, a)}
        corners = set(v for e, q in edges.items() if q == "R"
                      for v in (e[0], forward(e[0], e[1])))
        labels = defaultdict(set)
        for edge, label in edges.items():
            labels[edge[0]].add(label)
            labels[forward(*edge)].add(label)
        assert all("G" not in t or "Z" not in t for t in labels.values())
        assert all(v in corners for v, t in labels.items() if "R" in t)
        adj = defaultdict(set)
        for vtx in vertices:
            for a in range(4):
                for b in range(a+1, 4):
                    if not has(vtx, a) or not has(vtx, b):
                        continue
                    face = [(vtx, a), (forward(vtx, a), b),
                            (forward(vtx, b), a), (vtx, b)]
                    group = {edges[e] for e in face}
                    assert not ("G" in group and "Z" in group)
                    if "G" in group and "F" in group:
                        assert a == 0
                    if a != 0 and vtx[0] == 0:
                        assert group <= {"G", "R"}
                    for e in face:
                        for f in face:
                            if f != e:
                                assert f not in adj[e]
                                adj[e].add(f)
                    count += 1
        assert max(map(len, adj.values())) <= 18
        queue = deque((e, 0) for e, r in edges.items() if r == "G")
        seen = set(e for e, _ in queue)
        gap = None
        while queue:
            e, d = queue.popleft()
            if edges[e] == "Z":
                gap = d
                break
            for f in adj[e]:
                if f not in seen and edges[f] in ("F", "Z"):
                    seen.add(f)
                    queue.append((f, d+1))
        assert gap is not None and gap >= H-1
        n_geom += 1
        # Haar conditional TV for random staple fields, versus the single-face bound.
        rng = np.random.default_rng(198000+n_geom)
        q8 = np.r_[np.eye(4), -np.eye(4)]
        for beta in (.01, .052, .2, 1., 4.):
            for _ in range(20):
                s = q8[rng.integers(0, 8, 5)].sum(axis=0)
                x, y = q8[rng.integers(0, 8, 2)]
                a = prob(np.exp(beta*(q8@(s+x))))
                b = prob(np.exp(beta*(q8@(s+y))))
                assert .5*abs(a-b).sum() <= tanh(beta)+TOL
                checks += 1
    print("NRX14,40,43,62–64", n_geom, "layouts,", count, "oriented plaquettes,",
          checks, "single-neighbor TV tests")


def incidence_example():
    """NRX57–61. Affine incidence and all probability factors by exact rational arithmetic."""
    tests = marginal = 0
    for q in (2, 3, 5, 7, 11, 13):
        pairs = np.array(list(product(range(q), repeat=2)), dtype=int)
        x, y = pairs.T
        a = (((y[:, None]-y-x[:, None]*x) % q) == 0).astype(int)
        assert np.all(a.sum(axis=0) == q) and np.all(a.sum(axis=1) == q)
        gram = q*np.eye(q*q, dtype=int)+(x[:, None] != x)
        assert np.array_equal(a@a.T, gram)
        assert np.array_equal(a.T@a, gram)
        tests += a.size
        close(np.linalg.svd(a/q, compute_uv=False)[1], 1/sqrt(q))
        rng = np.random.default_rng(199006+q)
        for _ in range(40):
            d = int(rng.integers(1, q*q+1))
            s0, s1 = rng.permutation(q*q)[:d], rng.permutation(q*q)[:d]
            eta = d/(q*q)
            mass = a[s0[:, None], s1].sum()/q**4
            assert mass >= (eta**2-eta/sqrt(q))/q-TOL
            if 2/sqrt(q) <= eta:
                assert mass >= eta**2/(2*q)-TOL
        if q > 5:
            continue
        # Use uniform Haar; n is a square so V has rational entries.
        n, h = 4, Q(1, 10)
        N = n*q*q
        V = np.kron(2*np.eye(n, dtype=int), np.ones_like(a)).astype(object)
        V += q*h*np.kron(np.ones((n, n), dtype=int), a)+h
        J = np.kron(n*np.eye(n, dtype=int), np.ones_like(a)).astype(object)+h
        joint = V*(V@J)
        Z = 1+4*h/2+4*h*h+h*(Q(1, 2)+2*h)**2
        assert all(r == Z*N*N for r in joint.sum(axis=0))
        assert all(r == Z*N*N for r in joint.sum(axis=1))
        for i, j in product(range(q*q), repeat=2):
            if i == j:
                continue
            N0 = a[:, i]@a[:, j]
            denominator = sum(V[:, i]*V[:, j])/N
            assert denominator == 1+4*h/2+(3+int(N0))*h**2
            assert N0 in (0, 1)
            marginal += 1
    powers = 0
    for copies in range(1, 31):
        alpha = Q(copies-2, 2*copies-2) if copies >= 3 else Q(0)
        for u in (20, 100, 1000):
            D = u*u
            lq = alpha*D+8*u
            r = (Q(copies, 2)-1)*D-(copies-1)*lq+(copies+2)*u
            assert r <= -u
            powers += 1
    # Severe but homogeneous label concentration. Here one scaling step is exact.
    for n in (8, 64, 256):
        m = np.full(n, 1./n)
        t = sqrt(n)*np.eye(n)+1./n
        for copies in (3, 4, 8):
            ker = t**copies
            a, b = balance_cap(ker, m, m)
            joint = a[:, None]*b[None, :]*ker/(n*n)
            close(joint.sum(0), m)
            close(joint.sum(1), m)
            assert mi_matrix(joint) >= .8*log(n)
    print("NRX50–61", tests, "incidence entries,", marginal, "rational joint norms,",
          powers, "sharpness exponents")


def difference_matrix(n):
    return np.diff(np.eye(n+1), axis=0)


def trig_basis(n, normal):
    a = np.arange(n)+.5 if normal else np.arange(1., n)
    j = np.arange(n) if normal else np.arange(1., n)
    arg = np.outer(a, j)*pi/n
    b = sqrt(2/n)*(np.cos(arg) if normal else np.sin(arg))
    if normal:
        b[:, 0] /= sqrt(2.)
    eig = 4*np.sin(pi*j/(2*n))**2
    close(b.T@b, np.eye(len(j)))
    d = difference_matrix(n)[:, 1:-1]
    lap = d@d.T if normal else d.T@d
    close(lap@b, b*eig)
    return b, eig


def greens(n, l2, normal=False):
    theta = 2*asinh(sqrt(l2)/2)
    if normal:
        assert theta > 0
        return np.cosh((n-np.arange(n)-.5)*theta)/(2*np.sinh(theta/2)*np.sinh(n*theta))
    t = n-np.arange(1, n)
    return t/n if not theta else np.sinh(t*theta)/np.sinh(n*theta)


def maxwell_box(H, N, modes, L):
    """Build the raw d1,d0 matrices at one transverse frequency. No Green formula here."""
    v = list(product(range(H+1), range(N+1)))
    shift = lambda y, k: (y[0]+int(k == 0), y[1]+int(k == 1))
    def has(y, k):
        return k >= 2 or y[k] < (H, N)[k]
    phase = [0., 0.]+[np.exp(2j*pi*k/L)-1 for k in modes]
    edges = [(s, k) for k in range(4) for s in v if has(s, k)]
    faces = [(s, j, k) for j in range(4) for k in range(j+1, 4)
             for s in v if has(s, j) and has(s, k)]
    vi, ei = {x: i for i, x in enumerate(v)}, {x: i for i, x in enumerate(edges)}
    d0 = np.zeros((len(edges), len(v)), dtype=complex)
    d1 = np.zeros((len(faces), len(edges)), dtype=complex)
    def deriv(y, k):
        return [(y, phase[k])] if k >= 2 else [(y, -1.), (shift(y, k), 1.)]
    for i, (s, j) in enumerate(edges):
        for y, c in deriv(s, j):
            d0[i, vi[y]] += c
    for i, (s, j, k) in enumerate(faces):
        for y, c in deriv(s, j):
            d1[i, ei[y, k]] += c
        for y, c in deriv(s, k):
            d1[i, ei[y, j]] -= c
    close(d1@d0, 0.)
    F = [[] for _ in range(4)]
    G = []
    Z = [[], [], []]
    for a, ((t, x), k) in enumerate(edges):
        if k != 0 and t == 0:
            if H-int(k == 1) <= x <= N-H:
                G.append(a)
        elif k != 0 and t == H:
            Z[0].append(a)
        elif k != 1 and x == 0:
            Z[1].append(a)
        elif k != 1 and x == N:
            Z[2].append(a)
        else:
            F[k].append(a)
    I = [i for i, (t, x) in enumerate(v) if 0 < t < H and 0 < x < N]
    F0, Z0 = sum(F, []), sum(Z, [])
    Fd = d1[:, F0]
    D = d0[np.ix_(F0, I)]
    M = Fd.conj().T@Fd+D@D.conj().T
    assert np.linalg.eigvalsh(M).min() > 0
    m2 = sum(abs(x)**2 for x in phase)
    close(d1[:, G].conj().T@d1[:, Z0], 0.)
    Bg = Fd.conj().T@d1[:, G]
    Bz = Fd.conj().T@d1[:, Z0]
    direct = Bg.conj().T@np.linalg.solve(M, Bz)
    # Infinitesimal pure gauges at free G and Z vertices.
    ig = [i for i, (t, x) in enumerate(v) if t == 0 and H <= x <= N-H]
    iz = [i for i, (t, x) in enumerate(v) if t == H or (t > 0 and x in (0, N))]
    close(d0[np.ix_(G, ig)].conj().T@direct, 0.)
    close(direct@d0[np.ix_(Z0, iz)], 0.)
    # Reconstruct from one-dimensional separated modes, including both normal fields.
    approx = np.zeros_like(direct)
    foff = 0
    price = 0.
    nt = 0
    for k in range(4):
        bt, lt = trig_basis(H, k == 0)
        bx, lx = trig_basis(N, k == 1)
        col = slice(foff, foff+len(F[k]))
        foff += len(F[k])
        dt, dx = bt.shape[0], bx.shape[0]
        small = (np.kron((bt*lt)@bt.T, np.eye(dx))+
                 np.kron(np.eye(dt), (bx*lx)@bx.T)+m2*np.eye(dx*dt))
        close(M[col, col], small)
        close(M[col, :col.start], 0.)
        Gface = Bg[col].reshape(dt, dx, -1)
        close(Gface[1:], 0.)
        zoff = 0
        for side, zi in enumerate(Z):
            rows = slice(zoff, zoff+len(zi))
            zoff += len(zi)
            outer = Bz[col, rows].reshape(dt, dx, -1)
            if side == 0:
                close(outer[:-1], 0.)
                # x-mode decomposition, crossing the entire time height.
                for j, val in enumerate(lx):
                    c = greens(H, m2+val, k == 0)[-1]
                    a = Gface[0].conj().T@bx[:, j]
                    b = bx[:, j]@outer[-1]
                    approx[:, rows] += c*np.outer(a, b)
                    price += abs(c)*np.linalg.norm(a)*np.linalg.norm(b)
                    nt += 1
            else:
                ix = 0 if side == 1 else dx-1
                close(np.delete(outer, ix, axis=1), 0.)
                for j, val in enumerate(lt):
                    r = greens(N, m2+val, k == 1)
                    if side == 2:
                        r = r[::-1]
                    a = Gface[0].conj().T@r
                    b = bt[:, j]@outer[:, ix, :]
                    c = bt[0, j]
                    approx[:, rows] += c*np.outer(a, b)
                    price += abs(c)*np.linalg.norm(a)*np.linalg.norm(b)
                    nt += 1
    close(approx, direct)
    exact = np.linalg.svd(direct, compute_uv=False).sum()
    assert exact <= price+TOL
    return len(faces), nt, exact, price, np.max(abs(direct-approx))


def maxwell():
    num = terms = planes = 0
    peak = diff = 0.
    # Direct transverse Fourier matrices, including the real harmonic transverse block.
    for H in (2, 3, 4, 6):
        N, L = 3*H, 8*H
        for k in ((0, 0), (0, 1), (1, 2), (L//4, 0), (L//2, L//2)):
            nf, nt, _, price, err = maxwell_box(H, N, k, L)
            planes += nf
            terms += nt
            num += 1
            diff = max(diff, err)
            peak = max(peak, price*H)
    assert peak < 50.
    green = 0
    for b in (3, 5, 9, 17, 31):
        d = difference_matrix(b)[:, 1:-1]
        for l2 in (0., 1.e-4, .1, .4, 3., 8., 12.):
            for normal in (False, True):
                if normal and l2 == 0:
                    continue
                op = d@d.T if normal else d.T@d
                sol = greens(b, l2, normal)
                close(op@sol+l2*sol, np.eye(len(sol))[0], 1.e-10)
                green += 1
    # Check the trace inequality in the text as a matrix inequality on each line.
    for n in range(2, 52):
        d = difference_matrix(n-1)
        a = (2./n)*np.eye(n)+2*n*(d.T@d)
        a[0, 0] -= 1.
        assert np.linalg.eigvalsh(a)[0] > 0.
    print("NRX65–77", num, "Maxwell blocks,", planes, "face rows,", terms,
          "Green terms,", green, "recurrences, peak H*sum %.4g, max error %.3g" % (peak, diff))


def score_cost(x):
    x = np.asarray(x)
    return np.where(x <= .5, x, (1+np.log(np.maximum(2*x, .5)))/2)


def segments_and_scores():
    rng = np.random.default_rng(199009)
    ntest = parts = spectra = 0
    for nx, ny in ((2, 7), (3, 4), (7, 5), (9, 9)):
        for _ in range(25):
            joint = prob(rng.uniform(.02, 1., (nx, ny))**4)
            mu, nu = joint.sum(axis=1), joint.sum(axis=0)
            h = rng.uniform(-5., 5., joint.shape)
            ker = np.exp(h+rng.uniform(-6., 6., nx)[:, None])
            t = ker/(mu@ker)
            hc, s = weighted_svd(h, mu, nu)
            close(hc, weighted_svd(np.log(t), mu, nu)[0])
            assert np.sum(joint*np.log(t)) <= score_cost(s).sum()+TOL
            r = t@nu
            a = 1./np.maximum(r, 1.)
            x, b = 1.-a*r, 1.-mu@(a[:, None]*t)
            close(mu@x, nu@b)
            plus = a[:, None]*t+np.outer(x, b)/(mu@x)
            close(plus@nu, 1.)
            close(mu@plus, 1.)
            for d in (-2., 0., .5, 1., 2., 5.):
                e = np.log(t) >= d
                delta = joint[e].sum()
                if delta > 0:
                    assert d+log(delta) <= score_cost(s/delta).sum()+TOL
                    assert delta*(d+log(delta)) <= score_cost(s).sum()+TOL
                    cond = joint*e/delta
                    mu1, nu1 = cond.sum(axis=1), cond.sum(axis=0)
                    # Explicit test of the entropic comparison for the product coupling.
                    rhs = (cond*h).sum()-mu1@h@nu1+log(1./delta)
                    assert d <= rhs+TOL
                    ntest += 1
                for u in (.2, 1., 2.4, 6.):
                    bad = joint[np.log(plus) < d-u].sum()
                    assert bad <= 1.-delta+exp(-u)+TOL
            # PA19 and PA20 use the true endpoint marginal even for an arbitrary exterior.
            n0, n1 = nx+2, ny+1
            pin = rng.uniform(.1, 1., (nx, n0))
            mid = rng.uniform(.1, 1., (n0, n1))
            pout = rng.uniform(.1, 1., (n1, ny))
            ng = rng.uniform(.2, 1., nx)
            bx = (mu/ng)@pin
            by = bx@mid
            bz = by@pout
            full = pin@mid@pout
            ratio = full/(ng[:, None]*bz)
            bridge = np.einsum("ga,ab,bz->gazb", pin, mid, pout, optimize=True)
            bridge /= full[:, None, :, None]
            close(bridge.sum(axis=(1, 3)), 1.)
            joint4 = bridge*joint[:, None, :, None]
            mx = joint4.sum(axis=(0, 2, 3))
            tm = (bx[:, None]*mid)/(mx[:, None]*by)
            close(mx@tm, 1.)
            close((joint4*ratio[:, None, :, None]/tm[None, :, None, :]).sum(), 1.)
    for n in (2, 5, 13, 29):
        for steps in (1, 3, 17):
            u = 3.5
            lo = rng.uniform(.02, 1., (steps, n, n))
            lo[:, np.arange(n), np.arange(n)] = 0
            lo *= exp(-u/3)/(2*n*steps)
            assert np.max(lo.sum((0, 1))+lo.sum((0, 2))) <= exp(-u/3)
            c = lo+np.eye(n)[None, :, :]
            for sub in (np.arange(n), rng.permutation(n)[:max(n//2, 1)]):
                total = 0.
                parts += 1
                for mat in c[:, sub, :][:, :, sub]:
                    j = len(sub)
                    gauge = rng.normal(0., 3., j)[:, None]+rng.normal(0., 3., j)[None, :]
                    h = np.log(mat)+gauge
                    _, s = weighted_svd(h, np.ones(j)/j, np.ones(j)/j)
                    cost = score_cost(s).sum()
                    score = log(j)-np.mean(np.log(mat.sum(axis=0)))
                    assert score <= cost+TOL
                    total += max(0., log(j)-cost)
                    spectra += 1
                assert total <= exp(-u/3)+TOL
    print("NRX78–89", ntest, "nonempty score events, 100 inner bridges,",
          spectra, "partition spectra on", parts, "retained sets")


def level_scale(k, mu, nu):
    """Convex dual Newton iteration on the small positive level table only."""
    t = np.zeros(len(mu))
    def primal(t):
        a = np.exp(t)
        return a[:, None]*k/(a@k)*nu
    for _ in range(120):
        q = primal(t)
        dr = q.sum(axis=1)-mu
        if np.max(abs(dr)) < 3.e-13:
            return q
        J = np.diag(q.sum(axis=1))-(q/nu)@q.T
        delta = np.r_[np.linalg.solve(J[:-1, :-1], dr[:-1]), 0.]
        step = 1.
        while np.linalg.norm(primal(t-step*delta).sum(axis=1)-mu) >= np.linalg.norm(dr):
            step *= .5
            assert step > 1.e-12
        t -= step*delta
    raise AssertionError("level scaling")


def cycle_example():
    """NRX90–95. Sparse exact scalings and positive dense perturbations with moving margins."""
    pert = finite = extreme = 0
    for m, n, groups, eta in product((3, 4, 6), (12, 48), (2, 3), (.11, .24)):
        N0 = m*n
        a, b = np.zeros((N0, N0)), np.zeros((N0, N0))
        block = np.kron(np.eye(groups), np.ones((n//groups, n//groups))*groups/n)
        swaps = [m-1]+list(range(1, m-1))+[0]
        for j, i in enumerate(swaps):
            col = slice(j*n, (j+1)*n)
            a[i*n:(i+1)*n, col] = np.eye(n) if j == 0 else block
            r = (j+1) % m
            b[r*n:(r+1)*n, col] = block if j == m-1 else 1./n
        p = (1.-eta)*a+eta*b
        v = np.sqrt(p)
        close(p.sum(0), 1.)
        close(p.sum(1), 1.)
        ratio = sqrt((1-eta)/eta)*exp(-(log(n)+(m-2)*log(groups))/(2*(m-1)))
        prob_a = ratio/(1.+ratio)
        scaled = (prob_a*a+(1.-prob_a)*b)/N0
        close(scaled.sum(0), 1./N0)
        close(scaled.sum(1), 1./N0)
        # Recover a single multiplicative row and column function via the cycle.
        alpha = np.ones(m)
        alpha[1] = alpha[m-1]*sqrt((1.-eta)/eta/n)/ratio
        for j in range(1, m-1):
            x = alpha[j]*sqrt((1.-eta)/eta/groups)/ratio
            if j == m-2:
                close(x, alpha[m-1])
            else:
                alpha[j+1] = x
        actual = prob(v*np.repeat(alpha, n)[:, None], axis=0)/N0
        close(actual, scaled)
        score = N0*prob(v, axis=0)
        md = m*groups*sqrt((1-eta)/groups)/(sqrt((1-eta)/groups)+sqrt(eta))
        assert abs(score[n, n]-md) < TOL
        close(scaled[n, n]*N0**2, m*groups*prob_a)
        expected = scaled.reshape(m, n, m, n).sum((1, 3))
        finite += 1
        errors = []
        for eps in (1.e-4, 1.e-6, 1.e-8):
            k = v+eps
            real = prob(k*(k+eps*k.mean(axis=1, keepdims=True)))
            mu = real.sum(1).reshape(m, n).sum(1)
            nu = real.sum(0).reshape(m, n).sum(1)
            K0 = k.reshape(m, n, m, n).sum((1, 3))
            q = level_scale(K0, mu, nu)
            close(q.sum(0), nu)
            close(q.sum(1), mu)
            d = np.log(q/K0)
            close(d-d[:, :1]-d[:1, :]+d[0, 0], 0.)
            errors.append(np.sum(abs(q-expected)))
            pert += 1
        assert errors[2] < errors[1] < errors[0]
        assert errors[2] < 2.e-5
    # At true asymptotic scales no huge matrices are instantiated.
    for u in (5., 10., 20., 50., 100.):
        D = u*u
        lm = u+np.log1p(3*exp(-u))
        invm1 = exp(-lm)/(1.-exp(-lm))
        # n = N^(6m), so the exact log odds use (7 m - 2)/(m - 1).
        logodds = .5*(np.log1p(-exp(-u))+u) - .5*(7+5*invm1)*D
        assert lm+D+logodds-np.logaddexp(0., logodds) < -2*D
        assert lm+D+.5*(np.log1p(-exp(-u))-D)-np.logaddexp(
            .5*(np.log1p(-exp(-u))-D), -.5*u) >= D/2
        extreme += 1
    print("NRX90–95", finite, "exact support patterns,", pert,
          "positive moving-margin tests,", extreme, "closed-form counterexample scales")


def middle_wall():
    """NRX96–107. Two inner sites, two outer sites and integrated residual ends."""
    rng = np.random.default_rng(199010)
    entries = anchors = pairings = spectra = 0
    for nx, ny in ((3, 4), (5, 3), (4, 5)):
        for _ in range(20):
            f = rng.uniform(.01, 1., (2, 2, nx))
            d = rng.uniform(.01, 1., (ny, 2, 2))
            m = np.exp(rng.uniform(-3., 3., (nx, ny)))
            raw = np.einsum("gra,grc,ad,ce,dsb,esb->gracdesb",
                            f, f, m, m, d, d, optimize=True)
            a = f.reshape(-1, nx).T@f.reshape(-1, nx)
            j = d.reshape(ny, -1)@d.reshape(ny, -1).T/raw.sum()
            law = prob(raw)
            # The second law has no required positivity upon reflection.
            far = np.einsum("dsb,esb->desb", d, d)
            tilt = rng.uniform(.05, 3., far.shape)
            asym = prob(law*tilt[None, None, None, None, :, :, :, :])
            for p in (law, asym):
                x, y, g, b, r1, r2, r = (2, 3), (4, 5), (0,), (7,), (1,), (6,), (1, 6)
                lhs = info(p, x, y, r)-info(p, g, b, r)
                rhs = info(p, x, y, g+r)+info(p, g, y, b+r)
                close(lhs, rhs)
                close(info(p, x+r1, y+r2), info(p, x, y))
                lhs = info(p, x, y)-info(p, x, y, r)
                rhs = info(p, r1, r2)+info(p, r1, y, r2)+info(p, x, r2, r1)
                close(lhs, rhs)
                entries += 3*p.size
                # The true two-arm annular kernel, without either residual end.
                pp = p.sum(axis=(0, 1, 6, 7))
                mx = pp.sum(axis=(1, 2, 3))
                my = pp.sum(axis=(0, 1, 3))
                mx2 = pp.sum(axis=(0, 2, 3))
                my2 = pp.sum(axis=(0, 1, 2))
                _, sv = weighted_svd(np.log(m), (mx+mx2)/2, (my+my2)/2)
                actual = mi_matrix(pp.reshape(nx*nx, -1))
                assert actual <= 2*entropy_value(sv).sum()+TOL
                l, h = np.minimum(1., mx/mx2), np.minimum(1., my/my2)
                mask = pp*l[None, :, None, None]*h[None, None, None, :]
                _, sv = weighted_svd(np.log(m), mx, my)
                assert mi_matrix(prob(mask).reshape(nx*nx, -1)) <= (
                    2*entropy_value(sv/mask.sum()).sum()+TOL)
                spectra += 2
            core = law.sum(axis=(0, 1, 6, 7))
            close(core, a[:, :, None, None]*j[None, None, :, :]*m[:, None, :, None]*
                  m[None, :, None, :])
            mx = core.sum(axis=(1, 2, 3))
            my = core.sum(axis=(0, 1, 3))
            root = core.sum(axis=(1, 3))
            bmx = sinkhorn_marginal(a, mx)
            cmy = sinkhorn_marginal(j, my)
            for mode, u in enumerate((rng.uniform(.01, 1., nx), m.sum(axis=1), bmx, bmx)):
                u = u/sqrt(u@a@u)
                qx = u*(a@u)
                c = m.T@(a@u) if mode < 3 else cmy
                t = m/(u[:, None]*c)
                if mode < 3:
                    close(qx@t, 1.)
                assert c@j@c <= 1+TOL
                q1 = u[:, None]*a*u
                q2 = c[:, None]*j*c
                close(core/(q1[:, :, None, None]*q2[None, None, :, :]),
                      t[:, None, :, None]*t[None, :, None, :])
                if mode == 1:
                    xyp = prob(m*(a@m.sum(axis=1))[:, None])
                    close(xyp.sum(axis=1), qx)
                    close(prob(xyp, axis=0), qx[:, None]*t)
                if mode >= 2:
                    close(qx, mx)
                    assert mx@t@my <= 1+TOL
                if mode == 3:
                    p0, p1 = q1/mx[:, None], q2/my[:, None]
                    pt = p0@t@p1.T
                    close(root/(mx[:, None]*my), t*pt)
                    assert mx@(pt**2)@my <= 1+TOL
                gram = core.transpose(0, 2, 1, 3).reshape(nx*ny, -1)
                assert np.linalg.eigvalsh(gram).min() > -TOL
                for cut in (.1, .4, .7, 1., 2., 5.):
                    low = t < cut
                    both = (core*low[:, None, :, None]*low[None, :, None, :]).sum()
                    assert (root*low).sum()**2 <= both+TOL
                    pairings += 1
                anchors += 1
    print("NRX96–107", entries, "wall-removal entries,", anchors, "anchors,",
          pairings, "Gram tail tests,", spectra, "middle spectra")


def joint_deletion():
    """Arbitrary joint tilt, Gaussian posterior KL and sum-coordinate spectrum."""
    rng = np.random.default_rng(199011)
    ntests = posteriors = spectra = 0
    for a, b, k in ((2, 3, 1), (4, 5, 2), (5, 4, 4), (7, 8, 6)):
        for _ in range(64):
            u = rng.uniform(-1.5, 1.5, (a, k))
            v = rng.uniform(-1.5, 1.5, (b, k))
            w = u[:, None, :]+v[None, :, :]
            s = np.exp(rng.uniform(-4., 1., k))
            err = rng.uniform(-.05, .05, (a, b))
            e = abs(err).max()
            logp = rng.normal(size=(a, 1))+rng.normal(size=(1, b))+(u*s)@v.T+err
            p = prob(np.exp(logp))
            ip = info(p, (0,), (1,))
            r = prob(p*np.exp(rng.normal(size=(a, b))*3.))
            kl = (r*np.log(r/p)).sum()
            ir = mi_matrix(r)
            klm = sum((r.sum(axis=j)*np.log(r.sum(axis=j)/p.sum(axis=j))).sum()
                      for j in (0, 1))
            close((r*ip).sum(), ir-kl+klm)
            for y in (0.*s, .3*s, s, np.maximum(0., (4*s-1.)/8.), rng.random(k)*s):
                q = 1+4*y
                alpha = .5*(np.log(q)+1/q-1)+4*y*(s-y)/q**2
                beta = y/q+(s-y)/(2*q**2)
                cost = 2*e+alpha.sum()+.5*(w**2@beta)
                sep = 2*e+alpha.sum()+(u**2@beta)[:, None]+(v**2@beta)[None, :]
                close(sep-cost, .5*((u[:, None]-v[None, :])**2@beta))
                assert ir <= (cost*r).sum()+kl+TOL
                mgf = (p*np.exp(.5*(ip-cost))).sum()
                assert mgf <= 1.+TOL
                ntests += 1
                t = rng.normal(size=k)
                channel = np.exp(-.5*((t-np.sqrt(y)*w)**2).sum(axis=2))
                rt = prob(channel*r)
                pt = prob(channel*p)
                rp = rt.sum(axis=1, keepdims=True)*rt.sum(axis=0, keepdims=True)
                residual = (u*(s-y))@v.T+err
                close(mi_matrix(rt), (rt*np.log(rt/pt)-rp*np.log(rp/pt)
                                      +(rt-rp)*residual).sum())
                posteriors += 1
            z = w*np.sqrt(s)
            z -= (z*r[:, :, None]).sum(axis=(0, 1))
            gamma = np.einsum("ija,ijb,ij->ab", z, z, r)/4.
            d, basis = np.linalg.eigh(gamma)
            assert min(d) > -TOL
            d = np.maximum(d, 0.)
            val = entropy_value(d).sum()
            assert ir <= 2*e+val+kl+TOL
            wh = (z@basis)/np.sqrt(np.maximum(d, 1.e-30))
            y = np.maximum(0., (4*d-1.)/8.)
            q = 1+4*y
            price = .5*(np.log(q)+1/q-1)+4*y*(d-y)/q**2
            price = price.sum()+.5*(wh**2@(y/q+(d-y)/(2*q**2)))
            close((r*price).sum(), val)
            spectra += 1
    print("NRX108–117", ntests, "joint exponential bounds,", posteriors,
          "posterior KL identities,", spectra, "joint spectra")


def projected_swaps():
    """NRX118–123. The retained set can couple the two private endpoints."""
    rng = np.random.default_rng(199012)
    count = cells = 0
    for a, b, k in ((2, 3, 1), (4, 5, 3), (5, 4, 4), (7, 8, 5)):
        for _ in range(32):
            u = rng.uniform(-1., 1., (a, k))
            v = rng.uniform(-1., 1., (b, k))
            err = rng.uniform(-.3, .3, (a, b))
            h = u@v.T+err
            p = prob(np.exp(rng.normal(size=(a, 1))+rng.normal(size=(1, b))+h))
            ip = info(p, (0,), (1,)).ravel()
            delta = (h[:, :, None, None]+h[None, None, :, :]
                     -h[:, None, None, :]-h.T[None, :, :, None]).reshape(a*b, a*b)
            close(np.exp(-delta)@p.ravel(), np.exp(-ip))
            keep = rng.random(a*b) > .45
            keep[0] = True
            z = (u[:, None, :]+v[None, :, :]).reshape(a*b, k)[keep]
            d2 = .25*((z[:, None, :]-z[None, :, :])**2).sum(axis=2)
            sub = delta[keep][:, keep]
            # Fit a majorant using only retained pairs, with no sign constraint on Delta.
            cost = .5*(sub-d2).max(axis=1)
            K = np.exp(-cost[:, None]-cost[None, :]-d2)
            assert np.all(K <= np.exp(-sub)+TOL)
            w = p.ravel()[keep]*np.exp(ip[keep])
            B = np.sqrt(w)[:, None]*K*np.sqrt(w)[None, :]
            eig = np.linalg.eigvalsh(B)
            assert min(eig) >= -TOL and max(eig) <= 1.+TOL
            for t in (np.ones(k), np.exp(rng.normal(size=k))):
                m = rng.normal(size=k)
                c = (2*cost+np.log((1+t)/(2*np.sqrt(t))).sum()
                     +((z-m)**2)@(t/(1+t)))
                assert (w*np.exp(-c)).sum() <= 1.+TOL
                count += 1
            # Remove one additive pair coordinate and majorize only the residual swaps.
            ux = np.repeat(u[:, 0], b)[keep]
            vy = np.tile(v[:, 0], a)[keep]
            rem = sub-(ux[:, None]-ux[None, :])*(vy[:, None]-vy[None, :])
            fitted = .5*(rem-d2).max(axis=1)
            y = 3./8.
            q = 1+4*y
            alpha = .5*(log(q)+1/q-1)+4*y*(1-y)/q**2
            beta = y/q+(1-y)/(2*q**2)
            mixed = fitted+.25*(z*z).sum(axis=1)+alpha+.5*beta*(ux+vy)**2
            assert (p.ravel()[keep]*np.exp(.5*(ip[keep]-mixed))).sum() <= 1.+TOL
            cells += sub.size
    print("NRX118–123", cells, "retained swap entries,", count, "Gaussian projections,", count//2, "mixed bounds")


def controls():
    v1, v3 = 1/tanh(pi/32), 1/tanh(3*pi/32)
    for color in (1, 3):
        assert (4*v1*v3/(v1+v3)**2)**color < 1.
    assert Q(1, 27)/Q(1, 8)**2 == Q(64, 27)
    assert 4*pi < 32
    assert 2-40*Q(1, 20) == 0
    for n in (32, 64, 128, 256, 512, 1024):
        assert 4*sin(pi/n)**2 < 1/log(n)
        assert 0 < tanh(1.)**n < 1
        for nx in (n, n*n):
            t = 2*n*asinh(sin(pi/nx))
            w = np.asarray([(2, 1, 0, 1)[k % 4]/
                            (sin(pi/nx)**2+sin(pi*k/n)**2) for k in range(n)])
            r = w[0]/w.sum()
            if n == nx:
                assert abs(t-2*pi) < 24/n**2
                assert r <= 2./3+TOL
            else:
                assert 0 < t < 2*pi/n
                assert 0 <= 1.-r < 9/n**2
            k = 2*pi*np.arange(n)/nx
            close(np.cos(k)**2+np.sin(k)**2, 1.)
    close(8*sin(pi/4)**2, 4.)
    for p, q, a, b in product(range(1, 6), repeat=4):
        assert (p*a+q*b)*(p*a**3+q*b**3)-(p*a*a+q*b*b)**2 == p*q*a*b*(a-b)**2
    for v, w, t in product((0., .25, .75, 1., 3.), repeat=3):
        a, b = 2*exp(-v*t), 3*exp(-w*t)
        close((a+b)*(v*v*a+w*w*b)-(v*a+w*b)**2, a*b*(v-w)**2)
    print("NRX124–128 U(1), Maxwell limits, conformal pairs, fixed critical width, UV")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    parser = argparse.ArgumentParser()
    parser.add_argument("--lean", action="store_true")
    args = parser.parse_args()
    names = manifest()
    reflection_and_capacity()
    gaussian_entropy()
    wilson_plaquette()
    finite_disk()
    raw_edge_responses()
    wilson_geometry()
    incidence_example()
    maxwell()
    segments_and_scores()
    cycle_example()
    middle_wall()
    joint_deletion()
    projected_swaps()
    controls()
    if args.lean:
        lean(names)

