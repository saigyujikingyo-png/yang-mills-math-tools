"""DQ finite audits. No external data, writes or network."""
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
rng = np.random.default_rng(2160629)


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
    listed = re.findall(r"'Quartet216\.(\w+)' depends on axioms: \[([^\]]+)\]",
                        job.stdout)
    listed += [(x, "") for x in re.findall(
        r"'Quartet216\.(\w+)' does not depend on any axioms", job.stdout)]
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


def normalise(x, axis=None):
    return x/x.sum(axis=axis, keepdims=True)


def positive(*shape):
    return np.exp(rng.uniform(-2.7, 2.7, size=shape))


def folded(a, b):
    # Direct two-arm table, integrated over the common exterior only at the end.
    arm = a[:, :, None] * b[None, :, :]
    arms = normalise(np.einsum("ive,iwe->ivwe", arm, arm))
    p = arms.sum((2, 3))
    c = a @ b
    b = b / np.linalg.norm(c)
    c = a @ b
    l = c @ b.T
    close(p, a*l)
    pi = p.sum(1)
    close((c*c).sum(1), pi)
    d = c / np.sqrt(pi[:, None])
    r = d @ b.T
    qg = p / pi[:, None]
    close(arms.sum((1, 2)) / pi[:, None], d*d)
    close((d*d).sum(1), 1.)
    close(qg, r * a / np.sqrt(pi[:, None]))
    return p, c @ c.T, d, r, b


def calibrated(a, lam):
    # Averaging the log iterate also handles point-mass lambda.
    k = a.T @ a
    x = np.zeros(len(lam))
    for _ in range(1024):
        y = -np.log(k @ (lam*np.exp(x)))
        if np.max(np.abs(x-y)) < 4.e-14:
            break
        x = (x+y)/2
    else:
        raise AssertionError("calibration has not converged")
    f = np.exp(x)
    u = a @ (f*lam)
    close(u @ u, 1.)
    close((u @ a)*f, 1.)
    sigma = u[:, None]*a*f
    close(sigma.sum(0), 1.)
    close(sigma @ lam, u*u)
    return u, sigma


def cross(a):
    # Four axes in the order (g,v,h,w).
    direct = a[:, :, None, None] * a[None, None, :, :]
    swap = a[:, None, None, :] * a.T[None, :, :, None]
    return swap/direct, swap >= direct


def avg_next(x, law):
    return np.einsum("ivjw,jw->iv", x, law)


def posteriors():
    rows, operators, refcount, calcount = 0, 0, 0, 0
    err = 0.
    for rep in range(128):
        n, m, k = rng.integers(2, 8, size=3)
        a, b = positive(n, m), positive(m, k)
        p, op, d, r, b = folded(a, b)
        pi, q = p.sum(1), p.sum(0)
        qg = p / pi[:, None]
        t = qg / q
        cr, sign = cross(a)
        info = np.sum(p*np.log(t))
        # DQ4, conditional law at h,v. Then DQ3 for every row simultaneously.
        for i in range(n):
            cond = b[None, :, :]*d[:, None, :]/r[:, :, None]
            ratio = r[i, :]/r
            close(np.einsum("hve,he->hv", cond, d[i]/d), ratio)
            le(np.sum(qg * ratio**2, axis=1), 1.)
            gram = (a*(r[i]**2/q)) @ a.T
            le(np.linalg.eigvalsh(gram)[-1], 1.)
            rows += 1
        for s in [op, rng.normal(size=(n, n)), rng.normal(size=(n, n)) +
                  1j*rng.normal(size=(n, n)), np.eye(n), np.outer(np.sqrt(pi), np.sqrt(pi))]:
            f = (s @ a) / a
            le(np.sum(p*t*abs(f)**2, axis=1), np.sum(abs(s)**2, axis=1))
            operators += 1

        # Non-calibrated trials, including posterior ranks with entire ties.
        for nu in [pi, normalise(positive(n)), np.ones(n)/n]:
            u = np.sqrt(nu)
            score = a/u[:, None]
            sigma = u[:, None]*a/(u @ a)
            y = sigma/nu[:, None]  # exp(Y)
            w = p/q/nu[:, None]   # exp(W_nu)
            close(np.sum(p*y/w, axis=0), q)
            le(np.sum(qg*w/y**2, axis=1), 1.)
            le(np.sum(p*t/y**2), 1.)
            ey, ew = np.sum(p*np.log(y)), np.sum(p*np.log(w))
            le(ey, ew)
            le(ew, 2*ey)
            s = np.einsum("jiv,j->iv", score[:, None, :] >= score[None, :, :], nu)
            le(s, 1/y)
            for j in range(m):
                le((s[:, j, None] <= s[:, j]).T @ nu, s[:, j])

        for j in range(m):
            u = a[:, j]/np.linalg.norm(a[:, j])
            v, _ = calibrated(a, np.eye(m)[j])
            close(u, v)
            nu = u*u
            dd = cr[:, :, :, j] @ nu
            ss = sign[:, :, :, j] @ nu
            close(dd, (np.outer(u, u) @ a)/a)
            le(ss, dd)
            le(np.sum(p*t*dd**2), 1.)
            refcount += 1

        for lam in [q, normalise(positive(m)), np.ones(m)/m]:
            u, sigma = calibrated(a, lam)
            nu = u*u
            trial = sigma * lam
            y = sigma / nu[:, None]
            ell = p/trial
            close(trial.sum(0), lam)
            close(trial.sum(1), nu)
            dd = avg_next(cr, trial)
            ss = avg_next(sign, trial)
            err = max(err, np.max(np.abs(dd*y-1)))
            le(ss, dd)
            le(np.sum(p*t*dd**2), 1.)
            close(np.sum(qg*y/t*(lam/q), axis=1), 1.)
            if lam is q:
                le(np.sum(p*np.sqrt(ell/t)), 1.)
                le(np.sum(pi*np.log(pi/nu)), info)
                ey = np.sum(p*np.log(y))
                le(info/2, ey)
                le(ey, info)
                bound = np.exp(rng.uniform(-1, 2))
                tau = rng.uniform(.02, 1.)
                s = rng.uniform(.1, 4.)
                le(p[(t > bound) & (ss >= tau)].sum(), 1/bound/tau**2)
                le(p[(t <= bound) & (ss <= tau)].sum(),
                   np.exp(-s)+(2*tau*bound**3*np.exp(2*s))**(1/3))
            # Re-normalization of individual columns leaves the trial invariant.
            u1, sigma1 = calibrated(a*positive(m), lam)
            close(u1, u)
            close(sigma1, sigma)
            cols = a/np.linalg.norm(a, axis=0)
            smix = (cols*lam) @ cols.T
            close(avg_next(cr, cols*cols*lam), smix @ a/a)
            le(np.linalg.norm(smix), 1.)
            calcount += 1
    le(err, 1.e-11)
    print("positive tables", 128, "all-row tests", rows, "HS tests", operators,
          "single references", refcount, "calibrations", calcount,
          "DQ18 max relative error %.3g" % err)


def all_cycles(a, p, m):
    n, l = a.shape
    # Fix the first edge. Enumerate all other independent true edges.
    words = np.asarray(list(product(range(n*l), repeat=m)))
    g, v = words//l, words % l
    edge = a[g, v]
    other = a[np.roll(g, -1, axis=1), v]
    # Sorting before multiplying ensures that reordered equal products tie.
    direct = np.prod(np.sort(edge, axis=1), axis=1)
    swap = np.prod(np.sort(other, axis=1), axis=1)
    weight = np.prod(p[g[:, 1:], v[:, 1:]], axis=1)
    def rows(value):
        return np.bincount(words[:, 0], weights=weight*value).reshape(n, l)
    return rows(swap/direct), rows(swap >= direct), len(words)


def cycles():
    cells, er, tests = 0, 0., 0
    for _ in range(40):
        a = positive(2, 3)
        p, op, *_ = folded(a, positive(3, 3))
        pi, q = p.sum(1), p.sum(0)
        t = p / np.outer(pi, q)
        info = np.sum(p*np.log(t))
        k = np.sqrt(p)  # conjugate by the square roots of the two marginal laws
        gram = k.T @ k
        for m in [2, 3, 4, 5]:
            ell = m-1
            d, s, count = all_cycles(a, p, m)
            cells += count
            ratio = np.linalg.matrix_power(op, ell) @ a / a
            er = max(er, np.max(abs(d/ratio-1)))
            close(np.sum(p*d), np.trace(np.linalg.matrix_power(op, m)))
            tr = np.trace(np.linalg.matrix_power(op, 2*ell))
            le(np.sum(p*t*d*d), tr)
            le(s, d)
            loss = -np.sum(p*np.log(d))
            le((info-np.log(tr))/2, loss)
            le(loss, m*info)
            h0 = np.sqrt(q) if ell % 2 == 0 else k.T @ np.sqrt(pi)
            h = (np.linalg.matrix_power(gram, ell//2) @ h0) / np.sqrt(q)
            le(-2*q @ np.log(h), ell*info)
            le(np.sum(p*h**2/(d*t)), 1.)
            if m == 2:
                close(np.sum(p/np.sqrt(t)/h), 1.)
                le(np.sum(p/(t*t*d)**(1/3)), 1.)
            left = np.linalg.matrix_power(gram, ell)
            for w in [np.ones_like(p), positive(*p.shape), h**2/t/d**2]:
                phi = np.sqrt(w*t*q)
                mid = np.einsum("i,iv,vw,iw->", pi, phi, left, phi)
                le(mid, np.sum(p*w*d))
                le(np.sum(p*np.sqrt(w/t)*h)**2, mid)
                tests += 1
            for _bi in range(8):
                mask = rng.integers(0, 2, size=p.shape).astype(bool)
                if not np.any(mask):
                    continue
                bound = np.max(t[mask])
                kb = k*np.sqrt(t)*mask
                tr = np.trace(np.linalg.matrix_power(kb.T @ kb, m))
                le(p[mask].sum()**(2*m), tr)
                le(tr/(2*bound**m), (p*s)[mask].sum())
    le(er, 1.e-11)
    print("cycles", cells, "weighted ring tests", tests,
          "DQ22 max relative error %.3g" % er)


def fractional_rectangles():
    # Arbitrary rational joint law and an unrelated positive score table.
    # No conditional reflection is used in DQ19.
    events = 0
    pairs = list(product(range(2), range(3)))
    for _ in range(16):
        a = {x: int(rng.integers(1, 8)) for x in pairs}
        cnt = {x: int(rng.integers(1, 19)) for x in pairs}
        p = {x: Fr(c, sum(cnt.values())) for x, c in cnt.items()}
        pi = [sum(p[i, j] for j in range(3)) for i in range(2)]
        q = [sum(p[i, j] for i in range(2)) for j in range(3)]
        t = {(i, j): p[i, j]/pi[i]/q[j] for i, j in pairs}
        s = {(i, j): sum(p[h, w] for h, w in pairs
                          if a[h, j]*a[i, w] >= a[i, j]*a[h, w]) for i, j in pairs}
        for mask in range(1, 1 << len(pairs)):
            b = [x for idx, x in enumerate(pairs) if (mask >> idx) & 1]
            bound = max(t[x] for x in b)
            weight = sum(p[x] for x in b)
            total = sum(p[i, j]*p[h, w] for i, j in b for h, w in b
                        if a[h, j]*a[i, w] >= a[i, j]*a[h, w])
            assert 2*bound**2*total >= weight**4
            assert weight**3 <= 2*bound**2*max(s[x] for x in b)
            events += 1
    print("rational four-corner restrictions", events)


def reports():
    tests, cells = 0, 0
    for _ in range(64):
        n, m = 3, 4
        a = positive(n, m)
        p, *_ = folded(a, positive(m, 3))
        channel = normalise(positive(4, n, m)**2, axis=0)
        joint = p*channel
        pe = joint.sum((1, 2), keepdims=True)
        post = joint/pe
        q = p.sum(0)
        pi = p.sum(1, keepdims=True)
        t = p/pi/q
        qe = post.sum(1, keepdims=True)
        pie = post.sum(2, keepdims=True)
        te = post/qe/pie
        ma, mb, mc = post/p, (post/qe)/(p/q), pie/pi
        close(te, t*mb/mc)
        kx = max(np.sum(joint*np.sqrt(ma)), np.sum(joint*np.sqrt(mb)))**2
        close(np.sum(joint/mc), 1.)
        f, y, u, re, score = [], [], [], [], []
        sign = cross(a)[1]
        for i in range(4):
            s = rng.normal(size=(n, n))
            f.append((s @ a)/(np.linalg.norm(s)*a))
            ui, sigma = calibrated(a, qe[i, 0])
            u.append(ui**2)
            y.append(sigma/(ui**2)[:, None])
            re.append(sigma*qe[i])
            score.append(avg_next(sign, re[-1]))
            tests += 1
        y, f, u, re, score = map(np.asarray, [y, f, u, re, score])
        for g in [f*f, 1/y**2, score**2]:
            le(np.sum(joint*t/ma*g), 1.)
            le(np.sum(joint*(t*g)**(1/3)), kx**(1/3))
            le(np.sum(joint*(te*g)**(1/6)), kx**(1/3))
        close(np.sum(post*y/te, axis=2), pie[:, :, 0])
        we = post/qe/u[:, :, None]
        le(np.sum(joint*(we/y**2)**.2), kx**.4)
        le(np.sum(joint*(post/re/te)**(1/6)), kx**(1/3))
        le(np.sum(joint*np.log(y)), np.sum(joint*np.log(te)))
        le(np.sum(joint*np.log(te)), 2*np.sum(joint*np.log(y))+2*np.log(kx))
        for count in [2, 3]:
            sp = []
            for law in post:
                _, rate, num = all_cycles(a, law, count)
                sp.append(rate)
                cells += num
            sp = np.array(sp)
            le(np.sum(joint*te**(1/(4*count+1))*sp), kx**((2*count-1)/(4*count+1)))
            for bnd, tau in [(1.1, .15), (1., .02), (2., .002)]:
                fail = joint[(te <= bnd) & (sp <= tau)].sum()
                le(fail**(2*count-1), 2*tau*bnd**count)
    # Counterexample to blindly using DQ3 on a conditioned table.
    # Uniform A, uniform first joint. The report singles out near-equality.
    n = 9
    a = np.ones((n, n))
    p, *_ = folded(a, np.ones((n, 1)))
    tagged = normalise(p*(np.eye(n)+1.e-5))
    u, _ = calibrated(a, tagged.sum(0))
    f = np.outer(u, u) @ a / a
    t = tagged/np.outer(tagged.sum(1), tagged.sum(0))
    excess = np.sum(tagged*t*f*f)
    assert excess > 8.99
    print("report-conditioned laws", tests, "reported cycles", cells,
          "unpaid conditioned moment %.6f" % excess)


def ordinary_trace():
    total = 0
    for _ in range(96):
        b = positive(5, 5)
        s = b @ b.T
        s /= np.linalg.eigvalsh(s)[-1]
        eta = rng.random((5, 5))
        n = s*(1-eta)
        loss = s-n
        op = n.T @ n
        pair = normalise(s*s)
        close(np.trace(op)/np.trace(s @ s), np.sum(pair*(1-eta)**2))
        close(np.trace(np.linalg.matrix_power(s, 4))/np.trace(s @ s)**2,
              np.trace(np.linalg.matrix_power(np.sqrt(pair), 4)))
        for j in range(1, 7):
            full = np.trace(np.linalg.matrix_power(s, 2*j))
            ins = np.trace(np.linalg.matrix_power(op, j))
            once = np.sum(loss*np.linalg.matrix_power(s, 2*j-1))
            le(once, full-ins)
            le(ins, full)
            total += 1
    print("ordinary even traces", total)


def limiting_examples():
    for eps in [2.**-j for j in [3, 8, 16, 30]]:
        a = np.array([[1., eps], [eps, 1.]])
        p, op, *_ = folded(a, np.ones((2, 1)))
        t = p/np.outer(p.sum(1), p.sum(0))
        close((op @ a/a)*t, 1.)
        swap, sign = cross(a)
        le(.5, avg_next(sign, p))
        close(2*p[0, 0]*p[1, 1], .5/(1+eps)**2)
        close(swap[0, 0, 1, 1], eps**2)
        p, *_ = folded(a, np.array([[1.], [eps**3]]))
        u = a[:, 1]/np.linalg.norm(a[:, 1])
        close((swap[0, 0, :, 1] @ (u*u))/eps**2, 2/(1+eps**2))
        close((sign[0, 0, :, 1] @ (u*u))/eps**2, 1/(1+eps**2))
        le(1-3*eps**2, p[0, 0])

    # Construct actual incidence arrays before using reduced formulae.
    tables, points = 0, 0
    for prime in [2, 3, 5, 7]:
        rows = [[0]*i+[1]+list(x) for i in range(4)
                for x in product(range(prime), repeat=3-i)]
        w = np.asarray(rows, dtype=np.int64)
        incidence = ((w @ w.T) % prime == 0).astype(np.int64)
        n = prime**3+prime**2+prime+1
        h = prime**2+prime+1
        assert w.shape == (n, 4)
        assert np.all(incidence.sum(0) == h)
        assert np.all(incidence @ incidence.T == prime**2*np.eye(n)+prime+1)
        a = np.where(incidence, 1., n**-6)
        b = np.eye(n)+n**-6
        c = a @ b
        op = c @ c.T / np.sum(c*c)
        gamma = op.sum(1)[0]
        delta = (1-gamma)/(n-1)
        close(op, delta*np.eye(n)+(gamma-delta)/n)
        for m in [2, 3, 4]:
            d = np.linalg.matrix_power(op, m-1) @ a/a
            target = delta**(m-1)+(gamma**(m-1)-delta**(m-1))*a.sum(1)[:, None]/n/a
            close(d/target, 1.)
        tables += 1
        points += n
    print("projective incidence tables", tables, "total points", points)
    for family in ["spike", "incidence"]:
        for m in [2, 3, 4, 5]:
            if family == "spike":
                n = 1.e24
                count, first, second = 1, math.sqrt(n), 1.
                target = .5
            else:
                r = 10007
                assert all(r % j != 0 for j in range(2, int(math.sqrt(r))+1))
                n = r**3+r**2+r+1
                count, first, second = r**2+r+1, 1., n**-6
                target = m
            row = np.array([first, second])
            multiplicity = np.array([float(count), float(n-count)])
            line = row @ multiplicity
            raw = row*(row+(2*n**-6+n**-11)*line)
            mass = normalise(multiplicity*raw)
            gamma = (line*(1+n**-5))**2/(n*(raw @ multiplicity))
            delta = (1-gamma)/(n-1)
            info = mass @ np.log(n*mass/multiplicity)
            d = delta**(m-1)+(gamma**(m-1)-delta**(m-1))*line/n/row
            ratio = -(mass @ np.log(d))/info
            le(abs(ratio-target), .15 if family == "spike" else .001)
            if family == "spike":
                # Constant-order trace loss in DQ27 is included in this audit.
                tr = gamma**(2*m-2)+(n-1)*delta**(2*m-2)
                le((info-np.log(tr))/2, ratio*info)
            print("coefficient comparison", family, m, "%.8f" % ratio)



def uncut_and_adaptive():
    err, rows = 0., 0
    for _ in range(128):
        n, m = 4, 5
        a = positive(n, m)
        p, *_ = folded(a, positive(m, 4))
        p2, op, *_ = folded(a, positive(m, 3))
        t = p/np.outer(p.sum(1), p.sum(0))
        cr, _ = cross(a)
        ratio = avg_next(cr, p2)
        close(ratio, op @ a/a)
        le(np.sum(p*t*ratio**2), np.trace(op @ op))
        # In DQ42 the selected reference is allowed to depend on g.
        cols = a / np.linalg.norm(a, axis=0)
        for choice in [np.argmin(cols, axis=1), np.argmax(cols, axis=1),
                       rng.integers(m, size=n)]:
            adapt = np.stack([cr[i, :, :, j] @ (cols[:, j]**2)
                              for i, j in enumerate(choice)])
            u = cols[:, choice].T
            kernel = u*np.diag(u)[:, None]
            close(kernel @ a/a, adapt)
            le(np.sum(p*t*adapt**2, axis=1), np.diag(u)**2)
            rows += n
        channel = normalise(positive(3, n, m)**2, axis=0)
        joint = p * channel
        pe = joint.sum((1, 2), keepdims=True)
        post = joint / pe
        ma = post / p
        mb = ma * p.sum(0) / post.sum(1, keepdims=True)
        te = post/post.sum(1, keepdims=True)/post.sum(2, keepdims=True)
        kx = max(np.sum(joint*np.sqrt(ma)), np.sum(joint*np.sqrt(mb)))**2
        for mix in [post, np.broadcast_to(p, post.shape), .31*post+.69*p]:
            de = np.asarray([avg_next(cr, table) for table in mix])
            dd = avg_next(cr, p)
            err = max(err, np.max(abs((pe*de).sum(0)/dd-1.)))
            close(np.sum(joint*np.sqrt(t)*de/ma), np.sum(p*np.sqrt(t)*dd))
            le(np.sum(joint*(t*de**2)**(1/6)), kx**(1/3))
            le(np.sum(joint*(te*de**2)**(1/9)), kx**(1/3))
            if mix is post:
                le(np.sum(post/(te*te*de)**(1/3), axis=(1, 2)), 1.)
    for n in [7, 31, 127, 509]:
        a = np.full((n, n), n**-4)
        np.fill_diagonal(a, n-1-(n-2)*n**-4)
        a[np.arange(n), (np.arange(n)+1) % n] = 1.
        p = a/n**2
        x = np.outer(a[:, 1], a[0, :])/a
        close(np.sum(x*p), 1.)
        le(np.sum(np.minimum(1., np.sqrt(x))*p), 4/n+1/math.sqrt(a[0, 0]))
    le(err, 1.e-11)
    print("adaptive rows", rows, "uncut report max relative error %.3g" % err)


def gaussian_posterior():
    # A one-dimensional sign embedded on the real axis of S^3. Integrate
    # the Brownian observation density over time before numerical quadrature.
    x, w = np.polynomial.legendre.leggauss(160)
    r = np.r_[18*(x-1), 18*(x+1)]
    w = np.tile(w*18, 2)
    signs = np.array([1., -1.])
    weights = np.exp(np.outer(r, signs)-abs(r)[:, None])
    grids, err = 0, 0.
    for _ in range(64):
        a = positive(2, 4)
        p, *_ = folded(a, positive(4, 3))
        q = p.sum(0)
        pi = p.sum(1)
        mu = p/q
        for nu in [pi, calibrated(a, q)[0]**2, normalise(a[:, 0]**2)]:
            sg = normalise(np.sqrt(nu)[:, None]*a, axis=0)
            def pred(tau):
                return np.tanh(r[:, None]+np.log(tau[0, :]/tau[1, :])/2)
            def area(first, second):
                return np.sum(w[:, None]*(weights @ p)*(pred(first)-pred(second))**2)
            n = nu[:, None]
            bval = area(sg, n)
            cost = np.sum(p*np.log(mu/n))
            res = np.sum(p*np.log(mu/sg))
            err = max(err, abs(area(mu, n)/2-cost), abs(area(mu, sg)/2-res))
            le((3-2*np.sqrt(2))*bval, cost)
            le(cost, (3+2*np.sqrt(2))*bval)
            # Finite observations, followed by exact terminal re-normalization.
            obs = rng.uniform(-8, 8)
            scale = np.exp(signs*obs)[:, None]
            sgn = normalise(sg*scale, axis=0)
            nun = normalise(n*scale, axis=0)
            mun = normalise(mu*scale, axis=0)
            k4 = np.sum(sgn**4/nun**3, axis=0)
            close(np.sum(mun*(sgn/nun)**4*(nun/mun)/k4, axis=0), 1.)
            grids += len(w)
    le(err, 2.e-10)
    # Heat operator applied to the two exponentials. Constant gradient case
    # and the log-gradient calculation at arbitrary points of the mixture.
    for lam in [-1., .5, 2.-np.sqrt(2), 2.+np.sqrt(2), 4.]:
        a, b = rng.normal(size=(2, 256, 12))
        square = lambda f: (f*f).sum(1)
        close(square(lam*a+(1-lam)*b)-lam*square(a)-(1-lam)*square(b),
              lam*(lam-1)*square(a-b))
    print("Gaussian posterior integration points", grids, "KL max error %.3g" % err)


def angular_tails():
    # Gauss-Chebyshev quadrature of the second kind on the unit 3-sphere.
    j = np.arange(1, 2049)*np.pi/2049
    x, w = np.cos(j), np.sin(j)**2
    count = 0
    for rho in np.geomspace(.5, 2.e4, 32):
        q = normalise(w*np.exp(rho*(x-1)))
        moment = np.sum(w*np.exp(rho*(x-1)/2))/np.sum(w*np.exp(rho*(x-1)))
        le(moment, 2**1.5)
        for j0 in range(1, 17):
            exact = math.factorial(2*j0+1)/(2**j0*math.factorial(j0))
            le(q @ ((2*rho*(1-x))**j0), exact)
        assert 12*(84**2+3*12**2) == 89856
        b = math.sqrt(2*rho)
        for _ in range(8):
            u, v = rng.uniform(-.5, .5, size=2)
            f = b*u*np.sqrt(2*(1-x))
            g = b*v*(1-x)
            def logint(y):
                z = np.log(w)+rho*(x-1)+y
                return np.logaddexp.reduce(z)
            def logmgf(y):
                return logint(y)-logint(0.)
            k4 = logmgf(4*f-3*g)+3*logmgf(g)-4*logmgf(f)
            le(0., k4)
            le(k4, logmgf(4*f-3*g)-q @ (4*f-3*g)+
               3*(logmgf(g)-q @ g))
            for y in [g, f, 4*f-3*g]:
                le(q @ y, logmgf(y))
                bound = np.max(np.abs(y)/(b*np.sqrt(2*(1-x))))
                le(logmgf(y)-q @ y, 6*bound**2*b*b/rho)
                rem = np.sum(y*y*w*np.exp(rho*(x-1)+abs(y)-logint(0.)))
                le(logmgf(y)-q @ y, .5*rem)
            count += 1
    print("one-link angular moments", count, "Gamma moments", 32*16)
    tests = 0
    for n in [1, 2, 4, 128, 4096, 2**21]:
        for b in [1., 2., 12., 100., 2000.]:
            prec = n*b*b
            bad = math.exp(-prec/8)
            exactlog = n*np.logaddexp(math.log1p(-bad), -prec/8+144*b)
            if exactlog > 0:
                le(math.log(exactlog), math.log(n)-prec/8+144*b)
            le(144*b, prec/16+4*144**2/n)
            tests += 1
    print("finite-resolution bad radii", tests)




def bit_tree():
    # Two binary coordinates with arbitrary dependence. Enumerate every
    # transcript and keep the terminal value as part of the experiment.
    coords = np.array(list(product([-1., 1.], repeat=2)))
    eps = 1/8
    tables, leaves, error = 0, 0, 0.
    for _ in range(12):
        a = positive(4, 3)
        p, *_ = folded(a, positive(3, 3))
        q = p.sum(0)
        u, sg = calibrated(a, q)
        nu = u**2
        for v in range(3):
            laws = np.stack([p[:, v]/q[v], sg[:, v], nu])
            ys, ws = np.log(laws[1]/nu), np.log(laws[0]/nu)
            e4, half = 0., 0.
            for signs in product([-1, 1], repeat=7):
                like = np.ones(4)
                k4, h, rate = 0., 0., 0.
                for j, sign in enumerate(signs):
                    idx = j % 2
                    post = normalise(laws*like, 1)
                    x, y = post[1:] @ coords[:, idx]
                    r = (1+eps*np.array([x, y])[:, None]*np.array([1., -1.]))/2
                    odds = r[0]/r[1]-1
                    le(abs(odds), 2/7)
                    close(r[1] @ (odds*odds), eps**2*(x-y)**2/(1-eps**2*y*y))
                    k4 += np.log(np.sum(r[0]**4/r[1]**3))
                    h -= np.log(np.sum(np.sqrt(r[0]*r[1])))
                    rate += eps**2*(x-y)**2
                    like *= (1+eps*sign*coords[:, idx])/2
                le(k4, 8*rate)
                le(rate, 8*h)
                post = normalise(laws*like, 1)
                k4 += np.log(np.sum(post[1]**4/post[2]**3))
                h -= np.log(np.sum(np.sqrt(post[1]*post[2])))
                e4 += np.sum(like*laws[0]*np.exp(4*ys-ws-k4))
                half += np.sum(like*laws[0]*np.exp(.5*ys-ws+h))
                leaves += len(like)
            error = max(error, abs(e4-1.), abs(half-1.))
            tables += 1
    le(error, 2.e-12)
    print("binary observation trees", tables, "leaves", leaves,
          "DQ52 max error %.3g" % error)




def flipped_support():
    # Make a positive outer Gram matrix invariant under the simultaneous
    # flip, keeping the two true columns asymmetric.
    rows = 0
    for _ in range(96):
        n = 5
        a, b = positive(n, 6), positive(6, 4)
        flip = np.arange(6)^1
        b = np.column_stack([b, b[flip]])
        p, *_ = folded(a, b)
        bar, ap = (p+p[:, flip])/2, (a+a[:, flip])/2
        pi, q = bar.sum(1), bar.sum(0)
        tb = bar/np.outer(pi, q)
        t = p/np.outer(p.sum(1), p.sum(0))
        le(np.sum(p*np.log(t))-np.sum(bar*np.log(tb)), np.log(2.))
        for i in range(n):
            gram = (ap*(bar[i]*tb[i]/ap[i]**2)) @ ap.T
            le(np.linalg.eigvalsh(gram)[-1], 4.)
            rows += 1
        u = ap[:, 0]/np.linalg.norm(ap[:, 0])
        nu = u**2
        sg = normalise(ap*u[:, None], 0)
        y, w = sg/nu[:, None], bar/q/nu[:, None]
        le(np.sum(bar*w/y**2, axis=1), 4*pi)
        close(sg[:, flip], sg)
        for _j in range(4):
            vel = rng.random(n)
            pre = normalise(nu*vel)
            pos = normalise(sg*vel[:, None], 0)
            residual = (2*rng.random((12, n))-1) @ (pos-pre[:, None])
            close(residual[:, flip], residual)
    print("simultaneous centre-flip row tests", rows)



if __name__ == "__main__":
    assert sys.argv[1:] in ([], ["--lean"])
    posteriors()
    fractional_rectangles()
    cycles()
    reports()
    ordinary_trace()
    limiting_examples()
    uncut_and_adaptive()
    gaussian_posterior()
    angular_tails()
    bit_tree()
    flipped_support()
    if sys.argv[1:]:
        audit()

