"""Entire 177. Independent finite checks of DE1–79. No Wilson chain is run."""
import argparse
from fractions import Fraction
from itertools import product
from math import asinh, cos, erf, erfc, exp, log, pi, sin, sqrt
import os
from pathlib import Path
import re
import subprocess

for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np

HERE = Path(__file__).resolve().parent
ERRORS = {}


def close(label, left, right, tol=2.e-10):
    left, right = np.asarray(left), np.asarray(right)
    error = float(np.max(np.abs(left-right))/max(1., np.max(np.abs(right))))
    if not error <= tol:
        raise AssertionError((label, error, left.shape, right.shape))
    ERRORS[label] = max(ERRORS.get(label, 0.), error)


def inventory():
    doc = (HERE / "README.md").read_text()
    tags = list(map(int, re.findall(r"\\tag\{DE(\d+)\}", doc)))
    assert sorted(tags) == list(range(1, 80)), tags
    for left, right in [(r"\[", r"\]"), (r"\(", r"\)")]:
        assert doc.count(left) == doc.count(right)
    for link in re.findall(r"\]\(([^ #)]+\.(?:md|lean|py))(?:#[^)]*)?\)", doc):
        assert "://" in link or (HERE / link).is_file(), link
    print("DE1–79     unique labels, delimiters, relative links")


def lean():
    core = HERE.parents[3] / "VerifiedCore"
    release = (core / "lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    libs = sorted((core / ".lake" / "packages").glob("*/.lake/build/lib/lean"))
    assert libs, "Mathlib cache missing"
    source = HERE / "Audit.lean"
    body = source.read_text()
    assert not re.search(r"\b(sorry|admit|axiom)\b", body)
    run = subprocess.run(["elan", "run", release, "lean", "-j2",
                          "-DwarningAsError=true", str(source)],
                         stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                         env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
                         cwd=HERE, text=True)
    if run.returncode:
        print(run.stdout)
        run.check_returncode()
    expected = re.findall(r"^theorem (\w+)", body, flags=re.M)
    proved = re.findall(r"'Entire177\.(\w+)' depends on axioms: \[([^\]]+)\]", run.stdout)
    proved.extend((s, "") for s in re.findall(
        r"'Entire177\.(\w+)' does not depend on any axioms", run.stdout))
    assert len(expected) >= 40 and sorted(name for name, _ in proved) == sorted(expected)
    for name, axioms in proved:
        assert not axioms or set(axioms.split(", ")) <= {
            "propext", "Quot.sound", "Classical.choice"}, (name, axioms)
    print("Lean       4.32.0", len(proved), "finite proofs, standard axioms only")


def model(m, delta, sparse):
    assert m % 2 == 0
    j = np.arange(m)
    if sparse:
        blocks = ((j[:, None]//2) == j[None, :]//2).astype(float)/2.
        b = (1.-delta**2)*((1.-delta)*np.eye(m)+delta*blocks)+delta**2/m
        y = (j//2+1)*(j % 2)
    else:
        b = (1.-delta)*np.eye(m)+delta/m
        y = j+1
    return b, (y[:, None]+y[None, :]).ravel()


def return_formula(m, delta, sparse, time):
    def c(lam):
        return .5*((1.+lam)*exp(-time*(1.-lam))+
                   (1.-lam)*exp(-time*(1.+lam)))

    if sparse:
        return 1./m+.5*c((1.-delta**2)*(1.-delta))+(.5-1./m)*c(1.-delta**2)
    return 1./m+(1.-1./m)*c(1.-delta)


def first_time(m, delta, sparse):
    hi = 1
    while return_formula(m, delta, sparse, hi) > .75:
        hi *= 2
    lo = 0
    while hi-lo > 1:
        mid = (hi+lo)//2
        if return_formula(m, delta, sparse, mid) <= .75:
            hi = mid
        else:
            lo = mid
    assert return_formula(m, delta, sparse, hi-1) > .75
    return hi


def projection(p, key):
    """Assemble individual conditional expectations from a partition."""
    matrix = np.zeros((len(p), len(p)))
    for val in np.unique(key):
        ix = np.flatnonzero(key == val)
        matrix[np.ix_(ix, ix)] = p[ix]/p[ix].sum()
    close("idempotence", matrix@matrix, matrix)
    sym = p[:, None]*matrix
    close("projector detailed balance", sym, sym.T)
    return matrix


def spectral(p, h):
    root = np.sqrt(p)
    weighted = root[:, None]*h/root[None, :]
    close("weighted self-adjoint", weighted, weighted.T)
    values, vectors = np.linalg.eigh(weighted)
    assert min(values) >= -1.e-10
    return np.maximum(values, 0.), vectors


def calculus(p, spec, f):
    x, v = spec
    root = np.sqrt(p)
    return ((v*f(x)) @ v.T)*root[None, :]/root[:, None]


def compress(b, sums, n):
    """Sum out the visible pair at each central projection independently."""
    prod = np.kron(b, b)
    size = len(sums)
    out = np.zeros_like(prod)
    rows = []
    for s in np.unique(sums):
        ix = np.flatnonzero(sums == s)
        a = prod[ix]
        q = (a/a.sum(axis=0))@a.T
        close("hidden symmetry", q, q.T)
        close("hidden rows", q.sum(axis=1), 1.)
        assert np.linalg.eigvalsh(q).min() >= -1.e-10
        power = np.linalg.matrix_power(q, n)
        layer = a.T@power@a/len(ix)
        close("conditional layer", layer.sum(axis=1), a.mean(axis=0))
        out += layer*len(ix)/size
        rows.append((s, ix, q, layer))
    close("visible stationary rows", out.sum(axis=1), 1./size)
    return out, rows


def wedge(table, m):
    j = np.arange(m*m)
    swap = (j % m)*m+j//m
    return (np.trace(table)-table[j, swap].sum())*m/(m-1)


def by_layer(m, rows):
    idx = np.arange(m*m)
    swap = idx % m*m+idx//m
    checked = 0
    for s, ix, q, table in rows:
        mass = table.sum(axis=1)
        close("layer exchange", table[swap][:, swap], table)
        assert np.linalg.eigvalsh(.5*(table+table.T)).min() > -1.e-10
        diag = np.diag(table)-table[idx, swap]
        assert min(diag) >= -1.e-10
        for k in (1, 2, 3):
            colors = np.arange(m)//k
            v = np.stack([colors[idx//m], colors[idx % m]], axis=1)
            dist = np.abs(v[:, None]-v[None, :]).max(axis=2)
            for cut in (0., .1, .5, 1., 2.):
                keep = mass*m*m >= cut
                for radius in (0., .75, 1.25):
                    qualified = keep & (dist[idx, swap] > 2*radius)
                    neighbors = keep[None, :] & (dist <= radius)
                    missed = (table*(~neighbors)).sum(axis=1)
                    den = neighbors@mass
                    loss = missed[qualified].sum()
                    assert loss <= mass[~keep].sum()+table[dist > radius].sum()+1.e-11
                    for a in np.flatnonzero(qualified):
                        u = neighbors[a].astype(float)-neighbors[swap[a]]
                        assert not (neighbors[a] & neighbors[swap[a]]).any()
                        signal = (table[a]-table[swap[a]])@u
                        assert signal >= 2*(mass[a]-2*missed[a])-1.e-10
                        assert u@table@u <= 2*den[a]+1.e-10
                        assert 2*diag[a]*(u@table@u) >= signal**2-1.e-10
                        assert diag[a]*den[a] >= max(0., mass[a]-2*missed[a])**2-1.e-10
                        assert diag[a] >= mass[a]**2/den[a]-4*missed[a]-1.e-10
                    if qualified.any():
                        assert (mass[qualified]**2/den[qualified]).sum() >= (
                            mass[qualified].sum()**2/neighbors[qualified].sum(axis=0).max()
                            -1.e-10)
                    checked += 1
    return checked


def orientation_guard():
    """Without the orientation condition a genuine swap cancels all retention."""
    m = 4
    j = np.arange(m*m)
    swap = j % m*m+j//m
    table = (np.eye(m*m)+np.eye(m*m)[swap])/(2*m*m)
    close("swap penalty", wedge(table, m), 0.)
    assert np.trace(table) > .5 and min(np.linalg.eigvalsh(table)) >= -1.e-12
    # The combined ordering feature resolves the same unsigned alternatives.
    near = (j//m != j % m)
    assert near.sum() == m*(m-1)
    return float(np.trace(table))


def full_projection_check(sparse):
    m, delta = 4, .125
    b, sums = model(m, delta, sparse)
    n = first_time(m, delta, sparse)
    j, r = np.indices((m, m)).reshape(2, -1)
    p = b.ravel()/m
    k1, p1 = projection(p, j), projection(p, r)
    h = 2*np.eye(m*m)-k1-p1
    spec = spectral(p, h)
    for t in (.2, 1., n-1, n, 3*n):
        heat = calculus(p, spec, lambda x: np.exp(-t*x))
        observed = np.sum((p[:, None]*heat)*(r[:, None] == r[None, :]))
        close("DE40 direct", observed, return_formula(m, delta, sparse, t))
    p2 = np.outer(p, p).ravel()
    ids = np.arange(len(p2)).reshape(m*m, m*m)
    hidden = (j[:, None]*m+j[None, :]).ravel()
    visible = (r[:, None]*m+r[None, :]).ravel()
    kk = projection(p2, hidden)
    pd = projection(p2, visible*(sums.max()+1)+sums[hidden])
    close("product angular", kk, np.kron(k1, k1))
    t = kk@pd@kk
    close("pair conservation", t@sums[hidden], sums[hidden])
    close("hidden mean", t.sum(axis=1), 1.)
    assert np.max(np.abs(kk@pd-pd@kk)) > .001
    full_t = np.linalg.matrix_power(t, n)
    visible_ind = np.eye(m*m)[visible]
    direct = visible_ind.T@(p2[:, None]*full_t)@visible_ind
    compressed, rows = compress(b, sums, n)
    close("explicit against compression", direct, compressed)
    root = np.sqrt(p2)
    actual = root[:, None]*full_t/root[None, :]
    assert np.linalg.eigvalsh(actual).min() >= -1.e-10
    heat = calculus(p, spec, lambda x: np.exp(-n*x))
    ref = np.kron(heat, heat)
    weighted = root[:, None]*ref/root[None, :]
    eye = np.eye(len(p2))
    assert min(np.linalg.eigvalsh(6*(eye-weighted)-(eye-actual))) >= -1.e-9
    # DE39 on the *whole* visible difference subspace.
    read = np.eye(m)[r]
    diff = read[ids.ravel()//(m*m)]-read[ids.ravel() % (m*m)]
    left = diff.T@(p2[:, None]*((eye-t)@diff))
    right = read.T@(p[:, None]*(h@read))
    assert np.linalg.eigvalsh(left-2*right).min() >= -1.e-10
    assert np.linalg.eigvalsh(20*right-left).min() >= -1.e-10
    if not sparse:
        # DE44 includes all single-state functions, not just visible rows.
        lift = np.eye(m*m)[ids.ravel()//(m*m)]-np.eye(m*m)[ids.ravel() % (m*m)]
        form = lift.T@(p2[:, None]*((eye-t)@lift))
        energy = p[:, None]*h
        assert np.linalg.eigvalsh(form-.01*energy).min() >= -1.e-10
        assert np.linalg.eigvalsh(20.*energy-form).min() >= -1.e-10
    direct_wedge = 0.
    for a in range(m):
        for z in range(a+1, m):
            vec = (visible_ind[:, a*m+z]-visible_ind[:, z*m+a])*m/sqrt(2.)
            direct_wedge += vec@(p2*(full_t@vec))
    close("ordered retention", direct_wedge*2./(m*(m-1)), wedge(compressed, m))
    return by_layer(m, rows), (p2, kk, pd, hidden, visible)


def asymptotic_models():
    tests = 0
    observed = []
    for m in (4, 6, 8, 12, 16, 24):
        delta = 1./(10*m)
        for sparse in (False, True):
            b, sums = model(m, delta, sparse)
            n = first_time(m, delta, sparse)
            table, rows = compress(b, sums, n)
            clock = log(2.) if sparse else -log(1.-.25/(1.-1./m))
            assert abs(n*delta-clock) <= 3*delta
            gamma = wedge(table, m)
            assert -1.e-10 <= gamma <= 1.+1.e-10
            changed = 1.-np.trace(table)
            if sparse:
                assert changed <= 2./m+2*(3*n+1)*delta**2+4*delta
                assert 1.-gamma <= 2*m*changed/(m-1)+1.e-10
            else:
                for _, ix, q, _ in rows:
                    assert np.min(q) >= delta/(4*m)-1.e-12
                    if len(ix) >= m/2:
                        qt = np.linalg.matrix_power(q, n)
                        assert ((1.-np.trace(qt)/len(ix)) >=
                                (1.-(1.-delta/8)**n)*(1.-1./len(ix))-1.e-10)
                altered_balanced = table[(sums[:, None] == sums[None, :]) &
                                         (~np.eye(m*m, dtype=bool))].sum()
                assert changed-altered_balanced <= 4*delta+1.e-10
                stay = return_formula(m, delta, False, n)
                coarse = np.full((m, m), (1.-stay)/(m-1))
                np.fill_diagonal(coarse, stay)
                independent = np.kron(coarse, coarse)/(m*m)
                equal = (sums[:, None] == sums[None, :]) & (~np.eye(m*m, dtype=bool))
                assert independent[equal].sum() <= 1./m
                if m >= 16:
                    assert altered_balanced > 3*independent[equal].sum()
            tests += 1
            if m == 24:
                observed.append((sparse, n, round(1.-gamma, 7)))
    print("DE38–43   ", tests, "finite projection pairs, M=24 (sparse, m_A, 1-Gamma)", observed)


def oriented_integrals(data):
    """Use a full intermediate sample and a non-exact discrete 1-form."""
    p, kk, pd, hidden, visible = data
    n = len(p)
    f = np.cos(np.arange(n)*.519)
    psi = (.75+.25*np.sin(np.arange(n)*.274))
    line = (f[None, :]-f[:, None])*(psi[None, :]+psi[:, None])/2
    assert np.max(abs(line[:, 0, None]+line[0, None, :]-line)) > .02
    cases = []
    for a, b in [(kk, kk), (pd, projection(p, visible))]:
        # B supplies the full redraw given exterior only.
        # For each fixed start and each end in the same B-fibre, integrate
        # line(start, mid)+line(mid, end) over mid.
        midpoint = np.sum(line*b, axis=1)
        mean = midpoint[:, None]+b@line
        second = (np.sum((line**2)*b, axis=1)[:, None]+b@(line**2)
                  +2.*(b*line)@line)
        close("arc reversal", (a>0)*(mean+mean.T), np.zeros_like(mean))
        close("arc square reversal", (a>0)*(second-second.T), np.zeros_like(mean))
        assert min((second-mean**2)[a>0]) > -1.e-10
        ctr = np.sum(a*mean, axis=1)
        close("backward mean", a@ctr, 0.)
        forward = mean-ctr[:, None]
        ff = second-2*ctr[:, None]*mean+ctr[:, None]**2
        close("forward mean", (a*forward).sum(axis=1), 0.)
        cases.append((a, [(a*mean, a*second),
                          (a*forward, a*ff),
                          (a*ctr[:, None], a*ctr[:, None]**2)]))
    seq = [cases[i] for i in [0, 1, 0, 1, 0, 1, 0, 1, 0]]
    count = 0
    for left in range(len(seq)):
        first = [np.zeros(n) for _ in range(3)]
        second = [np.zeros(n) for _ in range(3)]
        diag = np.zeros(3)
        for step, matrices in seq[left:]:
            for i, (j, jj) in enumerate(matrices):
                second[i] = second[i]@step+2*first[i]@j+p@jj
                first[i] = first[i]@step+p@j
                diag[i] += p@jj.sum(axis=1)
            close("arc split", first[0], first[1]+first[2])
            close("martingale increment cost", diag[0], diag[1]+diag[2])
            close("forward variance", second[1].sum(), diag[1])
            close("reverse variance", second[2].sum(), diag[2])
            assert second[0].sum() <= 2*diag[0]+1.e-9
            count += 1
    return count


def posterior_tests():
    """A nonuniform reversible graph. No stationary labels are assumed Markov."""
    n = 22
    idx = np.arange(n)
    p = 2.+np.sin(.91*idx)
    p /= p.sum()
    c = np.zeros((n, n))
    for i in idx:
        c[i, (i+1) % n] = (.3+np.sin(.7*i)**2)/n
        c[i, (i+3) % n] = (.15+.1*np.cos(.8*i))/n
    c += c.T.copy()
    h = (np.diag(c.sum(axis=1))-c)/p[:, None]
    spec = spectral(p, h)
    f = np.eye(9)[np.array([0, 0, 4, 1, 7, 1, 1, 2, 3, 8, 2,
                            4, 7, 3, 0, 2, 7, 8, 6, 4, 4, 5])]
    label = np.argmax(f, axis=1)
    one = np.ones(n)
    for m in (.027, .71, 6.5):
        g = np.eye(n)+m*h
        r = np.linalg.inv(g)
        u = r@f
        close("resolvent simplex", u.sum(axis=1), one)
        assert u.min() >= -1.e-12
        w = f.T@(p[:, None]*u)
        w2 = u.T@(p[:, None]*u)
        close("second posterior table", w2, f.T@(p[:, None]*(r@r@f)))
        # The graph depends only on the actual time m.
        semi = lambda s: calculus(p, spec, lambda x: np.exp(-s*x))
        w0 = f.T@(p[:, None]*(semi(m)@f))
        for tau in (.0001, .002, .015):
            rel = (w0 >= tau) | np.eye(f.shape[1], dtype=bool)
            compose = rel@rel
            d = int(rel.sum(axis=1).max())
            eta = w0[~rel].sum()
            for rt in (0., .15, .3789, 1., 1.6, 2.):
                a = semi(rt*m/2.)@f
                b = semi((1.-rt/2.)*m)@f
                triples = np.einsum("x,xi,xj,xk->ijk", p, a, a, b)
                target = f.T@(p[:, None]*(semi(rt*m)@f))
                close("three branches normal", triples.sum(axis=2), target)
                close("branch anchor left", triples.sum(axis=1), w0)
                close("branch anchor right", triples.sum(axis=0), w0)
                assert target[~compose].sum() <= 2.*eta+1.e-10
            v = u@(~rel).astype(float)
            small = np.minimum(u, v)
            close("outside via complement", v, 1.-u@rel.astype(float))
            assert (g@small).min() >= -1.e-10
            assert (np.sum(p[:, None]*small*(g@small))
                    <= p@small.sum(axis=1)+1.e-10)
            for theta in (.001, .06, .13, .35):
                tail = np.minimum(u, theta).sum(axis=1)
                assert p@tail <= d*theta+w[~rel].sum()+1.e-10
                assert min(g@tail) >= -1.e-10
                assert p@(tail*(g@tail)) <= p@tail+1.e-10
                assert p@small.sum(axis=1) <= p@tail+w2[~rel].sum()/theta+1.e-10
                assert np.sum(p[:, None]*((u>theta) & ~rel[label])) <= (
                    w[~rel].sum()/theta+1.e-10)
        # A posterior event can depend on the rest of the state.
        for shift in range(6):
            assigned = ((idx+shift) % 5 < 2)
            event = f*assigned[:, None]
            compare_at_lengths(p, spec, m, event, f*(~assigned[:, None]))
    return 3*3*6, 3*3*4, 3*6*9


def compare_at_lengths(p, spec, m, f, g):
    routes = [(a, b) for a, b in product(range(f.shape[1]), repeat=2)
              if (7*a+5*b) % 4 == 0]
    left = np.column_stack([f[:, a] for a, _ in routes])
    right = np.column_stack([g[:, b] for _, b in routes])
    norm2 = lambda v: float(np.sum(p[:, None]*v*v))
    cost = norm2(left)+norm2(right)
    semi = lambda t: calculus(p, spec, lambda x: np.exp(-t*x))
    for fraction in np.linspace(.15, .95, 9):
        t = fraction*m
        a, b = semi(t/2)@left, semi(t/2)@right
        h = np.minimum(a, b)
        w = np.sum(p[:, None]*a*b)
        assert w > 0
        assert norm2(h)*cost >= w**2-1.e-11
        x, v = spec
        e = np.sum(x[:, None]*(v.T@(np.sqrt(p)[:, None]*h))**2)
        assert e*t <= cost+1.e-10
        final = float(np.sum(p[:, None]*left*(semi(m)@right)))
        lower = float(np.sum(p[:, None]*h*(semi(m-t)@h)))
        assert final+1.e-10 >= lower >= norm2(h)*exp(-(m-t)*e/norm2(h))-1.e-10
        assert final >= w*w/cost*exp(-(1./fraction)*(cost/w)**2)-1.e-10


def periodic_log_test():
    x = np.arange(8192)*2*pi/8192
    count = 0
    for n, s, eta in product((1, 4, 19), (.01, .5, 2.4), (1.e-11, .01)):
        src = .5+.35*np.cos(n*x)+.15*np.sin(2*n*x)
        u = .5+.35*np.cos(n*x)/(1.+s*n*n)+.15*np.sin(2*n*x)/(1.+4*s*n*n)
        grad = -.35*n*np.sin(n*x)/(1.+s*n*n)+.3*n*np.cos(2*n*x)/(1.+4*s*n*n)
        for k in (1, 4, 11):
            psi = .5+.4*np.cos(k*x)
            dpsi = -.4*k*np.sin(k*x)
            loggrad = grad/(u+eta)
            src_mass = np.mean(src*psi**2/(u+eta))
            cost = np.mean(psi**2*loggrad**2)
            close("log integration by parts", src_mass+s*cost,
                  np.mean(u*psi**2/(u+eta)+2*s*psi*dpsi*loggrad))
            assert src_mass+s*cost/2 <= np.mean(psi**2)+2*s*np.mean(dpsi**2)
            count += 1
    return count


def radial_checks():
    """Integrate both angular tails separately and invert the Maxwell CDF."""
    nodes, weights = np.polynomial.legendre.leggauss(164)
    def gtail(radius):
        return erfc(radius/sqrt(2.))+sqrt(2./pi)*radius*exp(-radius**2/2.)

    def gcdf(radius):
        return erf(radius/sqrt(2.))-sqrt(2./pi)*radius*exp(-radius**2/2.)

    def mass(lo, hi):
        theta = .5*(lo+hi+(hi-lo)*nodes)
        return .5*(hi-lo)*(weights@(np.sin(theta)**2*np.exp(-2.*a*np.sin(.5*theta)**2)))

    def radius(t):
        lc = mass(0., t)/normal
        rc = mass(t, pi)/normal
        close("angular CDF tails", lc+rc, 1.)
        left, right = 0., 45.
        for _ in range(74):
            center = .5*(left+right)
            too_small = gcdf(center) < lc if lc < .5 else gtail(center) > rc
            if too_small:
                left = center
            else:
                right = center
        r = .5*(left+right)
        if lc < .5:
            close("Maxwell lower inversion", gcdf(r)/lc, 1., 5.e-9)
        else:
            close("Maxwell upper inversion", gtail(r)/rc, 1., 5.e-9)
        return r

    count = 0
    max_front, max_back = 0., 0.
    for a in (0., .02, .2, .7, 1., 5., 15., 60., 180.):
        normal = mass(0., pi)
        assert .3 <= normal*(1.+a)**1.5 <= 5.
        for t in np.linspace(.03, pi-.001, 81):
            r = radius(t)
            density = sin(t)**2*exp(-a*(1.-cos(t)))/normal
            dr = sqrt(2/pi)*r*r*exp(-r*r/2.)/density
            h = min(3.e-4, .004*min(t, pi-t))
            f0 = (radius(t+h)-radius(t-h))/(2*h)
            f1 = (radius(t+h/2)-radius(t-h/2))/h
            inv_slope = (4*f1-f0)/3.
            close("radial derivative", dr*inv_slope, 1., 2.e-7)
            cost = max(dr, sin(t)/r)**2
            if t <= pi/2.:
                max_front = max(max_front, cost*(1.+a))
            else:
                max_back = max(max_back, cost/(1.+a))
            count += 1
    assert max_front < 20. and max_back < 20.
    # Covariance of the current and tangent at every Gaussian rotation.
    for angle in np.arange(97)*pi/192:
        q = np.array([[cos(angle), sin(angle)], [-sin(angle), cos(angle)]])
        close("rotated batch independence", q@q.T, np.eye(2))
    print(f"DE13–17    {count} quantiles, largest normalized costs "
          f"{max_front:.7g}, {max_back:.7g}")


def qmul(x, y):
    x, y = np.broadcast_arrays(x, y)
    return np.concatenate((x[..., :1]*y[..., :1]-
                           np.sum(x[..., 1:]*y[..., 1:], axis=-1, keepdims=True),
                           x[..., :1]*y[..., 1:]+y[..., :1]*x[..., 1:]
                           + np.cross(x[..., 1:], y[..., 1:])), axis=-1)


def inv(x):
    return x*np.array([1., -1., -1., -1.])


def wilson():
    """Check the actual six staples and conditional sum at deterministic links."""
    L = 8
    V = L**4
    sites = np.arange(V).reshape((L,)*4)
    nxt = np.stack([np.roll(sites, -1, axis=a).ravel() for a in range(4)])
    prev = np.stack([np.roll(sites, 1, axis=a).ravel() for a in range(4)])
    def make(phase):
        t = np.arange(V*16).reshape(V, 4, 4)
        data = np.cos(.0081*t+phase)+.3*np.sin(.1315*t+.9*phase)
        return data/np.linalg.norm(data, axis=2, keepdims=True)

    def action(links):
        values = []
        for a in range(4):
            for b in range(a):
                u = qmul(links[:, a], links[nxt[a], b])
                v = qmul(links[:, b], links[nxt[b], a])
                values.append(1.-np.sum(u*v, axis=1))
        assert np.array(values).size == 6*V
        return np.sum(values)

    def local(links, x, a):
        # Three-edge paths from x to x+a, in both directions for each b.
        mids = []
        for b in range(4):
            if b == a:
                continue
            y = prev[b, x]
            mids.extend([qmul(qmul(links[x, b], links[nxt[b, x], a]),
                              inv(links[nxt[a, x], b])),
                         qmul(qmul(inv(links[y, b]), links[y, a]), links[nxt[a, y], b])])
        assert len(mids) == 6
        return np.sum(mids, axis=0)

    left, right = make(.3), make(.9)
    ll, rr = action(left), action(right)
    for row in range(12):
        x, a = (row*237+17) % V, row % 4
        xs = [left, right]
        st = [local(obj, x, a) for obj in xs]
        rad = np.array([np.linalg.norm(z) for z in st])
        pos = np.array([s@obj[x, a] for obj, s in zip(xs, st)])
        jump = .37*min(rad[0]-pos[0], rad[1]+pos[1])
        assert jump > 1.e-8
        moved = []
        for i, obj in enumerate(xs):
            n = st[i]/rad[i]
            v = obj[x, a]-pos[i]*n/rad[i]
            v /= np.linalg.norm(v)
            z = (pos[i]+(1-2*i)*jump)/rad[i]
            new = obj.copy()
            new[x, a] = n*z+v*sqrt(1.-z*z)
            close("SU2 norm", new[x, a]@new[x, a], 1.)
            close("staples exterior", local(new, x, a), st[i])
            actual = action(new)
            close("single Wilson change", actual-[ll, rr][i], (2*i-1)*jump, 3.e-9)
            moved.append(actual)
        close("pair Wilson sum", sum(moved), ll+rr)
    print("DE2,13     8^4 deterministic noncommuting fields, 24576 faces, 12 paired moves")


def colored_checks():
    count = 0
    for s in (Fraction(1, 4), Fraction(1), Fraction(3)):
        for i, j in product(range(-28, 29), repeat=2):
            x, y = Fraction(i, 23), Fraction(j, 23)
            a, b = x//(s/8), y//(s/8)
            if abs(x-y) <= s/8:
                assert abs(a-b) <= 1
            if abs(x-y) > s/2:
                assert a not in {b-1, b, b+1}
            count += 1
    # Exact color contrast under heat on a separate circle. The square wave
    # has only odd harmonics. The leftover is bounded by its total L2 mass.
    for m in (.125, 1., 10.):
        errors = []
        for bit in range(6):
            corr = sum(8./(pi*k)**2*exp(-m*(2**bit*k)**2) for k in range(1, 160, 2))
            assert -1.e-15 <= corr <= exp(-m*(2**bit)**2)+1.e-15
            errors.append(corr/4.)
        assert errors[-1] < 1.e-10
    print("DE35–37   ", count, "exact grid comparisons, 18 circle heat contrasts")


def controls():
    # One compact direction and all twists of a flat lattice direction.
    for n in (8, 32, 128):
        f = .017
        assert abs(cos(pi/2)) < 1.e-15
        close("compact twist", cos(f-f), 1.)
        assert abs(sin(n*f)) > .1
    count = 0
    for n in (16, 64, 256, 1024, 4096):
        jj = np.arange(n)
        for ratio in (1, 2, 4, 16, 64, 128):
            N = n*ratio
            d = 4.*sin(pi/N)**2
            e = 2.*n*asinh(sin(pi/N))
            h2 = 2.*n*n*d
            weight = (1.+np.cos(pi*jj/2))/(d+4*np.sin(pi*jj/n)**2)
            r = weight[0]/weight.sum()
            assert 0 < r < 1 and e < 32 and 2*e < 32
            if n == 4096:
                close("Maxwell square and long", e*ratio, 2*pi, 3.e-7)
                close("auxiliary pairs", h2*ratio**2, 8*pi*pi, 3.e-7)
            if ratio == 1:
                assert r <= 2./3+1.e-10
            assert 1.-r**2 < 10./ratio**2
            count += 1
    assert Fraction(2, 40) == Fraction(1, 20)
    k = [1.+3.*exp(-t/2.) for t in (1., 2., 3.)]
    assert k[0]*k[2] > k[1]**2
    assert 1./2**12 < .001 and (8./2**18 < 8./2**16)
    for n in (16, 64, 256):
        for k in (2*pi/n, pi/2.):
            t = k*np.arange(n)
            close("paired modes", np.sin(t)**2+np.cos(t)**2, 1.)
        close("UV pair", 8*sin(pi/4)**2, 4.)
        assert 1./log(n) > 4.*sin(pi/n)**2
    print("controls   compact U(1),", count, "Maxwell shapes, conformal, thermal and UV")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--lean", action="store_true")
    args = parser.parse_args()
    inventory()
    wilson()
    angles = orientation_guard()
    count, d = full_projection_check(False)
    more, s = full_projection_check(True)
    print(f"DE3–10     {count+more} layer truncations, wrong unsigned trace {angles:.6g}")
    radial_checks()
    print("DE20      ", oriented_integrals(d)+oriented_integrals(s),
          "noncommuting projection intervals")
    clocks, tails, compare = posterior_tests()
    print(f"DE22–34    {clocks} anchor triples, {tails} cutoffs, {compare} time lifts, "
          f"{periodic_log_test()} weighted log tests")
    colored_checks()
    asymptotic_models()
    ladder_tests()
    resistance_tests()
    spherical_tests()
    endpoint_binomial()
    controls()
    limits = [ERRORS.pop(k) for k in ("Maxwell square and long", "auxiliary pairs")]
    print(f"limits     Maxwell finite-to-limit relative differences up to {max(limits):.3g}")
    worst = max(ERRORS, key=ERRORS.get)
    print(f"numeric    largest scaled residual {ERRORS[worst]:.3g} ({worst})")
    if args.lean:
        lean()
    print("PASS       finite checks only, no Wilson runs or continuum inference")


def ladder_return(N, delta, t):
    """Spectral clock from DE47, with the full g-sector on the same clock."""
    a = 1.-delta**2
    x = sqrt(1.-delta)
    hi, lo = (1.+x)/2., (1.-x)/2.
    alpha = (1.-delta/2.-lo)/(hi-lo)
    def c(r):
        return .5*((1.+r)*exp(-t*(1.-r))+(1.-r)*exp(-t*(1.+r)))

    def sector(r):
        return (c(r)+alpha*c(sqrt(hi)*r)+(1.-alpha)*c(sqrt(lo)*r))/2.
    return sector(1.)/N+(1.-1./N)*sector(a)


def ladder_pair(N, delta):
    """Hidden J transfer in every sum layer and an independent visible table."""
    w = np.array([(1.-delta)/2, delta/2, delta/2, (1.-delta)/2])
    # x is the hidden J and r is the visible edge.
    joint = np.zeros((5, 4))
    for r in range(4):
        joint[r:r+2, r] = w[r]/2.
    p = joint.sum(axis=1)
    tags = joint/p[:, None]
    f = np.eye(2)[np.arange(4)//2]
    b = (1.-delta**2)*np.eye(N)+delta**2/N
    hp = np.kron(p, p)
    sums = (np.arange(5)[:, None]+np.arange(5)[None, :]).ravel()
    link = np.kron(tags, tags)
    hread = np.kron(tags@f, tags@f)
    layers = []
    for d in range(9):
        ix = np.flatnonzero(sums == d)
        weighted = hp[ix, None]*link[ix]
        val = weighted.sum(axis=0)
        active = val > 0
        t = link[ix][:, active]@(weighted[:, active]/val[active]).T
        assert np.max(np.abs(np.triu(t, 2))) < 1.e-13
        close("layer nearest neighbour rows", t.sum(axis=1), 1.)
        for j, value in enumerate(ix[:-1]):
            r = value//5
            other = d-1-r
            assert 0 <= other < 4
            flow = hp[value]*t[j, j+1]
            close("gate flow", flow, w[r]*w[other]/8.)
            assert flow >= delta**2/32.-1.e-13
        spectral_values, _ = spectral(hp[ix], t)
        if len(ix) > 1:
            assert spectral_values[-2] <= 1.-delta**2/128.+1.e-12
        layers.append((ix, t))
    def gamma(n):
        end = np.zeros((4, 4))
        for ix, t in layers:
            mat = hp[ix, None]*np.linalg.matrix_power(t, n)
            end += hread[ix].T@mat@hread[ix]
        close("ladder stationary ends", end.sum(axis=1), .25, 5.e-8)
        # Separate hidden group transitions before the ordered swap subtraction.
        group_lambda = (1.-delta**2)**(2*n+2)
        stay_group = group_lambda+(1.-group_lambda)/N
        reverse_group = (1.+(N-1)*group_lambda**2)/N**2
        swap = end[np.arange(4), [0, 2, 1, 3]].sum()
        return (np.trace(end)*stay_group**2-swap*reverse_group)*2*N/(2*N-1)
    return gamma


def ladder_direct(N, delta):
    # Explicitly form all single-state and double-state fibre partitions.
    # No eigenvalue or compressed position kernel is used to form them.
    r, bit, g, h = np.indices((4, 2, N, N)).reshape(4, -1)
    j = r+bit
    width = len(j)
    w = np.array([(1.-delta)/2, delta/2, delta/2, (1.-delta)/2])
    b = (1.-delta**2)*np.eye(N)+delta**2/N
    p = .5*w[r]*b[g, h]/N
    first = j*N+h
    second = r*N+g
    read = (r//2)*N+g
    k = projection(p, first)
    pc = projection(p, second)
    H = 2*np.eye(width)-k-pc
    spec = spectral(p, H)
    for t in (1., .5/delta, 3./delta, 10./delta):
        heat = calculus(p, spec, lambda x: np.exp(-t*x))
        actual = ((p[:, None]*heat)*(read[:, None] == read[None, :])).sum()
        close("odd two-clock sector", actual, ladder_return(N, delta, t))
    i, z = np.indices((width, width)).reshape(2, -1)
    sums = j[i]+j[z]
    m = p[i]*p[z]
    central = (second[i]*(4*N)+second[z])*9+sums
    group = first[i]*(5*N)+first[z]
    f = np.eye(width)[i]-np.eye(width)[z]
    a = np.eye(2*N)[read]
    vis = np.eye((2*N)**2)[read[i]*(2*N)+read[z]]
    def refresh(key, v):
        out = np.empty_like(v)
        for label in np.unique(key):
            ix = np.flatnonzero(key == label)
            out[ix] = (m[ix]@v[ix])/m[ix].sum()
        return out

    # Compute the quadratic forms for all f at once, including hidden h.
    central_loss = f.T@(m[:, None]*(f-refresh(central, f)))
    one_loss = p[:, None]*(np.eye(width)-pc)
    assert np.linalg.eigvalsh(central_loss-one_loss).min() > -1.e-11
    assert np.linalg.eigvalsh(2.*one_loss-central_loss).min() > -1.e-11
    kkf = refresh(group, f)
    first_loss = f.T@(m[:, None]*(f-refresh(group, refresh(central, kkf))))
    assert np.linalg.eigvalsh(first_loss-.25*p[:, None]*H).min() > -1.e-10
    # Exact formula for the central form from differences in each four-cell.
    d = np.zeros_like(np.eye(width))
    delta_rows = []
    weights = []
    for r0, g0 in product(range(4), range(N)):
        gap = np.zeros(width)
        for bit0 in (0, 1):
            ix = np.flatnonzero((r == r0) & (g == g0) & (bit == bit0))
            avg = p[ix]/p[ix].sum()
            d[np.ix_(ix, ix)] = np.diag(p[ix])-np.outer(p[ix], avg)
            gap[ix] = (2*bit0-1)*avg
        delta_rows.append(gap)
        weights.append(w[r0]/N)
    delta_mat = np.array(delta_rows)
    weights = np.array(weights)
    sq = delta_mat.T@(weights[:, None]*delta_mat)
    avg = weights@delta_mat
    close("conditional bit formula", 2*d+.25*(sq+np.outer(avg, avg)), central_loss)
    close("single bit formula", d+.25*sq, one_loss)
    close("visible uniform", p@a, 1./(2*N))
    direct = vis.copy()
    gamma = ladder_pair(N, delta)
    for n in range(1, 10):
        direct = refresh(group, refresh(central, refresh(group, direct)))
        joint = vis.T@(m[:, None]*direct)
        close("ladder conditional pair", wedge(joint, 2*N), gamma(n))
    return len(m)


def ladder_tests():
    states = ladder_direct(2, .072)
    records = []
    for N in (2, 4, 8, 16, 32, 64, 128, 256, 512, 1024):
        delta = 1./(4*N)
        gamma = ladder_pair(N, delta)
        def first_before(test):
            a, b = 0, 1
            while not test(b):
                a, b = b, b*2
            while b-a > 1:
                mid = (a+b)//2
                if test(mid):
                    b = mid
                else:
                    a = mid
            return b
        n = first_before(lambda t: ladder_return(N, delta, t) <= .75)
        m = first_before(lambda t: gamma(t) <= .5)
        assert gamma(m) <= .5 < gamma(m-1)
        assert gamma(n) <= (1.-delta**2/128.)**n+1.e-10
        assert 1.-gamma(n) <= 20*(delta+n*delta**2)
        if records:
            assert records[-1][3] < n*delta < 8*log(2.)
        if N == 1024:
            assert abs(n*delta-8*log(2.)) < .05
        assert .02 < m*delta**2 < 2.
        records.append((N, n, m, round(n*delta, 6), round(m*delta**2, 6)))
    print(f"DE44–51    {states} full pair states, {len(records)*9} total-action layers, "
          f"(N,m_A,half,scaled clocks) {records[-1]}")


def exact_resistance(centers):
    # Unit-bin densities supported on [0, length]. For s=k+theta, a bin in
    # y splits in lengths theta, 1-theta. The integrated off-band charges
    # are affine in theta on each cell. We integrate those charges exactly.
    length = centers[-1]+3
    off = [all(i < a-1 or i >= a+1 for a in centers) for i in range(length)]
    mass = [(1+i % 4) if off[i] else 4096 for i in range(length)]
    z = [1+(3*i) % 5 for i in range(length)]
    total = sum(mass)
    outer = sum(x for x, keep in zip(mass, off) if keep)
    weighted = sum(x*b*b for x, b, keep in zip(mass, z, off) if keep)
    cost = np.zeros(2, dtype=object)
    comparisons = 0
    gaps = list(zip(centers, centers[1:]))
    d = min(b-a for a, b in gaps)
    assert d >= 16
    for k, twelfths in product(range(2*length), (1, 3, 6, 9, 11)):
        for a, b in gaps:
            charge = [0, 0]
            resistance = [Fraction(0), Fraction(0)]
            disconnected = False
            retained = 0
            for i, j in product(range(a, b), (0, 1)):
                width = twelfths if j == 0 else 12-twelfths
                other = k-i-j
                if not off[i]:
                    continue
                valid = 0 <= other < length
                if not valid or off[other]:
                    retained += width
                if not valid:
                    disconnected = True
                    continue
                first = mass[i]*mass[other]
                both = first*(z[i]+z[other])**2
                for l, w in enumerate((first, both)):
                    resistance[l] += Fraction(width, w)
                    if off[other]:
                        charge[l] += width*w
            assert retained >= 6*(b-a)
            for l in (0, 1):
                if not disconnected:
                    assert resistance[l]*charge[l] >= retained**2
                cost[l] += Fraction(charge[l], 12*5)
                comparisons += 1
    assert 0 < cost[0] <= outer**2 < total**2
    assert cost[1] <= 4*outer*weighted
    return comparisons


def angle_nodes(n):
    nodes, weights = np.polynomial.legendre.leggauss(n)
    phi = .5*pi*(nodes+1.)
    return .5*(1.-np.cos(phi)), (.25*pi)*weights*np.sin(phi)


def conditional_pair(a, b, t, nodes):
    lo, hi = max(0., t-2*b), min(2*a, t)
    assert lo < hi and hi-lo <= t
    x, w = nodes
    v = lo+(hi-lo)*x
    density = np.sqrt(v*(2*a-v)*(t-v)*(2*b-t+v))
    weights = density*w
    weights /= weights.sum()
    # Check unimodality independently using sample differences and log curvature.
    mid = np.argmax(density)
    assert np.all(np.diff(density[:mid+1]) >= 0)
    assert np.all(np.diff(density[mid:]) <= 0)
    assert np.all(np.diff(np.diff(np.log(density))/np.diff(v)) < 0)
    f = np.stack([v, np.cos(v), np.sin(v), np.sqrt(1.+v)], axis=1)
    df = np.stack([v*0+1, -np.sin(v), np.cos(v), .5/np.sqrt(1.+v)], axis=1)
    mean = weights@f
    var = (f-mean).T@(weights[:, None]*(f-mean))
    energy = df.T@(weights[:, None]*df)
    assert np.linalg.eigvalsh(t*t*energy-var).min() >= -1.e-9
    return v, weights


def resistance_tests():
    cases = ((2, 18, 34), (2, 23, 52, 70), (4, 21, 37, 84, 100))
    comp = sum(map(exact_resistance, cases))
    nodes = angle_nodes(64)
    batches = []
    for a, b in product((.12, 2.5, 5., 18.), repeat=2):
        for c in (.008, .17, .5, .81, .992):
            t = 2.*c*(a+b)
            v, w = conditional_pair(a, b, t, nodes)
            batches.append((t, v, w))
    for (t, v, w), (s, u, z) in zip(batches, batches[::-1]):
        y = v[:, None]+u[None, :]
        f = np.sin(2.*y)+np.cos(.1*y)
        der = 2.*np.cos(2.*y)-.1*np.sin(.1*y)
        avg = w@f@z
        loss = w@((f-avg)**2)@z
        first = w@((f-w@f)**2)@z
        second = w@((f-(f@z)[:, None])**2)@z
        assert loss <= first+second+1.e-12
        assert first+second <= (t*t+s*s)*(w@(der**2)@z)+1.e-10
    print(f"DE52–63    {comp} exact weighted collar comparisons, "
          f"{len(batches)} products of two conditional pairs")


def q_sphere(a, x):
    return np.exp(-x)*np.sqrt(np.maximum(0., x*(2.*a-x)))


def true_radial_clock(m, d, delta, a):
    # Integrate K given Y exactly up to quadrature under the continuous tilted
    # spherical law. P K P on R has the same odd/even projector identity as DE47.
    assert d % 2 and d >= 64*a and m % 4 == 0
    size = d*m
    r = np.arange(size)
    at = r % d == d//2
    probability = np.where(at, (1.-delta)/m, delta/(m*(d-1.)))
    x, wx = angle_nodes(22)
    radial = q_sphere(a, np.arange(2*a)[:, None]+x)
    radial /= np.sum(radial@wx)
    close("tilt normalization", radial.sum(axis=0)@wx, 1.)
    gram = np.zeros((size, size))
    root = np.sqrt(probability)
    for k in range(size+2*a-1):
        lo = max(k-2*a+1, 0)
        hi = min(k+1, size)
        q = radial[k-hi+1:k-lo+1][::-1]
        marginal = probability[lo:hi]@q
        assert np.min(marginal) > 0.
        y = root[lo:hi, None]*q
        gram[lo:hi, lo:hi] += (y*(wx/marginal))@y.T
    close("PKP spherical invariant", gram@root, root)
    assert np.max(np.abs(gram-gram.T)) < 1.e-12
    # DE67 as a quadratic form, all directions. The local overlap lower bound
    # comes from integrating a common density floor on [1.25,1.75].
    low = min(q_sphere(a, np.array([.25, .75, 1.25, 1.75])))
    low /= (q_sphere(a, np.arange(2*a)[:, None]+x)@wx).sum()
    adjacency = np.diff(np.eye(size), axis=0)
    test = np.diag(probability)-gram*root[:, None]*root[None, :]
    lower = (.25*low*delta/size)*(adjacency.T@adjacency)
    assert np.linalg.eigvalsh(test-lower).min() >= -1.e-12
    vals, vecs = np.linalg.eigh(gram)
    close("PKP constant", vals[-1], 1.)
    assert vals[0] >= -1.e-11
    vals[-1] = 1.
    u = np.sqrt(np.clip(vals, 0., 1.))
    coord = vecs.T@(root[:, None]*np.eye(m)[r//d])
    def endpoint(n):
        decay = .5*(1.+u)*np.exp(-(1.-u)*n)+.5*(1.-u)*np.exp(-(1.+u)*n)
        return coord.T@(decay[:, None]*coord)
    close("spherical label law", endpoint(0), np.eye(m)/m)
    upper = 1
    while np.trace(endpoint(upper)) > .75:
        upper *= 2
        assert upper < 100*d*d/delta
    lower = upper//2
    while lower+1 < upper:
        mid = (lower+upper)//2
        if np.trace(endpoint(mid)) > .75:
            lower = mid
        else:
            upper = mid
    result = endpoint(upper)
    assert np.trace(result) <= .75 < np.trace(endpoint(upper-1))
    assert np.min(result) >= -1.e-8
    close("spherical marginal", result.sum(axis=0), 1./m, 1.e-8)
    sq = np.sum(result*(np.arange(m)[:, None]-np.arange(m))**2)
    assert .25 <= sq < 4.
    assert 1.e-4 < upper*delta/d**2 < 100.
    return (m, d, delta, upper, round(upper*delta/d**2, 6), round(sq, 6))


def spherical_tests():
    clocks = [true_radial_clock(4, 257, delta, 4) for delta in (.125, .03125)]
    clocks.append(true_radial_clock(4, 385, .0625, 6))
    trials = 0
    nodes, weights = angle_nodes(100)
    for a in (8, 15, 36, 120):
        for cutoff in (1., 2., 5.):
            x = cutoff*nodes
            assert np.max(q_sphere(a, x)/q_sphere(a, x+1.)) <= exp(1.)+1.e-12
            # Nonlinear test with conditional mean exp(-t/8). The other terms
            # are antisymmetric in the two radial arguments at fixed t.
            b = 2*a*nodes
            w = 2*a*weights*q_sphere(a, b)
            q = cutoff*weights*q_sphere(a, x)
            for nu in (.03, .15, 1.):
                def fun(x, y):
                    return np.sin(nu*(x-y))*np.cos(.3*(x+y))+np.exp(-(x+y)/8.)
                u, v = x[:, None], x[None, :]
                s, t = b[:, None], b[None, :]
                bridge = q@((fun(u,v+1.)-fun(u+1.,v))**2)@q
                energy = w@((fun(s,t)-np.exp(-(s+t)/8.))**2)@w
                assert 0 < bridge < 4.*exp(1.)*energy
                trials += 1
    counts = 0
    for d, m in ((257, 12), (385, 16), (769, 20)):
        # Every possible target total phase is tested.
        w = np.ones(d, dtype=np.int64)
        w[0] = 0
        folded = np.convolve(w, w)
        folded[:d-1] += folded[d:]
        for b in (1, 3, 7, 11):
            window = sum(np.roll(folded[:d], k) for k in range(b+1))
            assert window.max() <= (d-1)*(b+2)
        for j in (1, 2, 4, 7):
            # A bridge is fixed by its first index and the sum of indices.
            multiplicity = np.zeros((2*m, m*d), dtype=np.int64)
            for k in range(m-j):
                for l in range(j, m):
                    lo = d//2+d*k
                    row = multiplicity[k+l, lo:lo+j*d]
                    row += 1
                    counts += len(row)
            assert multiplicity.max() <= j
            assert multiplicity.sum() == (m-j)**2*j*d
    print(f"DE64–74    {trials} spherical shifts, {counts} bridge incidences")
    print("           (M,D,delta,m_A,scaled clock,second moment)", clocks)


def endpoint_binomial():
    from math import comb
    count = 0
    for k in (4, 8, 16, 32, 64, 128):
        for b in range(k//2, 3*k//2+1):
            lo, hi = max(0, b-k), min(k, b)
            masses = {i: comb(k, i)*comb(k, b-i) for i in range(lo, hi+1)}
            denom = comb(2*k, b)
            assert sum(masses.values()) == denom
            assert sum((2*i-b)**2*n for i, n in masses.items())*(2*k-1) == b*(2*k-b)*denom
            for i in range(lo, hi):
                assert masses[i+1]*(i+1)*(k-b+i+1) == masses[i]*(k-i)*(b-i)
                assert masses[i] == masses[b-i]
                count += 1
            assert .1 <= sqrt(k)*max(masses.values())/denom <= 2.5
    cuts = 0
    # Signed endpoints. Neighbour sets can be asymmetric in size.
    for k in (64, 256, 1024):
        p = np.array([comb(k,i)/(1 << k) for i in range(k+1)])
        close("variation of a staircase", np.abs(np.diff(np.r_[0.,p,0.])).sum(), 2*p.max())
        for h in (1, 2, 4, 8):
            rows = np.stack([np.roll(np.pad(p,(0,63)), j) for j in (2, 9, 9, 23)]).T
            binned = np.repeat(rows.reshape(-1,h,4).mean(axis=1), h, axis=0)
            assert np.sum(np.abs(binned-rows)) <= 4*h*2*p.max()+1.e-12
            def optimized(z):
                vals = []
                for i,j,u in product((0,1),repeat=3):
                    mask = np.array([i,j,j,u], dtype=float)
                    value = -(z@(1.-mask))
                    for a, near in ((1,(0,1)),(2,(0,2))):
                        den = z[:,near]@mask[list(near)]
                        value += np.divide(mask[a]*z[:,a]**2,den,
                                           out=np.zeros_like(den),where=den>0.)
                    vals.append(value)
                return np.max(vals, axis=0)
            assert np.sum(np.abs(optimized(rows)-optimized(binned))) <= (
                16*np.sum(np.abs(rows-binned))+1.e-12)
            cuts += len(rows)*8
    print(f"DE75–79    {count} exact hypergeometric ratios, {cuts} choices of symmetric cuts")


if __name__ == "__main__":
    main()

