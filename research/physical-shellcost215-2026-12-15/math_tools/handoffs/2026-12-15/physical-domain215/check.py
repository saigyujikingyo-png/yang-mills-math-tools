"""DH finite audits. No external data, writes or network."""
import os
os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
                  MKL_NUM_THREADS="1")
from fractions import Fraction as Fr
from itertools import combinations, product
import math
from pathlib import Path
import re
import subprocess
import sys

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import ive, k0e, roots_jacobi
from scipy.stats import ncx2

base = Path(__file__).resolve().parent
rng = np.random.default_rng(2150519)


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
    listed = re.findall(r"'Domain215\.(\w+)' depends on axioms: \[([^\]]+)\]",
                        job.stdout)
    listed += [(x, "") for x in re.findall(
        r"'Domain215\.(\w+)' does not depend on any axioms", job.stdout)]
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


def unitq(*shape):
    a = rng.normal(size=shape+(4,))
    return a/np.linalg.norm(a, axis=-1, keepdims=True)


one = np.array([1., 0., 0., 0.])


def qinv(q):
    return q*np.array([1., -1., -1., -1.])


def qm(q, p):
    a, u, b, v = q[..., :1], q[..., 1:], p[..., :1], p[..., 1:]
    return np.concatenate((a*b-(u*v).sum(-1, keepdims=True),
                           a*v+b*u+np.cross(u, v)), axis=-1)


def expq(a, t):
    return math.cos(t)*one+math.sin(t)*a


# Oriented positive edges are indexed by 1,2,... . Minus means reversal.
def gauge_test():
    dims = (8, 10, 3, 3)
    n = math.prod(dims)
    loc = np.arange(n).reshape(dims)
    neigh = np.stack([np.roll(loc, -1, axis=d).ravel()
                      for d in range(4)], axis=1)
    yp, zp = dims[2:]
    width = yp*zp
    origin = np.arange(n).repeat(4)
    target = neigh.ravel()

    def gauge(u, h):
        return qm(qm(h[origin], u), qinv(h[target]))

    def link(u, idx):
        val = u[abs(idx)-1]
        return np.where(idx[..., None] > 0, val, qinv(val))

    faces = []
    for a, b in combinations(range(4), 2):
        sites = np.arange(n)
        faces.append(np.stack([4*sites+a+1, 4*neigh[:, a]+b+1,
                               -(4*neigh[:, b]+a+1), -(4*sites+b+1)], axis=1))
    faces = np.concatenate(faces)
    assert faces.shape == (6*n, 4)

    def traces(u, ff=faces):
        cols = link(u, ff)
        return qm(qm(cols[:, 0], cols[:, 1]), qm(cols[:, 2], cols[:, 3]))[:, 0]

    def strip(path):
        states = np.array([loc[t, x].ravel() for t, x in path])
        wires = []
        for i, ((t, x), (s, y)) in enumerate(zip(path, path[1:])):
            assert abs(t-s)+abs(x-y) == 1
            d = int(x != y)
            wires.append((4*states[i]+d+1) if s+y > t+x
                         else -(4*states[i+1]+d+1))
        tr = (4*states[..., None]+np.array([3, 4])).reshape(len(path), -1)
        return states, np.asarray(wires), tr

    bottom = [(0, k) for k in range(1, 7)]
    three = ([(t, 0) for t in range(4)]+[(3, x) for x in range(1, 8)]
             +[(t, 7) for t in range(2, -1, -1)])
    walls = [[(t, x) for t in range(4)] for x in (0, 7)]
    count = both = mixed = long = 0
    err = 0.
    beta = 2.67
    for routes in [[bottom, three], [bottom]+walls]:
        parts = list(map(strip, routes))
        for _ in range(2):
            raw = unitq(4*n)
            h = np.broadcast_to(one, (n, 4)).copy()
            ends = []
            for st, lines, tr in parts:
                for layer in range(len(lines)-1):
                    h[st[layer+1]] = qm(h[st[layer]], link(raw, lines[layer]))
                ends.append(qm(h[st[-2]], link(raw, lines[-1])))
            u = gauge(raw, h)
            close(gauge(u, qinv(h)), raw)
            close(traces(u), traces(raw))
            active = [[], []]
            support = [set(), set()]
            for l, (st, lines, tr) in enumerate(parts):
                side = int(l > 0)
                close(link(u, lines[:-1]), one)
                close(link(u, lines[-1]), ends[l])
                m = len(tr)-2
                roots = link(u, tr)
                reconstructed = [roots[0]]
                for i in range(1, m+1):
                    length = i & -i
                    par = i-length
                    x = qm(qinv(roots[par]), roots[i])
                    reconstructed.append(qm(reconstructed[par], x))
                    close(reconstructed[-1], roots[i])
                    close(np.linalg.norm(x-one, axis=-1), np.linalg.norm(
                        roots[i]-roots[par], axis=-1))
                    le(np.linalg.norm(x-one, axis=-1),
                       np.linalg.norm(np.diff(roots[par:i+1], axis=0),
                                      axis=-1).sum(axis=0))
                    for col in range(tr.shape[1]):
                        group = tr[i:min(i+length, m+1), col]-1
                        active[side].append((group, roots[par, col], x[col], length, 1))
                for edge in lines[-1]:
                    active[side].append((np.array([abs(edge)-1]), one,
                                         link(u, np.array(edge)), 1, np.sign(edge)))

            def update(table, entry, x):
                group, parent, old, _, sign = entry
                if sign < 0:
                    table[group] = qinv(x)
                else:
                    rot = qm(qm(parent, qm(x, qinv(old))), qinv(parent))
                    table[group] = qm(rot, u[group])

            for side in (0, 1):
                for entry in active[side]:
                    group, _, old, length, _ = entry
                    hits = np.isin(np.abs(faces)-1, group).sum(axis=1)
                    support[side].update(np.flatnonzero(hits))
                    assert hits.max() <= 2
                    counts = (hits == 1).sum()
                    assert counts <= 6*length
                    single = faces[hits == 1]
                    pair = faces[hits == 2]
                    both += len(pair)
                    alt = u.copy()

                    def energy(x):
                        update(alt, entry, x)
                        return beta*traces(alt, single).sum()

                    coeff = np.array([energy(e) for e in np.eye(4)])
                    le(np.linalg.norm(coeff), 6*beta*length)
                    q = unitq()
                    err = max(err, abs(energy(q)-q@coeff))
                    if len(pair):
                        close(traces(alt, pair), traces(u, pair))
                    dx = np.eye(4)[1+(count % 3)]
                    h0 = 1.e-5
                    deriv = (energy(qm(expq(dx, h0), old))
                             - energy(qm(expq(dx, -h0), old)))/(2*h0)
                    close(deriv, coeff@qm(dx, old), 2.e-8)
                    count += 1
                    long += int(length > 1)
            assert not (support[0] & support[1])
            for i in range(20):
                a, b0 = [side[rng.integers(len(side))] for side in active]
                ta, tb, tc = (u.copy() for _ in range(3))
                x, y = unitq(2)
                update(ta, a, x)
                update(tb, b0, y)
                update(tc, a, x)
                update(tc, b0, y)
                close(traces(tc)+traces(u), traces(ta)+traces(tb))
                mixed += 1
    le(err, 1.e-11, 0.)
    print("Wilson SU2", dims, "faces", len(faces), "variables", count,
          "long", long, "two-hit", both, "opposite-pairs", mixed,
          "max linear error %.3g" % err)


def layers_and_cost():
    for m in list(range(1, 2050))+[4095, 4096, 10**6]:
        total = sum(m//(1 << j) for j in range(1, m.bit_length()))
        assert total == m-m.bit_count()
        assert 4*m < (m*(1+math.log(24)+1/24)
                      +3*math.log(2)*total) < (7-8*math.exp(-3))*m
    m = 1023
    sub = [[] for _ in range(m+1)]
    for x in range(1, m+1):
        j = x
        while j:
            sub[j].append(x)
            j &= j-1
    for i in range(1, m+1):
        assert sub[i] == list(range(i, min(i+(i & -i), m+1)))
    q, w = leggauss(128)
    samples = 0
    for b in [1., 1.11, 3., 20., 600.]:
        for l in [1, 2, 4, 8, 32, 1024]:
            lo, hi = b/(l*l), 24*b*l
            z = (q+1)/2
            s = hi+z*320
            tail = np.zeros_like(s)
            if hi < 2000:
                tail = ncx2.cdf(.25*s, 4, s)
                le(tail, np.exp(-s/8), 1.e-15)
            corr = w@(tail*(1-b*l/s**2))*160
            le(corr, 8*math.exp(-3*b*l))
            ss = lo*(hi/lo)**z
            cost = (w.sum()/2*(lo*l*l/b)
                    +w@((ss*math.log(hi/lo))/ss)/2
                    +w@((b*l/(hi/z)**2)*(hi/z**2))/2+corr)
            close(cost, 1+math.log(24*l**3)+1/24+corr)
            samples += len(s)
    print("dyadic subtrees", m, "cost lengths", 2052,
          "radius points", samples)


def sphere_mean():
    # S^3 radial law and the three infinitesimal left translations.
    z, wq = roots_jacobi(360, .5, .5)
    wq /= wq.sum()
    axis = np.eye(4)[1:]
    err = 0.
    count = 0
    for b, l in product([1., 1.15, 3., 10.], [1, 2, 8, 16]):
        for _ in range(28):
            s = rng.uniform(24, 49)*b*l
            rho = rng.uniform(.5, 1.35)*s
            h = unitq()*rng.uniform(0, 6*(b-1)*l)
            v = unitq()
            w = h+rho*v
            r = np.linalg.norm(w)
            a = normalise(wq*np.exp(r*(z-1)))@z
            exact = ive(2, r)/ive(1, r)
            err = max(err, abs(a-exact))
            le(1-exact, 1.5/r)
            m = exact*w/r
            f = qm(axis, m)@h
            close(f, rho*(qm(axis, v)@m), 1.e-9)
            le(s*np.linalg.norm(m-v), 6+4*np.linalg.norm(f))
            count += 1
    le(err, 4.e-9, 0.)
    print("spherical conditional means", count,
          "Jacobi/Bessel max error %.3g" % err)



def joint_noise():
    """Two two-site arrays with all four pair derivatives retained.

    Each side is (x1,x2) in {-1,1}^2, with signs on the real axes of
    two unit quaternions, at one common precision s.  Integrating the
    centered N(0,sI) likelihood after multiplying by exp(-s) gives
    K0(sqrt(2)*|q|)/pi.  The cross covariance is rank one for this
    family.  Sum a uniformly convergent expansion of its cubic denominator.
    """
    signs = np.array(list(product([-1., 1.], repeat=2)))
    n = 768
    angle = 2*math.pi*np.arange(n)/n
    unit = np.array([np.cos(angle), np.sin(angle)]).T
    u, w = leggauss(88)
    v = (1+u)/2
    intervals = [(v**4, 2*v**3*w)]
    for a, b in [(1., 5.), (5., 21.), (21., 48.), (48., 105.)]:
        intervals.append((a+(b-a)*v, (b-a)*w/2))
    r, dr = (np.concatenate(z) for z in zip(*intervals))
    points = (r[:, None, None]*unit[None, :, :]).reshape(-1, 2)
    kr = math.sqrt(2.)*r
    expbase = np.exp(points@signs.T-np.repeat(kr, n)[:, None])
    area = np.repeat(2*dr*r*k0e(kr)/n, n)
    powers = np.arange(82)

    def integrals(p, f):
        z = expbase@p
        post = expbase*p/z[:, None]
        m = post@f
        cov = post@(f[:, None]*signs)-(post@signs)*m[:, None]
        wf = area*z*(cov**2).sum(1)
        a = np.ones_like(m)
        results = []
        for j in powers:
            results.append(wf@a)
            a *= m
        # Independent check from the f-moment derivative.
        target = 2*p@(f[:, None]**(powers+2))/((powers+1)*(powers+2))
        close(results, target, 4.e-10)
        return np.array(results)
    err = 0.
    for a in [.15, -.43, .58, -.6]:
        p, q = map(normalise, rng.uniform(.3, 2., (2, 4)))
        f, g = rng.normal(size=(2, 4))
        for r0, v0 in [(p, f), (q, g)]:
            v0 -= v0@r0
            v0 /= abs(v0).max()
        table = np.outer(p, q)*(1+a*np.outer(f, g))
        close(table.sum(0), q)
        close(table.sum(1), p)
        true = (table*np.log(table/np.outer(p, q))).sum()
        k = (-a)**powers*(powers+1)*(powers+2)/2
        observed = a*a/2*np.sum(k*integrals(p, f)*integrals(q, g))
        err = max(err, abs(observed-true))
    le(err, 4.e-10, 0.)
    print("two arrays, four cross derivatives", len(points),
          "quadrature points per side, max error %.3g" % err)


def score_correction():
    count = 0
    for _ in range(60):
        k = 9
        p = normalise(np.exp(rng.normal(size=k)))
        h1, h2 = rng.normal(size=(2, k, 4))
        ys = rng.normal(size=(2, 4))*rng.uniform(.1, 5.)
        atoms = unitq(37)
        post1 = normalise(np.exp((h1+ys[0])@atoms.T), 1)
        post2 = normalise(np.exp((h2+ys[1])@atoms.T), 1)
        joint = (post1.T*p)@post2
        m1, m2 = post1@atoms, post2@atoms
        full_cov = atoms.T@(joint-np.outer(joint.sum(1), joint.sum(0)))@atoms
        for _ in range(7):
            w1, w2 = np.exp(rng.normal(size=2))
            c1, c2 = rng.normal(size=(2, 4))
            a1, a2 = (m1-c1)/math.sqrt(w1), (m2-c2)/math.sqrt(w2)
            cov = (a1-p@a1).T@(p[:, None]*(a2-p@a2))
            close(math.sqrt(w1*w2)*cov, full_cov)
            close(w1*w2*(cov*cov).sum(), (full_cov*full_cov).sum())
            count += 1
    # Check the f'' coefficient in DH18 at random strictly positive ratios.
    for _ in range(1000):
        x = math.exp(rng.uniform(-12, 12))
        ep = math.exp(-rng.uniform(.1, 24))
        den = 1-ep+ep*x
        second = 1/x-2*ep/den+x*(ep/den)**2
        close(x*second, (1-ep)**2/den**2)
    print("posterior covariance changes", count,
          "truncated entropy weights", 1000)


def folded_arms():
    masks = 0
    tested = 128
    for trial in range(tested):
        g, v, e = map(int, rng.integers(2, 9, size=3))
        a, b = np.exp(2*rng.normal(size=(g, v))), np.exp(2*rng.normal(size=(e, v)))
        m = a@b.T
        z = np.sum(m*m)
        pv = a*(m@b)/z
        q, p = pv.sum(0), pv.sum(1)
        r = ((a.T@a)*(b.T@b))/z
        close(r.sum(0), q)
        le(0., np.linalg.eigvalsh(r-np.outer(q, q))[0])
        f = a/np.linalg.norm(a, axis=0)
        k = f.T@f
        lam = q@k@q
        close(lam, np.sum((f@q)**2))
        folded = f**2*q
        mu = folded.sum(1)
        j = np.log(pv/np.outer(p, q))
        j_new = np.log(folded/np.outer(mu, q))
        h = np.sqrt(mu)@(f@q)
        le(lam, h)
        le(h*h, lam)
        le(-math.log(lam), np.sum(folded*j_new))
        s2 = np.linalg.svd(f*np.sqrt(q), compute_uv=False)**2
        close(np.sum(s2), 1.)
        le(lam, s2[0])
        close(s2@s2, q@(k*k)@q)
        le(s2@s2, lam)
        le(np.cumsum(s2)**2, np.arange(1, 1+len(s2))*lam)
        for d in (0., .05, .2, 1., 2., 6., 18.):
            B = (j <= d)
            le(math.sqrt(lam), math.sqrt(pv[B].sum())+math.exp(-d/2))
            le(h, math.exp(-d/2)+math.sqrt(folded[j_new <= d].sum()))
            le(math.exp(-d/2)*folded[j_new <= d].sum(), h)
            for mask in (B, rng.uniform(size=j.shape) < .4):
                test = f*mask
                lhs = np.sum((test@q)**2)
                mid = ((test.T@test)*r).sum()
                le(lhs, mid)
                le(mid, pv[mask].sum())
                masks += 1
        # The following double sums open the two arms before marginalizing.
        report = np.einsum('gv,ev,gw,ew->gevw', a, b, a, b)/z
        close(report.sum((1, 3)), pv)
        close(report.sum((0, 1)), r)
        close(report.sum(1), f[:, :, None]*f[:, None, :]*(r/k))
        for _ in range(4):
            # Conditional reversible operator test on the g grid.
            w = rng.uniform(size=(g, g))
            w += w.T.copy()
            D = (np.diag(w.sum(0))-w)/np.sqrt(np.outer(mu, mu))
            spectrum, cols = np.linalg.eigh(D)
            le(-1.e-7, spectrum[0], 1.e-7)
            weights = ((cols.T@f)**2)@q
            energy = weights@spectrum
            # Equivalent symmetric graph Dirichlet form.
            chi = (f/np.sqrt(mu)[:, None]).T
            form = .5*np.sum(w*(q@((chi[:, :, None]-chi[:, None, :])**2).reshape(
                v, -1)).reshape(g, g))
            close(energy, form, 5.e-8)
            t = rng.uniform(.02, 2.)
            R = rng.uniform(.1, 5.)*(1+energy)
            le(1-energy/R, math.sqrt((spectrum <= R).sum()*lam))
            le(math.exp(-t*energy), math.sqrt(np.exp(-2*t*spectrum).sum()*lam))
    print("reflected positive tables", tested,
          "two-arm masks", masks, "Dirichlet forms", 4*tested)


def nonconverse():
    for m in (2, 3, 4, 6, 12, 32, 150, 10**3, 10**5):
        n, a = m**4, Fr(1, m)
        eps = Fr(1, n**3)
        d = 1+(n-1)*eps
        den = a*a + 1+(n-1)*eps**2
        mass0 = n*a*a/(n*a*a+d*d)
        lam = (a*a+d*d/n)/den
        assert 0 < lam <= 2*Fr(1, m**2)
        assert 0 < 1-mass0 <= 2*Fr(1, m**2)
        if m <= 4:
            f = np.full((n+1, n), float(eps))
            f[0] = float(a)
            f[np.arange(n)+1, np.arange(n)] = 1.
            pv = normalise(f*f.sum(axis=1)[:, None])
            close(pv.sum(0), 1./n)
            close(pv[0].sum(), float(mass0))
            close(np.sum(f.mean(1)**2)/float(den), float(lam))
    print("strictly positive nonconverse, exact n up to", n)


def transport():
    # Haar S^3 expressed in x=Re(q). Phi acts on x by a Mobius map.
    x, wt = roots_jacobi(144, .5, .5)
    wt /= wt.sum()
    n = 0
    for _ in range(96):
        q = normalise(np.exp(rng.normal(size=5)))
        a = rng.uniform(-1, 1, size=5)
        a -= a@q
        a *= rng.uniform(.3, .98)/abs(a).max()
        d = rng.uniform(-.8, .8)
        y = (x+d)/(1+d*x)
        jac = (1-d*d)/(1+d*x)**2
        close(1-y*y, jac*(1-x*x))
        ratio = 1+np.outer(a, x)
        # D Phi D Phi* = jac I. The radial log-score includes
        # the inverse map derivative, and its q posterior mean is 0.
        grad = .5*a[:, None]/ratio*np.sqrt(1-y*y)/jac
        close(q@(grad*ratio), 0.)
        energy = q@(grad**2*ratio*jac)@wt
        close(energy, .25*q@(a[:, None]**2/ratio*(1-x*x))@wt)
        info = q@(ratio*np.log(ratio))@wt
        lam = (q@np.sqrt(ratio))**2@wt
        le(-math.log(lam), info)
        le(info, energy)
        n += 1
    print("S3 transport and score/entropy tests", n)



def endpoint():
    cases = 0
    max_err = 0.
    for nu in range(96):
        n, z, v, g = map(int, rng.integers(2, 7, size=4))
        a = np.exp(1.3*rng.normal(size=(z, v, g)))
        f = a/np.linalg.norm(a, axis=-1, keepdims=True)
        gram = f@f.swapaxes(1, 2)
        pit = np.exp(rng.normal(size=(n, n)))
        S = pit@pit.T
        S /= np.linalg.eigvalsh(S)[-1]
        openlaw = normalise(np.exp(rng.normal(size=(n, n, z, v))),
                            axis=(-2, -1))
        eta = np.zeros((n, n))
        for a0 in range(n):
            for b0 in range(n):
                yy = openlaw[a0, b0]
                for z0 in range(z):
                    q = normalise(yy[z0])
                    eta[a0, b0] += yy[z0].sum()*(q@gram[z0]@q)
        u = rng.uniform(.1, 1., n)
        joint = normalise(S*np.outer(u, u))[:, :, None, None]*openlaw
        pair_by_z = joint.sum((0, 1))
        qz = normalise(pair_by_z, axis=-1)
        lam = np.sum(np.einsum("zv,zvw,zw->z", qz, gram, qz)
                     *pair_by_z.sum(axis=-1))
        by_e = np.sum(joint.sum((-2, -1))*eta)
        le(lam, by_e)
        qez = normalise(joint, axis=-1)
        info = np.log(qez/qz)
        for h in [.01, .5, 1., 2., 5.]:
            le(by_e, math.exp(h)*lam+joint[info > h].sum())
        # The replacement of the true law changes every conditional table.
        law2 = normalise(pair_by_z*np.exp(.15*rng.normal(size=(z, v))))
        q2 = normalise(law2, -1)
        lam2 = np.sum(np.einsum("zv,zvw,zw->z", q2, gram, q2)
                      *law2.sum(axis=-1))
        le(abs(lam2-lam), 2.5*np.sum(abs(law2-pair_by_z)))
        N = S*(1-eta)
        circ = normalise(S*S)
        sk = np.sqrt(circ)
        close(sk, S/np.linalg.norm(S))
        for p in [1, 2, 3, 6, 14]:
            def power(a, j):
                return np.linalg.matrix_power(a, j)
            Z = np.trace(power(S, 2*p))
            trace = np.trace(power(N.T@N, p))
            loss = np.sum((S-N)*power(S, 2*p-1))
            le(loss, Z-trace)
            le(trace, Z)
            cc = np.trace(power(S, 4*p))/Z**2
            le(cc, 1/Z)
            close(cc, np.trace(power(sk, 4*p))/np.trace(power(sk, 2*p))**2)
            if p == 1:
                close(trace/Z, 1-np.sum(circ*(2*eta-eta*eta)))
            if p == 2:
                # Enumerate actual alternating trace weights.
                s = np.einsum("ij,kj,kl,il", N, N, N, N)
                max_err = max(max_err, abs(s-trace))
            cases += 1
    le(max_err, 1.e-11, 0.)
    print("ordinary transfer and two-end tests", cases,
          "alternating trace max error %.3g" % max_err)


def true_arm_strength():
    # x=Re(g), g in S^3. The covariant derivative along grad x / |grad x|
    # is sqrt(1-x^2) d/dx. The dependence on g is otherwise radial.
    x, wt = roots_jacobi(96, .5, .5)
    wt /= wt.sum()
    s = np.sqrt(1-x*x)
    err = 0.
    cases = 96
    for _ in range(cases):
        n = int(rng.integers(2, 9))
        h = rng.uniform(-2., 2., n)
        b = np.exp(rng.normal(size=(n, 5)))
        ker = b@b.T
        a = np.exp(np.outer(x, h))
        norm = np.sum(a*(a@ker), axis=1)
        pi = normalise(wt*norm)
        c = a/np.sqrt(norm[:, None])
        cond = c[:, :, None]*ker*c[:, None, :]
        qg = cond.sum(2)
        joint = pi[:, None, None]*cond
        r = joint.sum(0)
        q = r.sum(1)
        pv = joint.sum(2)
        close(pv.sum(0), q)
        close(pv.sum(1), pi)
        score = np.log(qg/q)
        both = np.log(cond/r)
        i1, i2 = np.sum(pv*score), np.sum(joint*both)
        le(i1, i2)
        le(i2, 2*i1)
        gap = both-score[:, :, None]-score[:, None, :]
        le((joint*np.exp(gap/2)).sum(), 1.)
        # Positive continuous scaling, solved independently by geometric damping.
        logu = .5*np.log(q/ker.sum(1))
        for _ in range(120):
            res = np.log(q)-logu-np.log(ker@np.exp(logu))
            if abs(res).max() <= 2.e-14:
                break
            logu += res/2
        u = np.exp(logu)
        rstar = u[:, None]*ker*u
        close(rstar.sum(1), q)
        ratio = (ker@u)/(c@ker)
        le(np.sum(qg*ratio**2, axis=1), 1.)
        predicted = np.log(rstar/r)+np.log(ratio[:, :, None]*ratio[:, None, :])
        err = max(err, abs(predicted-gap).max())
        # Raw reflected two-plate score with no artificial diagonal condition.
        K = cond/qg[:, :, None]
        t = s[:, None]*h
        kt = (K@t[:, :, None]).squeeze(-1)
        for h0 in [0., h[0]]:
            ref = normalise(wt*np.exp(2*h0*x))
            f = t-h0*s[:, None]
            kf = kt-h0*s[:, None]
            v0 = (pv*f**2).sum()
            info = .25*(pv*(f+kf)**2).sum()
            le(.25*v0, info)
            le(info, v0)
            corrections = .25*(joint*((t[:, :, None]-t[:, None, :])**2+
                              (t[:, None, :]-kt[:, :, None])**2)).sum()
            close(info+corrections, v0)
            trial = np.log(joint/(ref[:, None, None]*r))
            close(np.sum(joint*trial), i2+pi@np.log(pi/ref))
            if h0 == 0.:
                le(i1+pi@np.log(pi/ref), info)
            for d in [.1, 1., 6., 13.]:
                v1 = .7
                le(pv[score > d+2*v1].sum(),
                   joint[trial > d].sum()+2*math.exp(-v1))
                le(joint[both > 2*d+2*v1].sum(),
                   2*pv[score > d].sum()+math.exp(-v1))
        sqrtpost = np.sqrt(pv/q)
        singular = np.linalg.svd(np.sqrt(pv), compute_uv=False)
        for m in [1, 2, n]:
            for d in [.2, 1., 3., 6., 13.]:
                hi = score > d
                le(np.linalg.norm(singular[:m]),
                   math.sqrt(pv[~hi].sum())+math.sqrt(m)*math.exp(-d/2))
                mask_op = np.linalg.svd(sqrtpost*hi*np.sqrt(q), compute_uv=False)
                le(mask_op[0], math.exp(-d/2))
        # Add data from the hidden g. Verify the same factor two and the
        # conditional least-squares account at each observed value.
        channel = normalise(np.exp(rng.normal(size=(len(x), 5))), 1)
        target = np.stack([x, 2*x*x-1, x**3], axis=1)
        for key in range(5):
            jj = normalise(joint*channel[:, key, None, None])
            rr = jj.sum(0)
            qq = jj.sum((0, 2))
            ii = np.sum(jj.sum(2)*np.log(qg/qq))
            ii2 = np.sum(jj*np.log(cond/rr))
            le(ii, ii2)
            le(ii2, 2*ii)
            inner = np.einsum("xvw,xd->vwd", jj, target)/rr[..., None]
            mean = np.einsum("vw,vwd->d", rr, inner)
            test = rng.normal(size=3)
            loss = lambda y: np.sum(rr[..., None]*(inner-y)**2)
            close(loss(test), loss(mean)+np.sum((mean-test)**2))
    le(err, 5.e-12, 0.)
    print("single/double arm score tests", 2*cases,
          "extra observed values", 5*cases, "max log error %.3g" % err)


def sharp_exponent():
    # Integer representatives of DH49, scaled by m^4 in each factor.
    for m in [2, 3, 8, 12, 64, 512, 10**3, 10**6]:
        d, s = m**4, m**3
        a = [[d, 1, 1], [1, d, 1], [s, s, d]]
        b = [[d, 1], [d, 1], [1, d]]
        idx = range(3)

        def mass(g, i, j):
            return a[g][i]*a[g][j]*sum(u*v for u, v in zip(b[i], b[j]))
        total = sum(mass(g, i, j) for g, i, j in product(idx, repeat=3))
        p3 = sum(mass(2, i, j) for i, j in product(idx, repeat=2))
        p31 = sum(mass(2, 0, j) for j in idx)
        p1 = sum(mass(g, 0, j) for g, j in product(idx, repeat=2))
        p12 = sum(mass(g, 0, 1) for g in idx)
        p312 = mass(2, 0, 1)
        p = Fr(p312, total)
        ratio = Fr(p312*total, p3*p12)/Fr(p31*total, p3*p1)**2
    assert abs(3*p*m**2-1) < Fr(1, 10**8)
    assert abs(12*ratio/d-1) < Fr(1, 10**8)
    print("sharp half exponent: 8 exact integer tables, largest denominator scale", m)



def shifted_precision():
    """Check both zero-edge terms of the two-parameter integration on
    arbitrary finite-dimensional Gaussian pairs. Direct log determinants."""
    n1, n2 = 3, 2
    x, w = leggauss(80)
    u = (1+x)/2
    ss = u/(1-u)
    dw = w/2/(1-u)**2
    errs = []
    for b in (1., 2., 6., 16.):
        root = rng.normal(size=(n1+n2, n1+n2))
        cov = root@root.T/5+.6*np.eye(n1+n2)
        precision = np.linalg.inv(cov)
        d1, d2 = b*np.array([0., 1., 0.]), b*np.array([1., 0.])

        def mutual(a, b0):
            D = np.eye(5)
            J = np.zeros(5)
            for pos, val in [(slice(None, n1), a), (slice(n1, None), b0)]:
                if val is not None:
                    D[pos, pos] = np.diag(np.sqrt(val))
                    J[pos] = 1
            c = D@cov@D.T+np.diag(J)
            logdet = lambda c: np.linalg.slogdet(c)[1]
            return .5*(logdet(c[:n1, :n1])+logdet(c[n1:, n1:])-logdet(c))

        init = mutual(d1, None)+mutual(None, d2)-mutual(d1, d2)
        le(0., init)
        post = (precision+np.diag(np.r_[d1, d2])
                +ss[:, None, None, None]*np.diag([1., 1., 1., 0., 0.])
                +ss[None, :, None, None]*np.diag([0., 0., 0., 1., 1.]))
        shift = np.linalg.inv(post)[..., :n1, n1:]
        integral = .5*dw@np.sum(shift**2, axis=(-2, -1))@dw
        errs.append(abs(mutual(None, None)-init-integral))
    le(max(errs), 1.e-11, 0.)
    print("shifted two-array precision", len(errs)*len(x)**2,
          "posterior matrices, max error %.3g" % max(errs))


def crossed_arms():
    # Independent true (g,v) and (h,u), no conditional mirror-law samples.
    err = 0.
    for _ in range(128):
        m, n, k = rng.integers(2, 10, 3)
        b = np.exp(1.5*rng.normal(size=(n, k)))
        a = np.exp(1.5*rng.normal(size=(m, n)))
        ker = b@b.T
        pi = normalise(np.sum(a*(a@ker), axis=1))
        c = a/np.sqrt(np.sum(a*(a@ker), axis=1))[:, None]
        qg = c*(c@ker)
        q = pi@qg
        joint = pi[:, None]*qg
        ir = qg/q
        aff = np.sum(joint/np.sqrt(ir))
        both = pi[:, None, None]*c[:, :, None]*ker*c[:, None, :]
        r = both.sum(0)
        ref = pi[:, None, None]*r
        cost = np.sum((both-ref)*np.log(both/ref))
        d = c@b
        rho = d@d.T
        close(np.diag(rho), 1.)
        y = (c@ker)/np.sqrt(qg)
        # Square expectation under q_g for each ordered g,h.
        t = np.einsum("iv,jv->ijv", y, np.sqrt(c/(c@ker)))
        le(np.einsum("iv,ijv->ij", qg, t**2), 1.)
        cr = ((a[:, :, None, None]*a[None, None, :, :])/
              (a.T[None, :, :, None]*a[:, None, None, :]))
        pair = joint[:, :, None, None]*joint[None, None, :, :]
        close(np.sum(pair*np.log(cr)), cost)
        eq = np.sum(pair/cr, axis=(1, 3))
        err = max(err, np.max(abs(eq-np.outer(pi, pi)*rho**2)))
        le(np.sum(pair*np.sqrt(ir[:, :, None, None])/cr), 1.)
        L = np.sum(pair/np.sqrt(cr))
        ij = np.sqrt(qg)@np.sqrt(qg).T
        le(aff**4, pi@(ij*ij)@pi)
        le(pi@(ij*ij)@pi, L)
        le(L*L, aff)
        clipped = np.sum(pair*np.minimum(1., 1/np.sqrt(cr)))
        le(clipped, L)
        le(L, clipped+np.sqrt(clipped))
    le(err, 1.e-12)
    print("crossed true arms", 128, "second moment max error %.3g" % err)


def observed_centres():
    count = 0
    for b in [1., 1.3, 2., 7., 25., 100., 400.]:
        lo = 1/math.sqrt(b)
        for s in np.geomspace(lo, b, 16):
            h = math.ceil((b/s)**(1/3))
            w = b**(-1/3)*s**(-2/3)
            le(h*h/b, 4*w)
            le(1/(s*h), w)
            le(1/(s+b), w)
            for m in sorted({max(h//2, 1), h, h+1, h+5}):
                x, p, r = unitq(m+1), unitq(m), unitq(m)
                a, c = rng.normal(size=(2, m, 4))
                y, z = p+a/math.sqrt(b+s), r+c/math.sqrt(b+s)
                y /= np.linalg.norm(y, axis=1, keepdims=True)
                z /= np.linalg.norm(z, axis=1, keepdims=True)
                le(np.linalg.norm(y-p, axis=1), 2*np.linalg.norm(a, axis=1)/math.sqrt(b))
                le(np.linalg.norm(z-r, axis=1), 2*np.linalg.norm(c, axis=1)/math.sqrt(b))
                ua, ub = one, one
                total = np.zeros(4)
                independent = np.zeros((4, 4))
                travel = 0.
                for j in reversed(range(max(m-h, 0), m)):
                    travel += np.linalg.norm(x[j+1]-qm(qm(qinv(p[j]), x[j]), r[j]))
                    travel += np.linalg.norm(y[j]-p[j])+np.linalg.norm(z[j]-r[j])
                    ua = qm(ua, qinv(y[j]))
                    ub = qm(z[j], ub)
                    rotation = qm(qm(ua, np.eye(4)), ub)
                    close(rotation@rotation.T, np.eye(4))
                    value = x[j]@rotation
                    le(np.linalg.norm(x[-1]-value), travel)
                    if m <= h:
                        total = value
                    else:
                        total += value/h
                        independent += rotation.T@rotation/(s*h*h)
                le(np.linalg.norm(x[-1]-total), travel)
                close(independent, 0. if m <= h else np.eye(4)/(s*h))
                count += 1
        extremal = 3+math.log(24)+1/24+8*math.exp(-3*b)
        assert 6 < extremal < 7
    print("local noisy transport averages", count)



if __name__ == "__main__":
    assert sys.argv[1:] in ([], ["--lean"])
    gauge_test()
    layers_and_cost()
    sphere_mean()
    joint_noise()
    score_correction()
    folded_arms()
    nonconverse()
    transport()
    endpoint()
    true_arm_strength()
    sharp_exponent()
    shifted_precision()
    observed_centres()
    crossed_arms()
    if sys.argv[1:]:
        audit()

