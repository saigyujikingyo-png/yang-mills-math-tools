#!/usr/bin/env python3
"""NTR. Deterministic finite identities, matrix checks and quadrature. Offline."""
import argparse
from fractions import Fraction as Q
from itertools import product
from math import asinh, exp, log, pi, sin, sqrt, tanh
import os
from pathlib import Path
import re
import subprocess

for key in ("OPENBLAS_NUM_THREADS", "BLIS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np

HERE = Path(__file__).resolve().parent


def close(a, b, tol=2.e-10):
    np.testing.assert_allclose(*np.broadcast_arrays(a, b), rtol=tol, atol=tol)


def manifest():
    doc = (HERE / "README.md").read_text()
    tags = re.findall(r"\\tag\{NTR(\d+)\}", doc)
    assert list(map(int, tags)) == list(range(1, 136))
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
    dep = re.findall(r"'Trace200\.(\w+)' depends on axioms: \[([^\]]+)\]", result.stdout)
    dep.extend((n, "") for n in re.findall(
        r"'Trace200\.(\w+)' does not depend on any axioms", result.stdout))
    assert sorted(n for n, _ in dep) == sorted(names)
    assert all(not a or set(a.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, a in dep)
    assert "warning:" not in result.stdout
    print("Lean      4.32.0, standard axioms only, zero warnings")


def unit(rng, n):
    p = rng.normal(size=(n, 4))
    return p / np.linalg.norm(p, axis=-1, keepdims=True)


def conj(p):
    return p*np.array([1., -1., -1., -1.])


def mul(*args):
    p = args[0]
    for q in args[1:]:
        p0, q0 = p[:, :1], q[:, :1]
        v, w = p[:, 1:], q[:, 1:]
        p = np.column_stack(((p0*q0).ravel()-(v*w).sum(1), p0*w+q0*v+np.cross(v, w)))
    return p


def geom():
    """Assign every temporal-gauge edge once. Test ordered noncommuting paths."""
    total = cuts = 0
    for n, r, l in [(3, 8, 3), (5, 12, 4), (6, 16, 5)]:
        radii = (r//4, 3*r//4)

        def region(j, x, direction):
            if not 0 < j < n:
                return -1
            a = abs(x) if direction != 0 else max(abs(x), abs(x+1))
            return sum(a > edge for edge in radii)

        counts = [0, 0]
        for j, x in product(range(n+1), range(-r, r+1)):
            for i in range(3):
                if i == 0 and x == r:
                    continue
                if j < n:
                    assert len({region(j, x, i), region(j+1, x, i)} - {-1}) <= 1
                    total += l*l
                for k in range(i+1, 3):
                    total += l*l
                    cells = (region(j, x, i), region(j, x, k), region(j, x+(i == 0), k),
                             region(j, x, i))
                    if len(set(cells) - {-1}) <= 1:
                        continue
                    assert i == 0 and k in (1, 2) and 0 < j < n
                    ix = radii.index(min(abs(x), abs(x+1)))
                    old = 1 if x >= 0 else 2
                    assert cells[old] == ix
                    assert all(z == ix+1 for h, z in enumerate(cells) if h != old)
                    counts[ix] += l*l
        assert counts == [4*(n-1)*l*l]*2
        cuts += sum(counts)
    rng = np.random.default_rng(200101)
    n = 1024
    p, a, b, c, ga, gb, gc, gd = (unit(rng, n) for _ in range(8))
    q = mul(a, b, conj(c))
    dot = (p*q).sum(1)
    close(dot, mul(p, c, conj(b), conj(a))[:, 0])
    p1 = mul(ga, p, conj(gb))
    q1 = mul(mul(ga, a, conj(gc)), mul(gc, b, conj(gd)), conj(mul(gb, c, conj(gd))))
    close(q1, mul(ga, q, conj(gb)))
    close((p1*q1).sum(1), dot)
    assert np.max(abs(q-mul(b, a, conj(c)))) > 1
    beta = np.exp(rng.normal(size=n))
    t = rng.random(n)
    for weight in [np.ones(n), np.exp(rng.normal(size=n))]:
        x = rng.normal(size=(n, 4))
        f = np.sqrt(beta[:, None])*(p*weight[:, None]+q/weight[:, None])
        prior = beta*dot+(x*f).sum(1)-t*(f*f).sum(1)/2
        rhs = (1.-t)*beta*dot+(x*f).sum(1)-.5*t*beta*(weight**2+weight**(-2))
        close(prior, rhs)
        close((x*f).sum(1), (mul(ga, x, conj(gb))*mul(ga, f, conj(gb))).sum(1))
    # Edge chain before and after temporal gauge on the two vertices.
    g, h = ga, gb
    for _ in range(7):
        u, v, lft, rgt = (unit(rng, n) for _ in range(4))
        gn, hn = mul(g, lft), mul(h, rgt)
        close(mul(g, lft, conj(gn))[:, 0], 1.)
        u1, v1 = mul(g, u, conj(h)), mul(gn, v, conj(hn))
        close((u1*v1).sum(1), mul(u, rgt, conj(v), conj(lft))[:, 0])
        g, h = gn, hn
    print(f"NTR1–8    {total} faces, {cuts} mixed faces, {n} ordered SU(2) paths, 7 time steps")


def marg(p, indices):
    return p.sum(axis=tuple(k for k in range(p.ndim) if k not in indices), keepdims=True)


def info(p, x, y, given=()):
    return np.log(marg(p, given+x+y)*marg(p, given)/(marg(p, given+x)*marg(p, given+y)))


def chains():
    """Original conditional laws, two disintegrations and arbitrary latent thinning."""
    rng = np.random.default_rng(200102)
    nchecked = 0
    for _ in range(60):
        sh = (2, 3, 4, 3, 2)
        p = np.ones(sh)
        for i in range(1, 4):
            f = rng.uniform(.05, 1.5, (2, sh[i], sh[i+1]))
            p *= f.reshape([2]+[1]*(i-1)+list(f.shape[1:])+[1]*(3-i))
        p /= p.sum()
        l = info(p, (2,), (3,), (0,))
        lower = info(p, (1,), (4,), (0,))
        close(l, lower+info(p, (2,), (4,), (0, 1))+info(p, (2,), (3,), (0, 4)))
        for term in (l, lower, info(p, (2,), (4,), (0, 1))):
            close((np.exp(-term)*p).sum(), 1.)
        # Selection is allowed to read both ends. The original marginal is used first.
        z = rng.uniform(.01, 1.2, sh).clip(0, 1)
        tau = marg(p*z, (0,))/marg(p, (0,))
        r = p*z/tau
        close(marg(r, (0,)), marg(p, (0,)))
        lr = info(r, (2,), (3,), (0,))
        ratio = marg(r, (0, 2, 3))/marg(p, (0, 2, 3))
        assert np.all(lr >= l+np.log(ratio)+2*np.log(tau)-1.e-12)
        nchecked += p.size
        # Given the root, the four noise variables are independent.
        y = rng.random((4, 1, 1, 1, 1))
        for i in range(4):
            tab = rng.uniform(.01, 1., (4, i+2))
            y = y*tab.reshape((4,)+(1,)*i+(i+2,)+(1,)*(3-i))
        y /= y.sum()
        lhs = info(y, (1, 3), (2, 4))-info(y, (3,), (4,), (1, 2))
        close(lhs, info(y, (1,), (2, 4))+info(y, (3,), (2,), (1,)))
        close(lhs, info(y, (1, 2), (0,))-info(y, (1,), (0,), (2, 4))
              -info(y, (2,), (0,), (1, 3)))
    print(f"NTR9–10,30,38  {nchecked} true points, selected likelihoods and public splits")


def quad(n):
    x, w = np.polynomial.legendre.leggauss(n)
    return (x+1)/2, w/2


def linear_response():
    """NTR11–19. One open strip, s=1, arbitrary real source."""
    rng = np.random.default_rng(200103)
    nodes, weights = quad(36)
    count = 0
    for _ in range(24):
        # From inside to outside. Interaction f1 f2 and g1 g2, central link unchanged.
        vals = [unit(rng, 3) for _ in range(4)]
        i, j, k, l = np.indices((3, 3, 3, 3)).reshape(4, -1)
        f1, f2, g1, g2 = (a[ind] for a, ind in zip(vals, (i, j, k, l)))
        scale = sqrt(.6)
        f, g = scale*(f1+f2), scale*(g1+g2)
        s0 = .6*((f1*f2).sum(1)+(g1*g2).sum(1))
        mid = rng.normal(size=(3, 3))[j, k]
        ext = rng.normal(size=3)[l]
        t = rng.random()
        x, y, y0 = rng.normal(size=(3, 4))*.6

        def observed(b, factor=1., a=x):
            weight = np.exp(s0+mid+factor*ext+f@a+g@b
                            -.5*t*(f*f).sum(1)-.5*(g*g).sum(1))
            law = weight/weight.sum()
            cov = ((f-law@f).T*law)@g
            close(cov, scale*((f-law@f).T*law)@g1)
            return law@f, cov, np.log(weight.sum())
        a, cov, _ = observed(y)
        close(a, observed(y, -4.)[0])
        close(cov, observed(y, 3.)[1])
        eps = 1.e-5
        for b in np.eye(4):
            close(cov@b, (observed(y+eps*b)[0]-observed(y-eps*b)[0])/(2*eps), 2.e-9)
        close(sum(w * (observed(y0+v*(y-y0))[1]@(y-y0)) for v, w in zip(nodes, weights)),
              a-observed(y0)[0])
        count += len(nodes)
    print(f"NTR11–19  {count} magnetic response nodes, mixed derivatives, exterior cancellation")


def posterior_quadrature():
    """NTR14, 22–25, 37, 57–61, 68. Integrate both actual channels."""
    vals = np.array([-.59, -.22, .28, .61])
    vals2 = np.array([-.55, -.13, .43])
    p = np.array([[.3, .05, .02], [.06, .11, .01], [.01, .09, .07], [.02, .02, .24]])
    assert abs(p.sum()-1) < 1.e-14
    keep = np.array([[0., .8, .9], [.4, .2, .01], [.2, .8, .2], [.42, .2, .7]])
    zmass = (p*keep).sum()
    nodes, w = quad(18)
    hg, weights = np.polynomial.hermite.hermgauss(44)
    hg *= sqrt(2.)
    weights /= sqrt(pi)
    coeff = np.outer(weights, weights)

    def tilts(t, u):
        return np.exp(sqrt(t)*np.outer(hg, u)-.5*t*u**2)

    def run(prior):
        f, g = vals[:, None], vals2[None, :]
        a = b = weighted_a = weighted_b = 0.
        y = tilts(1., vals2)
        x = tilts(1., vals)
        z = x@prior@y.T
        baseline = np.outer(x@prior.sum(1), y@prior.sum(0))
        mi = (coeff*z*np.log(z/baseline)).sum()
        close((coeff*z).sum(), 1.)
        assert mi > .00005
        for t, u in zip(nodes, w):
            x = tilts(t, vals)
            z = x@prior@y.T
            a0 = (x@(prior*f).sum(1))/(x@prior.sum(1))
            diff = (x@(prior*f)@y.T)/z-a0[:, None]
            a += u*(coeff*z*diff**2).sum()
            wa = u*(coeff*(x@(prior*keep)@y.T)*diff**2).sum()
            wb = 0.
            for s, v in zip(nodes, w):
                b0 = tilts(s, vals2)
                den = x@prior@b0.T
                c = (x@(prior*f*g)@b0.T)/den
                c -= ((x@(prior*f)@b0.T)/den)*((x@(prior*g)@b0.T)/den)
                b += u*v*(coeff*den*c**2).sum()
                gam = (x@(prior*keep)@b0.T)/den
                ell = -np.log(gam)
                wb += u*v*(coeff*den*gam*(1+ell+2*ell**2)*c**2).sum()
            assert wa <= wb+1.e-12
            weighted_a += wa
            weighted_b += wb
        close(2*mi, a)
        close(2*mi, b)
        assert weighted_a < weighted_b
        return mi
    before, after = run(p), run(p*keep/zmass)
    assert abs(before-after) > .001
    # Counterexample from NTR68, tested without Gaussian integration on tails.
    rows = []
    for a, b, e, h in product([1, 3], [1, 3], [1, -1], [1, -1]):
        rows.append((Q(3 if a == b else 1, 32), e*a, h*b))
    mean = lambda i, j: sum(w*f**i*g**j for w, f, g in rows)
    assert mean(0, 0) == 1 and mean(1, 1) == 0
    assert mean(2, 2)-mean(2, 0)*mean(0, 2) == 8
    for r in range(1, 10):
        assert mean(1, r) == mean(r, 1) == 0
    print(f"NTR22–25,57–61,68  Gaussian quadrature I={before:.10f}, selected I={after:.10f}")


def ld(a):
    sign, val = np.linalg.slogdet(a)
    assert sign > 0
    return val


def pub_price():
    """Fractional splits, noncommuting matrices and the exact joint cost."""
    rng = np.random.default_rng(200104)
    hits = nt = 0
    for k, l, r in ((1, 2, 2), (2, 3, 3), (5, 5, 4), (6, 8, 10)):
        d = k+l
        eye = np.eye(d)
        for _ in range(30):
            gen = rng.normal(size=(d, r))
            cov = gen@gen.T
            alias = np.diag(rng.uniform(0., 1., d))
            residual = np.diag(np.sqrt(1.-np.diag(alias)**2))
            close(alias.T@alias+residual.T@residual, eye)
            cc, e = alias@cov@alias, residual@cov@residual
            b = alias@cov@residual
            D = eye+cc
            inv = np.linalg.inv(D)
            H = eye-inv
            close(np.trace(inv@cc), np.trace(H))
            close(ld(eye+cov), ld(D)+ld(eye+e-b.T@inv@b))
            assert np.trace(H@H) <= 2*(ld(D)-np.trace(H))+2.e-11
            # Joint cost is strictly below separated cost on these ordinary draws.
            savings = ld(D[:k, :k])+ld(D[k:, k:])-ld(D)
            assert savings >= -1.e-11
            hits += savings > 1.e-4

            def twice_info(var):
                return ld(var[:k, :k])+ld(var[k:, k:])-ld(var)
            assert twice_info(eye+cov) <= ld(D)+twice_info(eye+e-b.T@inv@b)+1.e-10
            delta = rng.normal(size=d)
            cost = .5*(ld(D)-np.trace(H)+delta@inv@delta)
            noise = rng.normal(size=d)
            exact = (ld(D)+(noise+delta)@inv@(noise+delta)-noise@noise)/2
            tilt = delta@inv@noise-.5*(noise@H@noise-np.trace(H))
            close(exact, cost+tilt)
            for param in (0., 1.e-3, .2, 1., 4., 20.):
                mgf = (param*np.trace(H)-ld(eye+param*H))/2
                mgf += param**2/2*delta@inv@np.linalg.solve(eye+param*H, inv@delta)
                assert mgf <= param**2*cost+1.e-10
                nt += 1
    assert hits > 100
    print(f"NTR28–40  {nt} Gaussian tilt bounds, {hits} strict joint savings")


def algebra():
    """Pointwise drift inequalities and feedback bounds, no simulated trajectory."""
    rng = np.random.default_rng(200105)
    count = 0
    for d, m in ((1, 2), (3, 2), (8, 5), (10, 11)):
        for _ in range(125):
            c = rng.normal(size=(d, m))
            n = rng.normal(size=m)
            v = rng.normal(size=d)
            B = c@c.T
            trace = np.trace(B)
            assert v@B@v <= (v@v)*trace+1.e-10
            gamma = rng.random()
            t = -log(gamma)
            drift = gamma*(1+t)*trace+2*t*v@c@n-(v@v)*(n@n)/(2*gamma)
            assert drift <= gamma*(1+t+2*t*t)*trace+1.e-10
            # Joint row bound, including a highly inhomogeneous response.
            w = rng.exponential(size=m)
            w /= w.sum()
            h = rng.uniform(.1, 2.)
            ht = rng.exponential(size=m)**4
            H = w@ht
            ht *= h/H
            H = w@ht
            bell = (h+ht)*np.log1p(ht/h)
            K = (w@(ht*np.log(ht/H)))/H
            assert K >= -1.e-12
            assert w@bell <= H*K+(h+H)*log(1+H/h)+1.e-10
            delta2 = n*n
            phi = np.sqrt(h/(h+ht))*np.exp(delta2/(2*(h+ht)))
            assert w@delta2 <= 3*w@bell+2*(h+H)*log(h*(w@phi)/(h+H))+1.e-9
            count += 1
    # Strict upper triangular feedback for integrated rows.
    for d in (3, 4, 8, 16, 32):
        for _ in range(20):
            c = rng.random((d, d))/d
            m, n = rng.random((2, d))
            k = np.sqrt((c*c).sum(1))
            h = k@k
            u = np.zeros(d)
            for j in range(d-1, -1, -1):
                v = n+c[j+1:].T@u[j+1:]
                u[j] = m[j]+c[j]@v
                upper = m[j]+k[j]*np.linalg.norm(n)+k[j]*(k[j+1:]@u[j+1:])
                assert u[j] <= upper+1.e-12
            bound = (1+h*exp(h))*(np.linalg.norm(m)+sqrt(h)*np.linalg.norm(n))
            assert np.linalg.norm(u) <= bound
    print(f"NTR41–58  {count} scalar and matrix inequalities, 100 directed feedback systems")


def volterra():
    """Both common innovations and all signs in NTR49 on an affine Gaussian law."""
    prior = np.array([[1.2, .3, -.4, .1], [.3, 1., .28, .31],
                      [-.4, .28, 1.6, -.25], [.1, .31, -.25, .9]])
    inverse = np.linalg.inv(prior)
    k, w = quad(28)
    X = lambda t: [t*t+2*t, sin(t)]
    Y = lambda s: [s*s-3*s, sin(2*s)]
    dx = lambda t: np.array([2*t+2, np.cos(t)])
    dy = lambda s: np.array([2*s-3, 2*np.cos(2*s)])

    def post(t, s):
        cov = np.linalg.inv(inverse+np.diag([t, t, s, s]))
        m = cov@np.array(X(t)+Y(s))
        return m[:2], m[2:], cov[:2, 2:]
    omitted = []
    for t, s in product((0., .1, .27, .7, .93), repeat=2):
        k1, k2, k3, k4 = np.zeros((4, 2))
        for u, b in zip(k, w):
            q = s+(1-s)*u
            _, bb, c = post(t, q)
            bb1 = post(1., q)[1]
            k1 += (1-s)*b*c@(dy(q)-bb1)
            k2 += (1-s)*b*c@(bb1-bb)
            p = t+(1-t)*u
            aa, _, c = post(p, s)
            aa1 = post(p, 1.)[0]
            k3 += (1-t)*b*c.T@(dx(p)-aa1)
            k4 += (1-t)*b*c.T@(aa1-aa)
        close(k1+k2, post(t, 1.)[0]-post(t, s)[0])
        close(k3+k4, post(1., s)[1]-post(t, s)[1])
        omitted.extend([np.linalg.norm(k2), np.linalg.norm(k4)])
    assert min(omitted) > 1.e-7
    print("NTR49–52  50 affine identities with both nonzero feedback terms")


def maxwell():
    """Start with normal links and real tangential modes, integrate each Schur block."""
    rng = np.random.default_rng(200106)
    count = 0
    error = 0.
    for radius, n, width, beta in product((8, 16), (4, 7), (24, 51), (.6, 2.)):
        for j, ka, kb in ((1, 0, 0), (1, 1, 0), (1, 2, 3), (2, 3, 2)):
            m = 2*sin(pi*j/(2*n))
            kappa = 2*sqrt(sin(pi*ka/width)**2+sin(pi*kb/width)**2)
            lam = m*m+kappa*kappa
            gamma = 2*asinh(sqrt(lam)/2)
            for longitudinal in (True, False):
                size = 4*radius+1
                eye = np.eye(size)
                q = eye[2*radius+1:]
                node = eye[:2*radius+1]
                h = kappa if longitudinal else 0.
                a = m*m if longitudinal else lam
                steps = node[1:]-node[:-1]-h*q
                K = beta*(steps.T@steps+m*m*q.T@q+a*node.T@node)
                ext = rng.normal(size=(2, 2))
                ext = ext@ext.T
                ends = [0, 2*radius]
                K[np.ix_(ends, ends)] += ext
                c0 = m*m/lam if longitudinal else 1.
                normal = K[2*radius+1:, 2*radius+1:]
                cross = K[:2*radius+1, 2*radius+1:]
                tangent = K[:2*radius+1, :2*radius+1]-cross@np.linalg.solve(normal, cross.T)
                diff = np.diff(np.eye(2*radius+1), axis=0)
                expected = beta*c0*(diff.T@diff+lam*np.eye(2*radius+1))
                expected[np.ix_(ends, ends)] += ext
                close(tangent, expected)
                block = radius//4
                mid = np.diff(np.eye(block+1), axis=0)
                cut = beta*c0*(mid.T@mid+lam*np.diag([.5]+[1.]*(block-1)+[.5]))
                d0 = beta*c0*np.sinh(gamma)/np.tanh(block*gamma)
                theta = 1/np.cosh(block*gamma)
                close(np.linalg.inv(np.linalg.inv(cut)[np.ix_([0, block], [0, block])]),
                      d0*np.array([[1., -theta], [-theta, 1.]]))
                V = np.linalg.inv(K)

                def interface(r):
                    left = node[radius-r]+node[radius-r-1]+h*q[radius-r-1]
                    right = node[radius+r]+node[radius+r+1]-h*q[radius+r]
                    return sqrt(beta)*np.stack([left, right])

                F, G = interface(radius//4), interface(3*radius//4)
                T = np.concatenate([F, G])
                joint = np.eye(4)+T@V@T.T
                pos = lambda x: [radius-x, radius+x]
                A = node[pos(3*radius//8)]
                B = node[pos(5*radius//8)]
                prod = F@V@A.T@np.linalg.inv(A@V@A.T)@A@V@B.T@np.linalg.inv(B@V@B.T)@B@V@G.T
                close(prod, joint[:2, 2:])
                # Standardize without assuming that left and right are independent.
                first = np.linalg.cholesky(joint[:2, :2])
                second = np.linalg.cholesky(joint[2:, 2:])
                rho = np.linalg.svd(np.linalg.solve(first, joint[:2, 2:])
                                    @np.linalg.inv(second.T), compute_uv=False)
                assert max(rho) <= theta+1.e-10
                twice = ld(joint[:2, :2])+ld(joint[2:, 2:])-ld(joint)
                conditional = joint[:2, :2]-prod@np.linalg.solve(joint[2:, 2:], prod.T)
                close(twice, -np.log1p(-rho*rho).sum())
                risk = np.trace(np.linalg.solve(conditional, joint[:2, :2]-conditional))
                close(risk, sum(rho**2/(1.-rho**2)))
                assert twice <= risk+1.e-10
                # Integrate the squared posterior covariance. For these modes it is deterministic.
                if count % 7 == 0:
                    nodes, weights = quad(60)
                    base = T@V@T.T
                    D = np.array([np.diag([x, x, y, y]) for x, y in product(nodes, repeat=2)])
                    covs = np.linalg.solve(np.eye(4)+base@D, np.broadcast_to(base, D.shape))
                    hs = (covs[:, :2, 2:]**2).sum((1, 2))
                    val = hs@np.outer(weights, weights).ravel()
                    error = max(error, abs(val-twice))
                    close(val, twice, 2.e-8)
                count += 1
    print(f"NTR62–67  {count} Maxwell mode systems, max integral error {error:.2g}")


def controls():
    v1 = 1/tanh(pi/32)
    v3 = 1/tanh(3*pi/32)
    for c in (1, 3):
        assert (4*v1*v3/(v1+v3)**2)**c < 1.
    assert Q(1, 27)/Q(1, 8)**2 == Q(64, 27)
    assert 4*pi < 32 and 2-40*Q(1, 20) == 0
    for n in (32, 64, 128, 256, 512, 1024):
        assert 4*sin(pi/n)**2 < 1/log(n)
        assert 0 < tanh(1.)**n < 1
        assert 0 < 2*pi-2*n*asinh(sin(pi/n)) < 24/n**2
        assert 0 < 2*n*asinh(sin(pi/(n*n))) < 2*pi/n
        theta = 2*pi*np.arange(n)/n
        close(np.sin(theta)**2+np.cos(theta)**2, 1.)
    close(8*sin(pi/4)**2, 4.)
    for p, q, a, b in product(range(1, 6), repeat=4):
        assert (p*a+q*b)*(p*a**3+q*b**3)-(p*a*a+q*b*b)**2 == p*q*a*b*(a-b)**2
    for t, v, w in product((0., .25, .75, 1., 3.), repeat=3):
        a, b = 2*exp(-v*t), 3*exp(-w*t)
        close((a+b)*(v*v*a+w*w*b)-(v*a+w*b)**2, a*b*(v-w)**2)
    print("NTR69–72  U(1), both Maxwell limits, conformal pairs, fixed critical width, UV")


def projection_checks():
    """NTR73–76,82. Entire arbitrary masks, joint selector and arbitrary current spaces."""
    rng = np.random.default_rng(200107)
    count = 0
    for n in (8, 15, 36, 64):
        for k in (1, 3, 5):
            for _ in range(25):
                v = np.linalg.qr(rng.normal(size=(n, n)))[0]
                p = np.exp(rng.normal(size=n)*rng.uniform(1., 5.))
                p /= p.sum()
                phi = np.sqrt(p)
                clip = rng.uniform(-1., 1., n)
                q = (v[:, :k]**2).sum(1)/k
                close(q.sum(), 1.)
                a = exp(rng.uniform(.1, 5.))
                bad = p < a*q
                real = np.linalg.norm(v[:, :k].T@(phi*clip))
                assert real <= sqrt(k/a)*p[~bad].sum()+sqrt(p[bad].sum())+1.e-10
                lam = np.sort(rng.uniform(.1, 10., n))
                T = np.sqrt(lam[:, None])*v.T
                N = rng.normal(size=(n, 2))
                # Lifting a test space through the inverse above the cutoff.
                lifted = v[:, k:]@(N[k:, :]/np.sqrt(lam[k:, None]))
                P = np.linalg.qr(np.column_stack([v[:, :k], lifted]))[0]
                defect = 1.-np.linalg.norm(P.T@phi)**2
                best = np.linalg.lstsq(N, T@phi, rcond=None)[0]
                assert np.linalg.norm(T@phi-N@best)**2 >= lam[k]*defect-1.e-10
                count += 1
    print(f"NTR73–76,82  {count} clipped projections and lifted response spaces")


def static_currents():
    """Two separated SU(2) path couplings on great circles and a latent finite integral."""
    rng = np.random.default_rng(200108)
    n, z = 49, 13
    t = 2*pi*np.arange(n)/n
    freq = np.fft.fftfreq(n, 1./n)
    D = np.fft.ifft((1j*freq[:, None])*np.fft.fft(np.eye(n), axis=0), axis=0).real
    close(D@np.sin(t), np.cos(t))
    close(D+D.T, 0.)
    uu = np.column_stack([np.cos(t), np.sin(t), np.zeros((n, 2))])
    vv = np.column_stack([np.cos(t), np.zeros(n), np.sin(t), np.zeros(n)])
    checked = 0
    for beta in (.26, .57, .89):
        a, b, c, d, e = (unit(rng, z) for _ in range(5))
        P = mul(a, b, conj(c))
        Qe = mul(c, d, conj(e))
        T = .3*np.cos(t)+.25*np.sin(2*t)
        bare = np.exp(beta*(T[:, None]+uu@P.T))
        rear = np.exp(beta*(vv@Qe.T))
        outside = np.exp(.21*np.sin(t)-.36*np.cos(t))
        weight = bare[:, None, :]*rear[None, :, :]*outside[None, :, None]
        latent = weight/weight.sum(axis=2, keepdims=True)
        p = weight.sum(axis=2)
        p /= p.sum()
        u = p.sum(1)
        b0 = p.sum(0)
        ub = p/b0
        bu = p/u[:, None]
        j = (D@uu@P.T)[:, None, :]
        h = (D@vv@Qe.T)[None, :, :]
        M = (latent*j).sum(2)
        N = (latent*h).sum(2)
        C = (latent*j*h).sum(2)-M*N
        center = (M*bu).sum(1)
        close(D@np.log(ub), beta*((D@T)[:, None]+M))
        close(M@D.T, beta*C)
        close(D@np.log(ub)@D.T, beta**2*C)
        close(D@np.log(u), beta*(D@T+center))
        A = 2.+np.sin(2*t)
        inner = (latent*j**2).sum(2)-M**2
        outer = ((latent*j**2).sum(2)*bu).sum(1)-center**2
        S = ((outer-(bu*inner).sum(1))*u*A).sum()
        close(S, (p*A[:, None]*(M-center[:, None])**2).sum())
        # Arbitrary reference, first with true mixture, then with a reference endpoint.
        for mref in (center, M[:, 3]):
            T0 = D-np.diag(.5*beta*(D@T+mref))
            G = T0.T@(A[:, None]*T0)/beta
            eig, basis = np.linalg.eigh(G)
            phi = np.sqrt(ub)
            scores = .5*beta*(M-mref[:, None])
            close(T0@phi, scores*phi, 1.e-9)
            energy = ((T0@phi)**2*A[:, None]).sum(0)/beta
            close(energy, (A[:, None]*ub*scores**2).sum(0)/beta)
            assert np.all(energy >= eig[4]*(1.-((basis[:, :4].T@phi)**2).sum(0))-1.e-10)
            clip = .6+.3*np.cos(t[:, None]+t[None, :])
            close(T0@(phi*clip), phi*(D@clip+clip*scores), 1.e-9)
            assert np.all(np.sum((T0@(phi*clip))**2*A[:, None], axis=0)/beta
                          >= eig[4]*((ub*clip**2).sum(0)-((basis[:, :4].T@(phi*clip))**2).sum(0))
                          -1.e-10)
            checked += n
        # Reconstruct the centered score from mixed derivatives in B|u.
        K = 2.+np.cos(3*t)
        total = bound = 0.
        for i, w in enumerate(bu):
            lift = D.T*(w*K)
            L = lift@D
            psi = np.linalg.solve(L+np.outer(w, w), lift@C[i])
            close(beta*psi, M[i]-center[i])
            eig2 = np.linalg.eigvalsh(L/np.sqrt(np.outer(w, w)))[1]
            assert eig2 > 0.
            total += beta**2*u[i]*A[i]*(w@psi**2)
            bound += beta**2*u[i]*A[i]*(w@(K*C[i]**2))/eig2
        close(total, S)
        assert bound >= total-1.e-10
    print(f"NTR77–87  {checked} circle tests, ordered forces, covariance difference, conditional inverse")


def static_maxwell():
    rng = np.random.default_rng(200109)
    samples = 0
    for n, width, dist, beta in product((6, 9), (18, 43), (3, 7, 9), (.7, 2.5)):
        m = 2*np.sin(pi*np.arange(1, n)/(2*n))
        k = 2*np.sin(pi*np.arange(1, n)/width)
        lam = m*m+k*k
        c0 = np.r_[m*m/lam, np.ones(n-1)]
        gamma = np.tile(2*np.arcsinh(np.sqrt(lam)/2), 2)
        th = 1./np.cosh(gamma*dist)
        d = beta*c0*np.sinh(gamma)/np.tanh(dist*gamma)
        A = np.diag(1./c0)
        dmat = np.diag(d)
        E = np.diag(np.tile(d, 2))
        cross = np.column_stack([np.diag(d*th), np.diag(d*th)])
        for r in (0, 1, 3, 8):
            ext = rng.normal(size=(E.shape[0], r))
            off = np.diag(d*th)
            W = np.block([[np.zeros_like(off), off], [off, np.zeros_like(off)]])
            Cov = np.linalg.inv(E-W+ext@ext.T)
            root = np.linalg.cholesky(Cov)
            positive = np.maximum(0., np.linalg.eigvalsh(root.T@(W/2)@root))
            assert 2*positive.sum() <= (th/(1.-th)).sum()+1.e-10
            p1 = 2*dmat
            p0 = p1-cross@np.linalg.solve(E+ext@ext.T, cross.T)
            lower = np.diag(2*d*(1.-th*th))
            assert np.linalg.eigvalsh(p0-lower).min() >= -1.e-11
            assert np.linalg.eigvalsh(p1-p0).min() >= -1.e-11
            c = np.linalg.inv(p0)-np.linalg.inv(p1)
            score = np.sqrt(p1)@c@np.sqrt(p1)
            roots = np.linalg.eigvalsh(score)
            assert roots.min() >= -1.e-10
            assert roots.sum() <= (th*th/(1-th**2)).sum()+1.e-10
            assert roots.sum() <= np.expm1(np.log1p(roots).sum())+1.e-10
            val = np.trace(A@(p1-p0))/(4*beta)
            bound = .5*np.sum(np.sinh(gamma)/np.tanh(dist*gamma)*th*th)
            assert val <= bound+1.e-11
            gap = np.linalg.eigvalsh(np.sqrt(A)@p0@np.sqrt(A)).min()/beta
            assert gap >= 2*np.min(np.sinh(gamma)*np.tanh(dist*gamma))-1.e-10
            samples += 1
    print(f"NTR88–90,112,129,135  {samples} mixed Gaussian boundary spectra, retained longitudinal modes")


def shell_checks():
    """NTR91–96. Exact carrier on the line, shell costs and great-circle Hessians."""
    from math import erf

    rng = np.random.default_rng(200110)
    count = 0
    for n in (2, 3, 8, 16, 32):
        for _ in range(40):
            d = rng.random(n)+.01
            d *= .5/d.sum()
            s = rng.random(n)**3+.0001
            weights = d*d/s
            drop = weights/weights.sum()
            work = s@(drop/d)**2
            close(work, 1./weights.sum())
            assert work <= s.sum()/(d.sum()**2)+1.e-12
            eta, b = Q(int(rng.integers(1, 100)), 1200), Q(3, 4)
            xs = rng.random(n)
            xs /= xs.sum()
            assert s@(xs/d)**2 >= work-1.e-10
            m = Q(int(rng.integers(1, 100)), 100)
            h = eta/(1-b)+(m-eta/(1-b))/5**n
            for i in range(n):
                h = 5*h-4*eta/(1-b)
            assert h == m
            count += 1
    # q standard normal. k has shifted mean and altered inverse variance.
    # The reference OU gap is one and the constant projection is exact.
    nlines = 0
    nontrivial = 0
    for prec, mu in product((8., 32., 128., 512., 2048.), (0., 3., 6.)):
        eps = 2*sqrt(prec)/(1+prec)*exp(-mu**2*prec/(2*(1+prec)))
        slope = abs(prec-1)/2.
        r0 = sqrt(prec/2.)/slope
        cdf = lambda z: .5*(erf(r0*(z-mu/2))+erf(r0*(z+mu/2)))
        for a, b in [(0., .5), (.25, .5), (.51, .89)]:
            initial = cdf(a)
            nontrivial += ((1-b)*initial > eps)
            for n in (1, 3, 10):
                grid = np.linspace(a, b, n+1)
                s = np.array([slope**2*(cdf(r)-cdf(l))
                              for l, r in zip(grid, grid[1:])])
                best = 1./sum(np.diff(grid)**2/s)
                assert best >= (1-b)*((1-b)*initial-eps)-1.e-11
                nlines += 1
    assert nontrivial > 5
    # Directional covariant Hessian on S^3 for two normal magnetic staples.
    tested = 0
    for beta in (.35, 1.2, 2.):
        u = unit(rng, 1)[0]
        a, b, c, d, e, f = (unit(rng, 11) for _ in range(6))
        P = mul(a, b, conj(c))+mul(d, e, conj(f))
        pri = np.exp(rng.normal(size=(2, len(P))))

        def jet(u, prior):
            fac = np.exp(beta*(P@u))*prior
            p = fac/fac.sum()
            J = P-(P@u)[:, None]*u
            M = p@J
            cov = ((J-M).T*p)@(J-M)
            H = -(p@(P@u))*(np.eye(4)-np.outer(u, u))+beta*cov
            return M, H

        a, ha = jet(u, pri[0])
        b, hb = jet(u, pri[1])
        v = (a-b)/np.linalg.norm(a-b)
        exact = (ha-hb)@v
        for vec in np.eye(4):
            w = vec-u*(vec@u)
            w /= np.linalg.norm(w)
            dt = 1.e-5
            ups = np.cos(dt)*u+sin(dt)*w
            low = np.cos(dt)*u-sin(dt)*w
            rad = lambda t: np.linalg.norm(jet(t, pri[0])[0]-jet(t, pri[1])[0])
            close((rad(ups)-rad(low))/(2*dt), w@exact, 2.e-8)
            tested += 1
    print(f"NTR91–96  {count} optimized partitions, {nlines} normal tests, {tested} S³ derivatives")

def compressed_checks():
    """Arbitrary retained finite laws. Never substitute retained k for the original log."""
    rng = np.random.default_rng(20097)
    cross, negative_j, negative_h, observed = 0, 0, 0, 0

    def kl(a, b):
        return np.sum(a * (np.log(a)-np.log(b)), axis=-1)

    for i in range(260):
        n, m, j = 2+i%9, 2+i%7, 2+i%6
        p = np.exp(rng.normal(size=(n, m))*[.4, 1.2, 2.2, 4.5][i%4])
        p /= p.sum()
        k = p/p.sum(1)[:, None]
        q = p.sum(0)
        w = rng.uniform(.008, 1., (n, m)) if i%5 else np.ones_like(p)
        r = p*w
        tau = r.sum()
        r /= tau
        lam = r.sum(1)
        rb = r/lam[:, None]
        ru = r.sum(0)
        lk = np.log(k)
        direct = (r*(lk-np.log(q))).sum()
        M = rb@lk.T
        J = np.diag(M)[:, None]+np.diag(M)[None, :]-M-M.T
        expected = np.sum((rb[:, None]-rb[None, :])*(lk[:, None]-lk[None, :]), axis=-1)
        close(J, expected)
        negative_j += int(J.min() < -1.e-9)
        u = np.sqrt(lam)
        P = np.eye(n)-np.outer(u, u)
        H = -.5*P@(u[:, None]*J*u[None, :])@P
        A = u[:, None]*(rb-lam@rb)
        D = u[:, None]*(lk-lam@lk)
        close(H, (A@D.T+D@A.T)/2)
        sx, e = np.linalg.eigh(H)
        negative_h += int(sx[0] < -1.e-9)
        # A Gaussian observation of the positive eigenfunctions only needs linear MSE.
        s = sx[sx > 1.e-12]
        t = np.maximum(2*s-1., 0.)
        observed += int((t > 0).any())
        close(.5*np.log1p(t)+s/(1+t), np.where(2*s <= 1., s, .5+.5*np.log(2*s)))
        assert direct <= kl(ru, q)+np.sum(.5*np.log1p(t)+s/(1+t))+1.e-10
        assert kl(ru, q) <= -log(tau)+1.e-10
        # Independent posterior redraw after an arbitrary (non-Gaussian) disclosure.
        R = np.exp(rng.normal(size=(n, j)))
        R /= R.sum(1)[:, None]
        y = lam@R
        post = (lam[:, None]*R/y[None, :]).T
        ry = post@rb
        C = np.sqrt(y)[:, None]*post/u[None, :]
        charge = (post.T@(y[:, None]*post)*J).sum()/2
        close(charge, np.trace((np.eye(n)-C.T@C)@H))
        residual = 1.-np.sum((C@e)**2, axis=0)
        assert charge <= np.maximum(0., sx)@residual+1.e-10
        iuy = y@kl(ry, ru)
        iby = lam@kl(R, y)
        refund = (y[:, None]*post*kl(ry[:, None, :], k[None, :, :])).sum()
        close(direct, iuy+kl(ru, q)+charge-refund)
        assert iuy <= iby+1.e-10
        # Exact log factorization and one-column compression.
        X, Y = lk, np.eye(m)
        z = X[:, None, :]+Y[None, :, :]
        z -= (r[:, :, None]*z).sum((0, 1))
        gamma = np.einsum("ab,abi,abj->ij", r, z, z)/4
        eig = np.linalg.eigvalsh(gamma)[::-1]
        assert np.all(np.pad(eig, (0, n))[:n]+1.e-10 >= np.maximum(sx[::-1], 0.))
        # NTR114, joint likelihood change at the original density, posterior or noisy prediction.
        pb = p.sum(1)
        rho = rng.random(j)
        rho /= rho.sum()
        bprime = rng.uniform(.001, 1., (j, n))
        bprime /= bprime.sum(1)[:, None]
        prediction = bprime@k
        close(np.einsum("bu,by,by,yu->", p, R, rho[None, :]/R, prediction/q), 1.)
        cross += 1
    assert min(negative_h, negative_j, observed) > 0
    for m in (1, 2, 4, 8, 16, 32):
        D = np.ones((1, 1))
        while len(D) < m:
            D = np.block([[D, D], [D, -D]])
        S = np.kron(D, [[1., -1.], [-1., 1.]])
        v = np.arctanh(.4)
        M = (1+.4*S)@np.log(1+.4*S).T/(2*m)**2
        P = np.eye(2*m)-np.ones((2*m, 2*m))/(2*m)
        close(np.linalg.eigvalsh(P@M@P), np.repeat([0., .4*v/m], m))
        U, s, V = np.linalg.svd(v*S, full_matrices=False)
        X, Y = U[:, :m]*np.sqrt(s[:m]), V.T[:, :m]*np.sqrt(s[:m])
        close(X@Y.T, v*S)
        z = X[:, None, :]+Y[None, :, :]
        gamma = np.einsum("ij,ijk,ijl->kl", 1+.4*S, z, z)/(4*(2*m)**2)
        assert np.linalg.eigvalsh(gamma)[0] >= .6*v/(2*sqrt(m))-1.e-10
        close(s.sum()/(2*m), v*sqrt(m))
    print(f"NTR97–108,114  {cross} retained laws, {negative_j} signed tables,"
          f" {negative_h} indefinite or negative, {observed} above threshold, 6 Walsh sizes")


def endpoint_checks():
    """Endpoint tangent conditional covariance, sphere distance, and genuine mixed insertions."""
    rng = np.random.default_rng(20109)
    nodes, weights = np.polynomial.legendre.leggauss(36)
    nodes, weights = (1.+nodes)/2, weights/2
    count = 0
    for _ in range(18):
        # Open interval partition, finite random integrand, unit quaternion endpoint on S³.
        f = rng.normal(size=(5, 4, 4))*.4
        prior = rng.uniform(.2, 1., (5, 4))
        d = rng.uniform(.15, 1.8)
        u, v = unit(rng, 2)
        v -= (u@v)*u
        v /= np.linalg.norm(v)

        def field(t):
            b = np.cos(d*t)*u+sin(d*t)*v
            db = d*(-sin(d*t)*u+np.cos(d*t)*v)
            kernel = prior*np.exp(f@b)
            k = kernel.sum(1)/kernel.sum()
            T = (kernel*(f@db)).sum(1)/kernel.sum(1)
            return k, T

        k0, k1 = field(0.)[0], field(1.)[0]
        K, T = (np.array(a) for a in zip(*(field(t) for t in nodes)))
        exact = (k1-k0)@(np.log(k1)-np.log(k0))
        close(weights@T@(k1-k0), exact)
        mixed = (K*(T-(K*T).sum(1)[:, None]))@T.T
        close(weights@mixed@weights, exact)
        dist = 2*np.arccos(np.sqrt(k1)@np.sqrt(k0))
        length = weights@np.sqrt(np.maximum(0., np.diag(mixed)))
        assert dist <= length+2.e-6
        assert length**2 <= weights@np.diag(mixed)+1.e-10
        count += 1
    # One and two magnetic couplings on a finite strip with independent edge energies.
    for _ in range(12):
        base = rng.uniform(.1, 1., (4, 3))
        S1 = rng.uniform(-1., 1., (4, 3))
        S2 = rng.uniform(-1., 1., (1, 3))
        # No direct interaction between u and the outer cell at inner strength zero.
        base = base[:, :1]*base[:1, :]

        def state(x, y):
            p = base*np.exp(x*S1+y*S2)
            p /= p.sum()
            pu = p.sum(1)
            pc = p/pu[:, None]

            def cov(a, b):
                conditional = (pc*a*b).sum(1)-(pc*a).sum(1)*(pc*b).sum(1)
                total = (p*a*b).sum()-(p*a).sum()*(p*b).sum()
                return conditional-total

            return pu, (pc*S2).sum(1)-(p*S2).sum(), cov(S2, S2), cov(S1, S2)

        pu, derivative, _, _ = state(1., 1.)
        diff = np.log(pu)-np.log(state(1., 0.)[0])
        close(state(0., 0.)[0], state(0., 1.)[0])
        one = sum(w*y*(-state(1., y)[2]) for y, w in zip(nodes, weights))
        close(derivative+one, diff)
        close(pu@one, pu@diff)
        two = sum(wx*wy*state(x, y)[3] for x, wx in zip(nodes, weights)
                  for y, wy in zip(nodes, weights))
        close(two, diff)
        curve = [state(1., y) for y in nodes]
        length = weights@np.sqrt([prob@(score**2) for prob, score, _, _ in curve])
        assert length+5.e-8 >= 2*np.arccos(np.sqrt(pu)@np.sqrt(state(1., 0.)[0]))
    # Exact cancellation for arbitrary first closed interface, including many nested layers.
    for m in range(1, 15):
        values = [Q(int(rng.integers(-400, 400)), j+3) for j in range(m+1)]
        delta = sum((-1)**(m-sum(c))*values[c.index(0) if 0 in c else m]
                    for c in product((0, 1), repeat=m))
        assert delta == values[m]-values[m-1]
    print(f"NTR109–122  {count} group paths, 12 magnetic squares, 14 exact corner sums")


def slit_checks():
    """Four changing opening groups with only the adjacent time link in the score."""
    from itertools import permutations
    rng = np.random.default_rng(20123)
    x, w = np.polynomial.legendre.leggauss(40)
    x, w = (x+1)/2, w/2
    ntests = 0
    for beta in (.15, .7, 1.3):
        first, last = unit(rng, 4), unit(rng, 4)
        theta = np.arccos((first*last).sum(1))
        # At each u, v is an entire four-slit time-neighbor collection.
        v = unit(rng, 4*5*9).reshape((5, 9, 4, 4))
        prior = np.exp(rng.normal(size=(5, 9)))

        def jet(j, speed):
            score = beta*np.einsum("abif,if->ab", v, speed)
            p = prior*np.exp(beta*np.einsum("abif,if->ab", v, j))
            p /= p.sum()
            pu = p.sum(1)
            cond = p/pu[:, None]
            E = (cond*score).sum(1)
            force = E-(p*score).sum()
            signed = ((p*score**2).sum()-(p*score).sum()**2
                      -(cond*score**2).sum(1)+E**2)
            return pu, force, signed

        def corner(mask):
            j = np.array([last[i] if mask & (1 << i) else first[i] for i in range(4)])
            return j

        prob = {mask: jet(corner(mask), first)[0] for mask in range(16)}
        payment = {}
        for mask, i in product(range(16), range(4)):
            bit = 1 << i
            if mask & bit:
                continue
            u = first[i]
            t = theta[i]
            direction = (last[i]-np.cos(t)*u)/sin(t)
            j, vel = corner(mask), np.zeros_like(first)
            integrated = np.zeros(5)
            for s, weight in zip(x, w):
                j[i] = np.cos(s*t)*u+sin(s*t)*direction
                vel[i] = t*(-sin(s*t)*u+np.cos(s*t)*direction)
                _, force, _ = jet(j, vel)
                integrated += weight*force
            payment[mask, i] = integrated
            close(integrated, np.log(prob[mask | bit]/prob[mask]))
        exact = np.log(prob[15]/prob[0])
        for seq in permutations(range(4)):
            m = 0
            values = []
            for i in seq:
                values.append(payment[m, i])
                m |= 1 << i
            close(np.sum(values, axis=0), exact)
            assert np.all(np.max(values, axis=0)+1.e-10 >= exact/4)
            ntests += 1
        chord = last-first
        total = sum(weight*s*jet(first+s*chord, chord)[2] for s, weight in zip(x, w))
        close(prob[15]@total, prob[15]@exact)
    print(f"NTR123–129  {ntests} orders across 96 single-slit paths, 3 signed time responses")


def swap_checks():
    rng = np.random.default_rng(20130)
    nnegative = 0
    for k in range(90):
        n, m = 3+k%4, 2+k%5
        h = rng.normal(size=(n, m))
        p = np.exp(h+rng.normal(size=(n, 1))+rng.normal(size=(1, m)))
        p /= p.sum()
        keep = rng.uniform(size=p.shape)
        keep[keep < .33] = 0.
        keep[0, 0] = 1.
        r = p*keep
        r /= r.sum()
        x, y = np.where(r > 0)
        lam = r[x, y]
        z = h[x, y]
        swap = z[:, None]+z[None, :]-h[x[:, None], y]-h[x, y[:, None]]
        u = np.sqrt(lam)
        P = np.eye(len(u))-np.outer(u, u)
        H = -.5*P@(u[:, None]*swap*u[None, :])@P
        eig, U = np.linalg.eigh(H)
        nnegative += int(eig[0] < -1.e-9)
        e = U/u[:, None]
        rho = (e[:, None, :]-e[None, :, :])**2
        close(rho@eig, swap, 1.e-8)
        assert np.all(rho@np.maximum(eig, 0.)+1.e-8 >= swap)
        s = eig[eig > 0.]
        b = 1./(np.sqrt(1.+16*s**2)+4*s)
        close(b*b+8*s*b, 1.)
        phi0 = np.log((1.+b)/(2*np.sqrt(b)))
        phi1 = 4*s*b/(1.+b)
        phi = phi0+phi1
        assert np.all(phi <= np.minimum(2*s, .5*np.log1p(8*s)+.5)+1.e-12)
        price = (phi0+(e[:, eig > 0.]**2)*phi1).sum(1)
        close(lam@price, phi.sum())
        info = np.log(p[x, y]/(p.sum(1)[x]*p.sum(0)[y]))
        assert p[x, y]@np.exp(info-price) <= 1.+1.e-10
        # ME54-58. No positive-root cutoff in the pointwise price.
        W = e[:, eig > 0.]*np.sqrt(s)
        G = np.log(np.maximum(1.,2*s))/2 + np.minimum(.5,s)
        assert np.all(G <= phi+1.e-12)
        Cp = (np.log(np.maximum(1.,2*s))/2 + e[:, eig > 0.]**2*np.minimum(.5,s)).sum(1)
        close(lam@Cp, G.sum())
        assert p[x,y]@np.exp(info-Cp) <= 1.+1.e-10
        Cn = -np.log(np.exp(-np.sum((W[:,None]-W[None,:])**2,axis=-1))@lam)
        assert p[x,y]@np.exp(info-Cn) <= 1.+1.e-10
        assert lam@Cn <= -(lam@np.log(lam))+1.e-10
    a = 1.e-14
    s = 2*np.log(9)*a*(1-a)
    assert 0 < s < 1.e-12
    assert .81*(np.exp(-s*(1-a)/a)+np.exp(-s*a/(1-a))) < 1 < 2*.81
    print(f"NTR130–134 + ME54–58  90 sparse swap spectra, {nnegative} with negative roots, one rare mode")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    parser = argparse.ArgumentParser()
    parser.add_argument("--lean", action="store_true")
    args = parser.parse_args()
    names = manifest()
    geom()
    chains()
    linear_response()
    posterior_quadrature()
    pub_price()
    algebra()
    volterra()
    maxwell()
    controls()
    projection_checks()
    static_currents()
    static_maxwell()
    shell_checks()
    compressed_checks()
    endpoint_checks()
    slit_checks()
    swap_checks()
    if args.lean:
        lean(names)

