"""Finite strip identities and variational checks for DB. No external inputs."""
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

base = Path(__file__).resolve().parent


def audit():
    core = base.parents[3] / "VerifiedCore"
    toolchain = (core / "lean-toolchain").read_text().strip()
    assert toolchain == "leanprover/lean4:v4.32.0"
    pkgs = sorted((core / ".lake/packages").glob("*/.lake/build/lib/lean"))
    assert pkgs and any((p / "Mathlib").is_dir() for p in pkgs)
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, pkgs)))
    path = base / "Audit.lean"
    code = path.read_text()
    assert not re.search(r"\b(?:admit|sorry|axiom|unsafe)\b", code)
    names = re.findall(r"^theorem (\w+)", code, re.M)
    assert names and len(names) == len(set(names))
    reports = re.findall(r"^#print axioms (\w+)", code, re.M)
    assert sorted(names) == sorted(reports)
    job = subprocess.run(["elan", "run", toolchain, "lean", "-j2",
                          "-DwarningAsError=true", str(path)],
                         env=env, text=True, stdout=subprocess.PIPE,
                         stderr=subprocess.STDOUT)
    print(job.stdout, end="")
    job.check_returncode()
    listed = re.findall(r"'Bow214\.(\w+)' depends on axioms: \[([^\]]+)\]",
                        job.stdout)
    listed += [(x, "") for x in re.findall(
        r"'Bow214\.(\w+)' does not depend on any axioms", job.stdout)]
    assert sorted(x for x, _ in listed) == sorted(names)
    for name, ax in listed:
        assert not ax or set(ax.split(", ")) <= {
            "propext", "Classical.choice", "Quot.sound"}, (name, ax)
    print(toolchain, len(listed), "theorems individually checked")


def close(a, b, tol=3e-10):
    assert np.allclose(a, b, atol=tol, rtol=tol), np.max(np.abs(a-b))


def le(a, b, tol=3e-10):
    assert np.all(np.asarray(a) <= np.asarray(b) + tol*(1+np.abs(b))), (
        np.max(np.asarray(a)-np.asarray(b)))


def prodref(p):
    # The two last axes are private. Allow non-unit total mass.
    return (p.sum(-1, keepdims=True)*p.sum(-2, keepdims=True)
            / p.sum((-1, -2), keepdims=True))


def cmi(p):
    return np.log(p/prodref(p))


def norm_gap(f, m, verify=False):
    """Counting base. Normalize each z only for numerical stability."""
    assert m >= 2 and np.all(f > 0)
    mass = f.sum(axis=(-2, -1))
    p = f / mass[..., None, None]
    k = p**(1-1/m)
    if m == 2:
        sigma = np.linalg.svd(k, compute_uv=False)[..., 0]
    else:
        def mv(x, v):
            return (x @ v[..., None])[..., 0]
        kt = k.swapaxes(-1, -2)
        a = np.ones_like(p[..., 0])
        b = np.ones_like(p[..., 0, :])
        for step in range(90):
            u, v = mv(k, b)**(1/(m-1)), mv(kt, a)**(1/(m-1))
            err = max(abs(np.log(u/a)).max(), abs(np.log(v/b)).max())
            a, b = u, v
            if err < 1.e-12:
                break
        else:
            raise AssertionError((m, err))
        mass_a, mass_b = (a**m).sum(-1), (b**m).sum(-1)
        close(mass_a, mass_b)
        a /= mass_a[..., None]**(1/m)
        b /= mass_b[..., None]**(1/m)
        sigma = (a*mv(k, b)).sum(-1)
        close(sigma, mass_a**((m-2)/m))
        if verify:
            r = (mv(k, b)/a**(m-1)).max(-1)
            s = (mv(kt, a)/b**(m-1)).max(-1)
            close(sigma, sigma**(1-2/m)*(r*s)**(1/m))
            scaled = k/(a[..., :, None]*b[..., None, :])**((m-2)/2)
            close(sigma, np.linalg.svd(scaled, compute_uv=False)[..., 0])
            # Arbitrary trial vectors independently test the two enclosures.
            ta = p[..., 0]**(1/(2*m))
            tb = p[..., 0, :]**(1/(3*m))
            ta = ta/(ta**m).sum(-1, keepdims=True)**(1/m)
            tb = tb/(tb**m).sum(-1, keepdims=True)**(1/m)
            h = (ta*mv(k, tb)).sum(-1)
            r = (mv(k, tb)/ta**(m-1)).max(-1)
            s = (mv(kt, ta)/tb**(m-1)).max(-1)
            le(h, sigma)
            le(sigma, h**(1-2/m)*(r*s)**(1/m))
            scaled = k/(ta[..., :, None]*tb[..., None, :])**((m-2)/2)
            le(sigma, np.linalg.svd(scaled, compute_uv=False)[..., 0])
    le(sigma, 1.)
    gain = (mass*sigma**(m/(m-1))).sum()
    return f.sum()-gain


def check_gap(p, mu, m, verify=False):
    close(p.sum(), 1.)
    j, mass = cmi(p), mu.sum()
    k2 = np.sum(mu**2/p)
    q = m/(m-1)
    gap = norm_gap(mu, m, verify)
    raw = np.sum(mu*np.exp(-cmi(mu)/m))
    le(mass-gap, mass)
    le((raw/mass)**q, 1-gap/mass)
    if m >= 3:
        le(1-gap/mass, (raw/mass)**(m*(m-3)/(m-1)**2))
    for d in (0., .08, .5, 1., 4., 25., 100.):
        escaped = mu[j > d].sum()
        tail = q*mass**(1/m)*k2**(1/(2*q))*math.exp(-min(1/m, .5/q)*d)
        le(escaped, gap + tail)
        if p is mu:
            le(escaped, gap + q*math.exp(-d/m))
        for v in (.1, 2., 7.):
            le(gap, escaped+k2*math.exp(-v)+(mass*(d+v)+1/math.e)/(m-1))
    return gap


def trial_tables():
    rng = np.random.default_rng(214)
    n = 0
    for run in range(64):
        shape = (1+run % 4, 2+run % 6, 3+run % 8)
        p = np.exp(rng.standard_normal(shape)*(1+run % 3))
        p /= p.sum()
        fake = prodref(np.exp(rng.standard_normal(shape)))
        fake /= fake.sum()
        joint = np.sum(p*np.sqrt(fake/prodref(p)))
        le(joint, 1.)
        for m in (2, 3, 4, 5, 9, 32, 90):
            for mu in (p, p*np.exp(rng.normal(size=shape))):
                d = check_gap(p, mu, m, True)
                a = np.sum(mu**(1-1/m)*fake**(1/m))
                le(a**(m/(m-1)), mu.sum()-d)
                n += 1
    print("positive table comparisons", n)


def kl(p, q):
    return np.sum(p*np.log(p/q))


def normalized(p):
    return p/p.sum()


def fit(h, cuts):
    """Log of geometric mean of the fitted conditional products."""
    out = np.zeros_like(h)
    for l, r in cuts:
        out += np.log(h.sum(l, keepdims=True)*h.sum(r, keepdims=True)
                      /h.sum(l+r, keepdims=True))
    return out/len(cuts)


def coupled(f, cuts, m):
    assert m > 3
    h = np.ones_like(f)
    stream = []
    for step in range(128):
        u = np.exp((1-1/m)*np.log(f)+fit(h, cuts)/m)
        err = abs(np.log(u/h)).max()
        stream.append((math.log(h.sum()), err))
        h = u
        if err < 8.e-13:
            break
    else:
        raise AssertionError((m, err))
    for val, diff in stream:
        le(abs(val-math.log(h.sum())), diff*m/(m-3))
    law = normalized(h)
    obj = kl(law, f)+np.sum(law*(np.log(law)-fit(law, cuts)))/(m-1)
    close(-obj, math.log(h.sum()))
    return h


def dihedral(p):
    # Edges are given in cyclic order. A reflection also flips every edge.
    n = p.ndim
    assert n == 16
    images = []
    for k in range(4):
        turn = np.roll(np.arange(n), 4*k)
        images.extend((p.transpose(turn), p.transpose(turn[::-1])))
    return sum(images)/8


def union_tests():
    rng = np.random.default_rng(2026214)
    cuts = []
    for i in range(0, 16, 4):
        cuts.extend([((i,), (i+2, i+3)), ((i, i+1), (i+3,))])
    p = dihedral(normalized(np.exp(2*rng.normal(size=(2,)*16))))
    w = np.maximum.reduce([np.log(p)-fit(p, [c]) for c in cuts])
    close(dihedral(w), w)
    trial = normalized(p*np.exp(rng.normal(size=p.shape)))
    sym = dihedral(trial)
    dsym = kl(sym, p)
    info = np.sum(sym*(np.log(sym)-fit(sym, cuts)))
    for cut in cuts:
        close(info, np.sum(sym*(np.log(sym)-fit(sym, [cut]))))
    fair = np.sum(trial*(np.log(trial)-fit(trial, cuts)))
    le(info, fair+kl(trial, sym))
    close(kl(trial, p), dsym+kl(trial, sym))
    for m in (4, 7):
        q = m/(m-1)
        x = coupled(p, cuts, m)
        close(x, dihedral(x))
        le(-math.log(x.sum()), dsym+info/(m-1))
        le(dsym+info/(m-1), kl(trial, p)+fair/(m-1))
        for f in (p, trial, 2*sym):
            h = coupled(f, cuts, m)
            u = normalized(h)
            g = h.sum()
            le(g, f.sum())
            close(g**(1/q), np.exp(np.log(f)/q + fit(u, cuts)/m).sum())
            for nu in (p, trial, sym):
                val = kl(nu, f)+np.sum(nu*(np.log(nu)-fit(nu, cuts)))/(m-1)
                cost = np.sum(nu*(fit(nu, cuts)-fit(u, cuts)))
                close(val+math.log(g), q*kl(nu, u)-cost/(m-1))
                le((m-2)*kl(nu, u)/(m-1), val+math.log(g))
            cover = math.sqrt(np.sum(f*f/p))
            for d, v in product((.05, .3, 2., 200.), (.1, 4., 12.)):
                low = f[w <= d].sum()
                floor = max(0., low-cover**2*math.exp(-v))
                le(floor**q*math.exp(-(d+v)/(m-1)), g)
                le(g, low+q*len(cuts)*cover*math.exp(-d/(len(cuts)*m)))
    # On one split the coupled fixed point equals the two-vector computation.
    for m in (4, 5, 9):
        f = trial.reshape(-1, 4, 4)
        h = coupled(f, [((1,), (2,))], m)
        close(h.sum(), f.sum()-norm_gap(f, m))
    print("joint tests", len(cuts), "cuts", p.size, "states, D4 entropy and fixed point")


def schatten(a, p):
    return np.linalg.norm(np.linalg.svd(a, compute_uv=False), ord=p)


def positive_transfer():
    rng = np.random.default_rng(2145)
    runs = 0
    for n in (3, 6, 11):
        for trial in range(5):
            h = rng.exponential(size=(n, n))
            if trial == 0:
                h = np.diag(np.linspace(1., .1, n))+1.e-8*h
            s = h@h.T
            s /= np.linalg.norm(s, 2)
            lam, vec = np.linalg.eigh(s)
            lam, vec = lam[::-1], vec[:, ::-1]
            gate = rng.random(size=s.shape)
            if trial == 0:
                gate = np.ones_like(s)
                gate[0, :] = 0.
            a = gate*s
            b = s-a
            z = np.sum(s*s)
            # Wall powers from the ordinary pair law only.
            joint = s*s/z
            k = np.sqrt(joint)
            close(k/np.linalg.norm(k, 2), s)
            close(1/np.linalg.norm(k, 2)**2, z)
            wall = np.sqrt(joint.sum(0))
            internal = np.exp(rng.normal(size=(n, n, 2, 3, 4)))
            internal /= internal.sum((2, 3, 4), keepdims=True)
            strip = s[..., None, None, None]*internal
            p = joint[..., None, None, None]*internal
            fake = normalized(p*np.exp(rng.normal(size=p.shape)))
            fxy = fake.sum((2, 3, 4))
            x, y = fxy.sum(1), fxy.sum(0)
            uv = np.sqrt(np.outer(x, y))
            cost = kl(fake, uv[..., None, None, None]*strip)
            le(0., cost)
            close(cost, kl(fake, p)-kl(fxy, joint)/2
                  +kl(fxy, np.outer(x, y))/2-math.log(z)/2)
            close(kl(fake, np.outer(wall, wall)[..., None, None, None]*strip),
                  cost+kl(x, wall**2)/2+kl(y, wall**2)/2)
            for j in (1, 2, 3, 5):
                power = np.linalg.matrix_power(s, 2*j-1)
                norm = np.sum(power*s)
                close(norm, np.sum(lam**(2*j)))
                rad = joint*z/norm*power/s
                close(rad.sum(), 1.)
                close(rad, normalized(np.linalg.matrix_power(k, 2*j-1)*k))
                close(np.sum(rad**2/joint), z*np.sum(power*power)/norm**2)
                le(np.sum(rad**2/joint), z**2)
                le(1/z, wall@power@wall)
                close(norm*np.sum(rad*gate), np.sum(a*power))
            for r in range(1, min(4, n)):
                runs += 1
                v = vec[:, :r]
                pi = v@v.T
                co = np.eye(n)-pi
                d = np.linalg.norm(v, axis=1)
                tail = lam[r]
                beta = np.linalg.norm(a@d)+np.linalg.norm(a.T@d)
                le(np.linalg.norm(a@pi, 2)+np.linalg.norm(pi@a, 2), beta)
                le(d@a@d, d@s@d)
                le(0., d@a@d-np.sum(pi*a))
                le(d@a@d-np.sum(pi*a), d@s@d-np.sum(pi*s))
                for cut in (.5, 2., 8., 65.):
                    u = rng.exponential(size=n)
                    u /= np.linalg.norm(u)
                    trunc = np.maximum(0., u-cut*d)
                    le(np.linalg.norm(pi@trunc), d@trunc)
                    le(d@trunc, 1/cut)
                    le(np.linalg.norm(a, 2), tail+cut**(-2)+cut*beta)
                for j in (1, 2, 4):
                    exp = 2*j
                    w = a@np.linalg.matrix_power(a.T@a, j-1)
                    ap = schatten(a, exp)
                    sp = schatten(co@s, exp)
                    close(schatten(w, exp/(exp-1)), ap**(exp-1))
                    close(np.sum(w*a), ap**exp)
                    le(ap**exp, np.sum(w*s))
                    ap_err = r*np.linalg.norm(a@pi, 2)
                    le(np.sum(w*s), ap_err+ap**(exp-1)*sp)
                    le(max(0., ap-sp)**exp, ap_err)
                    ztot = np.sum(lam**exp)
                    zinsert = np.sum(np.linalg.matrix_power(s, exp-1)*a)
                    le(zinsert, ztot-schatten(b, exp)**exp)
                    le(zinsert, ap_err+sp**(exp-1)*ap)
                    for t in (0., .4, 1., 1.3, 2.):
                        psi = t*np.exp(2j*np.pi*rng.random(size=a.shape))
                        l = b+psi*a
                        hard = schatten(l, exp)**exp
                        soft = schatten(b+t*a, exp)**exp
                        le(hard, soft)
                        le(soft, ztot+max(0., t**exp-1)*zinsert)
                        le(np.linalg.norm(l-pi-co@l@co, "fro"),
                           math.sqrt(r)*(2*(1-lam[r-1])+(1+t)*beta))
                f = vec[:, r]
                g = np.sign((f@b@f)*np.outer(f, f))
                signed = b+g*a
                upper = np.linalg.norm(co@signed@co, 2)
                le(abs(f@b@f)+abs(f)@a@abs(f), upper)
                le(2*np.sum(np.maximum(0., -np.outer(f, f))*a), upper-tail)
                if trial == 0 and r == 1:
                    close(np.linalg.norm(a, 2), tail, 1.e-6)
                    close(np.linalg.norm(signed, 2), 1., 1.e-6)
    print("asymmetric insertions", runs, "projection, PSD powers, phases, entropy")


def one_wall_tests():
    rng = np.random.default_rng(5514)
    checks = 0
    for n in (6, 8, 10):
        h = rng.exponential(size=(n, n))
        sr = h@h.T
        s = sr+sr[::-1, ::-1]
        s /= np.linalg.norm(s, 2)
        z = np.sum(s*s)
        v, u = np.linalg.eigh(s)
        w = np.sqrt(np.diag(s@s)/z)
        r = np.outer(u[:, -1], u[:, -1])
        d = abs(u[:, -1])
        g = s*rng.random(size=s.shape)
        close(w, w[::-1])
        q = w.copy()
        prev = 0.
        for k in range(1, 6):
            q = s@q
            close(q, q[::-1])
            ratio = q/w
            mass = q@q
            le(ratio, np.sqrt(z))
            le(1/z, mass)
            law = s*s/z
            weighted = (ratio**2/mass)[:, None]*law
            close(weighted.sum(), 1.)
            le(np.sum(weighted**2/law), z**2)
            close(weighted/weighted.sum(1)[:, None], law/law.sum(1)[:, None])
            # Evaluate using the stable positive expression for the difference.
            err = np.sum((u.T@q)**2*np.maximum(0., 1-v))
            close(q@(q-s@q), err)
            le(prev, err**(1/(2*k)))
            prev = err**(1/(2*k))
            rem = np.linalg.norm(q-r@q)
            le(rem**2*(1-v[-2]), err)
            for cut in (.005, .2, .5):
                part = u[:, v > cut]
                diag = np.linalg.norm(part, axis=1)
                le(cut**(k+1)*diag, np.sqrt(z)*q)
                le(cut**(k+1)*np.linalg.norm(g@part, 2),
                   np.sqrt(z)*(np.linalg.norm(g@d)+rem))
            for b in (.8, .95, 1., 1.2):
                mark = q <= b*w
                dark = mark[:, None]*s*mark[None, :]
                light = (~mark)[:, None]*g
                close(np.sum(weighted[mark])*mass, np.linalg.norm(q*mark)**2)
                le(b*b*np.sum(law[~mark]), mass*np.sum(weighted[~mark]))
                diff = np.linalg.norm(q*mark-np.linalg.matrix_power(dark, k)@(w*mark))
                le(diff, k*np.linalg.norm(mark[:, None]*s*(~mark), 2))
                le(np.linalg.norm(d*mark), math.sqrt(z)*b)
                le(d@g@d, np.linalg.norm(d*mark)+np.linalg.norm(light, "fro"))
                le(np.sum(light*light), np.sum(light*s))
                le(np.sum(light*s), np.linalg.norm(light, 2)*np.trace(s))
                for t in (1., 2., 8.):
                    le(np.linalg.norm(light, 2),
                       t/b*np.linalg.norm(g.T@q)+math.sqrt(z)/t)
                for j in (1, 2, 4):
                    f = np.trace(np.linalg.matrix_power(dark, 2*j))
                    bias = np.sum(mark*np.diag(np.linalg.matrix_power(s, 2*j)))
                    leakage = np.sum((s*mark[:, None]*(~mark)[None, :])**2)
                    le(f, bias)
                    le(bias-f, 2**(2*j-1)*leakage)
                    le(np.linalg.norm(dark, 2)**(2*j), f)
                    le(f, z*np.linalg.norm(dark, 2)**(2*j-2))
                checks += 1
    # An even leading block, a larger odd root and an invisible component.
    # The one-wall moment improves the unrestricted second-root estimate.
    plus = np.array([1., 1., 0.])/math.sqrt(2)
    minus = np.array([1., -1., 0.])/math.sqrt(2)
    extra = np.array([0., 0., 1.])
    s = (np.outer(plus, plus)+.8*np.outer(minus, minus)
         +.3*np.outer(extra, extra))
    z = np.sum(s*s)
    w = np.sqrt(np.diag(s@s)/z)
    close(w@minus, 0.)
    for k in (1, 3, 7, 10):
        h = np.linalg.matrix_power(s, k)@w
        close(h/w, [1., 1., .3**k])
        close(h@(h-s@h), .3**(2*k)*.7*w[-1]**2)
        m = h <= .5*w
        hidden = m[:, None]*s*m[None, :]
        close(np.linalg.norm(hidden, 2), .3)
        weighted = (h*h/(h@h)/(w*w))[:, None]*(s*s/z)
        close(np.sum(weighted[m])*(h@h), .3**(2*k)*w[-1]**2)
        for j in (1, 2, 4):
            close(np.trace(np.linalg.matrix_power(hidden, 2*j)), .3**(2*j))
    print("wall filters", checks, "odd second root 0.8, residual norm 0.3")


def vectors(length):
    return np.array(list(product((-1., 1.), repeat=length)))


def transfer(n, bx, bt):
    states = vectors(n)
    potential = np.sum(states*np.roll(states, 1, axis=1), axis=1)
    return np.exp(bx*(states@states.T)
                  +bt*(potential[:, None]+potential[None, :])/2)


def square_tensors(h, bx, bt, theta):
    """An Ising rectangle [0,4] x [0,h] in a doubled periodic box.
    theta gives the normalization of the nearest-column transfer.
    q[a,c,d,mid,l,r]. The columns a,c run from bottom to top.
    """
    column = vectors(h-1)
    endpoints = vectors(2)
    b = vectors(3)
    n = len(column)
    f = np.empty((4, 4, n, n))
    layers = []
    for s in endpoints:
        layer = np.column_stack((np.full(n, s[0]), column, np.full(n, s[1])))
        layers.append(np.sum(layer[:, :-1]*layer[:, 1:], axis=1))
    for i, j in product(range(4), repeat=2):
        f[i, j] = np.exp(bx*(column@column.T+endpoints[i]@endpoints[j]/2)
                         +bt*(layers[i][:, None]+layers[j][None, :])/2)
    code = lambda x: int(sum(2**j for j, u in enumerate(x[::-1]) if u > 0))
    zid = {tuple(s): j for j, s in enumerate(endpoints)}
    idx = np.array([[[code([s[0], *a, s[1], *t[::-1]]) for t in column]
                     for a in column] for s in endpoints])
    for i, j in product(range(4), repeat=2):
        q = np.empty((n, n, 8, 2, 2, 2))
        for d, bot in product(range(8), repeat=2):
            a0, a1, a2 = [zid[x] for x in zip(b[bot], b[d])]
            q[:, :, d, (bot//2) % 2, bot//4, bot % 2] = (
                f[i, a0]@f[a0, a1]@f[a1, a2]@f[a2, j]/theta**2)
        yield idx[i], idx[j], q.reshape(n, n, -1)


def coarse_caps(step, shoulder, sem, z, tables, p):
    z2 = np.trace(sem)
    radii = np.sqrt(np.diag(sem))
    rho = radii**2/z2
    h = int(round(math.log2(len(sem))))//2
    order = np.arange(len(sem)).reshape((2,)*(2*h))
    flip = np.transpose(order, [0]+list(range(2*h-1, 0, -1))).ravel()
    n = shoulder/radii[:, None]
    close(np.linalg.norm(n, axis=1), 1.)
    close(n@ n.T, sem/np.outer(radii, radii))
    close(sem, z2*n.T@(rho[:, None]*n))
    close(sem[flip][:, flip], sem)
    antipodal = sem[:, flip]
    theta = np.sum(sem*antipodal)/z
    z2odd = .5*(z2-np.trace(antipodal))
    z6even = .5*np.trace((sem@sem)@(sem+antipodal))
    z4odd = .5*z*(1-theta)
    le(z2odd**3, np.trace(step)**2*z4odd)
    cover = z2/math.sqrt(z)

    def frame(w):
        slices = []
        for x, y, q in tables:
            f = q[None]*np.einsum("hik,hjl,klb->hijb", w[:, x], w[:, y],
                                    q, optimize=True)*z2/z
            slices.append(f.reshape(len(w), -1, 2, 2))
        return np.concatenate(slices, axis=1)

    # Exact conditional root means, including a deterministic erasure.
    ids = np.arange(len(rho))
    masks = [ids, ids//2, np.minimum(ids, flip), ids//4, 0*ids]
    actual = frame(n)
    close(np.einsum("h,hijr->ijr", rho, actual), p)
    le((rho*(actual.sum((1, 2, 3)))**2).sum(), cover**2)
    for j, address in enumerate(masks):
        part = rho[None, :]*(np.unique(address)[:, None] == address[None, :])
        weight = part.sum(1)
        posterior = part/weight[:, None]
        b = np.sqrt(posterior@(n*n))
        m = posterior@n
        budget = z2*b.T@(weight[:, None]*b)
        le(sem, budget)
        le(budget, np.outer(radii, radii))
        f = frame(b)
        law = weight[:, None, None, None]*f
        le((f*f/p).sum(axis=(1, 2, 3)), cover**2)
        close(f.sum(axis=(1, 2, 3)), np.sum((b@sem)*b, axis=1)*z2/z)
        le(p, law.sum(0))
        close(law.sum(), np.sum(budget*sem)/z)
        le(law.sum()-1, 2*z2/z*np.sqrt(max(0., 1-weight@(m*m).sum(1))))
        if j == 2:
            le(budget, sem+antipodal)
            le(law.sum()-1, min(theta, 2*math.sqrt(max(0., z2odd*z6even))/z))
        if j == len(masks)-1:
            close(budget, np.outer(radii, radii))
        if j == 0:
            close(law.sum(0), p)
        for exp in (2, 3, 8, 31):
            d = check_gap(weight[:, None, None, None]*p, law, exp)
            combined = weight @ np.array([norm_gap(f0, exp) for f0 in f])
            close(combined, d)
    # Approximate a single positive vector using a spectral subspace and cells.
    eig, vec = np.linalg.eigh(shoulder)
    for r in (1, 2, 4):
        cut = vec[:, -r:]
        proj = n@cut
        rem = eig[:-r]@eig[:-r]/z2
        close(rem, 1-rho@(proj*proj).sum(1))
        le(rem, (eig.sum())**2/((r+1)*z2))
        width = .4
        key = np.floor(proj*math.sqrt(r)/width).astype(int)
        labels = np.unique(key, axis=0, return_inverse=True)[1].reshape(-1)
        parts = rho[None, :]*(np.unique(labels)[:, None] == labels[None, :])
        mean = (parts@n)/parts.sum(1)[:, None]
        le(1-parts.sum(1)@(mean*mean).sum(1), width**2+rem)
    # All deterministic sign probes obey the independent-wall estimate.
    tests = np.vstack((np.abs(vec.T), np.ones((1, len(rho)))))
    tests /= np.linalg.norm(tests, axis=1, keepdims=True)
    trial = frame(tests)
    le((trial*trial/p).sum(axis=(1, 2, 3)), cover**2)
    print("report cells", len(masks), "normalized endpoint tests", len(tests))


def circle(h, bx, bt):
    assert h in (2, 4)
    one = transfer(2*h, bx, bt)
    theta = np.linalg.eigvalsh(one)[-1]
    step = one/theta
    shoulder = step@step
    sem = shoulder@shoulder
    z = np.trace(sem@sem)
    c = np.trace(sem)/math.sqrt(z)
    jgap = np.trace(shoulder)**2/z
    close(z*theta**8, np.trace(np.linalg.matrix_power(transfer(8, bt, bx), 2*h)))
    diag = np.sqrt(np.diag(sem))
    marginal = np.sqrt(np.diag(sem@sem)/z)
    gram = sem**2/z
    # Before any projection the two second moments are exact.
    for w, norm in [(diag, 1/z), (marginal, 1/math.sqrt(z))]:
        repl = sem*np.outer(w, w)*norm
        close((repl**2/gram).sum(), norm**2*z*(w@w)**2)
        if w is diag:
            le(gram, repl)
        else:
            le((gram**2/repl).sum(), c)
            le(repl.sum(), 1.)
    hist = [[], [], []]
    anchors = []
    transpose = {}
    tables = list(square_tensors(h, bx, bt, theta))
    for x, y, q in tables:
        n = len(x)
        block = sem[x[:, :, None, None], y[None, None, :, :]]
        close(np.einsum("ijb,klb->ikjl", q, q), block)
        u = q.reshape(n*n, -1)
        true = (u*((u@u.T)@u)/z).reshape(n, n, -1)
        close(true, q*np.einsum("ikjl,klb->ijb", block, q)/z)
        for j, f in enumerate((
            true,
            q*np.einsum("ik,jl,klb->ijb", diag[x], diag[y], q)/z,
            q*np.einsum("ik,jl,klb->ijb", marginal[x], marginal[y], q)/math.sqrt(z)
        )):
            hist[j].append(f.reshape(-1, 2, 2))
        if h == 2:
            qa = q[None]*np.einsum("hik,hjl,klb->hijb", shoulder[:, x],
                                    shoulder[:, y], q, optimize=True)/z
            close(qa.sum(axis=0), true)
            anchors.append(qa.reshape(len(sem), -1, 2, 2))
        else:
            # Store using clockwise corner bits, then (a,c,top,bottom).
            def ends(u):
                b0 = int(u[0, 0])//128
                b4 = (int(u[0, 0])//8) % 2
                return b0, b4
            key = (*ends(x), *ends(y))
            std = q.reshape(8, 8, 8, 2, 2, 2).swapaxes(-2, -3).reshape((8,)*4)
            transpose[key] = std
    if h == 4:
        for (i, j, k, l), u in transpose.items():
            # x,t exchange. Axes of the other square are B,D,C,A.
            close(u, transpose[i, k, j, l].transpose(3, 2, 1, 0))
    p, capped, slice_law = [np.concatenate(items) for items in hist]
    close(p.sum(), 1.)
    le(p, capped)
    le((capped**2/p).sum(), c**2)
    le((slice_law**2/p).sum(), 1.)
    le((p**2/slice_law).sum(), c)
    close(capped.sum(), diag@sem@diag/z)
    if anchors:
        coarse_caps(step, shoulder, sem, z, tables, p)
        a = np.concatenate(anchors, axis=1)
        close(a.sum(axis=0), p)
        close(a.sum(axis=(1, 2, 3)), marginal**2)
        jdelta = cmi(a)-cmi(p)
        den = a.sum(axis=0, keepdims=True)
        zr = a.sum(axis=-2, keepdims=True)
        zl = a.sum(axis=-1, keepdims=True)
        zz = a.sum(axis=(-2, -1), keepdims=True)
        with_r = np.log(a*zr.sum(axis=0)/(den*zr))
        no_r = np.log(zl*zz.sum(axis=0)/(zl.sum(axis=0)*zz))
        close(jdelta, with_r-no_r)
        for j in (with_r, no_r):
            le(np.sum(a*np.exp(j/2)), math.sqrt(jgap))
            close(np.sum(a*np.exp(-j)), 1.)
        for d in (.05, .2, 3., 10.):
            for v in (.05, 1., 6.):
                le(a[abs(jdelta)>math.log(jgap)+3*v].sum(), 4*math.exp(-v))
                le(p[cmi(p) > d+math.log(jgap)+3*v].sum(),
                   a[cmi(a)>d].sum()+2*math.exp(-v))
    ms = (2, 3, 4, 8, 23, 64)
    for m in ms:
        check_gap(p, p, m)
        check_gap(p, capped, m)
        check_gap(p, slice_law, m)
        if anchors:
            check_gap(a, a, m)
    print("Ising", (8, 2*h), (bx, bt), "frame", p.size,
          "frame with anchor", a.size if anchors else 0,
          "D_2", "%.9g" % norm_gap(p, 2))


def balanced_signs():
    # Even a fixed-order rank test can see an extensive flat spectrum.
    for n in (2, 4, 8, 16, 32):
        had = np.array([[(-1)**((i & j).bit_count())
                         for i in range(n)] for j in range(n)])
        h = np.kron(np.array([[1., -1.], [-1., 1.]]), had)
        close(h.sum(-1), 0.)
        close(h.sum(-2), 0.)
        for ep in (.1, .85):
            f = (1+ep*h)/h.size
            j = cmi(f)
            le(j, math.log(1+ep))
            u = np.linalg.svd(np.sqrt(f), compute_uv=False)
            c2 = (math.sqrt(1+ep)+math.sqrt(1-ep))/2
            close(u[0]**2, c2**2)
            close(u[1:n+1]**2, (1-c2**2)/n)
            for m in (2, 3, 5, 42):
                c = ((1+ep)**(1-1/m)+(1-ep)**(1-1/m))/2
                close(norm_gap(f, m), 1-c**(m/(m-1)))
    print("balanced sign tables", 10)


def falling(x, j):
    return math.prod(x-i for i in range(j))


def intersection(k, eps):
    # Exact moments. alpha,beta are the constant terms in the two Gram sums.
    n = k*k
    moment = [Fr(1)] + [Fr(falling(k, j)**2, falling(n, j)) for j in (1, 2, 3, 4)]
    a, b, c, d = moment[1:]
    raw = [Fr(1), a, a+b, a+3*b+c, a+7*b+6*c+d]
    delta = 2*k*eps+n*eps**2
    def sm(r):
        return sum(math.comb(r, j)*delta**(r-j)*raw[j] for j in range(r+1))
    # Binary event that the two letters (from opposite private parts) agree.
    h = (1+2*eps)**2
    g = 2*k*eps**2*(1+2*eps)+n*eps**4
    return (h*sm(3)+(g-h*delta)*sm(2))/sm(4)


def four_corners():
    # A private part contains a subset, a nearer and a farther symbol.
    # Write variables in edge rather than corner order. Uniform counting base.
    k, n = 2, 4
    eps = Fr(1, k**4)
    sets = list(combinations(range(n), k))
    u = np.array([[float(eps)+(i in a) for i in range(n)] for a in sets])
    q = (u[:, :, None]*u[:, None, :]).reshape(len(u), -1)
    g = q@q.T
    p = (q*(g@q)).reshape(-1, n, n)/np.sum(g*g)
    close(np.trace(p, axis1=-1, axis2=-2).sum(), float(intersection(k, eps)))
    # Enumerate all 6^2 * 16^2 configurations of one shared corner.
    w = np.einsum("ij,il,kj,kl->ikjl", q, q, q, q)
    close(w.sum((1, 3)).reshape(-1, n, n)/w.sum(), p)
    # The corner's 2x2 incidence graph can also be summed with exact integers.
    scale = k**4
    table = [[(1+scale*(x in a))*(1+scale*(y in a))
              for x, y in product(range(n), repeat=2)] for a in sets]
    joint = [0]*(n*n)
    for s, t in product(table, repeat=2):
        for x, y in product(range(n*n), repeat=2):
            joint[x] += s[x]*s[y]*t[x]*t[y]
    assert Fr(sum(joint[::n+1]), sum(joint)) == intersection(k, eps)
    # Two distinguished variables are conditionally independent only before
    # folding the return. Each transfer on an entire box is an outer product.
    close(np.linalg.svd(q.reshape(-1, n, n), compute_uv=False)[:, 1], 0.)
    assert np.min(np.linalg.svd(p, compute_uv=False)[:, 1]) > 0
    assert np.min(norm_gap(p, 2)) > 0
    for kernel in (g, q.T@q):
        flat = kernel.ravel()
        eig = np.linalg.eigvalsh(np.outer(flat, flat)/(flat@flat))
        close(eig[-1], 1.)
        close(eig[:-1], 0.)
    for t in (2, 3, 4, 5, 8, 12, 18, 48, 210, 10**3, 10**6):
        def factorial(j):
            return Fr(falling(t, j)**2, falling(t*t, j))
        for j in range(1, 5):
            assert factorial(j) <= 1
        if t < 20:
            norm = math.comb(t*t, t)
            law = [Fr(math.comb(t, i)*math.comb(t*t-t, t-i), norm)
                   for i in range(t+1)]
            for j in range(1, 5):
                assert sum(v*falling(i, j) for i, v in enumerate(law)) == factorial(j)
        zero = intersection(t, Fr(0))
        smooth = intersection(t, Fr(1, t**4))
        assert 0 < zero <= 1 and 0 < smooth <= 1
    assert abs(1-(1-smooth)**2-Fr(5, 9)) < Fr(1, 10**5)
    print("corner fold", w.size, "configurations", "two-component high limit 5/9")


if __name__ == "__main__":
    assert sys.argv[1:] in ([], ["--lean"])
    trial_tables()
    for geometry in [(2, .31, .49), (2, .65, .42), (4, .405, .405)]:
        circle(*geometry)
    balanced_signs()
    four_corners()
    union_tests()
    positive_transfer()
    one_wall_tests()
    if sys.argv[1:]:
        audit()

