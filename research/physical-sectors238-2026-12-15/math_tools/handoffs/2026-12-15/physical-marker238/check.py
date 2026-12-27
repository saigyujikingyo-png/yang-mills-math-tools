"""Offline finite and numerical checks for NMR. No production ensembles."""
import math
import os
import re
import subprocess
import sys
from fractions import Fraction as Q
from itertools import combinations, product
from pathlib import Path

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np

axes = tuple(range(4))
rng = np.random.default_rng(238022)
residuals = {}


def check(tag, left, right=0, tol=3e-11):
    diff = np.max(np.abs(np.asarray(left) - np.asarray(right)))
    assert np.isfinite(diff) and diff < tol, (tag, diff, tol)
    residuals[tag] = max(residuals.get(tag, 0.), float(diff))


def le(tag, left, right, tol=3e-11):
    check(tag, np.maximum(0, np.asarray(left)-np.asarray(right)), 0, tol)


def small_square():
    # Rational perturbation proof, independent of the floating eigensolver below.
    e = Q(1, 10**10)
    b = Q(3, 2)
    assert 4*b**3 < 14 and b*b*e < 3*e and (1+e)**2-1 < 3*e
    assert (2*3*b**2*b**4+14*b**4)/16 < 9
    gamma = 256*9*e
    assert 2*gamma**2 < ((Q(17, 16)-gamma-1)*Q(6, 10**6))**2
    assert 3*b**4+b**2*14 < 47 and b**6 < 12
    assert 47*e+12*(Q(6, 10**6)+gamma) < Q(1, 1000)
    assert 6 < Q(49, 8)-gamma and Q(49, 8)+gamma < 7
    assert (Q(1, 5)+Q(1, 1000))**2 < Q(1, 17)
    assert (1+e)**4 < 2 and Q(16*6, 5**2*2) > 1
    assert Q(16*7, 10**6) < Q(1, 2)
    # Direct wall transfer in the two axes. Symbol 2*a+b encodes color and bit.
    z = np.array(list(product(axes, repeat=4)))

    def test(normal, eps):
        def edge(i, j, d):
            return np.where(i//2 != j//2, eps,
                            1+np.where(i//2 == d, .5, eps)*(-1.)**(i+j))

        single = edge(np.arange(4)[:, None], np.arange(4), normal)
        assert np.linalg.eigvalsh(single).min() > 0
        d = edge(z, np.roll(z, 1, axis=1), 1-normal).prod(axis=1)
        c = edge(z[:, None, :], z[None, :, :], normal).prod(axis=2)
        t = c*np.sqrt(d[:, None]*d)/16
        assert t.min() > 0
        vals, cols = np.linalg.eigh(t)
        v = cols[:, -1]
        v *= np.sign(v.sum())
        le("square PSD", 0., vals)
        check("small top", vals[-1], 17/16)
        # Use the eigen-equation after dividing out the tiny wall weight.
        u = c @ (np.sqrt(d)*v)/(16*vals[-1])
        check("small eigen", u*np.sqrt(d), v)
        score = 16*u**2*t.trace()/np.diag(c)
        mark = score >= .5
        assert np.array_equal(mark, (z//2 == 1-normal).all(axis=1))
        assert score[mark].min() > 1 and score[~mark].max() < 112e-6
        mass = np.diag(np.linalg.matrix_power(t, 4))
        return mark, mass[mark].sum()/mass.sum(), score[mark].min(), score[~mark].max()

    hx, px, lo, hi = test(1, float(e))
    ht, pt, _, _ = test(0, float(e))
    check("small rotated", px, pt)
    overlap = z[:, None, 0] == z[None, :, 0]
    assert overlap.sum() == 4**7
    assert not np.any(overlap & hx[:, None] & ht[None, :])
    assert px > 0 and pt > 0
    print("NMR7–10   256 walls per axis, 16384 compatible pairs,"
          f" mark p={px:.9f}, covariance={-px*pt:.9f}, scores {lo:.6g} / {hi:.6g}")


def wall_checks():
    count = 0
    for n, k, rep in product((2, 3, 5, 7), (1, 2, 3, 5), range(15)):
        a = np.exp(rng.normal(size=(n, n))*.9)
        s = a.T @ a + np.diag(rng.uniform(.001, 1, size=n))
        s /= np.linalg.eigvalsh(s)[-1]
        vals, vec = np.linalg.eigh(s)
        phi = np.abs(vec[:, -1])
        check("wall PF", s@phi, phi)
        powers = [np.linalg.matrix_power(s, j) for j in range(4*k+1)]
        tr = [np.trace(x) for x in powers]
        rho = np.diag(powers[k])/tr[k]
        pi = np.diag(powers[4*k])/tr[4*k]
        joint = powers[2*k]**2/tr[4*k]
        check("opposite", joint.sum(axis=1), pi)
        mark = phi**2/rho
        for eps in (.04, .5, .97):
            h = mark >= eps
            eta = (1+eps)/2
            c = rng.random(n) < .5
            le("first mass", (1-eps)/tr[4*k], pi[h].sum())
            left = pi[h & c].sum()
            lead = tr[k]/(eps*tr[4*k])
            le("wrong color", left, lead*(phi[c]**2).sum())
            for j in (1, k, 3*k):
                le("tube bound", left, lead*np.diag(powers[j])[c].sum())
            loss = joint[np.ix_(h, ~h)].sum()
            le("same axis", loss, pi[h & (mark < eta)].sum()
               + tr[k]/tr[4*k]*math.sqrt(eps/eta))
            for j in range(4*k+1):
                pair = powers[j]*powers[4*k-j]/tr[4*k]
                le("opposite maximum", pair[np.ix_(h, ~h)].sum(), loss)
            count += 1
        g = rng.uniform(size=n)
        g /= np.linalg.norm(g)
        for j in (1, 2, 4):
            mask = rng.random(n) < .6
            cut = .35
            sp = ((vec[:, vals >= math.exp(-cut/k)].T @ g)**2).sum()
            rr = g @ powers[j*k] @ g
            le("low support", sp, math.exp(j*cut)*rr)
            le("trace bound", rr, np.diag(powers[j*k])[mask].sum()
               + 2*np.linalg.norm(g[~mask]))
        proj = vec[:, -min(rep % n+1, n):]
        proj = proj @ proj.T
        c = rng.random(n) <= .5
        block = proj[np.ix_(c, c)]
        root = np.sqrt(np.maximum(0, np.diag(block)))
        neg = np.minimum(block, 0)
        le("positive block", ((np.outer(root, root)-block)**2).sum(),
           np.linalg.norm(root)**4-np.linalg.norm(block)**2+
           4*np.linalg.norm(root)**2*np.linalg.norm(neg))
    print(f"NMR2–6,37,42–44   {count} positive-kernel marker cases")


def determinant3(a):
    x, y, z = a
    return (x[0]*(y[1]*z[2]-y[2]*z[1]) -
            x[1]*(y[0]*z[2]-y[2]*z[0]) +
            x[2]*(y[0]*z[1]-y[1]*z[0]))


def exact_cofactors():
    count = 0
    for c in ((1, 1, 1, 1), (2, 1, 1, 1), (1, 3, 1, 1),
              (1, 1, 2, 1), (1, 1, 1, 2), (2, 3, 2, 1)):
        r = [i*i for i in c]
        d = math.prod(c)
        for h in product(range(-2, 3), repeat=4):
            if not any(h):
                continue
            dr = sum(i*j*j for i, j in zip(r, h))
            u = [i*j for i, j in zip(r, h)]
            m = [[(i == j)*dr*r[i]-u[i]*u[j] for j in axes] for i in axes]
            for k in axes:
                mat = [[m[i][j] for j in axes if j != k] for i in axes if i != k]
                assert determinant3(mat) == d*d*dr*dr*h[k]*h[k]
                count += 1
    print("NMR13    ", count, "integer cofactor identities")


def theta(v):
    assert v > 0
    q = max(v, math.pi**2/v)
    z = 1+2*sum(math.exp(-q*j*j) for j in range(1, 10))
    return z if v >= math.pi else z*math.sqrt(math.pi/v)


def colors(a):
    return tuple(4 if i == a else 1 for i in axes)


def tangent(n):
    return tuple(i for i in axes if i != n)


def log_flux(h, ns, n, a):
    r = colors(a)
    w = math.prod(ns[i] for i in tangent(n))
    dual = sum(math.log(theta(2*math.pi*h*ns[i]**2/(r[n]*r[i]*w)))
               for i in tangent(n))
    magnetic = sum(math.log(theta(math.pi*r[i]*r[j]*h*w/(2*(ns[i]*ns[j])**2)))
                   for i, j in combinations(tangent(n), 2))
    return dual + magnetic


def gaussian():
    tests = 0
    modes = 0
    for ns, a in product(((3, 3, 3, 3), (3, 4, 5, 6), (4, 4, 5, 7), (5, 5, 5, 6)), axes):
        r = np.array(colors(a))
        v = math.prod(ns)
        logdet = 0.
        for p in product(*(range(j) for j in ns)):
            if not any(p):
                continue
            h = np.expm1(2j*math.pi*np.array(p)/np.array(ns))
            # Build weighted exterior differentiation independently of NMR13.
            d1 = np.zeros((6, 4), dtype=complex)
            for slot, (i, j) in enumerate(combinations(axes, 2)):
                fac = math.sqrt(r[i]*r[j]/2)
                d1[slot, j] = fac*h[i]
                d1[slot, i] = -fac*h[j]
            eig = np.linalg.eigvalsh(d1.conj().T @ d1)
            delta = r @ abs(h)**2
            check("Gaussian null", eig[0])
            check("complex det", np.log(eig[1:]).sum(),
                  math.log(.5*delta**2*np.vdot(h, h).real))
            logdet += math.log(delta)
            modes += 1
        logz = (v-1)*math.log(2)/2+math.log(v)/2-logdet
        for i, j in combinations(axes, 2):
            logz += math.log(theta(math.pi*r[i]*r[j]*v/(2*(ns[i]*ns[j])**2)))
        for n in axes:
            dirs = tangent(n)
            h = ns[n]
            omega = [2*math.asinh(math.sqrt(sum(r[i]/r[n]*math.sin(math.pi*j/ns[i])**2
                          for i, j in zip(dirs, p))))
                     for p in product(*(range(ns[i]) for i in dirs)) if any(p)]
            root = v/h*math.log(math.sqrt(2)/r[n])-sum(omega)
            heat = (-2*sum(math.log1p(-math.exp(-h*w)) for w in omega)
                    + log_flux(h, ns, n, a))
            check("flux and full heat", logz, h*root+heat, 1e-10)
            tests += 1
    print(f"NMR11–14  {modes} complex modes, {tests} heat factorizations")


def phi_values(ns, n, count):
    # Substitute v = u^2 in the theta integral. This makes the integrand bounded at 0.
    nodes, weights = np.polynomial.legendre.leggauss(count)
    bounds = (0, 1/32, 1/16, 1/8, 1/4, 1/2, 1, 2, 4)
    pairs = [((lo+hi+(hi-lo)*z)/2, (hi-lo)*w/2)
             for lo, hi in zip(bounds, bounds[1:]) for z, w in zip(nodes, weights)]
    def one(a):
        r = colors(a)
        return math.fsum(w*2*u**3*(math.prod(theta((u*ns[i])**2/r[i])
                                              for i in tangent(n))-1)
                         for u, w in pairs)/(2*math.pi**2)
    return np.array([one(a) for a in axes])


def root_density(k, ns, n, a):
    r = colors(a)
    base = 0
    for i in tangent(n):
        m = k*ns[i]
        base = np.add.outer(base, r[i]*np.sin(math.pi*np.arange(m)/m)**2)
    return math.log(math.sqrt(2)/r[n])-2*np.arcsinh(np.sqrt(base/r[n])).mean()


def continuum_heat(ns, n, a, b, cutoff):
    r = colors(a)
    base = 0
    for i in tangent(n):
        scale = b*2*math.pi*math.sqrt(r[i]/r[n])/ns[i]
        m = math.ceil(cutoff/scale)
        base = np.add.outer(base, (scale*np.arange(-m, m+1))**2)
    nonzero = np.sqrt(base[base > 0])
    return log_flux(b, ns, n, a) - 2*np.log1p(-np.exp(-nonzero)).sum()


def order_and_thermal():
    q = Q(1, 20)
    assert 2*q*(1+q)/(1-q)**3 == Q(840, 6859) < Q(1, 2)
    v = np.geomspace(.01, 90, 400)
    for x in v:
        direct = sum(math.exp(-x*j*j) for j in range(-160, 161))
        check("theta identity", theta(x), direct)
    ratios = [theta(x/4)/theta(x) for x in np.geomspace(.36, 100, 250)]
    assert all(x > y for x, y in zip(ratios, ratios[1:]))
    ns = (4, 4, 8, 32)
    n = 1
    phi = phi_values(ns, n, 48)
    check("theta integral", phi, phi_values(ns, n, 64))
    assert phi[0] > phi[2] > phi[3] > phi[1] > 0
    vol = math.prod(ns[i] for i in tangent(n))
    gaps = vol*(phi.max()-phi)
    errors = []
    for k in (1, 2, 4, 8):
        dd = np.array([root_density(k, ns, n, a) for a in axes])
        assert dd.argmax() == 0
        errors.append(max(abs(k**4*(dd.max()-dd)*vol-gaps)))
    assert errors[-1] < .02*max(gaps)
    assert all(x > y for x, y in zip(errors, errors[1:]))
    heat = np.array([continuum_heat(ns, n, a, 4, 40) for a in axes])
    heat2 = np.array([continuum_heat(ns, n, a, 4, 48) for a in axes])
    check("oscillator cutoff", heat, heat2)
    mass = np.exp(heat-4*gaps)
    check("rotated square log weights", heat[0]-4*gaps[0], heat[1]-4*gaps[1])
    assert 0 < 1/mass.sum() < mass[0]/mass.sum() < .5
    tails = []
    for length in (4, 8, 16, 32):
        terms = np.array([continuum_heat(ns, n, a, length, 40) for a in axes])
        tails.append(sum(np.exp(terms[1:]-length*gaps[1:])))
    assert all(x > y for x, y in zip(tails, tails[1:]))
    print("NMR15–18,31,40  x gaps", np.round(gaps, 9),
          "finite discrepancies", np.round(errors, 7))
    print("                 Z(4) ≈ %.9g, weights" % mass.sum(),
          np.array2string(mass/mass.sum(), precision=13),
          "wrong-color heat at 32 ≈ %.3g" % tails[-1])


def color_plaquettes():
    # Two spatial links, periodic. Sum common normal angle difference, keep
    # all colors of the spatial links. Each plaquette uses the same four factors.
    p = 5
    states = np.array(list(product(axes, axes, range(p))))
    a0, a1, u = states.T
    tests = 0
    for n, i in ((0, 1), (2, 3)):
        for delta in (.001, .28):
            chi = np.eye(4)+delta
            weights = np.array([colors(a)[i]*colors(a)[n]/2 for a in axes])
            f = np.array([[sum(math.exp(-math.pi*w*(x+j*p)**2/4)
                               for j in range(-8, 9)) for x in range(p)]
                          for w in weights])
            le("periodic positivity", 0, np.fft.fft(f, axis=1).real)
            diff = u[None, :]-u[:, None]
            for c, d in product(axes, repeat=2):
                def face(ids, delta_u):
                    return sum(chi[c,a]*chi[d,a]*np.outer(chi[ids,a], chi[ids,a])
                               *f[a, np.asarray(delta_u) % p] for a in axes)**4
                t = sum(face(a0, diff+j)*face(a1, -j)
                        for j in range(p))/p
                t /= t.max()
                assert t.min() > 0
                check("crossing symmetric", t, t.T)
                le("crossing PSD", 0, np.linalg.eigvalsh(t))
                tests += 1
    print(f"NMR19,22,26  {tests} colored two-plaquette normal-angle sums")


def masks():
    ns = (3, 4, 3, 3)
    vs = list(product(*(range(n) for n in ns)))
    def move(v, a):
        return tuple((x+(a == j)) % n for j, (x, n) in enumerate(zip(v, ns)))
    key = {(v, a):z for z, (v, a) in enumerate(product(vs, axes))}
    slots, dkeys, fkeys = set(), set(), set()
    for v, (i, j) in product(vs, combinations(axes, 2)):
        for vi, vj in product((0, 1), repeat=2):
            ei = key[move(v, j) if vj else v, i]
            ej = key[move(v, i) if vi else v, j]
            for k in ((ei, j, ej), (ej, i, ei)):
                assert k not in slots
                slots.add(k)
    # One independent mask for every needed tangential angle and full face.
    for b, e in product(axes, repeat=2):
        if b == e:
            continue
        inside = {v for v in vs if v[e] == 0 and v[b] < ns[b]-1}
        for v in inside:
            for i in tangent(e):
                if move(v, i) not in inside:
                    continue
                z = (b, e, v, i, key[v, i])
                assert z not in dkeys
                dkeys.add(z)
            for i, j in combinations(tangent(e), 2):
                if move(v, i) not in inside or move(v, j) not in inside:
                    continue
                z = (b, e, v, i, j, key[v, i], key[v, j])
                assert z not in fkeys
                fkeys.add(z)
    assert len(slots) == len(vs)*48
    print("NMR21,35   distinct H,D,F slots", len(slots), len(dkeys), len(fkeys))


def partial_matchings():
    # Each pair of ordered atoms matches with probability (m)_j/(N)_j^2
    # for j consistent distinct assignments, zero for inconsistent ones.
    trace_tests = lengths = 0
    for r, q in product((2, 3, 4, 8), (5, 7, 10)):
        n = r*q
        s = 1+Q(4*r, n)
        q0 = Q(n-r, n-1)
        bound = Q(1, n*r) + Q(n-1, n)/q0
        assert bound == 1+Q((r-1)**2, r*(n-r)) <= s
        assert (n*r)**2*Q(q, n*n) == n*r
        assert (n*r)**2*Q(q*(q-1), (n*(n-1))**2) == Q(n*(n-r), (n-1)**2)
        root = np.sqrt([1/n, 1-1/n])
        j = np.outer(root, root)
        d = np.diag([float(s*r), float(s*q0)])
        le("D minus J", 0, np.linalg.eigvalsh(d-j))
        if n <= 20:
            eq = (np.repeat(np.arange(n), n) == np.tile(np.arange(n), n)).astype(float)
            m = (n*r*np.outer(eq,eq) +
                 n*(n-r)/(n-1)**2*np.outer(1-eq,1-eq))/n**2
            check("partial eigen", np.linalg.eigvalsh(m)[-2:], [float(q0), r])
            le("full D-J", 0, np.linalg.eigvalsh(float(s)*m-1/n**2))
        for length in range(1, 10):
            open2 = root @ np.linalg.matrix_power(d/float(s), length) @ root
            check("open square", open2/float(r**length),
                  float((Q(r**length, n)+Q(n-1, n)*q0**length)/r**length))
            assert Q(r**length, n)+Q(n-1, n)*q0**length-1 <= Q(r**length, n)
            lengths += 1
            for bad in product((0, 1), repeat=length):
                w = np.eye(2)
                for i in range(length):
                    w = w @ (j if bad[i] or bad[i-1] else d)
                if any(bad):
                    le("broken cycle", np.trace(w)/float((s*r)**(length-sum(bad))), 1)
                else:
                    check("unbroken cycle", np.trace(w)/float((s*r)**length),
                          1+float((q0/r)**length))
                trace_tests += 1
    print(f"NMR23–25,28,34  {trace_tests} full coincidence words, {lengths} open paths")


def one_hot():
    # Every sign choice at a vertex has exactly one bit.
    accepted = 0
    for bits in product((0, 1), repeat=8):
        survives = all(sum(bits[2*i+sign[i]] for i in axes) == 1
                       for sign in product((0, 1), repeat=4))
        assert survives == (bits[::2] == bits[1::2] and sum(bits[::2]) == 1)
        accepted += int(survives)
    assert accepted == 4
    faces = 0
    for i, j in combinations(axes, 2):
        for bits in product((0, 1), repeat=4):
            weight = Q(0)
            for a in axes:
                if bits == (int(i == a), int(j == a))*2:
                    weight += Q(1, 1 if a in (i, j) else 2)
            assert weight == int(bits[:2] == bits[2:] and sum(bits[:2]) <= 1)
            faces += 1
    for i, a, b in product(axes, repeat=3):
        allowed = (i == a) == (i == b)
        for j in tangent(i):
            allowed &= (j == a) == (j == b)
        assert allowed == (a == b)
    # Eight atoms of the two markers and the decision, with exact masses.
    decisions = 0
    for z in product(range(4), repeat=8):
        # z[hx,ht,event] is a nonnormalized probability, including the all-zero test.
        m = np.array(z).reshape(2, 2, 2)
        loss = m[1, :, 0].sum()+m[0, :, 1].sum()
        lower = m[1, :, 0].sum()+m[:, 1, 1].sum()-m[1, 1].sum()
        assert loss >= lower
        decisions += 1
    # Two decompositions: moving the marker to wall 1 identifies its wall-0 marginal.
    pairs = 0
    for n, m, repeat in product((2, 5, 10), (2, 7, 12), range(20)):
        q, r = rng.uniform(size=n), rng.uniform(size=m)
        q, r = q/q.sum(), r/r.sum()
        a, b = q*rng.uniform(size=n), r*rng.uniform(size=m)
        scale = min(a.sum(), b.sum())
        a, b = a*scale/a.sum(), b*scale/b.sum()
        left, right = np.outer(a, r), np.outer(q, b)
        le("move marker", abs(left-scale*np.outer(q, r)).sum(), abs(left-right).sum())
        pairs += 1
    print(f"NMR45–50  {accepted} legal vertices, {faces} faces,"
          f" {decisions} classification tables, {pairs} posterior projections")
    points = 0
    for w in range(8, 34, 2):
        lat = {(u, v) for u in range(2*w) for v in range(2*w) if (u-v) % 2 == 0}
        assert len(lat) == 2*w*w
        for u, v in lat:
            reflected = (-u % (2*w), v)
            assert reflected in lat
            assert (reflected == (u, v)) == (u in (0, w))
            if u == 2:
                for a in axes:
                    f = int(a == 1)-int(a == 0)
                    tf = int(a == 0)-int(a == 1)
                    assert f*tf == -int(a in (0, 1))
            points += 1
    print(f"NMR51     {points} points on 13 untwisted diagonal tori")


def lean():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / "VerifiedCore"
    release = (core / "lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    libs = sorted((core / ".lake" / "packages").glob("*/.lake/build/lib/lean"))
    assert libs
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    path = here / "Audit.lean"
    src = path.read_text()
    assert not re.search(r"\b(sorry|admit|axiom|unsafe)\b", src)
    proc = subprocess.run(["elan", "run", release, "lean", "-j2",
                           "-DwarningAsError=true", str(path)],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, env=env)
    print(proc.stdout, end="")
    proc.check_returncode()
    results = re.findall(r"'Marker238\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, "") for name in re.findall(
        r"'Marker238\.(\w+)' does not depend on any axioms", proc.stdout))
    names = re.findall(r"^theorem (\w+)", src, re.M)
    assert sorted(a for a, _ in results) == sorted(names)
    assert len(names) == len(set(names)) and names
    assert all(not ax or set(ax.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, ax in results)
    print(len(names), "Lean declarations checked by name")


if __name__ == "__main__":
    assert __debug__, "Run with assertions enabled"
    small_square()
    wall_checks()
    exact_cofactors()
    gaussian()
    order_and_thermal()
    color_plaquettes()
    masks()
    partial_matchings()
    one_hot()
    print("largest floating residual %.3g" % max(residuals.values()))
    if sys.argv[1:] == ["--lean"]:
        lean()
    else:
        assert not sys.argv[1:]
