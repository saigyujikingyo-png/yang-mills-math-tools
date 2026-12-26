"""Independent finite tests for DG. No Wilson sampling, cache writes or network."""
from fractions import Fraction as Fr
from functools import reduce
from itertools import combinations, product
from pathlib import Path
import math
import os
import re
import subprocess
import sys
import numpy as np

HERE = Path(__file__).resolve().parent


def lean():
    core = HERE.parents[3] / 'VerifiedCore'
    release = (core / 'lean-toolchain').read_text().strip()
    assert release == 'leanprover/lean4:v4.32.0'
    libs = sorted((core / '.lake' / 'packages').glob('*/.lake/build/lib/lean'))
    assert libs, 'Existing Mathlib cache required'
    source = HERE / 'Audit.lean'
    proc = subprocess.run(['elan', 'run', release, 'lean', '-j2',
                           '-DwarningAsError=true', str(source)],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))))
    print(proc.stdout, end='')
    proc.check_returncode()
    found = re.findall(r"'Global204\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    found.extend((name, '') for name in re.findall(
        r"'Global204\.(\w+)' does not depend on any axioms", proc.stdout))
    expected = re.findall(r'^theorem (\w+)', source.read_text(), re.MULTILINE)
    assert len(found) == len(set(expected)) == 44
    assert sorted(name for name, _ in found) == sorted(expected)
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in found)


if __name__ == '__main__' and '--lean' in sys.argv:
    lean()


def close(x, y, tol=3e-9):
    assert np.allclose(x, y, rtol=tol, atol=tol), (x, y)


def dot(x, y):
    return float((x*y).sum())


def action(matrix, x):
    return matrix@x if x.ndim == 1 else matrix@x + x@matrix


def function_of(matrix, x, func):
    # First and second homogeneous Gaussian chaos in whitened coordinates.
    z, u = np.linalg.eigh(matrix)
    assert z.min() >= -2e-10
    z = np.maximum(z, 0)
    if x.ndim == 1:
        return u@(func(z)*(u.T@x))
    return u@((u.T@x@u)*func(z[:, None]+z[None, :]))@u.T


def test_covers(rng):
    total = dual = quadratics = noncommuting = misses = 0
    for nt, nx, mass in product((5, 7), (4, 6), (.04, 1., 9.)):
        n = nt*nx
        p = np.eye(n)*mass
        links = []
        for t, x in product(range(nt), range(nx)):
            i = t*nx+x
            for j in ((t+1) % nt*nx+x, t*nx+(x+1) % nx):
                val = nt**2*rng.uniform(.12, .98)
                p[i, i] += val
                p[j, j] += val
                p[i, j] -= val
                p[j, i] -= val
                links.append((i, j))
        d, o = np.linalg.eigh(p)
        root = (o*np.sqrt(d))@o.T
        inv = (o/np.sqrt(d))@o.T
        close(root@root, p)
        for single in (False, True):
            profile = np.ones(nx)
            if not single:
                profile[:2] = 0
                profile[2] = .5
            m1, m2 = profile.mean(), (profile**2).mean()
            phi = np.minimum(1., np.minimum(np.arange(nt), nt-np.arange(nt))/2)*np.pi/2
            c = np.cos(phi)
            c[c < 1.e-12] = 0
            weights = np.array([np.kron(c, np.roll(profile, j)) for j in range(nx)])
            reserve = np.sqrt(m2)*np.repeat(np.sin(phi), nx)
            close((weights**2).mean(axis=0)+reserve**2, np.full(n, m2))
            close(weights.mean(axis=0)[:nx], m1)
            slope = nt**2*max(((weights[:, i]-weights[:, j])**2).mean()
                              +(reserve[i]-reserve[j])**2 for i, j in links)
            # The ring graph has degree four. This sharper test uses 4/2 instead of 18/2.
            charge = 2*slope/m2
            for degree, s in product((1, 2), (.001, .2, 3.)):
                f = np.zeros((n,)*degree)
                if degree == 1:
                    f[:nx] = rng.normal(size=nx)
                    f = inv@f
                else:
                    f[:nx, :nx] = rng.normal(size=(nx, nx))
                    f = inv@(f+f.T)@inv
                    quadratics += 1
                f /= np.linalg.norm(f)
                b = 1/(1/s+charge)
                u = function_of(p, f, lambda r: 1/(1/b+r))
                hu = action(p, u)
                energy = dot(u, hu)
                base = dot(f, hu)
                close(base, dot(hu, hu)+energy/b)
                uncut = dot(f, function_of(p, f, lambda r: s*r/(1+s*r)))
                matches, rhs, grad, losses = [], [], [], []
                for w in weights:
                    active = (w > 0).astype(float)
                    ha = (root*active)@root
                    hw = (root*w)@root
                    hw2 = (root*(w*w))@root
                    noncommuting += int(np.linalg.norm(ha@p-p@ha) > 1e-8)
                    v = action(hw, u)
                    matches.append(dot(f, v))
                    imposed = dot(u, action(hw2, u))
                    rhs.append(dot(v, v))
                    grad.append(imposed)
                    a = dot(f, function_of(ha, f, lambda r: s*r/(1+s*r)))
                    e = dot(f, function_of(ha, f, lambda r: -np.expm1(-s*r)))
                    assert a-2e-9 <= e <= 2*a+2e-9
                    assert matches[-1]**2 <= a*(rhs[-1]+imposed/s)+2e-9
                    losses.append(a)
                    dual += 1
                close(np.mean(matches), m1*base)
                r = action((root*reserve)@root, u)
                assert np.mean(rhs)+dot(r, r) <= m2*dot(hu, hu)+2*slope*energy+3e-8
                assert np.mean(grad) <= m2*energy+3e-8
                assert m1*m1/m2*base-2e-9 <= np.mean(losses) <= uncut+2e-9
                if single:
                    misses += int(uncut > np.mean(losses)+1.e-5)
                    assert uncut <= (1+s*charge)*np.mean(losses)+2.e-8
                total += 1
    assert noncommuting == dual and misses
    return total, quadratics, dual, noncommuting, misses


def profile_geometry():
    # Integrate exact shifted trapezoids, with Simpson's rule on each piece.
    n = 0
    for p, scale, nt, x in product((Fr(1, 3), Fr(3, 5), Fr(9, 10)),
                                    (3, 5, 11), (16, 45, 250), (0, 1, 7)):
        r = p/scale
        shift = Fr(x, nt)
        cuts = {Fr(0), Fr(1)}
        for z in (0, shift):
            cuts.update((k+z) % 1 for k in (0, r, p-r, p))

        def j(t):
            t %= 1
            return max(Fr(0), min(Fr(1), t/r, (p-t)/r))

        def integrate(f):
            u = sorted(cuts)
            return sum((b-a)*(f(a)+4*f((a+b)/2)+f(b))/6 for a, b in zip(u, u[1:]))

        m1, m2 = integrate(j), integrate(lambda t: j(t)**2)
        assert m1 == p-r and m2 == p-4*r/3
        assert p-2*r < m1**2/m2 <= p
        assert integrate(lambda t: (j(t)-j(t-shift))**2) <= (shift/r)**2
        n += 1
    return n


def box_supremum(h):
    # Every maximum of a quadratic on [-1,1]^n has a stationary relative face.
    # In a singular face, a null direction can be extended to a smaller face.
    result = 0.
    dim = len(h)
    for flags in product((-1, 0, 1), repeat=dim):
        x = np.array(flags, float)
        free = np.flatnonzero(x == 0)
        if len(free):
            b = h[np.ix_(free, free)]
            if np.linalg.matrix_rank(b, tol=1e-11) < len(free):
                continue
            x[free] = np.linalg.solve(b, -(h@x)[free])
            if np.max(abs(x)) > 1+1e-10:
                continue
        result = max(result, x@h@x)
    return result


def one_box(rng, s, scale):
    # An explicitly conditioned graph G--Y, with both boundaries in the law.
    g, y = np.indices((3, 3))
    mu = np.exp(.7*rng.normal(size=g.shape)-scale*(g-y)**2)
    mu /= mu.sum()
    r, c = mu.sum(1), mu.sum(0)
    G = np.repeat(np.eye(3), 3, axis=0)
    Y = np.tile(np.eye(3), (3, 1))
    z = mu.ravel()
    pi = np.diag(z)
    eg = G@np.diag(1/r)@G.T@pi
    ey = Y@np.diag(1/c)@Y.T@pi
    slow = (.2+rng.random())*(np.eye(9)-eg)+(1.3+Y@rng.random(3))[:, None]*(np.eye(9)-ey)
    wt = np.sqrt(z[:, None]/z[None, :])
    l, o = np.linalg.eigh(slow*wt)
    assert l.min() > -1e-10
    exp = (o*np.exp(-s*l))@o.T/wt
    q = G.T@pi@exp@G/r[:, None]
    b = (mu/r[:, None])@(mu.T/c[:, None])
    close(b, G.T@pi@ey@G/r[:, None])
    for k in (q, b):
        close(k.sum(1), 1.)
        close(r[:, None]*k, k.T*r)
        assert k.min() > -1e-10
        assert np.linalg.eigvalsh(r[:, None]*k).min() > -1.e-10
    return r, q, b


def qform(r, k, f):
    return dot(r[:, None]*f, f-k@f)


def tensor_check(rng):
    total = nonzero = zero = noncommuting = phases = 0
    for num, s, scale, L in product((1, 2, 3), (.03, 1., 10.), (.2, 2., 7.), (1, 4, 32)):
        cells = [one_box(rng, s, scale) for _ in range(num)]
        r, q, b = [reduce(np.kron, (cell[k] for cell in cells)) for k in range(3)]
        penalties = []
        lifted = []
        for i, (ri, qi, bi) in enumerate(cells):
            z = ri[:, None]*((np.eye(3)-qi)-L*(np.eye(3)-bi))
            penalty = box_supremum(z)
            z2 = np.linalg.eigvalsh(bi*np.sqrt(ri[:, None]/ri[None, :]))[-2]
            assert penalty <= max(0., 1-L*(1-z2))+3.e-9
            nonzero += int(penalty > 1e-7)
            zero += int(penalty < 1.e-10)
            noncommuting += int(np.linalg.norm(qi@bi-bi@qi) > 1.e-10)
            penalties.append(penalty)
            def lift(k):
                return reduce(np.kron, (k if i == j else np.eye(3) for j in range(num)))
            lifted.append((lift(qi), lift(bi)))
            for _ in range(4):
                a = rng.normal(size=(3, 5))
                a = a/np.maximum(1, np.linalg.norm(a, axis=1, keepdims=True))
                x = .5*np.sum((a[:, None]-a[None, :])**2, 2)
                phase = -np.expm1(-x)
                assert (x/3 <= phase+1e-12).all() and (phase <= x+1e-12).all()
                assert (ri[:, None]*(qi-L*bi)*phase).sum() <= 2*penalty+1e-9
                assert qform(ri, qi, a) <= 3*L*qform(ri, bi, a)+6*penalty+1e-9
                phases += 1
        for dim in (1, 4):
            f = rng.normal(size=(len(r), dim))
            f /= np.maximum(1, np.linalg.norm(f, axis=1, keepdims=True))
            if dim == 1:
                f = np.sign(f)
            d, e = qform(r, q, f), qform(r, b, f)
            u = b@f
            a = sum(qform(r, k, u) for k, _ in lifted)
            v = sum(qform(r, k, u) for _, k in lifted)
            assert v <= e+1e-10 and qform(r, q, u) <= a+1e-10
            assert dot(r[:, None]*(f-u), f-u) <= e+1e-10
            assert a <= 3*L*v+6*sum(penalties)+1e-9
            assert d <= (math.sqrt(max(e, 0))+math.sqrt(max(a, 0)))**2+1e-9
            assert d <= 8*L*e+12*sum(penalties)+1e-9
            total += 1
    assert nonzero and zero and noncommuting > 75
    return total, nonzero, zero, noncommuting, phases


def axis_test(rng):
    # Integer positive transfer, compared across two true periods. All sums exact.
    trials = 0
    for n, w, a in product((2, 3), (1, 2, 3), (1, 3)):
        b = rng.integers(1, 5, size=(n, n), dtype=int).astype(object)
        k = b@b.T+a*np.eye(n, dtype=object)
        length = 3*w+3
        other = np.linalg.matrix_power(k, length-w)
        z1 = np.trace(np.linalg.matrix_power(k, length))
        z2 = np.trace(np.linalg.matrix_power(k, 2*w))
        z3 = np.trace(other@other)
        pts = list(product(range(n), repeat=w+1))
        for t in range(24):
            source = np.zeros_like(k)
            sq = np.zeros_like(k)
            v = [int(i) for i in rng.integers(0, 11, size=len(pts))]
            for obs, node in zip(v, pts):
                x, y = node[0], node[-1]
                val = math.prod(k[i, j] for i, j in zip(node, node[1:]))
                source[x, y] += val*obs
                sq[x, y] += val*obs**2
            short = np.linalg.matrix_power(k, w)
            assert (source**2 <= sq*short).all()
            left = Fr(int(np.trace(source@other)), int(z1))**2
            right = Fr(int(z2*z3), int(z1**2))*Fr(int(np.trace(sq@short)), int(z2))
            assert left <= right
            trials += 1
    return trials


def race_overlap(r, s, ok, ok2):
    # Integrate the nominated first exponential against survivor probabilities.
    return sum((1/sum(max(a/r[i], b/s[i]) for a, b in zip(r, s))
                for i in range(len(r)) if r[i]*s[i] and ok[i] and ok2[i]), Fr(0))


def race_audit():
    prs = [tuple(Fr(x, 6) for x in (a, b, 6-a-b))
           for a in range(7) for b in range(7-a)]
    trials = hashed = removed = 0
    for j, k in product(range(len(prs)), repeat=2):
        p, q = prs[j], prs[k]
        r, s = prs[(j*5+k*7) % len(prs)], prs[(j*9+2*k) % len(prs)]
        for D in (1, 2, 3):
            ok = [x <= D*y for x, y in zip(r, p)]
            ok2 = [x <= D*y for x, y in zip(s, q)]
            a = race_overlap(r, s, ok, ok2)
            b = D*sum(math.sqrt(x*y) for x, y in zip(p, q))
            assert float(a**3) <= b**3+2.e-12
            assert a <= sum(min(x, y) for x, y in zip(r, s) if x and y)
            removed += int(a < race_overlap(r, s, [1]*3, [1]*3))
            trials += 1
    for k in range(1, 7):
        # A genuine subprobability with nonuniform tuple weights.
        v = [Fr(2**sum(t), 27)*Fr(k, 7) for t in product((0, 1), repeat=3)]
        m = sum(v)
        total = 0
        for table in product((0, 1), repeat=8):
            z = sum(x*t for x, t in zip(v, table))
            total += 2*(z-m/2)**2
            hashed += 1
        assert total/256 == sum(x*x for x in v)/2
    assert removed
    return trials, removed, hashed


def list_test():
    kernels = maps = 0
    for n, k in ((4, 2), (5, 2), (5, 3), (6, 4), (7, 3), (8, 4)):
        subset = list(combinations(range(n), k))
        d = len(subset)
        incidence = np.array([[i in s for s in subset] for i in range(n)], float)
        J = incidence/incidence.sum(1, keepdims=True)
        back = incidence.T/k
        ell = (n-k)/(k*(n-1))
        close(J@back, np.eye(n)*ell+(1-ell)/n)
        close(np.linalg.eigvalsh(back@J)[-2], ell)
        # Check the full two-clock process by nested projections on (I,S).
        levels = [(i, j) for i in range(n) for j in range(d) if incidence[i, j]]
        lat = np.array([i for i, _ in levels])
        word = np.array([j for _, j in levels])
        m = len(levels)
        pr = (lat[:, None] == lat)*n/m
        all_states = np.full((m, m), 1/m)
        report = np.eye(d)[word]
        time = 4.
        h = time*(np.eye(m)-pr)+(np.eye(m)-all_states)/time
        z, o = np.linalg.eigh(h)
        for lag in (.04, 1., 3.):
            kernel = (o*np.exp(-lag*z))@o.T
            actual = report.T@kernel@report/k
            x, r = np.exp(-time*lag), np.exp(-lag/time)
            direct = r*(x*np.eye(d)+(1-x)*back@J)+(1-r)/d
            close(actual, direct)
            contact = (incidence.T@incidence > 0)
            assert float((actual*contact).sum()/d) >= r-1.e-10
            assert contact.mean() <= k*k/n
            if d <= 10:
                bits = np.array(list(product((0, 1), repeat=d)), float)
            else:
                bits = ((np.arange(d)[None, :]*np.arange(1, 45)[:, None]) % 7 < 3)*1.
            signs = 2*bits-1
            p = (1+signs.mean(axis=1)**2)/2
            hit = (1+((signs@actual)*signs).mean(axis=1))/2
            assert (hit <= p+(1-p)*r*(x+(1-x)*ell)+2.e-10).all()
            kernels += 1
            maps += len(bits)
    return kernels, maps


def physical_checks():
    # Positive nonzero transverse oscillators. Verify the whole-period covariance,
    # a single conditional step and the mass/length conversion in both geometries.
    count = 0
    for n, beta, color, ratio in product((12, 24, 48), (1., 5.), (1, 3), (1, 2, 8)):
        omega = 2*math.sin(math.pi/(ratio*n))
        nu = 2*math.asinh(omega/2)
        p = np.eye(n)*(2+omega**2)
        p -= np.roll(np.eye(n), 1, axis=1)+np.roll(np.eye(n), -1, axis=1)
        cov = np.linalg.inv(beta*p)
        close(cov[0, 0], 1/(2*beta*math.sinh(nu)*math.tanh(n*nu/2)))
        close(cov[0, n//2], 1/(2*beta*math.sinh(nu)*math.sinh(n*nu/2)))
        close(np.trace(np.kron(np.eye(color), cov)), color*n*cov[0, 0])
        assert cov[0, 0] - cov[0, 1]**2/cov[0, 0] > 0
        count += 1
    for ratio in (1., 8., 128.):
        n = 1_000_000
        close(2*n*math.asinh(math.sin(math.pi/(ratio*n))), 2*math.pi/ratio)
    wave = np.arange(12)*math.pi/2
    close(np.cos(wave)**2+np.sin(wave)**2, np.ones(len(wave)))
    close(8*math.sin(math.pi/4)**2, 4.)
    assert 4*math.sin(math.pi/10000)**2 < 1/10000
    # Summation over windings and the corresponding compact Fourier kernels.
    g = np.arange(-64, 65)
    for t, angle in product((.1, .5, 1., 2.), (0., .15, .5, .99)):
        wind = np.exp(-(angle+g)**2/(4*t)).sum()/math.sqrt(4*math.pi*t)
        freq = (np.cos(2*math.pi*g*angle)*np.exp(-4*math.pi**2*t*g*g)).sum()
        close(wind, freq, 2e-13)
    return count, 16


def structure():
    readme = (HERE / 'README.md').read_text()
    tags = [int(n) for n in re.findall(r'\\tag\{DG(\d+)\}', readme)]
    assert tags == list(range(1, 42)), tags
    for a, b in ((r'\[', r'\]'), (r'\(', r'\)'), (r'\begin{split}', r'\end{split}')):
        assert readme.count(a) == readme.count(b), (a, b)
    links = re.findall(r'\]\(([^)]+)\)', readme)
    assert all((HERE / x).is_file() for x in links if '://' not in x)
    return len(tags), len(set(links))


def main():
    rng = np.random.default_rng(20261226204)
    print('DG3-14 full, quadratic, dual, noncommuting, missing boundary', test_covers(rng))
    print('DG11 rational profiles', profile_geometry())
    print('DG19-26 tensor, active, inactive, noncommuting, phase', tensor_check(rng))
    print('DG28 rational transfer comparisons', axis_test(rng))
    print('DG37-38 races, clipped, ordered hashes', race_audit())
    print('DG39 full semigroups and binary reports', list_test())
    print('Free oscillator and compact winding tests', physical_checks())
    print('Equation tags and local references', structure())


if __name__ == '__main__':
    assert sys.flags.optimize == 0
    assert sys.argv[1:] in ([], ['--lean'])
    main()

