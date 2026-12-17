"""Deterministic checks of the DAC estimates. No trajectories or output files."""
import argparse
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import asinh, ceil, cosh, erf, exp, floor, log, pi, sin, sqrt, tanh
import os
from pathlib import Path
import re
import subprocess

for variable in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[variable] = "1"
import numpy as np

HERE = Path(__file__).resolve().parent
RESIDUAL = Counter()


def close(name, x, y, tol=1.e-9):
    x, y = np.asarray(x), np.asarray(y)
    e = float(np.max(np.abs(x-y))/max(1., np.max(np.abs(y))))
    assert e <= tol, (name, e, np.max(np.abs(x-y)))
    RESIDUAL[name] = max(RESIDUAL[name], e)


def le(x, y, tol=1.e-10):
    assert np.all(np.asarray(x) <= np.asarray(y)+tol*(1+np.abs(y))), (x, y)


def metadata():
    doc = (HERE/"README.md").read_text()
    tags = list(map(int, re.findall(r"\\tag\{DAC(\d+)\}", doc)))
    assert tags == list(range(1, 100)), tags
    for end in ("]", ")"):
        start = {"]": "[", ")": "("}[end]
        left, right = "\\"+start, "\\"+end
        assert doc.count(left) == doc.count(right)
        for m in re.finditer(re.escape(left)+"(.*?)"+re.escape(right), doc, re.S):
            text = m.group(1)
            assert text.count("{") == text.count("}"), m
    for section in set(re.findall(r"\\begin\{(\w+)\}", doc)):
        assert doc.count(r"\begin{"+section+"}") == doc.count(r"\end{"+section+"}")
    links = re.findall(r"\]\(([^ #)]+\.(?:md|py|lean))(?:#[^)]*)?\)", doc)
    for name in links:
        assert (HERE/name).is_file(), name
    assert not re.search(r"[\x00-\x09\x0b-\x1f]", doc)
    assert doc.count("~~~") % 2 == 0
    print(f"Text        {len(tags)} ordered tags, {len(links)} links, delimiters")


def lean():
    core = HERE.parents[3]/"VerifiedCore"
    tc = (core/"lean-toolchain").read_text().strip()
    assert tc == "leanprover/lean4:v4.32.0"
    cache = sorted((core/".lake/packages").glob("*/.lake/build/lib/lean"))
    assert cache
    path = HERE/"Audit.lean"
    source = path.read_text()
    assert not re.search(r"\b(?:admit|sorry|sorryAx|unsafe|axiom|set_option)\b", source)
    names = sorted(re.findall(r"^theorem (\w+)", source, re.M))
    assert len(set(names)) == len(names) == 128
    result = subprocess.run(
        ["elan", "run", tc, "lean", "-j2", "-DwarningAsError=true", str(path)],
        cwd=HERE, env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, cache))),
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if result.returncode:
        print(result.stdout)
        result.check_returncode()
    used = re.findall(r"'Action184\.(\w+)' depends on axioms: \[([^\]]+)\]", result.stdout)
    used += [(n, "") for n in re.findall(
        r"'Action184\.(\w+)' does not depend on any axioms", result.stdout)]
    assert names == sorted(n for n, _ in used), result.stdout
    assert all(not a or set(a.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, a in used)
    print(f"Lean        {len(names)} theorems, cached 4.32.0, standard axioms only")


def adjoint(u):
    return np.swapaxes(u.conj(), -1, -2)


def gauge_field(L):
    # SU(2) in the defining two-dimensional representation.
    i = np.arange(16*L**4, dtype=float).reshape((L,)*4+(4, 4))+1
    q = np.sin(i**1.05/7)+np.cos(.076*i+.5)
    q /= np.linalg.norm(q, axis=-1, keepdims=True)
    a = q[..., 0]+1j*q[..., 1]
    b = q[..., 2]+1j*q[..., 3]
    field = np.stack([a, b, -b.conj(), a.conj()], axis=-1).reshape(a.shape+(2, 2))
    close("unit determinant", np.linalg.det(field), 1.)
    return field


def faces(field):
    total = {}
    for i, j in combinations(range(4), 2):
        u, v = field[..., i, :, :], field[..., j, :, :]
        prod = u @ np.roll(v, -1, axis=i) @ adjoint(np.roll(u, -1, axis=j)) @ adjoint(v)
        tr = np.trace(prod, axis1=-2, axis2=-1)/2
        close("half trace", tr.imag, 0.)
        total[i, j] = 1-tr.real
    return total


def layers(plaquettes, axis):
    d = next(iter(plaquettes.values())).shape[0]
    y = np.zeros(d)
    for pair, z in plaquettes.items():
        w = z.sum(axis=tuple(a for a in range(4) if a != axis))
        y += w if axis in pair else (w+np.roll(w, -1))/2
    return y


def geometry():
    L = 8
    field = gauge_field(L)
    p = faces(field)
    pos = np.indices((L,)*4)
    coord = np.arange(L)
    left = (coord+L//4) % L < L//2
    count = 0
    for axis in range(4):
        y = layers(p, axis)
        close("whole", y.sum(), sum(a.sum() for a in p.values()))
        for cut in range(L//2):
            mirror = np.take(field, (2*cut-coord) % L, axis=axis)
            mirror[..., axis, :, :] = adjoint(np.roll(mirror[..., axis, :, :], -1, axis=axis))
            ym = layers(faces(mirror), axis)
            close("reflection", ym, y[(2*cut-1-coord) % L])
            if cut == L//4:
                close("interchanged bands", ym[left].sum(), y[~left].sum())
                for t in (cut, cut+L//2):
                    sl = pos[axis] == t
                    for arc in range(4):
                        if arc != axis:
                            close("fixed boundary", mirror[sl, arc], field[sl, arc])
            count += 1
        active = np.all(np.delete(pos, axis, axis=0) % 2 == 0, axis=0)
        for half in (left, ~left):
            chosen = active & half[pos[axis]]
            assert chosen.sum() == L**4//16
            touched = 0
            for j in range(4):
                if j != axis:
                    n = chosen.astype(int)+np.roll(chosen, -1, axis=j)
                    assert n.max() == 1 and np.all(half[pos[axis][n == 1]])
                    touched += n.sum()
            assert touched == 6*L**4//16
    layouts = 0
    for ell in range(32, 513, 8):
        for x in range(ceil(3*ell/16), floor(5*ell/16)+1):
            assert abs(ell//4-x) < floor(9*ell/32)
            d2 = min(abs(3*ell//4-x), ell-abs(3*ell//4-x))
            assert d2 > floor(11*ell/32)
            assert ell//8 < floor(9*ell/32) and 3*ell//8 > floor(11*ell/32)
            layouts += 1
    print(f"Wilson      {6*L**4} faces, {count} reflections, {8*L**4//16} half-stars, "
          f"{layouts} shell positions")


def uniform_components():
    # The one-link normalizer on the Haar polar angle and the common component.
    nodes, weights = np.polynomial.legendre.leggauss(240)
    theta, wt = (nodes+1)*pi/2, weights*pi/2
    omega = exp(-2)/2
    for a in (3., 3.25, 5., 12., 33., 128., 400.):
        norm = np.dot(wt, a*a*np.sin(theta)**2*np.exp(-a*(1-np.cos(theta))))
        le(norm, sqrt(2*a)*sqrt(pi)/2)
        z = np.linspace(1., 2., 501)
        le(omega, np.exp(-z)*np.sqrt(z*(2*a-z))/norm)
    bounds = 0
    for m in range(2, 257):
        assert sqrt(8*pi/m)+2/(m-1) < 4*pi/sqrt(m)
        n = ceil(4*m/omega)
        assert m-omega*(1-exp(-1))*n/2 <= -omega*n/16
        bounds += 1
    # A discrete convolution with the same evenness, monotonicity and
    # central variance bound checks both branches of the kernel comparison.
    comparisons = 0
    for m in (2, 3, 5, 16, 31):
        K = np.ones(1)
        for _ in range(m):
            K = np.convolve(K, np.ones(17)/17)
        diff = np.convolve(K, K[::-1])
        mid = len(diff)//2
        assert np.max(np.diff(diff[mid:])) < 1.e-12
        step = 1/(16*sqrt(m*64))
        d = np.arange(-mid, mid+1)*step
        B = 4*sqrt(64)
        le(np.dot(d*d, diff), 1/96)
        for z, mass in zip(d, diff):
            le(mass/step, 2*B*diff[np.abs(d-z) <= 1+1.e-12].sum())
            comparisons += 1
    print(f"Uniform     3507 one-link inequalities, {bounds} peak bounds, "
          f"{comparisons} kernel comparisons")


def finite_fourier():
    # Finite cyclic version of DAC8–10. Power-of-two padding avoids aliasing.
    count = 0
    for run in range(1, 17):
        size, M, nW = 11+run, 2+run % 4, 7+run % 5
        i, j = np.indices((nW, size))
        raw = 1+((7*i+13*j+5*i*j+run*j*j) % 19)
        lab = (j*j+i*j+run*i) % M
        for sharp in (0, 1):
            m = raw*(1+sharp*30*((j+3*i) % 8 == 0))
            p = m.sum(axis=1)/m.sum()
            u = m/m.sum(axis=1, keepdims=True)
            f = np.zeros((M, 2*size-1))
            direct = np.zeros_like(f)
            mean = np.zeros_like(f)
            diff = np.zeros(2*size-1)
            for w in range(nW):
                row = u[w]
                total = np.convolve(row, row)
                diff += p[w]*np.convolve(row, row[::-1])
                for a in range(M):
                    pick = row*(lab[w] == a)
                    direct[a] += p[w]*np.convolve(pick, row)
                    f[a] += p[w]*pick.sum()*total
                    # Give each half an explicit retained fraction.
                    keep = row*(1-(1+(i[w]+2*j[w]) % 3)/(20+run))
                    mean[a] += p[w]*pick.sum()*np.convolve(keep, keep)
            law = direct.sum(axis=0)
            close("ticket", f.sum(axis=0), law)
            delta = 1-direct.max(axis=0).sum()
            Q = 1-((direct**2).sum(axis=0)/law).sum()
            le(delta, Q)
            le(Q, 2*delta)
            target = np.eye(M)[np.argmax(direct, axis=0)].T*law
            le(np.abs(f-target).sum(), 6*Q)
            le(np.abs(mean-target).sum(), 6*Q+1-mean.sum())
            for nfft in (64, 256, 1024):
                for array in (f, mean):
                    le(np.abs(np.fft.fft(array, nfft)).sum()/nfft, diff[size-1])
                    count += 1
                ff = np.fft.fft(u, nfft)
                phi = (p[:, None]*np.abs(ff)**2).sum(axis=0)
                close("Plancherel", phi.mean(), diff[size-1])
                close("positive spectrum", phi, np.fft.fft(
                    np.roll(np.pad(diff, (0, nfft-len(diff))), 1-size)))
            le(diff.max(), diff[size-1])
            le(diff[size-2:size+1].sum(), 3*diff[size-1])
    print(f"Fourier     {count} cyclic norms, 32 conditional label tables")


def clipped_integral(x, w):
    return (max(x, 0)**2-max(x-w, 0)**2)/(2*w)


def trapezoid_primitive(x, width, ramp):
    return clipped_integral(x, ramp)-clipped_integral(x-width, ramp)


def potential(t):
    return np.where(t <= 1, t, 2-1/np.maximum(t, 1.))


def scale_checks():
    # Exact rational interval averages for each branch of DAC14.
    steps = quiet = 0
    for alpha in (F(1, 2), F(2, 5), F(1, 4), F(1, 6), F(1, 8)):
        d = ceil(16/alpha)
        theta, error, growth = F(d-2, d), F(1, 16*d**4), d**3
        assert 2 <= d*alpha/8 and 0 < theta < 1
        assert d*error <= alpha/32 and growth*error <= alpha/256
        assert F(3, d*d) < alpha/8
        for j in (0, 1):
            level = (1+2*j)*alpha/4
            opposite = alpha-level
            ramp = F(1, d**110)
            for m in range(1, 24):
                r = F(1, d**m)
                center = ramp/2+(2*level-1)*r
                f = lambda x: trapezoid_primitive(x, F(1), ramp)
                mean = lambda c, t: (f(c+t)-f(c-t))/(2*t)
                assert mean(center, r) == level
                assert abs(mean(center, r/d)-level) >= alpha/16
                point = ramp/2+(2*level-1)*r/d
                assert abs(point-center)+r/d <= r
                assert mean(point, r/d) == level
                assert ramp/(8*r) < error/growth**(23-m)
                steps += 1
            # A periodic train of exactly triangularly smoothed boxes.
            # On both radii the mean is the same. The centre is chosen
            # on the opposite plateau and the exact crossing is computed.
            r = F(d)
            def primitive(x):
                k = floor(x)
                return k*level+trapezoid_primitive(x-k, level, ramp)

            def average(c, t):
                return (primitive(c+t)-primitive(c-t))/(2*t)

            mid = (level+ramp)/2
            point = mid+F(j, 2)
            assert average(mid, r) == average(mid, r/d) == level
            assert average(point, theta*r) == level
            if j == 0:
                radius = level/(2*opposite)
            else:
                radius = (1-level)/(2*(1-opposite))
            assert average(point, radius) == opposite and radius < theta*r
            assert abs(point-mid)+theta*r <= r
            quiet += 1
    nchecks = 0
    for d in (32, 33, 64, 256, 4096):
        theta = 1-2/d
        j = np.arange(1, 66)
        ratio = np.where(j % 4 == 0, 1/d, theta)
        r = np.r_[1., np.cumprod(ratio)]
        t = r[1:]+(.5+.49*np.sin(j))*(r[:-1]-r[1:])
        freq = np.r_[0., np.logspace(-8, 65, 1000)]
        esc = r[:, None]*freq
        delta = np.abs(np.sinc(t[:, None]*freq/pi)-np.sinc(esc[1:]/pi))
        le(delta, d*(potential(esc[:-1])-potential(esc[1:])))
        le(delta.sum(axis=0), 2*d)
        nchecks += delta.size
    print(f"Descent     {steps} exact consecutive cuts, {quiet} exact quiet cases, "
          f"{nchecks} sinc steps")


def cover_checks():
    # For every binary string, check the finite covering bound at all
    # centres, using every centered interval in the string.
    total = 0
    for n in range(3, 12):
        for pattern in product((0, 1), repeat=n):
            a = 0
            b = 0
            for j in range(n):
                for r in range(n):
                    mass = sum(pattern[max(0, j-r):j+r+1])
                    if 4*mass > 2*r+1:
                        a += 1
                        break
            for s in range(n+1):
                for e in range(s+1, n+1):
                    if 4*sum(pattern[s:e]) > e-s:
                        b = max(b, e-s)
            assert a <= 12*sum(pattern) and b <= 4*sum(pattern)
            total += 1
    cases = 0
    for alpha in (F(1, 2), F(1, 4), F(1, 9)):
        d = ceil(16/alpha)
        for a in (F(1, 3), F(1, 2), F(9, 10)):
            for M in (10000, 65536, 1000000):
                e = a*F(1, 16*d**4*96)
                t = 48*e/a
                K = 40/alpha
                assert 3*e/t == a/16 and e < alpha*a/16
                assert (a*M/(4*K))*(K/M) == a/4
                assert F(5, 2)/K == alpha/16
                assert (3*alpha*a/16-e)*4*M/5 >= alpha*a*M/10
                assert (alpha*a*M/10)*(a/4)*alpha/(32*d) == alpha**2*a**2*M/(1280*d)
                cases += 1
    print(f"Packing     {total} strings, {cases} rational budgets")


def transfer():
    nodes, weights = np.polynomial.legendre.leggauss(128)
    t = (nodes+1)/2
    quadr = weights*(1-t)
    paths_total = traces = 0
    for L, n in ((8, 2), (8, 3), (16, 2)):
        labels = (np.arange(n**L)[:, None]//(n**np.arange(L))) % n
        nxt = np.roll(labels, -1, axis=1)
        i, j = np.indices((n, n))
        cost = (.75+(i+j)**2/7+(i-j)**2/6)
        c = cost[labels, nxt]
        x = c.sum(axis=1)
        diff = c[:, :L//2].sum(axis=1)-c[:, L//2:].sum(axis=1)
        for a in (2., 3.75, 7.5):
            T = 1+np.eye(n)*a+.25*(i+j)
            assert np.linalg.eigvalsh(T).min() > 0
            p = np.prod(T[labels, nxt], axis=1)
            Z = np.trace(np.linalg.matrix_power(T, L))
            close("trace", p.sum(), Z)
            p /= Z
            paths_total += len(p)
            mut = lambda z: T*np.exp(1j*z*cost)
            kernel = lambda z: np.linalg.matrix_power(mut(z), L//2)
            phase = lambda z: (np.abs(kernel(z))**2).sum()/Z
            for z in (-2., -1., -.5, -.25, 0., .1, .25, .5, .75, 1., 3.):
                value = phase(z)
                close("conjugate HS", value, p @ np.exp(1j*z*diff))
                le(abs(p @ np.exp(1j*z*x)), value)
                traces += 1
            J = np.dot(quadr, [phase(z) for z in t])
            close("triangle quadrature", J, p @ np.sinc(diff/(2*pi))**2)
            q = p[np.abs(diff) <= 1].sum()
            le(np.sinc(1/(2*pi))**2*q, J)
            le(J, 100*q)
            mu = p @ x
            heat = p @ (x-mu)**2
            le(p @ diff**2, heat)
            for u in (.05, .5, 1.):
                left = np.log(p @ np.exp(u*(x-mu)))+np.log(p @ np.exp(-u*(x-mu)))
                def variance(z):
                    pp = p*np.exp(z*(x-mu))
                    pp /= pp.sum()
                    return pp @ (x-pp @ x)**2
                right = u*u*np.dot(quadr, [(variance(u*z)+variance(-u*z))/2 for z in t])
                close("heat integral", left, right)
                le(2*log(p @ np.exp(u*diff)), left)
    print(f"Transfers   {paths_total} closed paths, {traces} complex kernel comparisons, "
          "27 real heat integrations")


def fisher():
    count = zeros = 0
    theta = (np.arange(8192)+.125)*2*pi/8192
    for b in range(1, 9):
        # A product of independent two-point measures with all zeros known.
        p = np.array([.5, .97, .23, .001, .75, .5])
        c = np.array([.5, 1., .2, 3., 5., 1.25])*(1+.17*b)
        mean = c @ p
        heat = c**2 @ (p*(1-p))
        def Fz(z):
            x = np.atleast_1d(z)
            return (np.prod(1-p+p*np.exp(x[:, None]*c), axis=1) * np.exp(-x*mean))
        for R in (.25, .61, 1.7, 3., 5.3, 9.9):
            roots = ((np.log((1-p)/p)[:, None]+
                      1j*pi*(2*np.arange(-90, 90)+1))/c[:, None]).ravel()
            if np.min(np.abs(np.log(np.abs(roots)/R))) < .006:
                continue
            z = roots[np.abs(roots) < R]
            P = float(np.log(Fz(R)[0]*Fz(-R)[0]))
            val = np.log(np.abs(Fz(R*np.exp(1j*theta))))
            t = np.log(R/np.abs(z))
            fee = -2*np.sinh(2*t)*np.cos(2*np.angle(z))
            close("Blaschke centre", t.sum(), val.mean())
            close("signed heat", R**2*heat-fee.sum(),
                  4*np.mean(val*np.exp(-2j*theta)))
            le(abs(R**2*heat-fee.sum()), 4*(P-t.sum()))
            le(R**2*heat, 4*P+np.maximum(fee-4*t, 0).sum())
            positive = fee > 4*t
            assert np.all(np.abs(z.imag[positive]) > np.abs(z.real[positive]))
            le(np.maximum(fee-4*t, 0), R**2/np.abs(z)**2)
            count += 1
            zeros += len(z)
    print(f"Fisher      {count} disks, {zeros} zeros with multiplicity")


def normalize(table):
    total = sum(table.values())
    return Counter({k: F(p, total) for k, p in table.items() if p})


def hidden_halves(flavour, four):
    # Conditional on w, independent identical labelled halves. Integrate
    # to the four readings U, Y, x, x*, then retain only the last two sums,
    # U and a private rank coordinate. All masses are rational.
    hidden = normalize({i: i+2 for i in range(3)})
    law = Counter()
    for w, pw in hidden.items():
        raw = Counter()
        for i in range(3):
            u = (i+w) % 2 if flavour % 2 else i % 2
            y = w if i != 2 or flavour == 1 else (w+1) % 3
            value = (1+flavour)*w+(i+flavour*w) % 3
            mass = (2+i+flavour+w)*(17 if i != 2 else 1)
            raw[value, y, u] += mass
        h = normalize(raw)
        for g in product(h, repeat=4 if four else 3):
            U, Y = g[0][2], g[1][1]
            V = g[1][0]
            x = g[0][0]+V
            star = g[-1][0]+(g[-2][0] if four else g[0][0])
            mass = pw
            for entry in g:
                mass *= h[entry]
            law[U, Y, x, star] += mass
    assert sum(law.values()) == 1
    return law


def hybrid_table(flavour, four):
    law = hidden_halves(flavour, four)
    uy, xlab, us, ux, uxs, pu, py, px, ps = [Counter() for _ in range(9)]
    for (u, y, x, v), m in law.items():
        uy[u, y] += m
        xlab[x, y] += m
        us[u, v] += m
        ux[u, x] += m
        uxs[u, x, v] += m
        pu[u] += m
        py[y] += m
        px[x] += m
        ps[v] += m
    assert px == ps
    decode = {x: max(py, key=lambda y: xlab[x, y]) for x in px}
    delta = sum(m for (x, y), m in xlab.items() if decode[x] != y)
    epsilon = sum(m for (u, y, x, v), m in law.items() if decode[x] != decode[v])
    assert epsilon <= (4 if four else 2)*delta
    Q = 1-sum(m*m/px[x] for (x, y), m in xlab.items())
    assert delta <= Q <= 2*delta
    r = Counter()
    breaks = set([F(0), F(1)])
    cdf = defaultdict(list)
    for u, m in pu.items():
        c = F(0)
        for v in sorted(ps):
            if us[u, v]:
                c += us[u, v]/m
                cdf[u].append((v, c))
                breaks.add(c)
                r[u, decode[v]] += us[u, v]/m
        assert c == 1
    breaks = sorted(breaks)
    quantile = {}
    for u in pu:
        for j, left in enumerate(breaks[:-1]):
            quantile[u, j] = next(v for v, c in cdf[u] if left < c)
    rows, check = Counter(), Counter()
    for (u, y, x, v), m in law.items():
        for j, left in enumerate(breaks[:-1]):
            if quantile[u, j] == v:
                w = m*(breaks[j+1]-left)*pu[u]/us[u, v]
                rows[u, y, x, j] += w
                check[u, j] += w
    assert sum(rows.values()) == 1
    for u in pu:
        for j in range(len(breaks)-1):
            assert check[u, j] == pu[u]*(breaks[j+1]-breaks[j])
    # Test the two row/column contractions before evaluating the loops.
    A = np.array([[sqrt(float(uy[u, y]*r[u, y]/py[y])) for y in py] for u in pu])
    le(np.linalg.norm(A, 2), 1.)
    C = []
    for u, x in ux:
        row = []
        for j, left in enumerate(breaks[:-1]):
            v = quantile[u, j]
            term = (uxs[u, x, v]*(breaks[j+1]-left)*pu[u]/us[u, v])
            val = (term/r[u, decode[x]]) if decode[x] == decode[v] else 0
            row.append(sqrt(float(val)))
        C.append(row)
    le(np.linalg.norm(C, 2), 1.)

    # For each true pair compute both swaps on the same start.
    starts = list(rows)
    mass = np.array([float(rows[t]) for t in starts])
    wt = np.outer(mass, mass)
    u, y, x, j = np.array(starts).T
    shell = np.array([[float(uy[a, b]) for b in py] for a in pu])
    ui = np.array([list(pu).index(a) for a in u])
    yi = np.array([list(py).index(b) for b in y])
    values = np.array([[quantile[a, k] for k in range(len(breaks)-1)] for a in pu])
    cross_star = values[ui[:, None], j[None, :]]
    shell_cross = shell[ui[:, None], yi[None, :]]
    inv_shell = (shell_cross*shell_cross.T)/np.outer(shell_cross.diagonal(),
                                                      shell_cross.diagonal())
    qstar = np.array([[float(uxs[uu, xx, v]*pu[uu]/(ux[uu, xx]*us[uu, v]))
                       if us[uu, v] else 0. for v in range(max(px)+1)]
                      for uu, xx in ux])
    ix = np.array([list(ux).index((uu, xx)) for uu, xx in zip(u, x)])
    scalar_cross = qstar[ix[:, None], cross_star]
    inv_scalar = (scalar_cross*scalar_cross.T)/np.outer(scalar_cross.diagonal(),
                                                        scalar_cross.diagonal())
    le((wt*inv_scalar).sum(), 1.)
    le((wt*inv_shell).sum(), 1.)
    R = np.array([float(r[a, b]) for a, b in zip(u, y)])
    prior = np.array([float(py[t]) for t in y])
    decode_vec = np.array([decode.get(i, -1) for i in range(max(px)+1)])
    mismatch = decode_vec[x][:, None] != decode_vec[cross_star]
    good = (decode_vec[x] == y) & (~mismatch.diagonal())
    E = np.outer(good, good)
    le(1-wt[E].sum(), 2*float(delta+epsilon))
    RR, pri = np.outer(R, R), np.outer(prior, prior)
    le((wt*np.sqrt(inv_shell*RR/pri)).sum(), 1.)
    for right, left in product((False, True), repeat=2):
        mask = E.copy()
        if right:
            mask &= mismatch
        if left:
            mask &= mismatch.T
        k = int(right)+int(left)
        assert np.all(RR[mask] > 0)
        le((wt[mask]*np.sqrt(inv_scalar[mask]/RR[mask])).sum(), float(epsilon)**(k/2))
        le((wt[mask]*(inv_scalar[mask]*inv_shell[mask])**.25).sum(),
           sqrt(float(max(py.values())))*float(epsilon)**(k/4))
    qmax = float(max(py.values()))
    for t in (.01, .1, .5, .9):
        le(wt[good[:, None] & (R[:, None] <= t) & ~mismatch].sum(), t)
        for a, k in product((.01, .5, 1., 3.), (.01, .5, 2., 41.)):
            ok = inv_scalar*inv_shell >= 1/k
            le(wt[ok].sum(), 2*float(delta+epsilon)+sqrt(qmax)*k**.25)
            rhs = (2*float(delta+epsilon)+qmax*sqrt(a)/t+2*t+
                   2*sqrt(qmax)*(k*float(epsilon))**.25)
            le(wt[ok & (inv_shell >= 1/a)].sum(), rhs)
    # If the rank is transferred as a raw old scalar, the conditional
    # marginal need not be correct. Check that this example is nontrivial.
    assert any(quantile[0, j] != quantile[1, j] for j in range(len(breaks)-1))
    return len(rows)**2


def bridge():
    n = sum(hybrid_table(i, four) for i, four in product(range(1, 6), (False, True)))
    print(f"Hybrid      10 joint tables, {n} common starts, 40 restricted moments, "
          "640 threshold pairs")


def tents():
    evaluations = 0
    models = 0
    for n in range(1, 25):
        D = 2**(n+1)
        tent = [(F(1), D//2, D//2)]
        for i in range(2, n+2):
            r = D//2**i
            tent.extend([(F(1, 2), r, r), (F(1, 2), r, D-r)])
        assert sum(a*r for a, r, _ in tent) == D-1
        assert sum(a/r for a, r, _ in tent) == 2-F(2, D)
        assert sum(a for a, _, _ in tent) == n+1
        points = sorted(set([F(0), F(D)]+[F(c+j*r) for _, r, c in tent for j in (-1, 0, 1)]))
        mid = [(x+y)/2 for x, y in zip(points, points[1:])]
        for t in points+mid:
            f = sum(a*max(0, 1-abs(t-c)/r) for a, r, c in tent)
            assert f == min(t, D-t, 1)
            evaluations += 1
        q = sum(a*r*(F(2, r)-F(1, r*r)) for a, r, _ in tent)/(D-1)
        assert q == (2*n+F(2, D))/(D-1)
        sigma = sum(a*r**3 for a, r, _ in tent)/(6*(D-1))
        assert D*D/48 <= sigma <= D*D/12
        for M in (2, 5, 17, 61):
            H = M*(D-1)
            # Use the exact triangle moments and
            # Simpson with midpoint for the quadratic posterior overlap.
            moment = sum(a*r*(F(r*r, 6)+(F(c)-F(D, 2))**2) for a, r, c in tent)/(D-1)
            var = moment+F((M*M-1)*(D-1)**2, 12)
            assert var == F(H**2+1, 12)
            t = F(1, 2)
            Q = F(M-1, H)*4*(1-t*t-(1-t)**2)/6
            delta = F(M-1, H)*t/2
            assert Q == F(M-1, 3*H) and delta == F(M-1, 4*H)
            assert delta <= Q <= 2*delta and var <= 10*M*M*sigma
            assert 2*n <= H*q/M <= 2*n+1
            for e in (F(1, 7), F(1, 23), F(1, M)):
                diagonal = (1-e)**2/M+(2*e-e*e)/M**2
                off = (2*e-e*e)/M**2
                assert M*diagonal+M*(M-1)*off == 1
                assert (diagonal/off)**2 == (1+M*(1-e)**2/(2*e-e**2))**2
            models += 1
    print(f"Tents       {evaluations} rational breakpoints and midpoints, "
          f"{models} exact variance, deficit and small-ball tests")


def resolution():
    # Three calculations of the overlap. Arbitrary discrete conditional
    # half laws, exact rational bin origins and an exact L2 integral.
    boxes = 0
    for n in range(2, 10):
        for b in (1, 3, 5):
            x = [F(i*i-3*i-5, b)+F(i, 17) for i in range(n)]
            p = [F(2*i+1, n*n) for i in range(n)]
            for h in (F(1, 9), F(4, 7), F(1), F(13, 5), F(12), F(100)):
                target = sum(p[i]*p[j]*max(0, h-abs(x[i]-x[j]))/h**2
                             for i, j in product(range(n), repeat=2))
                cuts = sorted(set(z+h*d/2 for z in x for d in (-1, 1)))
                integral = 0
                for l, r in zip(cuts, cuts[1:]):
                    mass = sum(a for z, a in zip(x, p) if abs(z-(l+r)/2) < h/2)
                    integral += (r-l)*(mass/h)**2
                assert target == integral
                cuts = sorted(set([F(0), h]+[z % h for z in x]))
                collision = 0
                for l, r in zip(cuts, cuts[1:]):
                    bins = defaultdict(F)
                    for z, a in zip(x, p):
                        bins[(z-(l+r)/2)//h] += a
                    collision += (r-l)/h*sum(a*a for a in bins.values())
                assert target*h == collision
                boxes += 1
    # Product of two triangular functions on [0,min(h,r)].
    # Simpson is exact on each quadratic piece.
    scales = 0
    for n in range(1, 25):
        for h in list(map(F, range(1, floor(sqrt(n))+1)))+[F(1, 9), F(5, 2)]:
            sum_scale = 0
            for k in range(n+1):
                r = F(2**k)
                t, u = min(h, r), max(h, r)
                def value(y):
                    return (1-y/h)*(1-y/r)/(h*r)
                direct = t*(value(0)+4*value(t/2)+value(t))/3
                assert direct == 1/u-t/(3*u*u)
                if h <= r:
                    assert F(2, 3) <= r*direct <= 1
                sum_scale += r*direct
                scales += 1
            assert F(2, 3)*sum(2**k >= h for k in range(n+1)) <= sum_scale <= n+1
    # Shifted Gaussian probability of a good external row decoding
    # incorrectly on unions of disjoint cells, against the density ratio.
    shifts = 0
    for i, j in product(range(-5, 6), range(1, 5)):
        m, r = i/3, float(j)
        def probability(l, u):
            return max(0., .5*(erf((u-m)/sqrt(2))-erf((l-m)/sqrt(2))))
        for shift in np.linspace(-r, r, 13):
            for s in (1, 3, 7, 13):
                intervals = [(k/s, (k+1)/s) for k in range(-4*s, 4*s) if (k*k+i)%7 < 3]
                ordinary = sum(probability(l, u) for l, u in intervals)
                moved = sum(probability(l-shift, u-shift) for l, u in intervals)
                central = sum(probability(max(l-shift, m-r), min(u-shift, m+r))
                              for l, u in intervals)
                le(central, exp(.5*(r+abs(shift))**2)*ordinary)
                le(moved, central+1-probability(m-r, m+r))
                shifts += 1
    print(f"Resolution  {boxes} exact three-way overlaps, {scales} triangle scales, "
          f"{shifts} shift bounds")


def lower_only():
    # Maximal averages relative to an arbitrary weight, including spikes.
    covers = 0
    for n in range(2, 8):
        for pattern in product(range(3), repeat=n):
            e = [0, 1, 43]
            f = [1, 10**6, 13]
            error = [e[i] for i in pattern]
            mu = [1+f[pattern[(j+1) % n]] for j in range(n)]
            for b, c in ((3, 5), (6, 1), (1, 1000000)):
                bad = set()
                for i in range(n):
                    u = v = 0
                    for j in range(i, n):
                        u += error[j]
                        v += mu[j]
                        if c*u > b*v:
                            bad.update(range(i, j+1))
                assert b*sum(mu[j] for j in bad) <= 6*c*sum(error)
                covers += 1
    # The central and half-radius means coincide exactly when the
    # waveform is periodic. Rescale the duty cycle to allow high spikes.
    spikes = 0
    for height in (F(1), F(5, 4), F(2), F(23), F(10**6), F(10**50)):
        for level in (F(1, 4), F(3, 4)):
            duty = level/height
            ramp = duty*F(1, 2**40)
            def primitive(x):
                k = floor(x)
                return k*level+height*trapezoid_primitive(x-k, duty, ramp)

            def mean(x, r):
                return (primitive(x+r)-primitive(x-r))/(2*r)

            mid = (duty+ramp)/2
            for r in map(F, (8, 16, 32)):
                assert mean(mid, r) == mean(mid, r/2) == mean(mid, r/8) == level
                if level == F(1, 4):
                    point = mid
                    radius = level/(2*(1-level))
                else:
                    point = mid+F(1, 2)
                    radius = height*(1-duty)/(2*(height-(1-level)))
                assert mean(point, radius) == 1-level
                assert abs(point-mid) <= r/8 and radius < 3*r/4
                assert mean(point, 3*r/4) == level
                assert abs(mean(point, radius)-level) > F(1, 16)
                spikes += 1
    budgets = 0
    for a, c in product((F(1, 10), F(1, 2), F(1)), (F(1, 200), F(1), F(30))):
        for m in (64, 1000, 10**6):
            for n in (40, 80, 100, 120):
                eta = F(1, 2**n)
                e = eta**2
                assert eta <= F(1, 2**18)
                assert F(48, 2**11) < F(1, 8) < F(3, 16)-8*eta
                assert 2**11*eta <= F(1, 128)
                assert F(15, 2)*eta*(2*n)/c <= (a/4-e)**2
                k = floor(a*m/8)
                assert a*F(3, 4)-F(5*k, 4*m)-e >= a/2
                assert (a/2-e)*4*m/5 >= a*m/4
                assert (a*m/4)*c*F(n-18, 256*m) == a*c*(n-18)/1024
                budgets += 1
    print(f"Lower only  {covers} weighted covers, {spikes} exact spike crossings, "
          f"{budgets} budgets")


def opposite_tilts():
    # G(z) = product of the mgfs of independent Bernoulli differences.
    # We know one representative of every opposite pair, including
    # repeated pairs for the fair Bernoulli. Work with logarithms.
    disks = pairs = estimates = 0
    t = np.linspace(.0001, .25, 101)
    m = np.arange(-200, 200)
    for b in (.1, .3, .5, 1., 1.7, 3., 4., 6., 12.):
        p = np.array([.5, .03, .23, .001, .75, .5])
        c = np.array([.5, 1., .2, 3., 5., 1.25])*b
        var = 2*c**2 @ (p*(1-p))
        pi1 = np.log(p)
        pi0 = np.log1p(-p)
        log_phi = 2*np.log(abs(1-p+p*np.exp(1j*t[:, None]*c))).sum(axis=1)
        roots = ((np.log((1-p)/p)[:, None]+1j*pi*(2*m+1))/c[:, None]).ravel()
        assert max(c)*11/2 < 399*pi
        for R in (1., 1.1, 2., 3., 5., 7., 11.):
            N = (np.logaddexp(pi0, pi1+c*R)+np.logaddexp(pi0, pi1-c*R)).sum()
            z = roots[abs(roots) < R/2]
            h = z[abs(z) < .5]
            A2 = (np.maximum(0, 1/sqrt(2)-np.cos(2*np.angle(h)))/abs(h)**2).sum()
            A4 = (abs(z[abs(z) >= .5])**-4).sum()
            v = np.real((1/z**2).sum())
            le(abs(var/2+v), 2*N*(2/R)**2)
            log_J = log_phi-np.log(abs(1+(t[:, None]/z)**2)).sum(axis=1)
            remainder = log_J+(var/2+v)*t*t
            le(abs(remainder), (128/3)*N*(t/R)**4, 1.e-8)
            le(log_phi, (A2-var/2)*t*t+(.5*A4+43*N/R**4)*t**4)
            disks += 1
            pairs += len(z)
            estimates += len(t)
    cs = np.linspace(-1, 1, 199)[:, None]
    us = np.logspace(-8, 6, 298)
    penalty = .5*np.log1p(2*cs*us+us**2)-cs*us
    le(penalty, np.maximum(1/sqrt(2)-cs, 0)*us)
    le(penalty, us**2/2)
    prev = -1
    for s in (4, 8, 16, 32, 64, 128):
        odds = np.arange(1, int(s*s/(4*pi))+1, 2)
        local = sqrt(2)/pi*np.sum(1/odds)
        assert local > prev
        prev = local
        le(.5, (1+np.exp(-s*s*t*t))/2)
    print(f"Odd tilts   {disks} disks, {pairs} opposite root pairs, {estimates} "
          f"fourth-order estimates, {penalty.size} angle bounds")


def raw_triples():
    conflicts = starts = thresholds = 0

    def abnormal(c, d, u, v):
        return (((u != c) & (v != d)) | ((u != c) & (u == d))
                | ((v != d) & (v == c)))

    for n in range(2, 11):
        for c, d, u, v in product(range(n), repeat=4):
            if c != d:
                assert abnormal(c, d, u, v) or abnormal(c, d, v, u)
                conflicts += 1
    # Signal W is the common true label. Reports are codewords 4**j
    # with small independent replacement errors. The sum gives an
    # unordered pair. The Bayes guess takes its more likely endpoint.
    for n, err in product((2, 3, 4, 5), (.10, .015, .0001)):
        prior = np.arange(n, 2*n, dtype=float)
        prior /= prior.sum()
        p = (1-err)*np.eye(n)+err/n
        gain = np.einsum('k,ki,kj->kij', prior, p, p)
        lab = np.argmax(gain, axis=0)
        assert np.all(lab == lab.T)
        delta = 1-gain.max(axis=0).sum()
        maximum, collision = prior.max(), prior @ prior
        law = np.einsum('k,ki,kj,kl->ijl', prior, p, p, p)
        digits = np.array(list(product(range(n), repeat=3))).T
        a, b, c = digits
        u, v, w = lab[a, b], lab[a, c], lab[b, c]
        good = (u == v) & (u == w)
        ok = np.outer(good, good) & (u[:, None] != u[None, :])
        wt = np.outer(law.ravel(), law.ravel())
        le(wt[~ok].sum(), collision+8*delta)
        swapped = []
        for i in range(3):
            cross = law[tuple(digits[j][:, None] if i != j else digits[j][None, :]
                              for j in range(3))]
            swapped.append(cross*cross.T)
            close("raw mass", swapped[-1].sum(), 1.)
        ratios = wt/np.stack(swapped)
        med = np.median(ratios, axis=0)
        fee = 8*delta*delta+4*maximum*delta
        for i, j, k in ((0, 1, 2), (0, 2, 1), (1, 2, 0)):
            left = lab[digits[j], digits[k]]
            right = lab[digits[i], digits[k]]
            lft = lab[digits[i][None, :], digits[j][:, None]]
            mask_i = abnormal(left[:, None], left[None, :], lft, lft.T)
            mask_j = abnormal(right[:, None], right[None, :], lft.T, lft)
            assert np.all(~ok | mask_i | mask_j)
            le(swapped[i][mask_i].sum(), fee)
            le(swapped[j][mask_j].sum(), fee)
            for t, s in product((.1, 1., 10., 100.), repeat=2):
                mask = (ratios[i] <= t) & (ratios[j] <= s)
                le(wt[mask].sum(), collision+8*delta+(s+t)*fee)
                le(wt[med <= t].sum(), collision+8*delta+6*t*fee)
                thresholds += 1
            starts += wt.size
        sums = np.unique(np.add.outer(4**np.arange(n), 4**np.arange(n)))
        code = np.searchsorted(sums, np.add.outer(4**np.arange(n), 4**np.arange(n)))
        v = np.array([np.bincount(code.ravel(), weights=np.outer(y, y).ravel())
                      for y in p])
        table = v.T @ (prior[:, None]*v)
        actual = table[:, :, None, None]*table[None, None, :, :]
        for t in (1., 2., 10., 1.e3):
            h = np.minimum(actual, t*actual.transpose(0, 3, 2, 1)).sum()
            le(h, collision+4*(2+sqrt(t)*maximum)*delta)
    print(f"Raw triples {conflicts} label conflicts, {starts} paired starts, "
          f"{thresholds} threshold pairs, 48 four-half tests")


def freedom():
    L = 8
    n = np.arange(4*L**4).reshape((L,)*4+(4,))
    angles = .3*np.cos(.091*n)+.4*np.sin(.01*n)
    def loop(a, i, j):
        x, y = a[..., i], a[..., j]
        return np.exp(1j*(x+np.roll(y, -1, axis=i)-np.roll(x, -1, axis=j)-y))
    for i in range(4):
        a = angles.copy()
        a[..., i] += .153
        for u, v in combinations(range(4), 2):
            close("U(1) action", loop(a, u, v), loop(angles, u, v))
        close("U(1) period", np.exp(1j*(a[..., i]-angles[..., i]).sum(axis=i)),
              np.exp(1j*L*.153))
    checks = 0
    for nc in (1, 3):
        v1 = 1/tanh(pi/32)
        v3 = 1/tanh(3*pi/32)
        assert 0 < (4*v1*v3/(v1+v3)**2)**nc < 1
        for N in (16, 64, 512, 4096):
            for x in (4, 16, 64, 256, 1024, 4096):
                a = x/N
                E = 2*asinh(sin(pi*a/x))/a
                le(abs(x*E-2*pi), 25/N**2)
                le(abs(x*E/x-2*pi/x), 25/(x*N**2))
                le(abs(N**2*8*sin(pi*a/x)**2-8*pi*pi), 300/N**2)
                assert 0 < F(3*nc*(N**4-1), 2*N**4) < F(3*nc, 2)
                checks += 1
    for k in (2*pi/128, pi/2):
        u = k*np.arange(128)
        close("paired waves", np.cos(u)**2+np.sin(u)**2, 1.)
    close("ultraviolet", 8*sin(pi/4)**2, 4.)
    t = exp(-.5)
    close("conformal", (1+3*t)*(1+3*t**3)-(1+3*t*t)**2, 3*t*(1-t)**2)
    assert F(4, 3)**3 == F(64, 27) and 2-40*F(1, 20) == 0
    assert all(F(7, 2**i) > F(7, 2**(i+1)) for i in range(40))
    print(f"Controls    4 flat directions, {checks} Maxwell cases, "
          "conformal, fixed heat width, ultraviolet pair")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lean", action="store_true")
    args = parser.parse_args()
    metadata()
    geometry()
    uniform_components()
    finite_fourier()
    scale_checks()
    cover_checks()
    transfer()
    fisher()
    bridge()
    tents()
    resolution()
    lower_only()
    opposite_tilts()
    raw_triples()
    freedom()
    print("Largest relative residual", max(RESIDUAL.values()),
          max(RESIDUAL, key=RESIDUAL.get))
    if args.lean:
        lean()


if __name__ == "__main__":
    main()
