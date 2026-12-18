"""Finite DPU checks. Read-only dependencies, no simulation or file output."""
import argparse
from fractions import Fraction as F
import importlib.util
from itertools import combinations, combinations_with_replacement, product
from math import pi
import os
from pathlib import Path
import re
import subprocess

for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np
from scipy.special import roots_jacobi

HERE = Path(__file__).resolve().parent
SPEC = importlib.util.spec_from_file_location("pulse186", HERE.parent/"physical-pulse186/check.py")
pulse = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(pulse)
close, le, star = pulse.close, pulse.le, pulse.star
mpow = np.linalg.matrix_power


def text_check():
    s = (HERE/"README.md").read_text()
    tags = list(map(int, re.findall(r"\\tag\{DPU(\d+)\}", s)))
    assert tags == list(range(1, 57)), tags
    assert not re.search(r"[\x00-\x09\x0b-\x1f]|(?<!\\)\\$", s, re.M)
    for op, cl in [(r"\(", r"\)"), (r"\[", r"\]")]:
        assert s.count(op) == s.count(cl)
        for block in re.findall(re.escape(op)+"(.*?)"+re.escape(cl), s, re.S):
            assert block.count("{") == block.count("}"), block
    for env in set(re.findall(r"\\begin\{(\w+)\}", s)):
        assert s.count(r"\begin{"+env+"}") == s.count(r"\end{"+env+"}"), env
    links = re.findall(r"\]\(([^ #)]+)\)", s)
    assert s.count("~~~") % 2 == 0
    for link in links:
        assert (HERE/link).is_file(), link
    print(f"DPU1–56    {len(tags)} equations and {len(links)} local links")


def lean():
    core = HERE.parents[3]/"VerifiedCore"
    version = (core/"lean-toolchain").read_text().strip()
    assert version == "leanprover/lean4:v4.32.0"
    cache = sorted((core/".lake/packages").glob("*/.lake/build/lib/lean"))
    assert cache
    f = HERE/"Audit.lean"
    source = f.read_text()
    assert not re.search(r"\b(?:axiom|sorry|admit|sorryAx|unsafe|set_option)\b", source)
    names = re.findall(r"^theorem (\w+)", source, re.M)
    assert len(names) == len(set(names)) == 83
    result = subprocess.run(["elan", "run", version, "lean", "-j2",
                             "-DwarningAsError=true", str(f)], cwd=HERE,
                            env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, cache))),
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if result.returncode:
        print(result.stdout)
        result.check_returncode()
    rows = re.findall(r"'Pulse189\.(\w+)' depends on axioms: \[([^\]]+)\]", result.stdout)
    rows += [(n, "") for n in re.findall(
        r"'Pulse189\.(\w+)' does not depend on any axioms", result.stdout)]
    assert sorted(n for n, _ in rows) == sorted(names), result.stdout
    for n, used in rows:
        assert not used or set(used.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}, n
    print(f"Lean        {len(names)} theorems, 4.32.0, standard axioms only")


def wilson_geometry():
    # One prescribed SU(2) field. A link change is read through the six true faces.
    L = 8
    t = np.arange(16*L**4).reshape((L,)*4+(4, 4))+1.
    u = pulse.su2(np.cos(.125*t**1.17)+np.sin(.235*t))
    f = pulse.plaquettes(u)
    grid = np.indices((L,)*4)
    marked, stars, shifts = 0, 0, 0
    for axis in range(4):
        other = [x for x in range(4) if x != axis]
        # A simultaneous flip of spatial links on one side changes exactly two seams.
        for bits in product((0, 1), repeat=3):
            if not any(bits):
                continue
            v = u.copy()
            for side, j in zip(bits, other):
                if side:
                    v[..., j, :, :][(grid[j] == L-1) & (grid[axis] < L//2)] *= -1
            shifted = pulse.plaquettes(v)
            for pair in f:
                flip = np.zeros_like(f[pair], dtype=bool)
                if axis in pair:
                    j = next(x for x in pair if x != axis)
                    if bits[other.index(j)]:
                        flip = ((grid[axis]+1) % (L//2) == 0) & (grid[j] == L-1)
                close("true twisted faces", shifted[pair], np.where(flip, 2-f[pair], f[pair]))
                shifts += 1
        for spatial in other:
            # Spatial chambers [0,3), [4,7), at one time basepoint.
            used = set()
            for pos in (0, 4):
                mask = (grid[spatial] >= pos) & (grid[spatial] < pos+3) & (grid[axis] == 2)
                marked += int(mask.sum())*6
                for point in product(*[([2] if j == axis else
                                        ([pos+2] if j == spatial else range(0, L, 2)))
                                       for j in range(4)]):
                    patch = []
                    for j in other:
                        pair = tuple(sorted((j, axis)))
                        prev = list(point)
                        prev[j] = (prev[j]-1) % L
                        for z in (point, tuple(prev)):
                            assert mask[z] and (pair, z) not in used
                            used.add((pair, z))
                            patch.append((pair, z))
                    assert len(patch) == 6
                    stars += 1
        # Joint affine response of two disjoint time edges, no factorization assumption.
        e0, e1 = (1, 1, 1, 1, axis), (3, 3, 3, 3, axis)
        def read(a, b):
            v = u.copy()
            v[e0], v[e1] = pulse.su2(a), pulse.su2(b)
            action = sum(x.sum() for x in pulse.plaquettes(v).values())
            return action
        z = np.array([.5, -.5, .5, .5])
        c = read(z, z)
        for a, b in zip(np.eye(4), np.eye(4)[::-1]):
            close("disjoint-star additivity", read(a, b)+c, read(a, z)+read(z, b))
    print(f"DPU1–7     {shifts} oriented seam tests, {marked} marked faces, {stars} disjoint stars")


def odd_iteration():
    counts = 0
    for h, b, start in product((F(1, 4), F(1, 8), F(1)), (F(0), F(1, 71), F(1, 5)),
                               (F(1), F(2), F(6))):
        u = start
        for j in range(1, 65):
            v = (1-h/8)*u+h*b/4
            assert v == (1-h/8)**j*(start-2*b)+2*b
            assert v <= (1-h/8)**j*start+2*b
            u = v
            counts += 1
    # Even, positive, strictly mixing real kernel. The complex factors
    # commute with the center, though the left and right phase arrays differ.
    g = np.eye(6)[np.arange(6) ^ 1]
    proj = (np.eye(6)-g)/2
    base = np.array([[5., 2., 1.], [2., 4., 2.], [1., 2., 5.]])/8
    real = np.kron(base, np.array([[.77, .23], [.23, .77]]))
    idx = np.arange(6)//2
    normalize = np.repeat(np.array([.1, -.3, .7]), 2)
    def phase(j, t):
        return np.diag(np.exp(1j*t*np.roll(normalize, 2*j)))@real
    checks = bounds = 0
    for label, n, t in product(range(3), (2, 3, 5), (.0, .2, 2.6, 5.3)):
        op = np.eye(6)
        fee = 1.
        for k in range(n):
            c = phase(k, t)
            close("real quadratic comparison", star(c)@c, real@real)
            d = c@phase(k+1, t)
            d *= ((idx[:, None]+idx[None, :]) % 3 == label)
            block = phase(2*k, t)@d
            close("commuting blocks", g@block, block@g)
            fee *= np.linalg.norm(proj@block, 2)
            op = op@block
        le(np.linalg.norm(proj@op, 2), fee)
        a, b = phase(1, t)@phase(2, t), phase(2, t)@phase(0, t)@phase(1, t)
        ma, mb = mpow(real, 2), mpow(real, 3)
        diff = a@(op-g@op)@b
        close("insert the flip at the core", diff, 2*a@proj@op@b)
        envelope = 2*fee*np.linalg.norm(ma, axis=1)[:, None]*np.linalg.norm(mb, axis=0)
        le(abs(diff), envelope)
        le((envelope*real.T).sum(), 2*fee*np.sqrt(np.trace(ma@ma)*np.trace(mb@mb)))
        # An arbitrary outer report can break the center.
        report = np.exp(1j*(.3+t)*np.arange(36).reshape(6, 6))
        outer = report*real
        close("arbitrary outer trace",
              np.trace(outer@a@op@b)-np.trace(outer@a@g@op@b), np.trace(outer@diff))
        le(abs(np.trace(outer@diff)), (real.T*envelope).sum())
        bounds += 36
        checks += 1
    print(f"DPU8–14    {counts} rational recursions, {checks} closures, {bounds} end pairs")


def heat_integrals():
    # Cosine-coordinate Haar law gives Jacobi weight sqrt(1-u^2).
    t, w = roots_jacobi(300, .5, .5)
    rows = 0
    for a in (3., 8., 19., 32., 63.):
        z = a*(1-t)
        weights = w*np.exp(-z)
        weights /= weights.sum()
        mean = z@weights
        variance = (z-mean)**2@weights
        le(.2, variance)
        le(variance, 2.)
        for V in (256, 4096, 65536):
            for s in (0., .1, 1., 5., 12., 24., 36.):
                y = np.exp(1j*s*z/np.sqrt(V))@weights
                le(abs(y)**(V//16), np.exp(-.001*min(s*s, V)))
                # Direct theta quadrature is a separate check of the density.
                theta = pi*(np.arange(2048)+.5)/2048
                z2 = a*(1-np.cos(theta))
                wa = np.sin(theta)**2*np.exp(-z2)
                close("Haar heat Fourier", y, np.exp(1j*s*z2/np.sqrt(V))@wa/wa.sum())
                rows += 1
    print(f"DPU15–17   {rows} independent Haar/Jacobi quadrature pairs")


def report_periods():
    n = 210
    x = np.arange(n)
    checks = decisions = 0
    for trial in range(12):
        a, y, z = np.indices((3, 4, n))
        p = (1+((trial+z*z+y+5*a+z*a*y) % 19)).astype(float)
        p /= p.sum()
        q = p*(.92+.08*np.cos(.3*trial+.1*z+y+a))
        keep = (a+y+trial) % 7 != 0
        good = keep & ((z+trial+3*a+y) % 101 != 0)
        f, g = p*good, q*good
        d = f-g
        # Exact cyclic Fourier inversion at record-dependent moduli.
        for i, j in product(range(3), range(4)):
            u = d[i, j]
            ft = np.fft.fft(u)
            period = (2, 3, 5, 6, 7, 10, 14, 15, 21, 30)[(trial+3*j+i) % 10]
            row = u.reshape(-1, period).sum(0)
            cyc = ft[::n//period]
            close("adaptive modular picture", np.fft.fft(row), cyc)
            le(abs(row).sum(), abs(cyc).sum())
            peak = np.max(abs(u))
            for K in (0, 1, 7, 29, 73, 210):
                chosen = np.argsort(p[i, j]-q[i, j])[-K:] if K else []
                le(abs(u[chosen].sum()), K*peak)
                decisions += 1
            checks += 1
        missed = (p-f).sum()
        le(abs(p.sum(0)-q.sum(0)).sum(), 2*(missed+np.maximum(d, 0).sum()))
    families = 0
    # Joint phases and periods chosen from a retained outer record.
    a, b = np.indices((60, 84))
    for outer in range(10):
        law = 1.+(a*a+3*b*b+outer*a*b+3*outer) % 13
        law /= law.sum()
        other = law*(.9+.08*np.cos(.17*a+.11*b+.71*outer))
        d = law-other
        ft = np.fft.fft2(d)
        for m, l in product((2, 5, 10, 20), (3, 7, 12)):
            pos = ((a % m)*l+(b % l)).ravel()
            joint = np.bincount(pos, weights=d.ravel(), minlength=m*l).reshape(m, l)
            sample = ft[::60//m, ::84//l]
            close("two independent periods", sample, np.fft.fft2(joint))
            le(abs(joint).sum(), abs(sample).sum())
            families += 1
    # Every direction must retain an actual thermal component.
    for k in (2, 3, 4, 16):
        u = np.arange(1., k+1.)
        b = np.eye(k)-2*np.outer(u,u)/(u@u)
        for phase in np.linspace(0., 1., 13):
            t = np.cos((u+1.1)*phase)
            le(np.linalg.norm(t)/np.sqrt(k), max(abs(t@b)))
        assert np.linalg.matrix_rank(np.ones((k, k))) == 1
    print(f"DPU18–23   {checks} adaptive and {families} joint periods, {decisions} list decisions")


def same_bridge():
    # Compute the short-bridge kernel and its Cauchy-frequency average separately.
    from scipy.integrate import quad
    x = np.array([0., .5, 1.25, 3.25, 7.])
    a, b, k = np.indices((4, 4, len(x)))
    counts = phases = cuts = 0
    for nu in (.125, .25, .5, 1.):
        diffs = abs(x[:, None]-x[None, :])
        kernel = np.empty_like(diffs)
        for gap in np.unique(diffs):
            if gap:
                y, err = quad(lambda v: 2/(pi*(1+v*v)), 0., np.inf,
                              weight="cos", wvar=nu*gap, epsabs=1.e-12, limlst=200)
                le(err, 5.e-11)
            else:
                y = 1.
            kernel[diffs == gap] = y
        close("Cauchy inversion", kernel, np.exp(-nu*diffs))
        for trial in range(16):
            law = (1+(k+k*k+a*b+trial*(a+b+k)) % 11).astype(float)
            law /= law.sum(axis=2, keepdims=True)
            h = (1+((a[:, :, 0]+b[:, :, 0]+trial) % 5)).astype(float)
            h *= (a[:, :, 0]+b[:, :, 0]+trial) % 3 == 0
            h /= np.linalg.norm(h)
            pair = (h[:, :, None,None]**2*law[:, :, :, None]*law[:, :, None, :]).sum((0, 1))
            close("bridge normalization", pair.sum(), 1.)
            close("shared endpoints", np.sum(pair*kernel),
                  np.einsum("ab,abk,abl,kl->", h*h, law, law, np.exp(-nu*diffs)))
            for t in (.0, .5, .89, 1., 1.3, 2., 5.2):
                z = law@np.exp(1j*t*x)
                close("bridge HS", np.linalg.norm(h*z)**2, np.sum(pair*np.cos(t*diffs)))
                if t <= nu:
                    le(1., 2*nu*nu/(nu*nu+t*t))
                phases += 1
            counts += 1
    for step in (4, 9, 16, 25):
        scale = int(step**1.5)
        law = np.ones(scale)/scale
        conv = np.array([1.])
        for _ in range(16):
            conv = np.convolve(conv, law)
        close("16 genuine convolutions", np.fft.fft(conv), np.fft.fft(law, n=len(conv))**16)
        close("convolution mass", conv.sum(), 1.)
        le(conv.max(), 1./scale)
        assert np.maximum(conv-1/step, 0.).sum() == 0.
        for num in (3, 5, 11, 23):
            prior = np.arange(1., num+1)
            prior /= prior.sum()
            d = prior[:, None]*conv
            close("equal rows", (d.sum(0)-d.max(0)).sum(), 1-prior.max())
            cuts += 1
    print(f"DPU24–30   {counts} common bridges, {phases} kernel phases, {cuts} list tests")


def gap_coupling():
    # Two raw rooms with correlated removed parts. Kappa sees one retained
    # report only. The same uniform heat coordinates smooth either filling.
    estimates = trials = 0
    for size in (2, 4, 8):
        mesh = 3*size+8
        ramp = np.zeros((2*size+6, mesh))
        for j in range(len(ramp)):
            ramp[j, j:j+size] = 1./size
        for left, right in product(range(len(ramp)), repeat=2):
            close("uniform translation", abs(ramp[left]-ramp[right]).sum()/2,
                  min(1., abs(left-right)/size))
            estimates += 1
        for seed in range(12):
            a, b, z, w = np.indices((2, 3, 4, 4))
            raw = 1.+(3*a+2*b+z*w+seed*(a*z+b*w+z)) % 7
            raw /= raw.sum()
            ka, kb = raw.sum((1, 3)), raw.sum((0, 2))
            ka /= ka.sum(1, keepdims=True)
            kb /= kb.sum(1, keepdims=True)
            old = np.zeros((mesh, mesh))
            new = np.zeros_like(old)
            fee = 0.
            for i, j, u, v in product(range(2), range(3), range(4), range(4)):
                prob = raw[i, j, u, v]
                old += prob*np.outer(ramp[i+u], ramp[j+v])
                for q, h in product(range(4), repeat=2):
                    mass = prob*ka[i, q]*kb[j, h]
                    new += mass*np.outer(ramp[i+q], ramp[j+h])
                    fee += mass*min(1., abs(q-u)/size)+mass*min(1., abs(h-v)/size)
            close("gap probability", [old.sum(), new.sum()], np.ones(2))
            le(abs(old-new).sum()/2, fee)
            prior = np.outer(old.sum(0), old.sum(1))
            post = np.outer(new.sum(0), new.sum(1))
            le(abs(prior-post).sum()/2, fee)
            for t in (0., .17, .99, 1.9):
                ht = np.exp(1j*t*np.arange(mesh))
                direct = ht@new@ht
                fa = np.array([ka[i]@(ramp[i:i+4]@ht) for i in range(2)])
                fb = np.array([kb[j]@(ramp[j:j+4]@ht) for j in range(3)])
                close("local gap product kernels", direct, fa@raw.sum((2, 3))@fb)
                trials += 1
    print(f"DPU41–45   {estimates} translations, {trials} conditional gap-kernel products")


def room_prefix():
    n, labels = 3, 5
    z = np.indices((n,)*4).reshape(4, -1).T
    raw = np.array([(1+(z[:, 0]*z[:, 1]+3*z[:, 2]*z[:, 3]+l*z[:, 1]+l) % 7)
                    for l in range(labels)], dtype=float)
    raw /= raw.sum(1, keepdims=True)
    p = np.arange(1., labels+1)
    p /= p.sum()
    # Good-star deletion depends on one room alone in each factor.
    good = np.array([[1., .9, .95], [.91, 1., .94], [.93, .88, 1.], [.95, .91, .89]])
    trans = np.array([[.79, .19, .02], [.1, .6, .3], [.2, .15, .65]])
    groups = {}
    for r in (2, 3, 4):
        q = raw.reshape(labels, n**(r-1), n, -1).sum(-1)
        prev, last = q.sum(2), q.sum(1)
        d = (q-prev[:, :, None]*last[:, None, :]).reshape(labels, -1)
        tensor = (p[:, None]*d).T@d
        groups[r] = (d, abs(tensor).sum())
    checks = terms = bins = 0
    for case in product(range(5), repeat=4):
        h = np.array([good[j]*(trans@np.exp(2j*pi*val*np.arange(n)/5))
                      for j, val in enumerate(case)])
        local = np.array([h[j][z[:, j]] for j in range(4)])
        marg = raw@local.T
        target = raw@local.prod(0)-marg.prod(1)
        parts = []
        fee = 0.
        for r, (delta, tv2) in groups.items():
            test = np.array([np.prod([h[j, x[j]] for j in range(r)])
                             for x in product(range(n), repeat=r)])
            response = delta@test
            le(p@abs(response)**2, tv2*max(abs(test))**2)
            parts.append(response*marg[:, r:].prod(1))
            fee += tv2*np.prod(np.max(abs(h), axis=1))**2
            terms += 1
        close("prefix joint minus product", target, np.sum(parts, axis=0))
        le(p@abs(target)**2, 3*fee)
        checks += 1
    # Keep the submass unnormalized, then push the true and product tables to the sum.
    bare = np.array([raw[:, z[:, j] == k].sum(1)
                     for j in range(4) for k in range(n)]).reshape(4, n, labels)
    joined = (raw*np.prod([good[j, z[:, j]] for j in range(4)], axis=0))
    factor = np.prod([bare[j, z[:, j]].T*good[j, z[:, j]] for j in range(4)], axis=0)
    for dim in (1, 2, 4):
        b = np.arange(4) % dim
        projected = np.array([z[:, b == j].sum(1) for j in range(dim)]).T
        for period in (2, 3, 4, 7):
            ind = (projected % period)@(period**np.arange(dim))
            rows = np.array([np.bincount(ind, weights=row, minlength=period**dim)
                             for row in joined-factor])
            freq = np.fft.fft(rows, axis=1)
            close("periodic Parseval", np.sum(abs(freq)**2, axis=1),
                  (rows**2).sum(1)*rows.shape[1])
            le(p@np.sum(abs(rows), axis=1)**2, p@np.sum(abs(freq)**2, axis=1))
            for width in (1, 2, 4, 8):
                chosen = np.argsort(-abs(rows), axis=1)[:, :width]
                captured = np.take_along_axis(abs(rows), chosen, axis=1).sum(1)
                le((p@captured)**2, width*(p@(rows**2).sum(1)))
                bins += 1
    print(f"DPU31–40   {checks} phases, {terms} centered prefix terms, {bins} volume bounds")


def chirps():
    xi = .375
    classes = trial = repeats = 0
    for p in (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 43):
        s = np.arange(p)
        chars = np.exp(2j*pi*np.outer(s[1:], s*s % p)/p)
        close("quadratic character moduli", abs(np.fft.fft(chars)/p), 1/np.sqrt(p))
        f = chars.real
        r = f.mean(1, keepdims=True)
        le(abs(r), 1/np.sqrt(p))
        v = xi*(f-r)
        assert np.min(1+v) > 0.
        le((1-1/np.sqrt(p))/2-1/p, f.var(1))
        le(xi*f.var(1)/4, abs(v).mean(1)/2)
        a = (s[:, None]+s) % p
        d = v[:, a]/p**2
        close("both marginals vanish", d.sum(1), 0.)
        close("uniform marginals", d.sum(2), 0.)
        for u, w in product((0., .119, .73, 1.23), (.3, .991, 2.51, 6.16)):
            observed = np.einsum('nab,a,b->n', d, np.exp(1j*u*s), np.exp(-1j*w*s))
            le(abs(observed), xi/np.sqrt(p))
            trial += p-1
        # Two or three copies, reduced to independent uniform sums.
        pair = v.T@v/(p-1)
        le(abs(pair).mean(), 12*xi**2/(p-1))
        triple = np.einsum('ni,nj,nk->ijk', v, v, v, optimize=True)/(p-1)
        le(abs(triple).mean(), 24*xi**3/(p-1))
        summed = np.array([np.bincount(a.ravel(), weights=row.ravel()) for row in d])
        close("sum modulo p", summed, v/p)
        classes += p-1
        repeats += 2
    print(f"DPU46–49   {classes} chirps, {trial} ordinary phases, {repeats} tensor checks")


def marks():
    # A small deterministic instance of the statement for m=2, including the empty sum.
    # The asymptotic proof uses no FFT. Here we check a finite grid and its curvature margin.
    N, prime, length = 256, 257, 2**21
    j = np.arange(N, dtype=np.int64)
    spread = 2*prime*j+j*j % prime
    digits = spread+spread.max()+1
    order = np.argsort((j*41771+j*j*7189+j**3*13099) % 1677827, kind="stable")
    signs = np.ones(N, dtype=np.int64)
    signs[order[:N//2]] = -1
    assert signs.sum() == 0
    records = {}
    for m in range(3):
        for seq in combinations_with_replacement(range(N), m):
            key = sum(int(digits[a]) for a in seq)
            assert key not in records
            records[key] = int(np.prod([signs[a] for a in seq]))
    assert len(records) == 1+N+N*(N+1)//2
    v = np.zeros(length)
    v[spread] = signs
    samples = np.fft.rfft(v)/N
    gridmax = abs(samples).max()
    # The global maximum of |M|^2 is stationary, and |(|M|^2)''| <= 2 Var(d).
    margin = np.var(spread)*(pi/length)**2
    le(gridmax**2+margin, .24**2)
    for l in (0, 1, 513, 57389, int(np.argmax(abs(samples))), length//2):
        close("direct digit Fourier", signs@np.exp(-2j*pi*l*spread/length)/N, samples[l])
    # A finite closure sum over paths with or without marks.
    path_cases = checks = 0
    reset = .002
    R = (1-reset)*np.eye(3)+reset*np.ones((3, 3))/3
    g = np.kron(np.eye(3), np.array([[0., 1.], [1., 0.]]))
    U = np.array([[1., 1.], [1., -1.]])/np.sqrt(2)
    for p, l in product((.003, .13, .3, .5), (0, 1, 3, 21, 173, 3035)):
        t = 2*pi*l/length
        f = np.exp(1j*t*digits)
        odd, even = (signs@f)/N, f.mean()
        le(abs(odd), .25)
        w = (1-p)*np.eye(2)+p*np.ones((2, 2))/2
        z = U@np.diag([1-p+p*even, 1-p+p*odd])@U.T
        shift = np.diag(np.exp(1j*t*np.arange(3)*.7))
        W, C = np.kron(R, w), np.kron(shift@R, z)
        le(0., np.linalg.eigvalsh(W-star(C)@C))
        close("center action commutation", C@g, g@C)
        for k in (1, 2, 7, 16, 37):
            cost = np.trace(mpow(W, k))
            close("ordinary denominator", cost,
                  (1+2*(1-reset)**k)*(1+(1-p)**k))
            close("true twisted mass ratio", np.trace(g@mpow(W, k))/cost,
                  (1-(1-p)**k)/(1+(1-p)**k))
            direct = np.trace(mpow(C, k)-g@mpow(C, k))
            model = 2*np.trace(mpow(shift@R, k))*(1-p+p*odd)**k
            close("odd product and closure", direct, model)
            le(abs(direct)/cost, 2*(1-.75*p)**k)
            checks += 1
        # Simultaneously recover the label and marker parity by exact quotient.
        base = 4*int(digits.max())+2
        for i in range(3):
            for key in (0, int(digits[5]), int(digits[1]+digits[17]), int(2*digits[-1])):
                reported = F(i*base+key)+F(3, 8)
                index, residue = divmod(round(reported), base)
                assert index == i and records[residue] == records[key]
                path_cases += 1
    print(f"DPU50–55   {len(records)} exact sums, grid+curvature {np.sqrt(gridmax**2+margin):.7f}, "
          f"{checks} trace checks, {path_cases} decodes")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lean", action="store_true")
    args = parser.parse_args()
    text_check()
    wilson_geometry()
    odd_iteration()
    heat_integrals()
    report_periods()
    same_bridge()
    room_prefix()
    gap_coupling()
    chirps()
    marks()
    pulse.controls()
    if args.lean:
        lean()
    print("DPU         all finite checks passed")


if __name__ == "__main__":
    main()
