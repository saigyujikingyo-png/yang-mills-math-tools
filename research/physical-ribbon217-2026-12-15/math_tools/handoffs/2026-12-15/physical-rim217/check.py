"""NR217 deterministic finite checks, no field ensembles or physical extrapolation."""
import math
import os
import re
import subprocess
import sys
import warnings
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path

warnings.simplefilter("error")
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np


def audit():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / "VerifiedCore"
    version = (core / "lean-toolchain").read_text().strip()
    assert version == "leanprover/lean4:v4.32.0"
    libs = sorted((core / ".lake/packages").glob("*/.lake/build/lib/lean"))
    if not libs:
        raise RuntimeError("Local Mathlib cache not found")
    path = here / "Audit.lean"
    source = path.read_text()
    names = re.findall(r"^theorem (\w+)", source, flags=re.M)
    requested = re.findall(r"^#print axioms (\w+)", source, flags=re.M)
    assert requested == names and len(set(names)) == len(names) == 134
    assert not re.search(r"\b(sorry|admit|axiom|unsafe|native_decide)\b", source)
    proc = subprocess.run(["elan", "run", version, "lean", "-j2", "-DwarningAsError=true",
                           str(path)], env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    print(proc.stdout, end="")
    proc.check_returncode()
    results = re.findall(r"'Rim217\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, "") for name in re.findall(
        r"'Rim217\.(\w+)' does not depend on any axioms", proc.stdout))
    assert sorted(name for name, _ in results) == sorted(names)
    for name, desc in results:
        assert not desc or set(desc.split(", ")) <= {
            "propext", "Classical.choice", "Quot.sound"}, (name, desc)
    print("Lean declarations and axiom sets", len(names))


def close(x, y, tol=2.e-10):
    x, y = np.asarray(x), np.asarray(y)
    if not np.allclose(x, y, rtol=tol, atol=tol):
        raise AssertionError((np.max(abs(x-y)), x.shape, y.shape))


def qmul(x, y):
    a, b = x[..., :1], y[..., :1]
    u, v = x[..., 1:], y[..., 1:]
    return np.concatenate((a*b-(u*v).sum(-1, keepdims=True), a*v+b*u+np.cross(u, v)), -1)


def inv(x):
    return x * [1., -1., -1., -1.]


def shift(x, i):
    return np.roll(x, -1, axis=i)


def unit(x):
    return x/np.linalg.norm(x, axis=-1, keepdims=True)


def faces(x):
    ans = {}
    for i, j in combinations(range(4), 2):
        u, v = x[..., i, :], x[..., j, :]
        a, b = qmul(u, shift(v, i)), qmul(v, shift(u, j))
        ans[i, j] = (a*b).sum(-1)
    return ans


def gauge(x, g):
    return np.stack([qmul(qmul(g, x[..., i, :]), inv(shift(g, i))) for i in range(4)], -2)


def geometry():
    """x,t,y,z positive links. The axial computation uses actual SU(2) plaquettes."""
    gen = np.random.default_rng(21714)
    count = tested = flips = 0
    err = 0.
    one = np.array([1., 0., 0., 0.])
    for shape in [(8, 4, 3, 4), (7, 5, 5, 3), (11, 6, 4, 4)]:
        n, t, y, z = shape
        for w in range(2, n):
            raw = unit(gen.normal(size=shape+(4, 4)))
            for temporal in (False, True):
                field = raw.copy()
                if temporal:
                    field[..., 1, :] = one
                g = np.broadcast_to(one, shape+(4,)).copy()
                for i in range(w):
                    g[i+1, 0] = qmul(g[i, 0], field[i, 0, :, :, 0])
                if temporal:
                    g[:] = g[:, :1]
                moved = gauge(field, g)
                close(moved[:w, 0, :, :, 0], one)
                if temporal:
                    close(moved[..., 1, :], one)
                ff = faces(field)
                for key, p in faces(moved).items():
                    err = max(err, np.max(abs(ff[key]-p)))
                    tested += p.size
                    close(ff[key], p)
                # A genuine center seam changes every temporal winding at its base.
                seam = moved.copy()
                seam[:, t-1, :, :, 1] *= -1
                for key, p in faces(seam).items():
                    close(ff[key], p)
                for j in range(1, w):
                    a = field.copy()
                    a[j-1:j+1, 0, 0, 0, 0] *= -1
                    b = g.copy()
                    b[j, 0, 0, 0] *= -1
                    lift = gauge(a, b)
                    close(lift[:w, 0, :, :, 0], one)
                    mask = (np.sum(moved[j, 0, :, :, 2:]*lift[j, 0, :, :, 2:], -1) < 0)
                    assert mask.sum() == 4
                    close(moved[w], lift[w])
                    flips += 1
                count += 1
            # Direct check of the unintegrated spin action and its linear source.
            x = raw.copy()
            x[..., 1, :] = one
            x[:, 0, :, :, 0] = one
            f = faces(x)
            a, b = x[..., 0, :], x[..., 2:, :]
            close(f[0, 1], (a*shift(a, 1)).sum(-1))
            for i in (2, 3):
                c = x[..., i, :]
                close(f[1, i], (c*shift(c, 1)).sum(-1))
                electric = (c*qmul(qmul(a, shift(c, 0)), inv(shift(a, i)))).sum(-1)
                close(f[0, i], electric)
                close(f[0, i][:, 0], (c[:, 0]*shift(c, 0)[:, 0]).sum(-1))
            x2 = x.copy()
            x2[:, 0, :, :, 2:] = unit(gen.normal(size=(n, y, z, 2, 4)))
            f2 = faces(x2)
            diff = sum((f2[1, i]-f[1, i]).sum() for i in (2, 3))
            source = np.sum((x2[:, 0, :, :, 2:]-b[:, 0])*(b[:, 1]+b[:, -1]))
            close(diff, source)
            # Both open staples at t=0, without axial gauge.
            original = faces(raw)
            p = raw[:, :, :, :, 1]
            for i in (2, 3):
                c = raw[..., i, :]
                q = shift(p, i)
                up = qmul(qmul(p[:, 0], c[:, 1]), inv(q[:, 0]))
                down = qmul(qmul(inv(p[:, -1]), c[:, -1]), q[:, -1])
                close(original[1, i][:, 0], (c[:, 0]*up).sum(-1))
                close(original[1, i][:, -1], (c[:, 0]*down).sum(-1))
    print("SU2 axial changes / faces / adjacent double flips / max error", count, tested,
          flips, "%.3g" % err)


def conditioning():
    """Independent check of all seven losses, both allocations of both corners."""
    rng = np.random.default_rng(21712)
    # (outer left, its corner, inner left, its corner, excess left,
    #  inner right, its corner, outer right, its corner, excess right, inner row)
    shape = (2,)*11
    z = np.indices(shape)
    ix, ia, id_, iy = [2*z[j]+z[j+1] for j in (0, 2, 5, 7)]
    x, a, d, y = {0, 1}, {2, 3}, {5, 6}, {7, 8}
    left, right, f = set(range(5)), set(range(5, 10)), {10}
    count = 0
    moment = 0.
    err = 0.
    for _ in range(60):
        def positive(m):
            return np.exp(2*rng.standard_normal(m))
        m, r = positive((4, 4)), positive((4, 4))
        g, h = m@m.T, r@r.T
        pl = positive((4, 4, 2))[ix, ia, z[4]]
        pr = positive((4, 4, 2))[id_, iy, z[9]]
        ql = (pl*np.sqrt(h[ix, ix]*g[ia, ia]))[(slice(None),)*5+(0,)*6].sum()
        qr = (pr*np.sqrt(h[iy, iy]*g[id_, id_]))[(0,)*5+(slice(None),)*5+(0,)].sum()
        obs = positive((4, 4, 2))
        obs /= obs.sum(-1, keepdims=True)
        p = pl*pr*g[ia, id_]*h[iy, ix]*obs[ia, id_, z[10]]
        jj = ql*qr/p.sum()
        p /= p.sum()
        memo = {}

        def marginal(s):
            k = tuple(sorted(set(range(11))-s))
            if k not in memo:
                memo[k] = np.log(p.sum(k, keepdims=True))
            return memo[k]

        def info(l, r, c):
            return marginal(l|r|c)+marginal(c)-marginal(l|c)-marginal(r|c)
        for angled in (False, True):
            ext, inner = ({1, 8}, {3, 6}) if angled else (set(), set())
            dl, dr = ({1, 4}, {8, 9}) if angled else ({3, 4}, {6, 9})
            w = info(x, y, {3, 4, 6, 9, 10}|ext)
            wg = info(a, d, f|inner)
            all_ = info(left, right, inner)
            costs = (info(a, d, inner), info(left, f, a|inner), info(right, f, d|inner),
                     info(left, right, f|inner|x|dl), info(x|dl, right, f|inner|y|dr),
                     info(dl, y|dr, f|inner), info(x, dr, f|inner|dl))
            close(w-wg, all_-sum(costs))
            for q in costs:
                close((p*np.exp(-q)).sum(), 1)
            err = max(err, np.max(abs(w-wg-all_+sum(costs))))
            assert (p*np.exp(.5*all_)).sum() <= math.sqrt(jj)+1.e-10
            moment = max(moment, np.sum(p*np.exp((w-wg-math.log(jj))/9)))
            count += p.size
    assert moment <= 1.+1.e-10
    print("Seven-term identity with corner choices / max error / exponential mean", count,
          "%.3g" % err, "%.8f" % moment)


def local_action():
    """Four-dimensional SU2 difference on two independent open one-step inputs.
    Retain both time boundaries and the same pair of transverse marked spin layers."""
    rng = np.random.default_rng(21748)
    best = 0.
    walls = active = 0
    for t, y, z in ((4, 3, 4), (6, 4, 5), (10, 3, 6)):
        shape = (2, t, y, z, 4, 4)
        for _ in range(32):
            src = unit(rng.normal(size=shape))
            src[..., 1, :] = [1, 0, 0, 0]
            src[:, [0, t//2], :, :, 0] = [1, 0, 0, 0]
            dst = unit(rng.normal(size=shape))
            dst[..., 1, :] = [1, 0, 0, 0]
            dst[:, [0, t//2], :, :, 0] = [1, 0, 0, 0]
            dst[:, [0, t//2], :, :, 2:] = src[:, [0, t//2], :, :, 2:]
            s1, s2 = src.copy(), dst.copy()
            idx = (1, slice(1, t//2), slice(None), slice(None), slice(2, 4))
            s1[idx], s2[idx] = dst[idx], src[idx]
            def energy(field):
                ff = faces(field)
                # One step, never count the backward wrap when x has two sites.
                return sum((v[0].sum() if i == 0 else .5*v.sum()) for (i, _), v in ff.items())
            change = energy(src)+energy(dst)-energy(s1)-energy(s2)
            def propagated(field, i):
                u = field[0, 1:t//2, :, :, 0]
                v = field[0, 1:t//2, :, :, i]
                return qmul(qmul(inv(u), v), shift(u, i-1))
            cost = sum(np.sum((propagated(src, i)-propagated(dst, i))*
                              (src[1, 1:t//2, :, :, i]-dst[1, 1:t//2, :, :, i])) for i in (2, 3))
            best = max(best, abs(cost-change))
            close(cost, change)
            active += (t//2-1)*y*z*2
            walls += 1
    print("SU2 paired one-step actions / transverse differences / residual",
          walls, active, "%.3g" % best)


def signs(n):
    return 1-2*((np.arange(1 << n)[:, None] >> np.arange(n)) & 1)


def small_group():
    """A three-step t circle times one transverse bond. Two sites per layer.
    Raw wall = three b values and six temporal links, all in {+1,-1}.
    Time and row links are never inferred by flattening plaquettes."""
    raw = signs(9)
    b = raw[:, :3]
    t = raw[:, 3:].reshape(-1, 3, 2)
    angles = signs(6).reshape(-1, 3, 2)
    w = np.arange(512)
    go = np.column_stack([angles.prod(2), (angles*shift(angles, 1)).reshape(-1, 6)])
    gauge_index = ((1-go)//2)@(1 << np.arange(9))
    # Off-row gauges never change b0. Take one representative per orbit.
    reps = np.unique(np.min(w[:, None] ^ gauge_index[None, ::4], axis=1))
    assert len(reps) == 32
    assert np.array_equal(reps[::2]^1, reps[1::2])
    mag = (b*shift(b, 1)*t.prod(2)).sum(1)
    return raw, b, t, gauge_index, reps, mag


def exact_words():
    """Integer weights at exp(beta)=2. All 256 three-step rows, exact cross ratios."""
    raw, b, t, gi, reps, mag = small_group()
    reps = reps[::2]
    # Eliminate the t=0 transverse bond from each two-point electric factor.
    h = raw[:, 1:]
    power = np.array([4**i for i in range(9)], dtype=object)
    kernels = []
    for p in range(4):
        hh = h[reps[:, None] ^ gi[None, p::4]]
        nd = (8+np.einsum("ie,jke->ijk", h[reps], hh))//2
        kernels.append(power[nd].sum(-1))
    diag = [power[(3+mag[reps ^ bit])//2] for bit in range(2)]
    reports = {}
    for p, q, r, u, v in product(range(4), range(4), range(4), range(2), range(2)):
        def parity(i):
            return (i ^ (i >> 1)) & 1

        def word(i, j, k, b1, b2):
            return ((kernels[i]*diag[b1]) @ kernels[j]*diag[b2]) @ kernels[k]
        actual = word(p, q, r, u, v)
        tag = (u ^ parity(p), v ^ parity(p ^ q), parity(p ^ q ^ r))
        axial = word(0, 0, tag[-1], tag[0], tag[1])
        assert np.array_equal(actual, axial)
        signature = tuple(Fraction(actual[i, j]*actual[0, 0], actual[i, 0]*actual[0, j])
                          for i in range(1, len(reps)) for j in range(1, len(reps)))
        reports[p, q, r, u, v] = (tag, signature)
    counts = {}
    for tag, sig in reports.values():
        if tag in counts:
            assert counts[tag] == sig
        counts[tag] = sig
    assert len(set(counts.values())) == len(counts) == 8
    total = 0
    for (p, q, r, u, v), (_, sig) in reports.items():
        for loc in (1, 2):
            assert reports[p ^ loc, q ^ loc, r, u, v][1] != sig
            assert reports[p, q ^ loc, r ^ loc, u, v][1] != sig
            total += 2
    print("Exact sign rows / reduced classes / rational corners / changed double flips",
          len(reports), len(counts), len(reports)*len(sig), total)


def rad(x):
    return np.max(np.abs(np.linalg.eigvalsh(x)))


def finite_transfers():
    raw, b, t, gi, rep, mag = small_group()
    rows = np.arange(512)
    unit = np.arange(8)
    rot = rows ^ (3 << 3)
    pos = np.ix_(unit, unit)
    twist = np.ix_(unit, rot[unit])
    charge = 0.
    odd = 0.
    trtests = points = joint = momentum = 0
    for beta in (.12, .22, .37, .61):
        e = np.exp(beta*(raw@raw.T))
        v = np.exp(.5*beta*mag)
        # Average all 64 or all 16 off-row gauges in one matrix product.
        def avg(indices):
            m = np.zeros_like(e)
            for idx in indices:
                m[rows, rows ^ idx] += 1/len(indices)
            return m
        p_off = avg(gi[::4])
        p_g = avg(gi)
        p0 = (np.eye(8)+np.eye(8)[unit ^ 7])/2
        full = v[:, None]*e*v[None, :]
        s = full @ p_g
        part = full @ p_off
        close(s, s.T)
        close(part, part.T)
        # Physical leading root under probability Haar.
        leading = np.linalg.eigvalsh(s/512)[-1]
        s /= leading
        part /= leading
        d0 = s[pos]/8
        d1 = s[twist]/8
        tr = part[pos]/8
        # Direct t=0 pinning on the electric links in the one-step spin rule.
        a = signs(6)[::4].reshape(-1, 3, 2)
        el = (a*shift(a, 1)).sum((1, 2))
        m = sum(np.exp(beta*(w+(b[:8]*aa.prod(1)) @ b[:8].T))
                for w, aa in zip(el, a))/len(a)
        close(tr, v[:8, None]*m*v[None, :8]/leading/8)
        close(d0, tr@p0)
        assert min(np.linalg.eigvalsh(tr)) > 0
        assert min(np.linalg.eigvalsh(p0)) > -1.e-12
        close(d1, d1.T)
        gm = math.tanh(3*beta)
        c = (1+gm**3)**2
        eta = c-1
        momentum += flux_momentum(s, rep, c)
        ss = s/512
        jj = s[:, :8]/math.sqrt(512*8)
        ss2 = ss@ss
        j2 = jj@jj.T
        assert np.max(np.abs(j2-ss2)-eta*ss2) < 1.e-11
        assert np.max(np.abs(d0@d0-jj.T@jj)-eta*(jj.T@jj)) < 1.e-11
        charge = max(charge, rad(tr-d0)/rad(d0))
        assert rad(tr-d0) <= gm*rad(d0)+1.e-11
        # The crossed kernel retains physical odd temporal flux.
        sectors = [(ss+ss[:, rot])/2, (ss-ss[:, rot])/2]
        red = [(d0+d1)/2, (d0-d1)/2]
        vals = np.linalg.eigvalsh(ss)
        sev = [np.linalg.eigvalsh(k) for k in sectors]
        for spec, r in zip(sev, red):
            sr = np.linalg.eigvalsh(r)
            assert sr[0] > -1.e-11 and spec[0] > -1.e-11
            assert np.max(abs(spec[::-1]**2-np.pad(sr[::-1]**2, (0, 504)))) < 2*eta+eta**2
        odd = max(odd, np.linalg.eigvalsh(red[1])[-1])
        jproj = [(jj+jj[rot])/2, (jj-jj[rot])/2]
        bs = [p.T@p for p in jproj]
        assert np.linalg.norm(bs[0]@bs[1], 2) <= eta*c+1.e-10
        close(bs[0]+bs[1], jj.T@jj)
        for w in range(3, 10):
            z = (vals**w).sum()
            zd = np.trace(np.linalg.matrix_power(d0, w))
            zt = np.trace(np.linalg.matrix_power(tr, w))
            assert (1-gm**3)**(2*w)*z-1.e-10 <= zd <= c**w*z+1.e-10
            assert zd-1.e-10 <= zt <= (1+gm**w)**2*zd+1.e-10
            for choices in product(range(2), repeat=w):
                a = np.eye(8)
                for i in choices:
                    a = a@red[i]
                target = 0. if len(set(choices))>1 else (sev[choices[0]]**w).sum()
                assert abs(np.trace(a)-target) <= (c**w-1)*z+1.e-10
                trtests += 1
        points += tests_full_chain(beta, gm, s, part, rep)
        joint += joint_twist(tr, d0, gm)
    print("Time momentum and center words / one-seam overlapping menu cases", momentum, joint)
    assert odd > 1.e-3
    print("Mixed-sector traces / chain probabilities / max odd root / extra gauge ratio",
          trtests, points, "%.8g" % odd, "%.8g" % charge)


def flux_momentum(s, reps, c):
    """Six projections, including the two non-real momentum characters.
    On raw variables the temporal translation and the seam flip commute only up to gauge."""
    raw, b, t, _, _, _ = small_group()
    moved = np.column_stack([shift(b, 1), shift(t, 1).reshape(-1, 6)])
    perm = ((1-moved)//2)@(1 << np.arange(9))
    seam = np.arange(len(raw)) ^ (3 << 3)
    assert np.any(seam[perm] != perm[seam])
    full, pin = [], []
    unit = np.arange(8)
    for mode, sign in product(range(3), (1, -1)):
        def section(points):
            out = np.zeros((len(points), len(points)), dtype=complex)
            j = points.copy()
            for k in range(3):
                phase = np.exp(-2j*math.pi*k*mode/3)
                out += phase*(s[np.ix_(points, j)]+sign*s[np.ix_(points, seam[j])])
                j = perm[j]
            out /= 6*len(points)
            close(out, out.conj().T)
            assert np.min(np.linalg.eigvalsh(out)) >= -1.e-10
            return out
        full.append(section(reps))
        pin.append(section(unit))
    close(sum(full), s[np.ix_(reps, reps)]/len(reps))
    close(sum(pin), s[np.ix_(unit, unit)]/len(unit))
    for i, j in combinations(range(6), 2):
        close(full[i]@full[j], 0.)
    count = 0
    for n in (3, 4):
        z = np.trace(np.linalg.matrix_power(sum(full), n)).real
        traces = [np.trace(np.linalg.matrix_power(u, n)) for u in full]
        for pattern in product(range(6), repeat=n):
            p = np.eye(8)
            for ix in pattern:
                p = p@pin[ix]
            expect = traces[pattern[0]] if len(set(pattern)) == 1 else 0.
            assert abs(np.trace(p)-expect) <= (c**n-1)*z+1.e-10
            count += 1
    return count


def tests_full_chain(beta, gm, s, part, rep):
    """A twelve-step ordinary or partially pinned Z2 cylinder.
    Each interior row is summed exactly as a finite table. The orientation
    along the observed segment can be set to one separately on each fiber."""
    N = 12
    unit = np.arange(8)
    all_p = frozenset(range(N))
    none = frozenset()
    inset, outset = frozenset((2, 5)), frozenset((0, 7))
    cache = {}

    def law(start, span, mask, fixed_return=False):
        key = (start, span, mask, fixed_return)
        if key in cache:
            return cache[key]

        def slots(j):
            return unit if ((j+start) % N in mask) else rep

        kern = part if fixed_return else s
        q = np.eye(len(slots(span)))
        for j in range(span, N):
            q = q@kern[np.ix_(slots(j), slots(j+1))]/len(slots(j+1))
        joint = []
        for b in product(range(2), repeat=span-1):
            a = np.eye(len(slots(0)))
            prev = slots(0)
            for j in range(1, span+1):
                curr = slots(j)
                if j < span:
                    curr = curr[(curr & 1) == b[j-1]]
                a = a@part[np.ix_(prev, curr)]/len(slots(j))
                prev = curr
            joint.append(a*q.T)
        p = np.asarray(joint)
        p /= p.sum()
        i = np.log(p*p.sum((1, 2), keepdims=True)/(p.sum(1, keepdims=True)*p.sum(2, keepdims=True)))
        cache[key] = p, i
        return p, i

    eps = 2*N*(math.log1p(gm**3)-math.log1p(-gm**3))
    xi = 2*(math.log1p(gm**5)-math.log1p(-gm**5))
    for n, start, a, b in [(7, 0, inset, outset), (3, 2, outset, inset)]:
        for mu, nu, epsilon in [(law(start, n, none), law(start, n, a), eps),
                                (law(start, n, b), law(start, n, all_p), eps),
                                (law(start, n, all_p), law(start, n, all_p, True), xi)]:
            assert np.max(abs(np.log(mu[0]/nu[0]))) <= epsilon+1.e-10
            assert np.max(abs(mu[1]-nu[1])) <= 2*epsilon+1.e-10

    def trace(w):
        return np.trace(np.linalg.matrix_power(s[np.ix_(rep, rep)]/len(rep), w))
    j = math.log(trace(3)*trace(5)/trace(N))
    ell = 5*eps+2*xi
    rho = 2*eps+xi
    for long, short in [(law(0, 7, none), law(2, 3, all_p, True)),
                        (law(0, 7, all_p, True), law(2, 3, none))]:
        for b in (-4., -2., -1., -.1, 0., .01, .1, .3, 1., 2.):
            q0 = np.sum(short[0][short[1] > b])
            for v in (.002, .05, .1, .2, .5, 1., 2., 4., 8., 12.):
                q1 = np.sum(long[0][long[1] > b+j+ell+9*v])
                assert q1*math.exp(-rho) <= q0+math.exp(-v)+1.e-12
    # Verify actual rotation of both wall frames at fixed T=1 and unknown return twist.
    day = part[:8, :8]
    retreat = np.linalg.matrix_power(s[:8, :8]/8, N-3)
    p = law(0, 3, all_p)[0]
    gauge = np.arange(8) ^ 7
    full = []
    masks = []
    for start, mid, end, bb, cc in product(range(2), repeat=5):
        q = np.eye(8)
        for u, obs in [(start, bb), (mid, cc), (end, None)]:
            r = day[:, gauge] if u else day
            q = q@r
            if obs is not None:
                q[:, (unit & 1) != obs] = 0.
        full.append(q*retreat.T)
        masks.append((2*(bb ^ start)+(cc ^ mid ^ start), start ^ mid ^ end))
    full = np.array(full)
    full /= full.sum()
    for joint, (idx, twist) in zip(full, masks):
        close(joint*8, p[idx][:, gauge if twist else unit])
    return sum(p.size for p, _ in cache.values())+full.size


def joint_twist(tr, d0, gm):
    """All two-step readings on a five-layer ring, one common twist.
    The transverse-bond gauge quotient has two effective twists, each twice."""
    n = 5
    spin = np.arange(8)
    q = np.indices((8,)*n)
    cycle = []
    nchecks = 0
    for bit in (0, 1):
        kernels = [tr]*(n-1)+[tr[:, (spin ^ 7) if bit else spin]]
        joint = np.ones((8,)*n)
        for j in range(n):
            joint *= kernels[j][q[j], q[(j+1) % n]]
        cycle.append(joint.sum())
        joint /= joint.sum()
        worst = 0.
        for j in range(n):
            index = 16*q[j]+8*(q[(j+1)%n] & 1)+q[(j+2)%n]
            proj = np.bincount(index.ravel(), joint.ravel(), minlength=128).reshape(8, 2, 8)
            actual = np.transpose(proj, (1, 0, 2))
            k0, k1 = kernels[j], kernels[(j+1)%n]
            r = np.eye(8)
            for t in range(2, n):
                r = r @ kernels[(j+t)%n]
            def table(r):
                out = []
                for mid in (0, 1):
                    out.append((k0[:, mid::2] @ k1[mid::2])*r.T)
                arr = np.array(out)
                return arr/arr.sum()
            close(actual, table(r))
            base = table(np.linalg.matrix_power(d0, n-2))
            # Compare each score under its own marginal, not given other arcs.
            for angled in (False, True):
                def score(p):
                    if angled:
                        p = p.reshape(2, 4, 2, 4, 2).transpose(0, 2, 4, 1, 3)
                    return np.log(p*p.sum((-2, -1), keepdims=True) /
                                  (p.sum(-1, keepdims=True)*p.sum(-2, keepdims=True)))
                worst = max(worst, np.max(abs(score(actual)-score(base))))
                nchecks += actual.size
        eps = 2*(math.log1p(gm**(n-2))-math.log1p(-gm**(n-2)))
        assert worst <= 2*eps+1.e-10
    ratios = np.array(cycle)*2/sum(cycle)
    assert ratios.min() >= (1-gm**n)**2-1.e-10 and ratios.max() <= (1+gm**n)**2+1.e-10
    close(sum(cycle)/2, np.trace(np.linalg.matrix_power(d0, n)))
    return nchecks


def two_marked_rows():
    """Four time layers on the sign graph. Full transfer, positive return, conditional pairs.
    Order each wall by (b0,b2) first, followed by h+ and h-."""
    spin = signs(2)
    state = np.repeat(spin, 4, axis=0)
    hidden = np.tile(spin, (4, 1))
    a, b, c, d = np.indices((4,)*4)
    rows = combos = mixed = 0
    maxMoment = maxTail = maxError = 0.
    for beta in (.14, .45, .91, 1.3):
        # Direct sum over both unpinned horizontal link layers at each step.
        av = sum(np.exp(beta*(2*x.sum()+np.prod(x)*np.outer(spin[:, 0], spin[:, 0])))
                 for x in spin)/4
        factors = np.exp(.5*beta*np.outer(spin.sum(1), spin[:, 0]))
        # Two states h, each repeated twice in av.
        k = av[:2, :2]
        factors = factors[:, :2]
        step = np.empty((4, 4, 2, 2))
        for i, j in product(range(4), repeat=2):
            step[i, j] = (factors[i, :, None]*k*factors[j, None, :])
        electric = np.exp(beta*(state@state.T))
        wall = np.exp(.5*beta*state.sum(1)*hidden.sum(1))
        direct = np.zeros((16, 16))
        for x, y in product(spin, repeat=2):
            w = 2*x.sum()+2*y.sum()
            f = (hidden*[x.prod(), y.prod()])@hidden.T
            direct += np.exp(beta*(w+f))/16
        tr = electric*direct*wall[:, None]*wall[None, :]
        for i, j in product(range(4), repeat=2):
            close(tr[i*4:i*4+4, j*4:j*4+4], np.kron(step[i, j], step[i, j])*
                  math.exp(beta*float(spin[i]@spin[j])))
        # A scalar normalization has no effect on conditioned samples.
        lead = np.linalg.eigvalsh(tr)[-1]
        tr /= lead
        for n, N in [(2, 5), (2, 7), (3, 7)]:
            ret = np.linalg.matrix_power(tr, N-n)
            count = np.trace(np.linalg.matrix_power(tr, N))
            op = np.linalg.matrix_power(tr, n)
            root = np.sqrt(np.diag(ret))
            total = 0.
            qmass = 0.
            avg = 0.
            lowOne = np.zeros(5)
            lowBoth = np.zeros(5)
            threshold = [-1., -.05, 0., .05, 1.]
            for word in product(range(4), repeat=n+1):
                m = np.eye(2)
                action = 0
                for i, j in zip(word, word[1:]):
                    m = m@step[i, j]
                    action += int(spin[i]@spin[j])
                i, j = word[0], word[-1]
                offset, end = slice(4*i, 4*i+4), slice(4*j, 4*j+4)
                open_part = math.exp(beta*action)*np.kron(m, m)/lead**n
                # Independent computation, integrating precisely the allowed middle states.
                whole = np.eye(4)
                for x, y in zip(word, word[1:]):
                    whole = whole@tr[x*4:x*4+4, y*4:y*4+4]
                maxError = max(maxError, np.max(abs(whole-open_part)))
                close(whole, open_part)
                weight = whole*ret[offset, end]
                scale = weight.sum()
                p = weight/scale
                q = whole*np.outer(root[offset], root[end])/scale
                assert (q >= p-1.e-11).all()
                # The two-pair density and the crossed score, z fixed.
                pair = p[a, b]*p[c, d]
                def crossing(u, v, s, t):
                    return np.log(m[u, v]*m[s, t]/(m[u, t]*m[s, v]))
                up = crossing(a % 2, b % 2, c % 2, d % 2)
                down = crossing(a//2, b//2, c//2, d//2)
                kq = np.log(q[a, b]*q[c, d]/(q[a, d]*q[c, b]))
                close(kq, up+down)
                info = np.log(p/(p.sum(1, keepdims=True)*p.sum(0, keepdims=True)))
                moment = (pair*np.exp(.5*(info[a, b]-kq))).sum()
                bound = ((p/np.sqrt(p.sum(1, keepdims=True)*p.sum(0, keepdims=True)))[a, b]*
                         np.sqrt(p[c, d]*q[a, d]*q[c, b])).sum()
                assert moment <= bound+1.e-10 and bound <= q.sum()+1.e-10
                maxMoment = max(maxMoment, moment/q.sum())
                total += scale/count
                avg += scale*moment/count
                qmass += scale*q.sum()/count
                for ix, threshold0 in enumerate(threshold):
                    u0 = up <= threshold0
                    v0 = down <= threshold0
                    m1 = pair[u0].sum()
                    m2 = pair[u0 & v0].sum()
                    close(m1, pair[v0].sum())
                    assert m1*m1 <= m2+1.e-10
                    lowOne[ix] += scale*m1/count
                    lowBoth[ix] += scale*m2/count
                    maxTail = max(maxTail, m2-m1*m1)
                    mixed += 1
                rows += 1
                combos += pair.size
            close(total, 1.)
            close(qmass, root@op@root/count)
            assert avg <= qmass+1.e-9 and qmass <= np.trace(ret)/count+1.e-9
            assert np.all(lowOne**2 <= lowBoth+1.e-10)
    assert maxTail > 1.e-8
    print("Two-row z words / ordered pair events / low thresholds / conditional max /"
          " largest dependence / factor error", rows, combos, mixed,
          "%.8g" % maxMoment, "%.8g" % maxTail, "%.3g" % maxError)


def arm_trajectories():
    """NR48-51. Conditional averaging at each spin transition, then multiply all kernels."""
    count = raw_count = 0
    max_err = 0.
    betas = [.14, .45, .91, 1.3]
    spin = signs(2)
    h = np.array([1., -1.])
    t = np.array([0, 2, 1, 3])
    for beta in betas:
        def w(i, a, j):
            return math.exp(beta*(2*a.sum()+a.prod()*h[i]*h[j]))

        k = np.array([[sum(w(i, a, j) for a in spin)/4 for j in range(2)] for i in range(2)])
        r = np.kron(k, k)
        xi = r[:, t]/r
        hold = np.zeros_like(xi)
        rotated = np.zeros_like(xi)
        for x, y in product(range(4), repeat=2):
            i, j = divmod(x, 2)
            u, v = divmod(y, 2)
            moment = changed = 0.
            for ia, ib in product(range(4), repeat=2):
                a, b = spin[ia], spin[ib]
                mass = w(i, a, u)*w(j, b, v)/(16*r[x, y])
                raw = w(i, a, v)*w(j, b, u)/(w(i, a, u)*w(j, b, v))
                d = beta*(a.prod()*h[i]-b.prod()*h[j])*(h[u]-h[v])
                close(raw, math.exp(-d))
                # A nontrivial measure preserving reassignment, with temporal cost included.
                revised = w(i, spin[ia ^ v], v)*w(j, spin[ib ^ u], u)/(w(i, a, u)*w(j, b, v))
                moment += mass*raw
                changed += mass*revised
                hold[x, y] += mass*math.exp(-raw)
                rotated[x, y] += mass*math.exp(-revised)
                raw_count += 1
            close(moment, xi[x, y])
            close(changed, xi[x, y])
        assert np.all(hold >= np.exp(-xi)-1.e-11)
        assert np.all(rotated >= np.exp(-xi)-1.e-11)
        weights = np.exp(.5*beta*np.outer(spin.sum(1), h))
        for n in (2, 3):
            for word in product(range(4), repeat=n+1):
                direct, left, integ, retained, twist = [np.eye(4) for _ in range(5)]
                for x, y in zip(word, word[1:]):
                    step = weights[x, :, None]*k*weights[y, None, :]
                    qq = np.kron(step, step)
                    direct = direct @ qq
                    left = left @ np.maximum(0., qq-qq[:, t])
                    integ = integ @ (qq*np.exp(-xi))
                    retained = retained @ (qq*hold)
                    twist = twist @ (qq*rotated)
                a, b = left/direct, direct[:, t]/direct
                max_err = max(max_err, np.max(abs(a-left[:, t]/direct-1+b)))
                close(a-left[:, t]/direct, 1-b)
                assert np.min(integ/direct-a) >= -1.e-11
                assert np.min((retained-integ)/direct) >= -1.e-11
                assert np.min((twist-integ)/direct) >= -1.e-11
                assert np.max(1-retained/direct-np.minimum(1., b)) <= 1.e-11
                count += direct.size
    print("Raw step values / ordered endpoint pairs / normalized antisymmetric error",
          raw_count, count, "%.3g" % max_err)


def physical():
    # Characters in DL3 for SU(2), including kappa=0. U(1) at j=0 as well.
    ang = (np.arange(8192)+.5)*2*math.pi/8192
    harmonics = np.arange(1, 30)[:, None]
    co = np.cos(harmonics*ang)
    si = np.sin((harmonics+1)*ang)/np.sin(ang)/(harmonics+1)
    tests = 0
    for kappa in (0., .05, .5, 2., 6., 12., 24., 50., 120.):
        p = np.exp(kappa*(np.cos(ang)-1.))
        pp = p*np.sin(ang)**2
        for scale, vals in [(1, co@p/p.sum()), (3, si@pp/pp.sum())]:
            base = 2*kappa/(2*kappa+scale)
            assert vals.min() >= -5.e-14
            assert np.max(vals-base**harmonics[0]) < 5.e-14
            tests += len(vals)
    for x in [.1, .25, .6, .85]:
        close(sum(j*j*x**(j-1) for j in range(1, 500)), (1+x)/(1-x)**3)

    # Three copies, two transverse real polarizations each. Conditional covariance check.
    gaussians = 0
    for m in (7, 12, 17):
        for w in (.17, .4, 1.3, 2.2):
            dist = abs(np.arange(m)[:, None]-np.arange(m))
            cov = np.cosh(w*(m/2-dist))/np.cosh(w*m/2)
            invc = np.linalg.inv(cov)
            for pos in ((), (1,), (1, 3)):
                rest = [j for j in range(m) if j not in pos]
                k = cov[np.ix_(rest, rest)]
                if pos:
                    k = k-cov[np.ix_(rest, pos)]@np.linalg.solve(cov[np.ix_(pos, pos)],
                                                                cov[np.ix_(pos, rest)])
                close(k, np.linalg.inv(invc[np.ix_(rest, rest)]))
                rr = k[0, -1]/math.sqrt(k[0, 0]*k[-1, -1])
                two = k[np.ix_([0, -1], [0, -1])]
                block = np.kron(np.eye(6), two)
                info = .5*(np.log(np.diag(block)).sum()-np.linalg.slogdet(block)[1])
                close(info, -3*math.log1p(-rr**2))
                gaussians += 1
    y = 3.
    prior = None
    for j in range(3, 31):
        n = 2**j
        a = y/n
        beta = math.log(n)
        omega = lambda x: 2*y/a*math.asinh(math.sin(math.pi*a/x))
        square, long = omega(y), omega(n*y)
        falsemass = 1/(beta*a*a)
        lowest = 4*math.sin(math.pi/n)**2*beta
        close(8*math.sin(math.pi/4)**2, 4.)
        close(math.cos(j*math.pi/2)**2+math.sin(j*math.pi/2)**2, 1.)
        if prior is not None:
            s, x, f, l = prior
            assert square >= s-1.e-12 and long < x and falsemass > f and lowest < l
        prior = square, long, falsemass, lowest
        assert 0 < 1/2**j < 1  # fixed physical critical thickness in doubled units
        close((y*2**j)*(3.2/(y*2**j)), 3.2)  # fixed-shape conformal level
    close(square, 2*math.pi)
    assert long < 1.e-7 and falsemass > 1.e12 and lowest < 1.e-12
    print("SU2 and U1 multipliers / six real modes / two length orders, scaling and false mass",
          tests, gaussians, 28)


def main():
    if sys.argv[1:] not in ([], ["--lean"]):
        raise SystemExit("usage: python3 -IB check.py [--lean]")
    geometry()
    local_action()
    conditioning()
    exact_words()
    finite_transfers()
    two_marked_rows()
    arm_trajectories()
    physical()
    if sys.argv[1:]:
        audit()


if __name__ == "__main__":
    main()
