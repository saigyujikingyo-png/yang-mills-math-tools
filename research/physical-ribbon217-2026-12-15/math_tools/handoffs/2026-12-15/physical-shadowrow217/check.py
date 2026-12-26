"""EP217. Deterministic finite checks. Only stdlib + NumPy, no network or files written."""
from argparse import ArgumentParser
from fractions import Fraction as Fr
from itertools import product
from math import asinh, ceil, cos, exp, log, pi, sin, sqrt
from pathlib import Path
import os
import re
import subprocess
import warnings

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
warnings.simplefilter("error")
import numpy as np


def lean():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / "VerifiedCore"
    release = (core / "lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    cache = sorted((core / ".lake" / "packages").glob("*/.lake/build/lib/lean"))
    assert cache
    src = (here / "Audit.lean").read_text()
    assert not re.search(r"\b(axiom|unsafe|sorry|admit)\b", src)
    names = re.findall(r"^theorem (\w+)", src, re.M)
    assert len(set(names)) == len(names) == 135
    assert re.findall(r"^#print axioms ShadowRow217\.(\w+)$", src, re.M) == names
    proc = subprocess.run(
        ["elan", "run", release, "lean", "-j2", "-DwarningAsError=true",
         str(here / "Audit.lean")], text=True, stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT, env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, cache))))
    print(proc.stdout, end="")
    proc.check_returncode()
    report = re.findall(r"'ShadowRow217\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    report += [(a, "") for a in re.findall(
        r"'ShadowRow217\.(\w+)' does not depend on any axioms", proc.stdout)]
    assert sorted(a for a, _ in report) == sorted(names)
    assert all(not s or set(s.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, s in report)
    print("Lean theorems checked by name and axiom set", len(names))


def close(a, b, tol=3.e-10):
    err = np.max(abs(np.asarray(a)-b), initial=0.)
    assert np.allclose(a, b, rtol=tol, atol=tol), (err, np.shape(a), np.shape(b), tol)
    return float(err)


def mark(h, e):
    """Add a bit. h can also have exact rational entries."""
    n = h.shape[0]
    r = np.arange(n) % 3
    if h.dtype == object:
        one = np.asarray([Fr(int(i+1), 4) for i in r])
    else:
        one = (1+r)/4.
    p = np.stack((1-one, one), axis=1).reshape(-1)
    lift = np.kron(h, np.ones((2, 2), dtype=int))*p
    v = np.kron(np.eye(n, dtype=int), np.ones((2, 2), dtype=int))*p
    return lift+e*(np.eye(2*n, dtype=int)-v), p/n


def arc(kernel, word):
    """One factor for every step. Only the strictly interior bits are observed."""
    a = kernel.copy()
    for bit in word:
        if bit is None:
            a = a @ kernel
        else:
            a = a[:, bit::2] @ kernel[bit::2]
    return a


def exact():
    n = 2
    m = 3*n
    eye = np.eye(m, dtype=int)
    jumps = np.roll(eye, 1, 1)+np.roll(eye, -1, 1)
    h = Fr(3, 5)*eye+Fr(1, 6)*jumps+Fr(1, 15*m)*np.ones((m, m), dtype=int)
    t, stat = mark(h, Fr(1, 6))
    t2 = t @ t
    assert (t2 == mark(h @ h, Fr(1, 36))[0]).all()
    assert (t > 0).all() and (t.sum(1) == 1).all()
    assert (stat[:, None]*t == stat[None, :]*t.T).all()
    z = np.trace(t2@t2@t)
    total = 0
    acc = np.zeros_like(t)
    count = 0
    for word in product(range(2), repeat=2):
        p = arc(t, word)*t2.T/z
        # Explicitly enumerate both interior states, independent of the masked product.
        q = np.asarray([[sum(t[i, a]*t[a, b]*t[b, j] for a in range(word[0], 2*m, 2)
                           for b in range(word[1], 2*m, 2))*t2[j, i]/z
                         for j in range(2*m)] for i in range(2*m)])
        assert (p == q).all() and (p > 0).all()
        acc += p
        total += p.sum()
        rows, cols, mass = p.sum(1), p.sum(0), p.sum()
        base = p.reshape(n, 6, n, 6).sum(axis=(0, 2))
        for u, v in product(range(6), repeat=2):
            dprob = [sum(p[a*6+u, ((a+d) % n)*6+v] for a in range(n))/base[u, v]
                     for d in range(n)]
            assert sum(dprob) == 1
            for a, b in product(range(n), repeat=2):
                i, j = a*6+u, b*6+v
                assert p[i, j]*n == base[u, v]*dprob[(b-a) % n]
                lhs = p[i, j]*mass/(rows[i]*cols[j])
                rhs = base[u, v]*mass/(base[u].sum()*base[:, v].sum())*n*dprob[(b-a) % n]
                assert lhs == rhs
                count += 1
    assert total == 1 and (acc*z == (t2@t)*t2.T).all()
    print("rational loop entries", count, "normalization", total, "trace", z)


def heat_cycle(m, theta):
    idx = np.arange(m)
    eig = 2*theta*np.sin(pi*idx/m)**2
    row = np.fft.ifft(np.exp(-eig)).real
    return row[(idx[None, :]-idx[:, None]) % m], eig


def heat_direct(m, theta):
    """Positive Poisson series, for modest jump means only."""
    assert theta <= 40
    eye = np.eye(m)
    p = .5*(np.roll(eye, 1, 1)+np.roll(eye, -1, 1))
    term = exp(-theta)*eye
    out = term.copy()
    for i in range(1, 231):
        term = (theta/i)*(term @ p)
        out += term
    return out


def chain(m, n, t):
    h, eig = heat_cycle(m, n**3*t)
    rate = (n**3+n**12)*t
    return *mark(h, exp(-rate)), np.r_[eig, np.full(m, rate)]


def semigroups():
    residual = []
    smallest = 1.
    for n in (2, 3, 4, 6, 8):
        for m in (3, 3*n):
            times = [1/n**12, 1/(5*n**3), 1/n**3, 5/n**3, 40/n**3]
            for t in times:
                k, p, ene = chain(m, n, t)
                root = np.sqrt(p)
                sym = root[:, None]*k/root
                b = chain(m, n, t*.37)[0] @ chain(m, n, t*.63)[0]
                hpos = heat_direct(m, n**3*t)
                q = mark(hpos, exp(-(n**3+n**12)*t))[0]
                assert q.min() > 0
                residual.extend((close(k, q), close(k, b), close(k.sum(1), 1.),
                                 close(sym, sym.T), close(np.trace(k), np.exp(-ene).sum()),
                                 close(np.linalg.eigvalsh(sym), np.sort(np.exp(-ene)))))
                if t == times[0]:
                    smallest = min(smallest, np.linalg.eigvalsh(sym)[0])
                    assert np.all(q >= (5/32)*np.kron(hpos, np.ones((2, 2))))
                if m > 3:
                    proj = k.reshape(n, 6, n, 6).sum(axis=2)
                    residual.append(close(proj, chain(3, n, t)[0]))
    assert smallest > exp(-2)
    print("semigroup comparisons", len(residual), "max error %.4g" % max(residual),
          "minimum one-factor eigenvalue %.9g" % smallest)
    for t in (1.e-4, 1.e-2, .25):
        values = []
        for n in (4, 16, 64, 256, 1024):
            def defect(m):
                return (np.exp(-2*t*n**3*np.sin(pi*np.arange(1, m)/m)**2).sum()
                        +m*exp(-t*(n**3+n**12)))
            a, b = defect(3*n), defect(3)
            values.append(a+b+a*b)
        assert values[-1] < values[0]
        print("trace minus one at t=%g" % t, *(f"{x:.6g}" for x in values))


def tv(a, b):
    return float(.5*abs(a-b).sum())


def exchange_coordinates(n):
    # Same wall space, same first bit observed. Exchange the two six-state coordinates.
    return np.arange(36*n).reshape(n, 6, 6).transpose(0, 2, 1).ravel()


def info_mass(p):
    assert p.min() > 0
    return np.sum(p*(np.log(p)+log(p.sum())-np.log(p.sum(1))[:, None]-np.log(p.sum(0))))


def matched_pair():
    residual = []
    for n in (2, 3, 4):
        # An intentionally coarse sampling grid to allow direct enumeration.
        steps = 7
        dt, outside = .85/n**3, 2.
        a, pa, _ = chain(3*n, n, dt)
        b, pb, _ = chain(3, n, dt)
        sa, sb = np.linalg.matrix_power(a, steps), np.linalg.matrix_power(b, steps)
        ca = chain(3*n, n, outside)[0]
        cb = chain(3, n, outside)[0]
        za, zb = np.trace(sa@ca), np.trace(sb@cb)
        sw = exchange_coordinates(n)
        q = np.kron(a, b)
        p = np.kron(pa, pb)
        sym = np.sqrt(p[:, None]/p)*q
        residual += [close(p, p[sw]), close(np.linalg.eigvalsh(sym),
                                            np.linalg.eigvalsh(sym[sw][:, sw]))]
        for closed, blind in product((False, True), repeat=2):
            ra = ca.T/za if closed else pa[:, None]
            rb = cb.T/zb if closed else pb[:, None]
            sides = np.zeros(4)
            totals = np.zeros(2)
            means = np.zeros(2)
            for w in product(range(2), repeat=steps-1-2*blind):
                f = w[:2]+((None, None) if blind else ())+w[2:]
                p1 = np.kron(arc(a, f)*ra, sb*rb)
                p0 = np.kron(sa*ra, arc(b, f)*rb)[sw][:, sw]
                sides += [tv(p1.sum(1), p0.sum(1)), tv(p1.sum(0), p0.sum(0)),
                          tv(p1, p0), .5*abs(p1.sum()-p0.sum())]
                totals += [p1.sum(), p0.sum()]
                means += [info_mass(p1), info_mass(p0)]
            residual.append(close(totals, 1.))
            if not closed:
                residual.append(close(sides[[0, 3]], 0.))
                # The open X,F and Y,F pairs match exactly, but the unused factor
                # was kept in each table under its own stationary law.
                residual.append(close(sides[1], 0.))
            if closed and not blind:
                print("two models n=%d  TV(XF,YF,XYF,F)" % n,
                      *(f"{x:.5g}" for x in sides),
                      "mean scores", *(f"{x:.6g}" for x in means))
    print("marginal, permutation and normalization residual %.3g" % max(residual))


def decode(blocks):
    out = []
    for i in range(1, len(blocks)):
        if blocks[i] == blocks[i-1] and (not out or out[-1] != blocks[i]):
            out.append(blocks[i])
    return out


def bit_runs():
    count = 0
    for length in range(1, 7):
        for truth in product(range(3), repeat=length):
            if any(a == b for a, b in zip(truth, truth[1:])):
                continue
            for bad in product(range(3), repeat=length-1):
                blocks = [truth[0]]*2
                for a, b in zip(bad, truth[1:]):
                    blocks.extend([a, b, b])
                assert tuple(decode(blocks)) == truth
                count += 1
    # Exact two-state recursion in floating point. Track the number of ones.
    ratios = []
    for p, init in product((.25, .5, .75), (0, 1)):
        rho = exp(-1)
        trans = rho*np.eye(2)+(1-rho)*np.tile([1-p, p], (2, 1))
        vec = np.zeros((2049, 2))
        vec[0, init] = 1.
        for i in range(1, 2049):
            val = vec[:i] @ trans
            vec[:i, 0] = val[:, 0]
            vec[1:i+1, 1] = val[:, 1]
            vec[i, 0] = vec[0, 1] = 0.
            if i in (32, 128, 512, 2048):
                close(vec.sum(), 1.)
                bad = vec[abs(np.arange(2049)-i*p) >= i/8].sum()
                ratios.append(bad/(2*exp(-i/128)))
    assert max(ratios) < 1
    print("corrupted runs", count, "block tails", len(ratios), "max bound ratio %.5g" % max(ratios))


def integer_jumps(theta, length=40):
    assert 0 < theta <= 1
    # Poisson splitting into independent right and left jumps.
    a = [exp(-theta/2)]
    for i in range(1, length+1):
        a.append(a[-1]*theta/(2*i))
    p = np.convolve(a, a[::-1])
    w = np.arange(-length, length+1)
    r = (w+1) % 3-1
    t = (w-r)//3
    close(p.sum(), 1.)
    close(p @ w**2, theta)
    assert np.all(w == 3*t+r)
    return p, r, t


def losses(n, theta):
    p, r, t = integer_jumps(theta)
    jj = np.arange(n)
    result = np.zeros(n)
    # Use 1 - |characteristic function|^2 directly. This is stable even for tiny theta.
    for residue in (-1, 0, 1):
        sel = r == residue
        a, b = p[sel], t[sel]
        delta = (b[:, None]-b[None, :]).ravel()
        weights = np.outer(a, a).ravel()/a.sum()
        result += 2*(np.sin(np.outer(pi*jj/n, delta))**2) @ weights
        freq = np.exp(2j*pi*np.outer(jj, b)/n) @ a / a.sum()
        close(2*(np.sin(np.outer(pi*jj/n, delta))**2) @ weights,
              a.sum()*(1-abs(freq)**2))
    lo = exp(-2)/4 *theta**2 *np.sin(pi*jj/n)**2
    assert result.min() >= 0 and (result >= lo-1.e-24).all() and result.max() < 1
    return result


def sampling():
    # Exhaust the conditional increment tables without using the product bound.
    compare = []
    for n, theta, size in product((3, 5, 8), (.07, .3, .9), (1, 2, 4)):
        p, r, t = integer_jumps(theta)
        rows = {a: np.bincount(t[r == a] % n, weights=p[r == a], minlength=n)
                for a in (-1, 0, 1)}
        actual = 0.
        for word in product((-1, 0, 1), repeat=size):
            joint = np.eye(n)[0]
            for a in word:
                temp = np.convolve(joint, rows[a])
                joint = temp[:n].copy()
                joint[:-1] += temp[n:]
            actual += n*(joint @ joint)/joint.sum()
        compare.append(close(actual, np.sum((1-losses(n, theta))**size)))
    print("Fourier collision checks", len(compare), "max error %.4g" % max(compare))
    tau = .125
    reference = sum(exp(-pi*pi*j*j*tau) for j in range(-50, 51))
    values = []
    for n in (8, 16, 32, 64, 128, 256):
        # s=1, lambda=n^3. theta=1/(8*n) gives effective variance parameter tau.
        def moment(m):
            d = losses(n, n**3/m)
            return np.exp(m*np.log1p(-d)).sum()
        coarse = moment(n**3)
        critical = moment(8*n**4)
        mid = moment(n**5)*sqrt(pi/n)
        finite = moment(n**6)/n
        fine = moment(n**7)/n
        values.append([coarse, critical, mid, finite, fine])
        print("sampling n=%3d" % n, *(f"{x:.8g}" for x in values[-1]))
    ref = [1., reference, 1., exp(-.5)*np.i0(.5), 1.]
    print("predicted limits  ", *(f"{x:.8g}" for x in ref))
    assert np.max(abs(np.array(values[-1])-ref)) < .006


def generators(r):
    """Five reversible generators as a symmetric list, least significant bit first."""
    n = 1 << r
    x = np.arange(n)
    cycle = ((x << 1) % n)+(x >> (r-1))
    back = np.argsort(cycle)
    swap = x ^ (3*((x ^ (x >> 1)) & 1))
    add = x ^ ((x >> 1) & 1)
    flip = x ^ 1
    return [np.eye(n)[a] for a in (cycle, back, swap, add, flip)]


def compact():
    errs = []
    for s in (.003, .0125, .05, .25):
        freq = np.arange(-85, 86)
        x = np.arange(512)/512
        real = np.exp(-(x[:, None]+np.arange(-20, 21))**2/(4*s)).sum(1)/sqrt(4*pi*s)
        ft = np.exp(-4*pi*pi*s*freq**2)
        recon = np.cos(2*pi*np.outer(x, freq)) @ ft
        errs.extend([close(real, recon), close(np.fft.fft(real)[freq % 512]/512, ft)])
    def theta(t):
        return np.exp(-t*np.arange(-60, 61, dtype=float)**2).sum()
    for box in ((4., 8., 32.), (2., 2., 2.), (2., 4., 7.)):
        for h, beta in product((1., 2., 4.), (.6, 1.2)):
            v = np.prod(box)
            b = 2*pi*pi*beta
            for i in range(3):
                a = b*v/(h*box[i]**2)
                inv = h*box[i]**2/(2*beta*v)
                errs.append(close(theta(a), sqrt(pi/a)*theta(inv)))
                j, k = (i+1) % 3, (i+2) % 3
                assert theta(inv) >= 1 and theta(b*h*v/(box[j]*box[k])**2) >= 1
    print("compact angle and winding comparisons", len(errs), "max %.4g" % max(errs))
    # Bound for the high-frequency readout in the rotor, k=n^4 and s=1.
    print("rotor union bounds", *(f"{2*n**4*exp(-n*n/16):.4g}" for n in (16, 24, 32, 64)))


def physical():
    ntests = 0
    for x in (1., 2., 4., 8., 16., 32.):
        for y in (1., x):
            for k in (4, 16, 64, 256):
                e = 2*k*asinh(sin(pi/(k*x)))
                gamma = 1/(1-exp(-e))
                close(4*np.sinh(e/(2*k))**2, 4*sin(pi/(k*x))**2)
                close((gamma**2)**3, gamma**6)
                if k == 256:
                    assert abs(y*e-2*pi*y/x) < .0004
                ntests += 1
    for l in (16, 32, 64, 256, 1024):
        v = np.arange(l)
        for freq in (1, l//4):
            angle = 2*pi*v*freq/l
            a, b = np.cos(angle)*sqrt(2/l), np.sin(angle)*sqrt(2/l)
            close(a*a+b*b, 2/l)
            energy = np.sum(np.diff(np.r_[a, a[0]])**2+np.diff(np.r_[b, b[0]])**2)
            close(energy, 8*sin(pi*freq/l)**2)
        x = exp(-.5)
        close((1+3*x)-2*(1+3*x*x)+(1+3*x**3), 3*x*(1-x)**2)
        assert 4*sin(pi/l)**2 < 1/log(l)
        assert l*l/log(l) > l
        assert 1/(2*l) < 1/l
    for s in (.1, .25, 1., 4.):
        p, q = exp(-.3*s), .7*exp(-2*s)
        close((p+q)*(.09*p+4*q)-(.3*p+2*q)**2, p*q*1.7**2)
    print("Maxwell shapes", ntests, "cube / fixed transverse", 2*pi, 2*pi/32,
          "critical widths and UV doublets", 5)


def color_data():
    blocks = [[0, 1, 10], [2], [9], [3, 8], [4, 7], [5, 6]]
    idx = np.arange(11)
    shifts = (idx[None, :]-idx[:, None]) % 11
    colors, label = [], np.empty(11, dtype=int)
    for j, block in enumerate(blocks):
        label[block] = j
        weight = [.75, .125, .125] if j == 0 else [1./len(block)]*len(block)
        colors.append(sum(w*(shifts == h) for w, h in zip(weight, block)))
    inv = np.array([0, 2, 1, 3, 4, 5])
    for i, a in enumerate(colors):
        assert (a.T == colors[inv[i]]).all()
        assert (a > 0).sum() == (label[shifts] == i).sum()
        close(a.sum(1), 1.)
    return colors, label, inv


def pair_spectrum():
    errors = []
    colors = color_data()[0]
    rho = np.linalg.eigvalsh(colors[0])[-2]
    assert .5 <= np.linalg.eigvalsh(colors[0])[0] < rho < 1
    for r in (2, 3, 4):
        n = 2**r
        gens = generators(r)
        eye, uni = np.eye(n), np.ones((n, n))/n
        for g in gens:
            close(g@g.T, eye)
        c = sum(np.kron(g, g) for g in gens)/5
        close(c, c.T)
        c0 = np.eye(n*n)-c
        eq = (eye-uni).reshape(-1)
        f = gens[-1]
        close(c0@eq, 0.)
        close(np.linalg.norm(np.kron(f, eye)@eq-eq)**2/(eq@eq), 2*n/(n-1))
        gap0 = np.linalg.eigvalsh(c0)
        assert abs(gap0[:2]).max() < 1.e-13 and gap0[2] >= 1/(5*(20*r**3)**2)
        nu, rate, k = sqrt(r), r**10, r**24
        q = nu/k
        # Stable energy decomposition of k(I-R2[(1-p)I+p C]R2).
        dif = eye-f
        flip = eye-q*dif
        both = np.kron(flip, flip)
        local = (2*nu*(1-q))*(np.kron(dif, eye)+np.kron(flip@flip, dif))
        h = local+rate*both@c0@both
        lower = .5*rate*c0+.5*nu*np.kron(dif, eye)
        assert np.linalg.eigvalsh(h-lower).min() > -3.e-9
        eig = np.linalg.eigvalsh(h)
        assert abs(eig[0]) < 2.e-9 and eig[1] > .25*nu and eig[2] >= .49*rate*gap0[2]
        p = rate/k
        direct = both@(np.eye(n*n)-p*c0)@both
        errors.append(close(np.eye(n*n)-h/k, direct))
        for t in (.1, .5):
            m = ceil(t*k)
            terms = np.exp(m*np.log1p(-eig[1:]/k))
            assert terms.sum() <= exp(-.25*nu*t)+(n*n-2)*exp(-.49*rate*gap0[2]*t)
        print("affine r=%d  common gap %.8g  k times defects %.9g %.9g" %
              (r, gap0[2], eig[1], eig[2]))
    print("paired transfer residual %.4g, first nontrivial color norm %.9g" %
          (max(errors), rho))


def edge_checks():
    # Inspect the product of local cube factors. Work in one hidden copy until the
    # last contraction to avoid building a dense matrix of dimension 11^4 n^2.
    colors, label, inv = color_data()
    errs = []
    for r in (2, 3):
        n = 2**r
        eye, gens = np.eye(n), generators(r)
        # Auxiliary noise and rate allow the smoothing and the words to be seen at small r.
        q, p = .025, .01
        prob = np.array([1-p]+[p/5]*5)
        noise = (1-q)*eye+q*gens[-1]
        small = [noise@g@noise for g in [eye]+gens]
        mats = [np.kron(m, a) for m, a in zip(small, colors)]
        for j, m in enumerate(mats):
            errs.append(close(m.T, mats[inv[j]]))
            errs.append(close(m.sum(0), 1.))
        for eta in (0., 1.e-8, 1.e-5):
            mass, target = np.zeros((n*11, n*11)), 0.
            sums = [np.sqrt(m[0]).sum() for m in mats]
            for i, j in product(range(6), repeat=2):
                d = (np.sqrt(mats[i])+eta)*(np.sqrt(mats[j])+eta)
                if not eta:
                    errs.append(close(d, mats[i] if i == j else np.zeros_like(d)))
                else:
                    assert d.min() > 0
                d0 = (i == j)+eta*(sums[i]+sums[j])+eta*eta*n*11
                t = sqrt(prob[i]*prob[j])
                mass += t*np.outer(d.sum(1), d.sum(1))
                target += t*d0**2
            errs.append(close(mass, target))
            assert target >= 1-1.e-14
            assert target-1 < .01
        # Conditional on two complete transverse records, a single residue gives the mark.
        for length in (2, 3, 4):
            total, weight, cost = 0., 0., 0.
            for word in product(range(6), repeat=length):
                w = np.prod(prob[list(word)])
                a = eye
                for j in word:
                    shifts = np.flatnonzero(colors[j][0] > 0)
                    assert (label[shifts] == j).all()
                    a = a @ small[j]
                weight += w
                total += w*np.trace(a)**2
                nz = a[a > 0]
                cost += w*2*np.sum(nz*np.log(n*nz))/n
            errs.append(close(weight, 1.))
            kernel = sum(z*np.kron(m, m) for z, m in zip(prob, small))
            errs.append(close(np.trace(np.linalg.matrix_power(kernel, length)), total))
            assert 0 < cost < 2*log(n)
        print("cube r=%d  recorded sheet score %.7g  mean squared trace %.9g" %
              (r, cost, total))
    # In a reflected direction, both components belong to one normalized positive rank.
    w = np.array([.1, .3, .2, .7, 1.1])
    p = np.outer(w, w)/(w@w)
    errs.append(close(p@p, p))
    errs.append(close(np.trace(p), 1.))
    print("cube products", len(errs), "max residual %.5g" % max(errs))


def ownership():
    # The b and c labels occupy independent endpoint slots on different raw edges.
    volume, counts, touched = (3, 4, 5, 6), 0, set()
    axes = range(4)
    coords = list(product(*(range(m) for m in volume)))
    def move(v, i, step):
        return tuple((x+(step if i == j else 0)) % volume[j] for j, x in enumerate(v))
    def reflect(v, i):
        return tuple(((-x if i == j else x) % volume[j]) for j, x in enumerate(v))
    def endpoint(v, b, sign):
        return (v if sign == 1 else move(v, b, -1), b, sign)
    def mirror(edge, i):
        v, b, sign = edge
        x = reflect(v, i)
        return (move(x, b, -1), b, -sign) if i == b else (x, b, sign)
    triples = [(a, b, c) for a, b, c in product(axes, repeat=3) if len({a, b, c}) == 3]
    for v, (a, b, c), sign, dim in product(coords, triples, (-1, 1), (0, 1)):
        h = (b, c)[dim]
        left = endpoint(v, h, sign)
        right = endpoint(move(v, a, 1), h, sign)
        touched.add((a, b, c, left))
        for d in axes:
            v0 = reflect(v, d)
            if d == a:
                v0 = move(v0, a, -1)
            z = -sign if d == h else sign
            ll = endpoint(v0, h, z)
            rr = endpoint(move(v0, a, 1), h, z)
            if d == a:
                ll, rr = rr, ll
            assert (ll, rr) == (mirror(left, d), mirror(right, d))
            counts += 1
    assert len(touched) == len(coords)*24*4
    roles = dict(unread=0, signal=0, small=0, complete=0)
    for t, y, z, (a, b, c) in product(range(volume[0]), range(volume[2]), range(volume[3]), triples):
        if a == 1:
            key = "unread" if t else "signal" if b == 0 else "small" if c == 0 else "complete"
            roles[key] += 1
    assert roles["signal"] == roles["small"] == roles["complete"] == 2*volume[2]*volume[3]
    print("reflected endpoint pairs", counts, "chain roles", roles)


def multiple_windows():
    """EP41-42 with all the marginals computed independently."""
    residuals = []
    for n, m in product((2, 3, 4), (2, 3)):
        k = 3*n
        j = np.arange(k)
        h = heat_direct(k, .53)
        # Positive nonuniform conjugate table used only to stress the algebra.
        aux = np.arange(k*k).reshape(k, k)
        special = 1+((aux*7+aux.T*5+3)**2 % 13)
        levels = 2*m-1
        full = np.zeros((k, k)+(3,)*levels)
        for labels in product(range(3), repeat=levels):
            x = h
            for a in labels:
                ids = j[j % 3 == a]
                x = x[:, ids] @ h[ids]
            full[(slice(None), slice(None))+labels] = x/k
        close(full.sum(), 1.)
        for kind, ret in (("arc", np.ones((k, k))), ("loop", heat_direct(k, 2.75)),
                          ("tilted", special)):
            tab = full*ret.T.reshape((k, k)+(1,)*levels)
            tab /= tab.sum()
            holes = tuple(range(2, levels+2, 2))
            assert len(holes) == m
            def logmar(remove):
                return np.log(tab.sum(tuple(remove), keepdims=True))
            def total_corr(omit):
                return ((m-1)*logmar(omit)-sum(logmar((*omit, a)) for a in holes)
                        +logmar((*omit, *holes)))
            def score(noholes):
                return (logmar(noholes)+logmar((*noholes, 0, 1))
                        -logmar((*noholes, 0))-logmar((*noholes, 1)))
            d, dx, dy, dxy = (total_corr(omit) for omit in ((0, 1), (1,), (0,), ()))
            rhs = (m-1)*score(())-sum(score((a,)) for a in holes)+score(holes)
            residuals.append(close(dxy-dx-dy+d, rhs))
            if kind == "arc":
                for term in (d, dx, dy):
                    residuals.append(close(term, 0.))
                assert np.max(dxy) > .01
    print("multiple windows checks", len(residuals), "max error %.4g" % max(residuals))


def extra_pressure():
    # Bound the full contribution using the analytic rate estimates in EP30 and EP33.
    # Logarithms of upper bounds keep the number of lines separate from heat decay.
    def logsum(values):
        top = max(values)
        return top+log(sum(exp(a-top) for a in values))
    for r in (1 << 16, 1 << 20, 1 << 24, 1 << 28):
        rho = .75+cos(2*pi/11)/4
        vk = 24*log(r)
        dims = 4*log(11)+2*r*log(2)
        def chain(t):
            return logsum([
                -sqrt(r)*t/4,
                2*r*log(2)-t*r**4/4000,
                dims+(r**24*t)*log((1-r**(-14))*rho+r**(-14)),
                log(180)+dims+vk+log(t)-r*r+(log(11)+r*log(2))/2])
        bulk = logsum([log(6)+3*vk-log(t)+chain(t) for t in (1, 1, 1)])
        walls = log(6*4*8*32)+3*vk+chain(1)
        print("log upper bounds r=2^%2d  bulk %.7g  wall-log-trace %.7g" %
              (int(round(log(r, 2))), bulk, walls))
    assert bulk < -2000 and walls < -2000


def exact_certificate():
    # e > 1+1+1/2+1/6=8/3. No numerical exponentiation is used here.
    n = 256
    k, l, s = n**12, 12288, Fr(1, 2)
    lam, rho = n**3, Fr(3, 8)
    assert l >= 32 and s*k > 12*l
    event = (10*lam+5*s*lam**2)*Fr(l, k)+2*s*k*rho**(l//128)
    epsilon = event+72*n*rho**((8*n*s)//9)+144*n*rho**((8*n*(4-s))//9)
    assert epsilon < Fr(111, 10**12)
    # 1-exp(-1/40) >= 1/41.
    assert (8*41)*epsilon < Fr(37, 10**9)
    assert 1-Fr(1, n)-2*epsilon > Fr(996093749, 10**9)
    print("certified n=256 TV upper %.10g, prob error %.10g" %
          (float(epsilon), float(8*41*epsilon)))


def dense_cube():
    # Two marks, three colors and a two-state sheet. A reduced test of the entire
    # EP31 tensor and both alternative directions. No infinite-volume extrapolation.
    c = [np.eye(3), (1-np.eye(3))/2]
    r = np.array([[.97, .03], [.03, .97]])
    m = np.array([np.kron(r@r, c[0]), np.kron(r@r[::-1], c[1])])
    w = np.array([.94, .06])
    x, y, u, v = np.indices((6, 6, 3, 3)).reshape(4, -1)
    errors = []
    for eta in (0., 1.e-5):
        def side(z, h):
            j = (z[:, None] != z).astype(int)
            l0 = np.sqrt(w[j])*np.asarray(c)[j, z[:, None], z]
            d = np.sqrt(m[j, h[:, None], h])+eta
            return l0, d
        a, d = side(u, x)
        b, e = side(v, x)
        _, f = side(u, y)
        _, g = side(v, y)
        kernel = a*b*d*e*f*g
        direct = sum(w[j]*np.kron(np.kron(m[j], m[j]), np.kron(c[j], c[j])) for j in range(2))
        errors.append(close(kernel, kernel.T))
        if eta:
            assert kernel.min() > 0
        else:
            errors.append(close(kernel, direct))
        assert np.linalg.eigvalsh(kernel).min() > .5
        s = kernel.reshape(36, 9, 36, 9)
        errors += [close(kernel.sum(1), kernel[0].sum()),
                   close(s.sum(3), s.sum(3)[:, :1]), close(s.sum(2), s.sum(2)[:1])]
        # Remove the unused copy, then sum the square of each independent partial
        # amplitude over the two-step ring. The result is the same ordinary trace.
        norm = np.trace(kernel@kernel)
        one_h = np.flatnonzero(y == 0)
        hfactor = (np.sqrt(a*b)*d*e)[np.ix_(one_h, one_h)]
        xpair = (hfactor*hfactor.T).reshape(6, 9, 6, 9).sum(axis=(0, 2))
        one_u = np.flatnonzero(v == 0)
        ufactor = (a*d*f)[np.ix_(one_u, one_u)]
        upair = (ufactor*ufactor.T).reshape(36, 3, 36, 3).sum(axis=(1, 3))
        errors.extend((close(norm, np.sum(xpair**2)), close(norm, np.sum(upair**2))))
    print("dense 324-state cross-direction checks", len(errors), "max %.5g" % max(errors))


def main():
    parser = ArgumentParser()
    parser.add_argument("--lean", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Assertions disabled")
    exact()
    semigroups()
    matched_pair()
    bit_runs()
    exact_certificate()
    sampling()
    pair_spectrum()
    edge_checks()
    dense_cube()
    ownership()
    multiple_windows()
    extra_pressure()
    compact()
    physical()
    if args.lean:
        lean()


if __name__ == "__main__":
    main()
