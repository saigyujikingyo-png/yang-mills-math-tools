"""Finite cross-checks for LS. No sampling or file I/O."""
from fractions import Fraction
from itertools import product
import math
import os

for name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[name] = "1"

import numpy as np


ATOL = 2.e-10


def near(a, b=0.):
    assert np.allclose(a, b, atol=ATOL, rtol=ATOL), np.max(abs(a - b))


def psd(a):
    near(a, a.T)
    smallest = np.linalg.eigvalsh((a + a.T) / 2.)[0]
    assert smallest >= -ATOL, smallest


def exact_scalar():
    # Direct cosine recurrence in Q, including points very close to 1.
    grid = {Fraction(i, 64) for i in range(65)}
    grid.update(1 - Fraction(1, 2**i) for i in range(7, 18))
    count = 0
    for z in sorted(grid):
        c = 2*z - 1
        t = [1, c]
        for _ in range(2, 25):
            t.append(2*c*t[-1] - t[-2])
        for s in range(1, 26):
            g = (Fraction(s) + 2*sum((s-j)*t[j] for j in range(1, s))) / s**2
            f = z*z*g
            assert 0 <= f <= g <= 1
            assert s**2*(1-z)*g <= 1
            assert s**2*(1-z*z)*(z*g)**2 <= 256*(1-f*f)
            count += 1
    return count


def filt(t, s):
    # Matrix polynomial computed independently of spectral decomposition.
    eye = np.eye(len(t))
    c = 2*t - eye
    old, cur = eye, c
    g = s*eye
    for j in range(1, s):
        g += 2*(s-j)*cur
        old, cur = cur, 2*c@cur - old
    f = t@t@g/s**2
    psd(f)
    psd(eye-f)
    return f


def ordered(projections):
    result = np.eye(len(projections[0]))
    for item in projections:
        # Every diagonal 1 of an orthogonal projection fixes that row.
        active = np.flatnonzero(np.diag(item) != 1.)
        result[active] = item[np.ix_(active, active)] @ result[active]
    return result


def sweep(projections, degree):
    u = ordered(projections)
    t = u @ u.T
    eye = np.eye(len(t))
    h = sum(eye - a for a in projections)
    psd((eye - u.T@u) - u.T@h@u/degree**2)
    psd((t - t@t) - t@h@t/degree**2)
    return u, t, h


def normal(logp):
    p = np.exp(logp-np.max(logp))
    return p / p.sum()


def group_index(bits, sites):
    mask = sorted(set(range(bits.shape[1])) - set(sites))
    return bits[:, mask] @ (1 << np.arange(len(mask)))


def conditional(p, groups):
    return p / np.bincount(groups, weights=p)[groups]


def projection(q, groups):
    root = np.sqrt(conditional(q, groups))
    return np.outer(root, root) * (groups[:, None] == groups[None, :])


def cond_entropy(p, groups, labels):
    combined = groups * (labels.max()+1) + labels
    totals = np.bincount(groups, weights=p)
    joint = np.bincount(combined, weights=p)
    return p @ np.log(totals[groups] / joint[combined])


def positive_table(tune):
    # The trial law has pair interactions only. The target also sees parity.
    n = 6
    bits = np.array(list(product((0, 1), repeat=n)))
    sig = 2*bits - 1
    eye = np.eye(len(bits))
    mag = sig.sum(axis=1)
    bond = (sig * np.roll(sig, 1, axis=1)).sum(axis=1)
    far = (sig * np.roll(sig, 2, axis=1)).sum(axis=1)
    q = normal(tune*bond + .13*mag)
    p = normal(.71*bond - .18*far + .35*sig.prod(axis=1) - .11*mag)
    root = np.sqrt(p)[:, None]
    f = np.exp(-.18*(mag[:, None] - np.array([-6., -2., 2., 6.]))**2)
    f /= f.sum(axis=1)[:, None]
    psi = root * f
    labs = np.argmax(f, axis=1)
    theta = root * np.eye(4)[labs]
    external = 2*bits[:, 2] + bits[:, 5]
    phi = root * np.eye(4)[external]
    pi = np.bincount(external, weights=p)
    parts = ((0, 1), (3, 4))
    inside = parts[0]+parts[1]

    def data(which):
        g = group_index(bits, which)
        cp, cq = conditional(p, g), conditional(q, g)
        d = p @ np.log(cp/cq)
        a = projection(q, g)
        near(a@a, a)
        diff = (eye-a)@psi
        var = ((eye-projection(p, g))@psi)**2
        assert np.sum(diff**2) <= 2*var.sum()+2*d+ATOL
        return a, d, d+cond_entropy(p, g, labs)

    pa, da, dla = data(inside)
    p1, d1, dl1 = data(parts[0])
    p2, d2, dl2 = data(parts[1])
    near(p1@p2, pa)
    near(p1@pa, pa)
    assert da <= d1+d2+ATOL and dla <= dl1+dl2+ATOL
    assert d1 <= data((0, 1, 2))[1]+ATOL
    w = phi.T@pa@phi
    diag = np.diag(w)
    near(w, np.diag(diag))
    g = group_index(bits, inside)
    cprod = np.sqrt(conditional(p, g)*conditional(q, g))
    aff = np.bincount(g, weights=cprod)
    near(diag, np.bincount(external, weights=p*aff[g]**2))
    costs = pi @ np.log(pi/diag)
    assert costs <= da+ATOL
    assert np.trace(theta.T@pa@theta) >= math.exp(-dla)-ATOL
    r0 = (psi-phi).T@(psi-phi)
    psd(psi.T@pa@psi+r0-.5*w)

    # Average translations of the input. The sweep itself may break translation.
    idx = np.roll(bits, 1, axis=1) @ (1 << np.arange(n)[::-1])
    shift = eye[idx]
    avg = sum(np.linalg.matrix_power(shift, i) for i in range(n)) / n
    near(avg@avg, avg)
    near(avg@psi, psi)
    projs = [data((i,))[0] for i in range(n)]
    u, t, h = sweep(projs[::2]+projs[1::2], 2)
    near(avg@h, h@avg)
    assert np.linalg.norm(t@avg-avg@t) > 1.e-5
    v = avg @ u @ avg
    psd(4*avg@h@avg-(avg-v.T@v))
    # Check the return integral in Markov coordinates, both directions.
    sq = np.sqrt(q)
    trans = lambda mat: mat*sq[None, :]/sq[:, None]
    fwd, bwd = trans(u), trans(u.T)
    near(fwd.sum(axis=1), 1)
    near(bwd.sum(axis=1), 1)
    near(np.trace(avg@fwd@avg@bwd@avg), np.sum(v**2))

    # Test LS24-26 in finite dimension. The small ring uses one full patch.
    roots, basis = np.linalg.eigh(avg)
    basis = basis[:, roots > .5]
    levels, vec = np.linalg.eigh(basis.T@h@basis)
    vec = basis@vec
    repeated = np.linalg.eigvalsh(basis.T@v.T@v@basis)[::-1]
    assert np.max(1-repeated-4*levels) < ATOL
    for j in (1, 9, 64):
        keep = levels <= 1/8
        assert np.all(repeated[keep]**j+ATOL >= np.exp(-8*j*levels[keep]))
        near(np.trace(np.linalg.matrix_power(v.T@v, j)), np.sum(repeated**j))
    patch = eye - projection(q, group_index(bits, range(n)))
    order = np.argsort(-diag)
    wsort, psort = diag[order], pi[order]
    y = 1+np.minimum(1.e4*np.maximum(levels[:4], 0.), 4**3)
    assert np.any(y == 65.)
    assert psort@np.log(y)/6 <= costs + np.log(wsort@y**(1/6)) + ATOL
    tests = 0
    for s in (1, 2, 5, 8):
        ft = filt(t, s)
        psd(ft-pa+patch)
        xi = avg@ft@psi
        gram_loss = psi.T@psi-xi.T@xi
        psd(gram_loss)
        psd(3*psi.T@(eye-ft)@psi - gram_loss)
        psd(eye-ft@ft - s*s*ft@h@ft/(256*4))
        psd(psi.T@(eye-ft@ft)@psi - s*s*xi.T@h@xi/(256*4))
        for size in (1, 2, 3):
            omega = (levels[size-1]+levels[size])/2
            keep = levels <= omega
            e = vec[:, keep]@vec[:, keep].T
            psd(avg@(2*e+8*eye/(s*s*omega)-ft)@avg)
            err = r0+psi.T@(patch+8*eye/(s*s*omega))@psi
            psd(2*psi.T@e@psi+err-.5*w)
            assert .5*wsort[keep.sum():].sum() <= np.trace(err)+ATOL
            tests += 1
    return tests


def adjacent_counterexample():
    bits = np.array(list(product((0, 1), repeat=2)))
    half = np.array([.5, .5])
    def bern(x):
        v = np.array([x, 1-x])
        return v@np.log(v/half)
    for k in range(2, 19):
        delta = 2.**(-k)
        q = np.array([1-delta, delta, delta, 1-delta])/2
        p = q*np.array([1.5, 1.5, .5, .5])
        d = []
        for subset in ((0,), (1,), (0, 1)):
            idx = group_index(bits, subset)
            d.append(p@np.log(conditional(p, idx)/conditional(q, idx)))
        near(d, [bern(.75)-bern(.75-delta/2), 0, bern(.75)])
        assert d[0]+d[1] < d[2]
    assert d[0] < 1.e-4*d[2]
    return k-1


def exact_positive_cones():
    # q(sigma) is proportional to the product of 2+sigma_i sigma_{i+1}.
    # Its L^2(q) conditional expectations preserve the linear spin span.
    n = 80
    for a, b in product((-1, 1), repeat=2):
        plus, minus = (2+a)*(2+b), (2-a)*(2-b)
        assert 5*(plus-minus) == 2*(a+b)*(plus+minus)
    den = 5**4

    def filtered(start, s, omit):
        def step(v):
            # Integer numerator of T v, common denominator 5^4.
            for colour in (1, 0, 0, 1):
                out = [5*u for u in v]
                for i in range(colour, n, 2):
                    if omit and i == 0:
                        continue
                    out[i] = 0
                    out[i-1] += 2*v[i]
                    out[(i+1) % n] += 2*v[i]
                v = out
            return v

        # den^j times the j-th Chebyshev polynomial at 2T-I.
        v = [int(i == start) for i in range(n)]
        total = [s*den**(s-1)*u for u in v]
        old, cur = v, [2*a-den*b for a, b in zip(step(v), v)]
        for j in range(1, s):
            c = 2*(s-j)*den**(s-1-j)
            total = [a+c*b for a, b in zip(total, cur)]
            old, cur = cur, [4*a-2*den*b-den**2*d for a, b, d in zip(step(cur), cur, old)]
        # F_s(T) v with common denominator s^2 den^(s+1).
        return step(step(total))

    count = 0
    for s in range(1, 9):
        radius = 4*(s+1)
        for start in range(radius+1, n-radius):
            assert filtered(start, s, False) == filtered(start, s, True)
            count += 1
        assert filtered(3, s, False) != filtered(3, s, True)
    return count


def particle_chain():
    # One-particle conditional amplitudes permit long light cones on a small
    # matrix. They test only the projection algebra and locality, not LS5.
    n = 128
    index = np.arange(n)
    root = 1+.3*np.cos(2*np.pi*index/n)+.12*np.sin(10*np.pi*index/n)
    eye = np.eye(n)

    def patch(sites):
        ix = np.array(sorted({i % n for i in sites}), dtype=int)
        m = eye.copy()
        w = root[ix]
        m[np.ix_(ix, ix)] = np.outer(w, w)/(w@w)
        return m

    def ring(a, b):
        return patch(range(a, b))

    bonds = [ring(i, i+2) for i in range(n)]
    seq = list(range(0, n, 2))+list(range(1, n, 2))
    _, t, hf = sweep([bonds[i] for i in seq], 2)
    groups = ((0, n//2), (4, n//2+4))
    cuts = set()
    rings = [t]
    for group in groups:
        cuts.update(group)
        u = ordered([bonds[i] for i in seq if i not in cuts and (i+1)%n not in cuts])
        rings.append(u@u.T)
    pa = patch(set(index)-cuts)
    smallest_counter = 1.
    tests = 0
    for s in range(1, 7):
        filters = [filt(a, s) for a in rings]
        err = np.zeros_like(t)
        # Disjoint interval projections commute, hence one site per layer.
        radius = 4*(s+1)+1
        for a, b, group in zip(filters, filters[1:], groups):
            large = [ring(i-radius, i+radius+1) for i in group]
            tiny = [ring(i-1, i+2) for i in group]
            near((a-b)@ordered(large))
            err += sum(eye-j for j in large)
            bad = np.linalg.norm((a-b)@ordered(tiny))
            smallest_counter = min(smallest_counter, bad)
            assert bad > 1.e-4
            tests += 1
        psd(filters[-1]-pa)
        psd(filters[0]-pa+err)
        # A missing patch charge would give a false inequality even for e_0.
        assert (filters[0]-pa)[0, 0] < -.1

    # Two scales, with the cone size adjusted to a one-dimensional cycle.
    b = 16
    rooms = [ring(i, i+b) for i in range(0, n, b)]
    enlarged = [ring(i-b, i+2*b) for i in range(0, n, b)]
    hd = sum(eye-p for p in rooms)
    uplus, _, hplus = sweep([p for i in range(4) for p in enlarged[i::4]], 4)
    for size in range(1, b):
        # The one-dimensional version of the rate comparison in LS34.
        combined = sum(eye-ring(i, i+size) for i in range(n))/size
        psd((b/size)*hplus-combined)
    for s in (1, 2, 3):
        assert 4*(s+1) <= b
        fb = filt(t, s)
        for p, pp in zip(rooms, enlarged):
            near((eye-p)@fb@pp)
        psd(hplus-fb@hd@fb)
        psd(eye-fb@fb-s**2*fb@hf@fb/(4*256))
        v = fb@uplus
        z = v@v.T
        h = hd + b**2*hf
        bound = max(4**2, (b/s)**2*4*256)
        psd(eye-v.T@v-v.T@h@v/bound)
        psd(z-z@z-z@h@z/bound)
        for r in (1, 2, 6):
            f = filt(z, r)
            ev, bas = np.linalg.eigh(f)
            rf = (bas*np.sqrt(np.maximum(ev, 0.)))@bas.T
            psd(eye/r**2-rf@h@rf/bound)
    return tests, smallest_counter


def arithmetic():
    count = 0
    for b in range(128, 65537):
        s = b//64
        assert 32*(s+1) <= b <= 128*s
        if b >= 8192:
            s = b//2048
            assert 2*4**4*3*(s+1) <= b <= 4096*s
    for power in range(55, 100):
        l = 3*2**power
        upper = l//2**40
        for j in range(4, 10):
            k = upper//2**j
            if k < 8192:
                continue
            r = k//4096
            assert 1538*(r+1)+3 <= k
            assert l % (8*k) == 0
            outlined = (l//k)**4 - (l//upper)**4*(upper//k-2)**4
            assert outlined <= 8*(l//upper)*(l//k)**3
            count += 1
    return count


if __name__ == "__main__":
    scalar = exact_scalar()
    shapes = arithmetic()
    spectral = sum(positive_table(v) for v in (-1.1, -.35, .2, .7, 1.15, 1.75))
    pairs = adjacent_counterexample()
    exact = exact_positive_cones()
    cones, bad = particle_chain()
    print(f"LS OK | rational filters {scalar} | 4D shapes {shapes} | "
          f"positive-table windows {spectral} | exact Ising cones {exact} | "
          f"matrix cone comparisons {cones} | "
          f"adjacent counterexamples {pairs} | "
          f"undersized patch min residual {bad:.6g}")
