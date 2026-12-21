"""Finite checks for RN. No sampling from a physical Wilson ensemble."""
from fractions import Fraction
from itertools import product
from pathlib import Path
import math
import os
import re
import subprocess
import sys

os.environ['OPENBLAS_NUM_THREADS'] = '1'
import numpy as np


def lean():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / "VerifiedCore"
    release = (core / "lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    libs = sorted((core / ".lake" / "packages").glob("*/.lake/build/lib/lean"))
    assert libs
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    path = here / "Audit.lean"
    proc = subprocess.run(["elan", "run", release, "lean", "-j2",
                           "-DwarningAsError=true", str(path)],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, env=env)
    print(proc.stdout, end="")
    proc.check_returncode()
    results = re.findall(r"'Rim202\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, "") for name in re.findall(
        r"'Rim202\.(\w+)' does not depend on any axioms", proc.stdout))
    names = re.findall(r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE)
    assert len(results) == len(names) == 45
    assert sorted(name for name, _ in results) == sorted(names)
    assert all(not ax or set(ax.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, ax in results)

def close(x, y, tol=4e-10):
    assert np.allclose(x, y, rtol=tol, atol=tol), (x, y)


def le(x, y, tol=4e-10):
    assert np.all(np.asarray(x) <= np.asarray(y) * (1 + tol) + tol), (x, y)


def normalize(x):
    return x / x.sum()


def unit(x):
    return x / np.linalg.norm(x)


def relative(p, q):
    return np.sum(p * np.log(p / q))


def arms(rng):
    # RN6. Public readings and private outputs on each side are dependent.
    count = 0
    for n in range(2, 8):
        x = normalize(rng.random(n))
        g = rng.lognormal(size=(n, 3, 4))
        g /= g.sum(axis=(1, 2), keepdims=True)
        joint = np.einsum("x,xai,xbj->xaibj", x, g, g)
        given_x = g / g.sum(axis=2, keepdims=True)
        single = joint.sum(axis=(0, 3, 4))
        single /= single.sum(axis=1, keepdims=True)
        score = np.log(given_x / single)
        given_both = joint.sum(axis=0)
        given_both /= given_both.sum(axis=(1, 3), keepdims=True)
        pxy = joint / joint.sum(axis=(2, 4), keepdims=True)
        both = np.log(pxy / given_both)
        extra = np.log(given_both / (single[:, :, None, None] * single))
        close(score[:, :, :, None, None] + score[:, None, None, :], both + extra)
        close((joint * np.exp(-extra)).sum(), 1)
        for threshold in (-.5, 0., .5, 1.):
            bad = score <= threshold
            e = (bad * g).sum(axis=(1, 2))
            double = np.sum(joint * bad[:, :, :, None, None] * bad[:, None, None, :])
            close(double, x @ (e * e))
            le((x @ e)**2, double)
        count += joint.size
    return count


def mixed(rng):
    # RN8--15,19. Q is the opposite arc of the SAME averaged x transfer.
    # W is a finite alphabet with a reference rho chosen before the test.
    count, signs = 0, 0
    for n in (4, 6, 8):
        for nw in (2, 5, 8):
            rho = normalize(rng.uniform(.3, 1., nw))
            v = rng.lognormal(size=(nw, n, n))
            kernel = v @ v.transpose(0, 2, 1)
            s = np.einsum("w,wij->ij", rho, kernel)
            kernel /= np.linalg.eigvalsh(s)[-1]
            s = np.einsum("w,wij->ij", rho, kernel)
            eig, phi = np.linalg.eigh(s)
            assert eig[0] > 0
            signs += int((phi < 0).sum())
            z = np.trace(s @ s)
            q = rho[:, None, None] * kernel * s / z
            close(q.sum(), 1)
            bmax = (q.sum(axis=(1, 2)) / rho).max()
            f = unit(rng.lognormal(size=n))
            m = rho[:, None, None] * kernel * np.outer(f, f)
            close((m*m/q).sum(), z)
            p = normalize(m)
            norm = m.sum()
            kh = kernel + kernel[:, :, np.arange(n) ^ 1]
            a = np.einsum("i,wij,j->w", f, kernel, f)
            close(a @ rho, norm)
            le(rho @ (a*a), bmax*z)
            for w in range(nw):
                j = kernel[w]
                h = kh[w]
                # Indices are x,y,u,v. The second endpoint pair uses u,v.
                true = j[:, :, None, None] * j[None, None, :, :]
                neutral = h[:, :, None, None] * h[None, None, :, :]
                crossed = neutral.transpose(0, 3, 2, 1)
                d = np.log(neutral / crossed)
                root = np.sqrt(j * np.outer(f, f))
                delta = np.linalg.norm(root, 2) / np.sqrt(a[w])
                le(delta, 1.)
                first = m[w, :, :, None, None]
                second = q[w, None, None, :, :]
                r = first * second / rho[w]
                pi = p[w, :, :, None, None] * p[w, None, None, :, :] / p[w].sum()
                f2 = p[w] / q[w]
                close(pi, r / norm * f2 / (a[w]/norm))
                four_bound = 0.
                for lam, col in zip(eig, phi.T):
                    u = np.abs(col)
                    t = np.sqrt(j * np.outer(u, u))
                    left = np.sqrt(h * np.outer(f, u))
                    right = np.sqrt(h * np.outer(u, f))
                    ring = np.trace(root @ right.T @ t @ left.T)
                    direct = (np.sqrt(true * crossed) * np.outer(f, f)[:, :, None, None]
                              * np.outer(u, u)[None, None, :, :]).sum()
                    close(ring, direct)
                    rhs = np.linalg.norm(root, 2) * np.linalg.norm(t)
                    rhs *= np.linalg.norm(left) * np.linalg.norm(right)
                    le(ring, rhs)
                    four_bound += lam * rhs
                for lim in (-.5, .05, 1.5):
                    good = d <= lim
                    le(true[good], np.exp(lim/2) * np.sqrt(true[good] * crossed[good]))
                    le(r[good].sum(), np.exp(lim/2) * rho[w] * four_bound / z)
                    count += true.size
    assert signs > 10
    return count


def t_reflect(rng):
    # RN8,17,18. Positive transfers on (horizontal reading, private state).
    # Assemble the replicated time trace two ways, by a glued transfer
    # and by a sum over all common sequences of horizontal readings.
    cases = 0
    for k in (4, 8):
        for repeat in range(7):
            nf, ng = 2, 3
            c = rng.lognormal(size=(2*nf, 2*nf))
            d = rng.lognormal(size=(2*ng, 2*ng))
            c, d = c @ c.T, d @ d.T
            c, d = c/np.linalg.norm(c, 2), d/np.linalg.norm(d, 2)
            zc, zd = [np.trace(np.linalg.matrix_power(v, k)) for v in (c, d)]
            rho = normalize(np.diag(d).reshape(2, ng).sum(axis=1))
            beta = np.trace(d)**k / zd
            states = list(product(range(2), range(nf), range(ng)))
            w, f, g = np.asarray(states).T
            mf, mg = w*nf + f, w*ng + g
            base = c[np.ix_(mf, mf)] * d[np.ix_(mg, mg)] / np.sqrt(np.outer(rho[w], rho[w]))
            cut = rng.uniform(.01, 1., base.shape)
            cut = np.sqrt(cut * cut.T)
            pow0 = lambda n: np.linalg.matrix_power(base, n)
            pow1 = lambda n: np.linalg.matrix_power(base * cut, n)
            a = [np.trace(pow1(s) @ pow0(k-s)) / (zc*zd) for s in range(k+1)]
            for s in range(1, k//2+1):
                le(a[s]**2, a[0]*a[2*s])
            le(a[1]**k, a[0]**(k-1)*a[k])
            actual = 0.
            for word in product(range(2), repeat=k):
                cf, dg = np.eye(nf), np.eye(ng)
                for i, j in zip(word, word[1:]+word[:1]):
                    cf = cf @ c[i*nf:(i+1)*nf, j*nf:(j+1)*nf]
                    dg = dg @ d[i*ng:(i+1)*ng, j*ng:(j+1)*ng]
                q_w = np.trace(dg) / zd
                b_w = q_w / np.prod(rho[list(word)])
                le(b_w, beta)
                actual += np.trace(cf) / zc * b_w
                cases += 1
            close(a[0], actual)
    return cases


def bad_normalization():
    # Exact finite countercheck. Q has 4 time slices, 2 values of W and
    # 2 hidden values. The first copy is uniform. Hold both reflection
    # walls at (0,0) and both private intermediate states at zero.
    v = [[1, 2, 2, 1], [1, 4, 3, 2], [3, 1, 2, 5], [4, 2, 3, 1]]
    s = [[sum(a*b for a, b in zip(x, y)) for y in v] for x in v]
    def cycle(items):
        return math.prod(s[i][j] for i, j in zip(items, items[1:]+items[:1]))
    def mass(i, j):
        return sum(cycle([a, 2*i+b, c, 2*j+d])
                   for a, b, c, d in product(range(2), repeat=4))
    def good(i, j):
        return cycle([0, 2*i, 0, 2*j])
    def bad(i, j):
        return Fraction(good(i, j), mass(i, j))
    det = lambda fun: fun(0, 0)*fun(1, 1) - fun(0, 1)*fun(1, 0)
    assert det(good) == 0 and det(mass) > 0 and det(bad) < 0
    return float(det(bad))


def purity_and_entropy(rng):
    cases = 0
    # RN20--23. Replicate after observing the same latent label.
    for n in range(2, 7):
        for r in (1, 2, 4):
            joint = rng.lognormal(sigma=1.7, size=(r, 4, n, n))
            joint /= joint.sum(axis=(1, 2, 3), keepdims=True)
            p = joint.mean(axis=0)
            q = normalize(rng.lognormal(size=(4, n, n)))
            pin = joint.sum(axis=(2, 3))
            pw, qw = (v.sum(axis=(1, 2)) for v in (p, q))
            diag = np.einsum("rwij,rwkl,rw->wijkl", joint, joint, 1/pin) / r
            pair = np.einsum("wij,wkl,w->wijkl", p, p, 1/pw)
            qpair = np.einsum("wij,wkl,w->wijkl", q, q, 1/qw)
            i_latent = relative(diag, pair)
            le(i_latent, math.log(r))
            close(relative(diag, qpair),
                  2*relative(p, q)-relative(pw, qw)+i_latent)
            le(relative(diag, qpair), 2*math.log((p*p/q).sum())+math.log(r))
            swapped = pair.transpose(0, 1, 4, 3, 2)
            affinity = np.sqrt(pair * swapped).sum()
            roots = np.sqrt(p / pw[:, None, None])
            grams = roots @ roots.transpose(0, 2, 1)
            close(affinity, np.einsum("w,wij,wji->", pw, grams, grams))
            # This score intentionally differs from the joint likelihood.
            test = p ** .7 * rng.uniform(.5, 2., p.shape)
            wtest = test[:, :, :, None, None] * test[:, None, None, :, :]
            le(affinity, 2*np.sqrt(pair[wtest <= wtest.transpose(0, 1, 4, 3, 2)].sum()))
            marginal = p.sum(axis=2)[:, :, None]*p.sum(axis=1)[:, None, :]
            info = np.log(p * pw[:, None, None] / marginal)
            for d in (-2., -1., 0., .4, 1.):
                le(p[info <= d].sum(), math.exp(d/2) * affinity**.25)
            cases += diag.size
    return cases


def slits():
    # RN25,27 in exact rationals relative to each fixed residual wall.
    n = 3
    keys = list(product(range(n), repeat=4))
    count = 0
    for shift in range(5):
        p = {key: 1+(shift + 17*a*b + 12*(a-c)**2 + 5*d*c + c*b*a) % 29
             for key in keys for a, b, c, d in (key,)}
        for key in keys:
            def mass(cols):
                return sum(v for x, v in p.items() if all(key[i] == x[i] for i in cols))
            def info(x, y, z=()):
                return Fraction(mass(x+y+z)*mass(z), mass(x+z)*mass(y+z))
            a, c, j, h = [(i,) for i in range(4)]
            diff = info(a, c, j+h) / info(a, c)
            assert info(a, j+h, c) == diff * info(a, j+h)
            assert info(c, j+h, a) == diff * info(c, j+h)
            assert info(a+c, j, h) * info(a+c, h, j) == (
                info(a+c, j+h) * info(j, h, a+c) / info(j, h))
            count += 3
    return count


def quaternion():
    # Q8 inside SU(2). Two independent holonomies leave exactly the centre.
    # A two-plaquette open strip has altered charged term but neutral sum.
    elements = tuple(product((-1, 1), range(4)))
    def mul(u, v):
        s, i = u
        t, j = v
        if i == 0 or j == 0:
            return s*t, i+j
        if i == j:
            return -s*t, 0
        return (s*t if (j-i) % 3 == 1 else -s*t), 6-i-j
    def flip(q):
        return -q[0], q[1]
    def plaquette(x, y):
        dot = x[0]*y[0]*(x[1] == y[1])
        return Fraction(3)**dot
    def m(x, y):
        return sum(plaquette(x, z)*plaquette(z, y) for z in elements)
    def h(x, y):
        return m(x, y)+m(x, flip(y))
    i, j = (1, 1), (1, 2)
    central = [x for x in elements if all(mul(g, x) == mul(x, g) for g in (i, j))]
    assert central == [(-1, 0), (1, 0)] and m(i, i) != m(i, flip(i))
    count = 0
    for x, y in product(elements, repeat=2):
        assert h(flip(x), y) == h(x, y) == h(x, flip(y))
        for f, g in product(elements, repeat=2):
            assert m(mul(f, mul(x, g)), mul(f, mul(y, g))) == m(x, y)
            count += 1
    return count


def ordinary_junction(rng):
    """RN29--33. Enumerate periodic histories without opening a complement."""
    count = 0
    for n in (2, 3, 4):
        for length in (3, 4, 5):
            v = rng.uniform(.02, 2., size=(n, n))
            s = v @ v.T
            eig, phi = np.linalg.eigh(s)
            s, f = s / eig[-1], np.abs(phi[:, -1])
            # Conditional wall records need not be symmetric in x.
            emit = rng.lognormal(size=(3, n, n))
            emit /= emit.sum(axis=0, keepdims=True)
            rho = normalize(rng.random(3)+.2)
            k = s*emit
            long = np.linalg.matrix_power(s, length-1)
            z = np.trace(long @ s)*np.trace(s @ s)
            base = long[:, :, None, None] * s[None, None, :, :] / z
            direct, crossed = 0., 0.
            by_trace, via_single, via_two, lower = 0., 0., 0., 0.
            for j, r in zip(k, rho):
                pair = j[:, :, None, None] * j[None, None, :, :]
                other = pair.transpose(0, 3, 2, 1)
                d0, d1 = base*pair/r, base*other/r
                direct += d0.sum()
                crossed += d1.sum()
                score = np.log(pair/other)
                close(d0*np.exp(-score), d1)
                close((np.sqrt(d1*d0)).sum(), (d1*np.exp(score/2)).sum())
                by_trace += np.trace(j @ s @ j @ long) / (r*z)
                # Use singleton terminal bins to verify the lower estimate.
                ok = s >= np.outer(f, f)/8
                good = j * np.outer(f, f) * ok
                prior = np.outer(f, f)[:, :, None, None] * s[None, None, :, :]
                le(np.sum(good**2)/16, (prior*other).sum())
                lower += np.sum(good**2)/(16*r)
            le(1/(64*n*n), lower)
            close(by_trace, crossed)
            def explicit(size):
                total = np.zeros(3)
                for seq in product(range(n), repeat=size):
                    edges = list(zip(seq, seq[1:]+seq[:1]))
                    wt = math.prod(s[a, b] for a, b in edges)
                    total += wt*emit[:, seq[0], seq[1]]
                return total
            via_two = (explicit(length)*explicit(2)/rho).sum()/z
            for seq in product(range(n), repeat=length+2):
                edges = list(zip(seq, seq[1:]+seq[:1]))
                wt = math.prod(s[a, b] for a, b in edges)
                matches = emit[:, seq[0], seq[1]]*emit[:, seq[2], seq[3]]/rho
                via_single += wt*matches.sum()/z
                count += 1
            close(via_two, direct)
            close(via_single, crossed)
    return count


def local_test(rng):
    """RN30,35. Whole-circle Hellinger integral vs one observed band."""
    n = 4
    inds = np.arange(n) ^ 1
    traces = 0
    for rep in range(16):
        walls = 3
        t0, t1, affinity, h0, h1, h_affinity, reverse = (
            np.zeros((walls, walls)) for _ in range(7))
        v = rng.lognormal(size=(walls, walls, n, n))
        v = (v+v.transpose(1, 0, 2, 3))*.5
        # Independent exterior weights. The neutral sum must use the
        # same corner sign convention in every local cell.
        x, y = rng.lognormal(size=(2, n, n))
        x, y = (x+x[inds][:, inds])*.5, (y+y[inds][:, inds])*.5
        prior = normalize(x[:, :, None, None]*y[None, None, :, :])
        for a, b in product(range(walls), repeat=2):
            t = v[a, b]
            j = (t + t[inds][:, inds])*.5
            h = j + j[:, inds]
            first = j[:, :, None, None]*j[None, None, :, :]
            second = first.transpose(0, 3, 2, 1)
            hat = h[:, :, None, None]*h[None, None, :, :]
            swap = hat.transpose(0, 3, 2, 1)
            close(h[inds], h)
            for m, val in ((t0, first), (t1, second),
                           (affinity, np.sqrt(first*second)), (h0, hat), (h1, swap),
                           (h_affinity, np.sqrt(hat*swap)),
                           (reverse, second*np.sqrt(hat/swap))):
                m[a, b] = (prior*val).sum()
            le(reverse[a, b], h_affinity[a, b])
        for k in (4, 8):
            tr = lambda m: np.trace(np.linalg.matrix_power(m, k))
            le(tr(affinity), np.sqrt(tr(t0)*tr(t1)))
            le(tr(reverse), tr(h_affinity))
            le(tr(h_affinity), np.sqrt(tr(h0)*tr(h1)))
            for test, base in ((affinity, t0), (affinity, t1), (reverse, t1)):
                single = np.trace(test @ np.linalg.matrix_power(base, k-1))
                le((single/tr(base))**k, tr(test)/tr(base))
                traces += 1
    return traces


def two_arms(rng):
    # RN36--39. Genuine shared positive Gram, asymmetric exterior variables.
    # G - (B,H) - (E,V); fixing G and the public datum leaves the Gram.
    count = 0
    for ng in (2, 4, 8, 16):
        for nz in (3, 5, 7):
            prior = normalize(rng.random(ng))
            a = rng.lognormal(size=(nz, 2, 3))
            j = np.einsum("iev,kev->ik", a, a)
            v = rng.lognormal(sigma=2.1, size=(ng, nz))
            v /= np.sqrt(np.einsum("gi,ik,gk->g", v, j, v))[:, None]
            p = np.einsum("g,gi,gk,iev,kev->gikev", prior, v, v, a, a)
            close(p.sum(), 1.)
            def marg(axes):
                return p.sum(axis=tuple(k for k in range(5) if k not in axes), keepdims=True)
            def score(x, y, z=()):
                return np.log(marg(x+y+z)*marg(z)/(marg(x+z)*marg(y+z)))
            g, l, r, e, u = ((i,) for i in range(5))
            close(score(g, l+r), score(g, u, e)+score(g, e)+score(g, l+r, e+u))
            # Independently check the Gram-to-single factor estimate CL38.
            b = rng.uniform(.2, 2., nz)
            b /= np.sqrt(b @ j @ b)
            conditional = p.sum(axis=(2, 3, 4)) / prior[:, None]
            m = b*(j @ b)
            close(conditional/m, v/b*(v @ j)/(b @ j))
            close(np.sum(conditional*(b @ j)/(v @ j), axis=1), v @ j @ b)
            le(v @ j @ b, 1.)
            for _ in range(4):
                mask = rng.random((ng, nz)) > .5
                both = np.einsum("gi,ik,gk->g", v*mask, j, v*mask)
                le((conditional*mask).sum(axis=1)**2, both)
            count += p.size
    # Dropping one bit on the first side and two on the second side.
    t = normalize(rng.lognormal(size=(5, 2, 4, 4)))
    marg = t.sum(axis=(1, 3))
    left, right = t.sum(axis=(2, 3)), t.sum(axis=(0, 1))
    full = np.log(t / (left[:, :, None, None]*right[None, None, :, :]))
    reduced = np.log(marg/np.outer(marg.sum(axis=1), marg.sum(axis=0)))
    left_cost = -np.log(left / left.sum(axis=1, keepdims=True))
    right_cost = -np.log(right / right.sum(axis=1, keepdims=True))
    le(full-reduced[:, None, :, None], left_cost[:, :, None, None]+right_cost[None, None, :, :])
    return count


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    rng = np.random.default_rng(20261221)
    print("RN6 arm table entries", arms(rng))
    print("RN8–15,19 mixed crossing entries", mixed(rng))
    print("RN8,17–18 positive time traces", t_reflect(rng))
    print("RN17 conditional normalization determinant", bad_normalization())
    print("RN20–23 affinity and KL entries", purity_and_entropy(rng))
    print("RN25,27 exact gap identities", slits())
    print("RN2 centre and gauge checks", quaternion())
    print("RN29–33 ordinary periodic sequences", ordinary_junction(rng))
    print("RN30,35 one-band and full-cycle comparisons", local_test(rng))
    print("RN36–39 exterior Gram entries", two_arms(rng))
    n = 16000
    dispersion = lambda aspect: 2*n*aspect*math.asinh(math.sin(math.pi/n))
    close(dispersion(1), 2*math.pi, 2e-8)
    le(dispersion(1/128), .05)
    if "--lean" in sys.argv:
        lean()


if __name__ == "__main__":
    main()
