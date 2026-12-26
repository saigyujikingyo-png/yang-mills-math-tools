"""ER finite checks on deterministic small samples. No production or cache writes."""
from fractions import Fraction as F
from itertools import combinations, permutations, product
from pathlib import Path
import math
import os
import re
import subprocess
import sys

os.environ['OPENBLAS_NUM_THREADS'] = '1'
os.environ['OMP_NUM_THREADS'] = '1'
import numpy as np


def lean():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / 'VerifiedCore'
    toolchain = (core / 'lean-toolchain').read_text().strip()
    assert toolchain == 'leanprover/lean4:v4.32.0'
    cache = sorted((core / '.lake' / 'packages').glob('*/.lake/build/lib/lean'))
    assert cache
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, cache)))
    path = here / 'Audit.lean'
    src = path.read_text()
    assert not re.search(r'\b(sorry|admit|axiom)\b', src)
    proc = subprocess.run(['elan', 'run', toolchain, 'lean', '-j2',
                           '-DwarningAsError=true', str(path)],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, env=env)
    print(proc.stdout, end='')
    proc.check_returncode()
    report = re.findall(r"'Hinge213\.(\w+)' depends on axioms: \[([^\]]+)\]",
                        proc.stdout)
    report.extend((name, '') for name in re.findall(
        r"'Hinge213\.(\w+)' does not depend on any axioms", proc.stdout))
    names = re.findall(r'^theorem (\w+)', src, re.M)
    assert sorted(a for a, _ in report) == sorted(names) and len(set(names)) == len(names) == 100
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in report)
    print(len(report), 'Lean declarations checked')


def close(a, b, tol=2e-10):
    assert np.allclose(a, b, rtol=tol, atol=tol), np.max(np.abs(np.array(a)-b))


def marg(p, groups):
    return p.sum(axis=tuple(i for i in range(p.ndim) if i not in groups), keepdims=True)


def info(p, a, b, f=None):
    f = [] if f is None else f
    return np.log(marg(p, a+b+f)) + np.log(marg(p, f)) - np.log(
        marg(p, a+f)) - np.log(marg(p, b+f))


def defect(p, a, b, f, eta):
    return 1.-np.sum(p*np.exp(-eta*info(p, a, b, f)))


def finite_channels(rng):
    atoms = comparisons = 0
    for _ in range(80):
        p = np.exp(rng.uniform(-7., 7., size=(2, 3, 2, 2, 2, 2)))
        p /= p.sum()
        d, x, y, r, f, other = ([i] for i in range(6))
        left, right = x+d, y+r+other
        j = info(p, left, right, f)
        small = info(p, x, y, d+r+f)
        close(j-small, info(p, d, right, f)+info(p, x, r, f+d)
              + info(p, x, other, f+d+r+y))
        close((p*np.exp(-j)).sum(), 1.)
        a, b, c, e = x, d, y, r+other+f
        close(info(p, a, c, b+e) - info(p, b, e, a+c),
              info(p, a, c, b)+info(p, a, c, e)-info(p, a, c)
              -info(p, b, e, a)-info(p, b, e, c)+info(p, b, e))
        # CL18. x=G, d and r are the two public wings.
        m = info(p, x, y+other, d+f+r)
        first = info(p, x, other, d+f+r+y)
        star = info(p, x+d, y+r, f)
        close(m-first, star-info(p, d, y+r, f)-info(p, x, r, f+d))
        for eta in (.001, .03, .2, .5, .87, .999):
            base = defect(p, left, right, f, eta)
            assert 0. <= base <= 1.
            for b0 in (.02, .2, 1., 3., 20.):
                tail = np.sum(p*(j>b0))
                h = -math.expm1(-eta*b0)
                assert h*tail-eta <= base+1.e-12 and base <= tail+h+1.e-12
            for order in (left, left[::-1]):
                cost = 0.
                for l, k in enumerate(order):
                    # A genuine common erasure followed by an arbitrary residual channel.
                    size = p.shape[k]
                    q = rng.dirichlet(np.ones(size), size)
                    q = .75/size+.25*q
                    yq = np.moveaxis(np.tensordot(p, q, axes=(k, 0)), -1, k)
                    before = defect(p, order[:l+1], right, f, eta)
                    after = defect(yq, order[:l+1], right, f, eta)
                    gone = defect(p, order[:l], right, f, eta)
                    assert .75*(before-gone)-1.e-11 <= before-after <= before-gone+1.e-11
                    cost += before-after
                assert .75*base-1.e-11 <= cost <= base+1.e-11
                comparisons += 1
            # Prefix mixed differences telescope even when some have negative sign.
            mixed = np.array([[defect(p, left[:i], right[:k], f, eta)
                               for k in range(4)] for i in range(3)])
            close(np.diff(np.diff(mixed, axis=0), axis=1).sum(), base)
        atoms += p.size
    print('ER1-4,9-12', atoms, 'atoms,', comparisons, 'one-sided channel comparisons')


def reflect(rng):
    # EH7a-d. e=(outside bottom, opposite slice). The last variable is the extra roof.
    g, out, opp, j, k, h, r = ([i] for i in range(7))
    y, v, e = j+k, j+k+h, out+opp
    total = 0
    for _ in range(64):
        a = np.exp(rng.uniform(-3., 3., size=(2, 1, 1, 2, 2, 2, 1)))
        b = np.exp(rng.uniform(-3., 3., size=(1, 2, 2, 2, 2, 2, 2)))
        m = marg(a*b, g+e)
        scale = np.sqrt(np.sum(m*m))
        a, m = a/scale, m/scale
        p = m*a*b
        close(p.sum(), 1.)
        rho, sigma = marg(p, g), marg(p, e)
        l, s, c = marg(m*b, g+v), marg(m*a, e+v), marg(p, v)
        d = info(p, g, e, v)-.5*info(p, g, e)
        close(np.exp(d), c*np.sqrt(rho*sigma)/(l*s))
        upper = marg(a*np.sqrt(rho), v)*marg(b*np.sqrt(sigma), v)
        assert np.all(marg(p*np.exp(d/2), v)**2 <= c*upper+1.e-12)
        assert upper.sum() <= 1.+1.e-12
        z, w, local = info(p, g, j, out+h+r), info(p, g, out), info(p, g, y, h)
        cost = 1.5*math.log(2.)
        close(z+.5*w-local, d+.5*info(p, g, opp, out)
              -info(p, g, opp, out+h+r+j)-info(p, g, h+r, out)
              -info(p, g, k, out+opp+h+r+j)+info(p, g, h))
        for expr, den in ((z+.5*w-local, 8.), (z-local, 8.5), (.5*w-local, 9.)):
            assert (p*np.exp((expr-cost)/den)).sum() <= 1.+1.e-11
        total += p.size
    print('ER11', total, 'reflected cap states with the return')


def integrals():
    # Haar coordinates u,v on two S^3's. A hidden sign gives mixed, nonproduct q.
    nodes = 30
    theta = np.pi*np.arange(1, nodes+1)/(nodes+1)
    u, wh = np.cos(theta), 2*np.sin(theta)**2/(nodes+1)
    x, y, wt = u[:, None], u[None, :], wh[:, None]*wh[None, :]
    close(wh.sum(), 1.)
    close(wh@u**2, .25)
    g, gw = np.polynomial.legendre.leggauss(21)
    z, zt = (1.+g)/2., gw/2.
    checks = points = 0
    for a, b, d, e in ((.15, .10, .55, -.62), (-.17, .13, .49, .42),
                       (.21, -.19, -.54, .49)):
        assert abs(a)+abs(d) < 1. and abs(b)+abs(e) < 1.

        def fields(h, k):
            qx, qy = 1+a*h*x, 1+b*k*y
            r = qx*qy
            correl = d*e*h*k
            q = r+correl*x*y
            j = np.log(q/r)
            dx = correl*y/(q*qx)
            dy = correl*x/(q*qy)
            c = correl/(q*q)
            return q, j, dx, dy, c

        # posterior covariance evaluated via a different route
        for h, k in product((.1, .7, 1.), (.04, .55, 1.)):
            q, j, dx, dy, c = fields(h, k)
            post = []
            for sign in (-1, 1):
                ax, by = h*(a+sign*d), k*(b+sign*e)
                post.append(((1+ax*x)*(1+by*y)/2., ax/(1+ax*x), by/(1+by*y)))
            close(sum(p for p, _, _ in post), q)
            pa = sum(p*sa for p, sa, _ in post)/q
            pb = sum(p*sb for p, _, sb in post)/q
            close(pa-h*a/(1+h*a*x), dx)
            close(pb-k*b/(1+k*b*y), dy)
            close(sum(p*sa*sb for p, sa, sb in post)/q-pa*pb, c)
        metric = (1-x*x)*(1-y*y)
        for eta in (.01, .2, .5, .91):
            alpha = 1.-eta
            q, j, *_ = fields(1., 1.)
            target = 1.-np.sum(wt*q*np.exp(-eta*j))
            mixed = rest = direct = finite = 0.
            for h, mass in zip(z, zt):
                for cutoff in (0., math.exp(-3)):
                    he = h*(1.-cutoff)+cutoff
                    q, j, dx, *_ = fields(he, 1.)
                    inc = alpha*eta*np.sum(wt*q*np.exp(-eta*j)*dx**2*(1.-x*x))
                    inc *= mass*(1.-cutoff)/(3*he)
                    if cutoff:
                        finite += inc
                    else:
                        direct += inc
                for k, mass2 in zip(z, zt):
                    q, j, dx, dy, c = fields(h, k)
                    base = wt*metric*q*np.exp(-eta*j)*mass*mass2/(9*h*k)
                    mixed += 2*eta*(1+eta)*np.sum(base*c*c)
                    rest += eta**2*np.sum(base*(2*c+alpha*dx*dy)**2)
                    points += q.size
            close(target, direct, 1.e-11)
            close(target+rest, mixed, 1.e-11)
            assert 0 < .75*target <= finite <= target <= mixed and rest > 0.
            checks += 1
    print('ER4-8', checks, 'S^3 quadratures,', points, 'mixed heat nodes')


def group_trials(rng):
    # Two independent binomial counts conditional on L give the product-law integral.
    tests = bounds = 0
    for _ in range(40):
        p = np.exp(rng.uniform(-6., 6., size=(4, 2)))
        p /= p.sum()
        a, b = p.sum(1), p.sum(0)
        y = p/np.outer(a, b)
        old_a, old_t = 1., math.log(2.)
        for k in range(1, 17):
            count = np.arange(k+1)
            masses = np.array([math.comb(k, i)*b[0]**i*b[1]**(k-i) for i in count])
            means = (y[:, :1]*count+y[:, 1:]*(k-count))/k
            s0, s1 = means[:, :, None], means[:, None, :]
            weight = a[:, None, None]*np.outer(masses, masses)[None, :, :]
            out = .5*(s0+s1)
            acc = .5*np.sum(weight*np.abs(s0-s1))
            bits = .5*np.sum(weight*(s0*np.log(s0/out)+s1*np.log(s1/out)))
            post = s1/(s0+s1)
            close(np.sum(weight*out), 1.)
            close(bits, np.sum(weight*out*(math.log(2.)+post*np.log(post)
                                          +(1-post)*np.log1p(-post))))
            close(acc, 2*np.sum(weight*out*np.maximum(post, 1-post))-1)
            assert 0. <= acc <= old_a+1.e-10
            assert -1.e-11 <= bits <= min(old_t, acc*math.log(2.))+1.e-10
            old_a, old_t = acc, bits
            tests += 1
            for threshold in (1.1, 4., 10., 57., 211., 10000., 1.e6):
                tail = p[y > threshold].sum()
                assert tail-k/threshold-1.e-12 <= acc <= tail+math.sqrt(threshold/(2*k))
                if threshold >= 4:
                    z = 1/math.sqrt(threshold)
                    gain = math.log(2.)+z*math.log(z)+(1-z)*math.log1p(-z)
                    assert bits >= gain*(tail-(2*k-1)*z)-1.e-12
                bounds += 1
    print('ER12a-c', tests, 'list lengths,', bounds, 'binary threshold bounds')


def group_force():
    # K=1, one noisy left S^3 edge and two independently noised right edges.
    # P(x,y) = 1+rho*x*y, the second y is independent. Compare the group
    # conditioning by both direct posterior force and mixed posterior covariance.
    nodes = 17
    angle = np.pi*np.arange(1, nodes+1)/(nodes+1)
    coord = np.cos(angle)
    x, y, z = coord[:, None, None], coord[None, :, None], coord[None, None, :]
    w = 2*np.sin(angle)**2/(nodes+1)
    weight = w[:, None, None]*w[None, :, None]*w[None, None, :]
    h, mass = np.polynomial.legendre.leggauss(19)
    h, mass = (h+1)/2, mass/2
    count = 0
    for rho in (.13, -.34, .51):
        first = 1+rho*x*y
        mixture = 1.+rho*x*(y+z)/2.
        target = np.sum(weight*first*np.log(first/mixture))
        finite = full = signed = 0.
        for s, ws in zip(h, mass):
            for cutoff in (0., math.exp(-3.)):
                smooth = s*(1-cutoff)+cutoff
                r = rho*smooth
                direct = 1.+r*x*y
                blind = 1.+r*x*(y+z)/2.
                delta = r*y/direct-r*(y+z)/(2*blind)
                inc = np.sum(weight*direct*(1-x*x)*delta**2)*ws*(1-cutoff)/(3*smooth)
                if cutoff:
                    finite += inc
                else:
                    full += inc
            hs = s*(1.-math.exp(-3.))+math.exp(-3.)
            for t, wt in zip(h, mass):
                r = rho*hs*t
                direct = 1.+r*x*y
                blind = 1.+r*x*(y+z)/2.
                # Average over a random right copy, including one inactive copy
                # when the bit is disclosed.
                seen = direct*r**2*(1-y*y)/(2*direct**4)
                hidden = blind*r**2*((1-y*y)+(1-z*z))/(8*blind**4)
                signed += (4*ws*wt*(1-math.exp(-3.))/(9*hs*t)
                           *np.sum(weight*(1-x*x)*(seen-hidden)))
                count += nodes**3
        assert .75*target <= finite <= target
        close(full, target, 1.e-11)
        close(finite, signed, 1.e-11)
    print('ER12d-g', count, 'S^3 group-force and signed covariance nodes')


def partial_maps(n):
    half = n//2
    for dom in combinations(range(n), half):
        for values in permutations(range(n), half):
            k = np.zeros((n, n), dtype=np.int64)
            k[list(dom), list(values)] = 2*n
            yield k


def single_transfer():
    count = 0
    for n in (4, 6):
        collection = np.stack(list(partial_maps(n)))
        close(collection.mean(axis=0), 1.)
        # Kernel entries before division by the n^2 probability factor.
        s = np.einsum('iaj,ibk->abjk', collection, collection).reshape(
            n*n, n*n)/len(collection)
        diag = np.eye(n).reshape(-1)
        off = 1.-diag
        lam = (n-2)/(n-1)
        close(s, 2*n*np.outer(diag, diag)+lam*n/(n-1)*np.outer(off, off))
        eig = np.linalg.eigvalsh(s/(n*n))
        close(eig[-2:], [lam, 2.])
        close(eig[:-2], 0.)
        for k in range(1, 16):
            power = np.linalg.matrix_power(s/(n*n), k)
            close(power.sum()/(n*n), 2.**k/n+(1-1/n)*lam**k)
            close(np.trace(power), 2.**k+lam**k)
            close(power[np.ix_(diag>0, diag>0)]*(n*n), 2.**k*n)
        count += len(collection)
    print('ER13-16', count, 'uniform partial bijections')


def closed_tables():
    n, width = 4, 3
    maps = np.stack(list(partial_maps(n)))
    prob = F(n-2, n-1)
    counts = 0
    for k in range(1, width+1):
        # H counts surviving starting letters. B counts actual fixed starting letters.
        index = np.array(list(product(range(len(maps)), repeat=k)))
        mat = np.broadcast_to(np.eye(n, dtype=np.int64), (len(index), n, n))
        for l in range(k):
            mat = mat@(maps[index[:, l]]//(2*n))
        h = mat.sum(axis=(1, 2))
        fixed = np.trace(mat, axis1=1, axis2=2)
        denom = len(h)
        assert F(2**k*int(h.sum()), n*denom) == 1
        assert F(4**k*int(h@h), n*n*denom) == F(2**k, n)+F(n-1, n)*prob**k
        assert F(2**k*int(h@(h-1)), n*denom) == (n-1)*(prob/2)**k
        assert F(int(fixed.sum()), denom) == F(1, 2**k)
        assert F(2**k*int(fixed@(fixed-1)), denom) == (prob/2)**k
        assert F(4**k*int(fixed@fixed), denom) == 2**k + prob**k
        if k == width:
            # Direct comparison of the time kernel and the rank-one formula.
            v = (2**k)*fixed
            sample = np.arange(0, len(h), 853)
            word = index[sample]
            a = np.array(list(product(range(n), repeat=k)))
            w = np.ones((len(sample), len(a)), dtype=np.int64)
            for l in range(k):
                w *= maps[word[:, l, None], a[:, l], a[:, (l+1)%k]]
            close(w.mean(axis=1), v[sample])
            assert np.any(fixed > 0) and np.any(fixed == 0)
        counts += denom
    print('ER16-17', counts, 'exact periodic and open table sequences')


def projected_rings(rng):
    cases = 0
    mismatch = 0
    for n in (4, 6, 10, 18):
        length = 9
        for _ in range(80):
            # Sample the exact periodic planted law. All scores below use direct
            # products of projected kernels, including unobserved return arcs.
            anchors = rng.integers(n, size=length)
            maps = []
            for i in range(length):
                a, b = anchors[i], anchors[(i+1)%length]
                src = rng.permutation([j for j in range(n) if j != a])[:n//2-1]
                dst = rng.permutation([j for j in range(n) if j != b])[:n//2-1]
                k = np.zeros((n, n), dtype=np.int64)
                k[a, b] = 1
                k[src, dst] = 1
                maps.append(k)

            def h(start, size, cycle=False):
                mat = np.eye(n, dtype=np.int64)
                for j in range(size):
                    mat = mat@maps[(start+j)%length]
                return int(np.trace(mat) if cycle else mat.sum())

            cache = {}

            def measure(obs):
                t = frozenset(obs)
                if t not in cache:
                    mat = np.eye(n, dtype=np.int64)
                    for j in range(length):
                        k = 2*n*maps[j] if j in t else np.ones((n, n), dtype=np.int64)
                        if length+j in t:
                            k = k*(np.arange(n)[:, None] == anchors[j])
                        mat = mat@k
                    cache[t] = int(np.trace(mat))
                    assert cache[t] > 0
                return cache[t]

            def ratio(a, b, f):
                return F(measure(a|b|f)*measure(f), measure(a|f)*measure(b|f))

            def seg(j, k):
                return set(range(j, k))

            lc, gap, rc = seg(0, 2), seg(2, 4), seg(4, 7)
            full, outside = seg(0, 7), seg(7, length)
            yl, yr = {length}, {length+7}
            bottom = lc|rc
            # ER19 without any vertical wall.
            assert ratio(seg(0, 2), seg(4, 7), gap) == F(h(0, 7)*h(2, 2),
                                                         h(0, 4)*h(2, 5))
            # ER21 with one wall or both.
            assert ratio(seg(0, 2), seg(4, 7)|yr, gap) == F(h(2, 2), h(0, 4))
            assert ratio(seg(0, 2)|yl, seg(4, 7)|yr, gap) == h(2, 2)
            assert ratio(yl, yr, full) == h(0, 7)
            a1 = ratio(gap, yl, bottom|yr)
            b2 = ratio(gap, yr, bottom)
            m = ratio(gap, yl|yr, bottom)
            z = ratio(gap, yl, bottom|outside)
            w = ratio(gap, outside, bottom)
            assert m == a1*b2 == w*z
            assert a1 == h(0, 2) and b2 == F(h(4, 3), h(0, 7))
            assert z == F(h(4, 7), h(0, length, True))
            star = ratio(seg(0, 5), seg(6, 7)|yr, {5})
            assert star == F(h(5, 1), h(0, 6))
            mismatch += int(z != m)
            cases += 1
    assert mismatch > 0
    # Piecewise-linear formula and limits for strictly separated scales.
    coeff = 0
    for c, u, f, v in product(range(1, 18), repeat=4):
        pos = lambda x: max(x, 0)
        value = pos(c-f)-pos(c-f-u)-pos(c-f-v)+pos(c-f-u-v)
        lhs = pos(u+f+v-c)+pos(f-c)-pos(u+f-c)-pos(v+f-c)
        assert lhs == value == max(0, min(c-f, u, v, u+f+v-c))
        assert (value > 0) == (f < c < f+u+v)
        coeff += 1
    print('ER19-24', cases, 'periodic posteriors,', mismatch,
          'distinct Z and M,', coeff, 'integer scales')


def mul(a, b):
    s, x = a[..., :1], a[..., 1:]
    t, y = b[..., :1], b[..., 1:]
    return np.concatenate([s*t-(x*y).sum(axis=-1, keepdims=True),
                           s*y+t*x+np.cross(x, y)], axis=-1)


def inv(q):
    return q*np.array([1., -1., -1., -1.])


def unit(q):
    return q/np.linalg.norm(q, axis=-1, keepdims=True)


def triad(p, q):
    u = unit(p[:, 1:])
    v = unit(np.cross(u, q[:, 1:]))
    return np.stack([u, np.cross(v, u), v], axis=-1)


def rotations(q):
    e = np.broadcast_to(np.eye(4)[1:], (len(q), 3, 4))
    h = q[:, None, :]
    return mul(mul(h, e), inv(h))[..., 1:].transpose(0, 2, 1)


def frames(quats):
    g, p, q, t = quats.transpose(1, 0, 2)
    left = triad(mul(p, inv(g)), mul(q, inv(g)))
    right = triad(mul(inv(p), g), mul(inv(q), g))
    return left.transpose(0, 2, 1)@rotations(t)@right


def gauge(rng):
    count = 4096
    gen = lambda *shape: unit(rng.normal(size=shape+(4,)))
    # Four actual parallel links and transverse parallel transports from each basepoint.
    a, b, edges = gen(count, 4), gen(count, 4), gen(count, 4)
    a[:, 0, :] = [1., 0., 0., 0.]
    b[:, 0, :] = [1., 0., 0., 0.]
    h, j = gen(count, 4), gen(count, 4)
    paths = mul(mul(a, edges), inv(b))
    ap = mul(mul(h[:, :1], a), inv(h))
    bp = mul(mul(j[:, :1], b), inv(j))
    shifted = mul(mul(h, edges), inv(j))
    newer = mul(mul(ap, shifted), inv(bp))
    old = frames(paths)
    close(old, frames(newer))
    close(old.transpose(0, 2, 1), frames(inv(paths)))
    close(np.linalg.det(old), 1.)
    x = np.arctan2(old[:, 1, 2], old[:, 0, 2])
    y = np.arctan2(old[:, 2, 1], old[:, 2, 0])
    # Two circle angles and the remaining polar coordinate.
    for f, g in product(range(-2, 3), repeat=2):
        if not f and not g:
            continue
        val = np.exp(1j*(f*x+g*y))
        assert abs(val.mean()) < .08 and abs((val*old[:, 2, 2]).mean()) < .08
    print('ER25', count, 'SU(2) frame changes and inversions')


def smooth(rng):
    count = 0
    for n in (4, 6):
        maps = np.stack(list(partial_maps(n)))
        for _ in range(8):
            m = 7
            a, b = rng.dirichlet(np.ones(n), size=(2, m))
            degenerate = rng.integers(n, size=2)
            a[0] = np.eye(n)[degenerate[0]]
            b[0] = np.eye(n)[degenerate[1]]
            g = rng.random(m)
            p = rng.random()
            h = (n*(a*b).sum(axis=1)-1)/math.sqrt(n-1)
            multiplier = np.sqrt(np.outer(g, g))
            full = np.zeros((m, m))
            for sign in (-1, 1):
                x = (a@maps@a.T)*(1+sign/2)
                y = (b@maps@b.T)*(1+sign/2)
                raw = 1+p*multiplier*(x-1)
                other = 1+p*multiplier*(y-1)
                full += .5*np.mean(raw*other, axis=0)
                assert raw.min() > 0 and other.min() > 0.
            s = 5./4.
            k = np.array([[s-1, s/math.sqrt(n-1)],
                          [s/math.sqrt(n-1), s*(2*n-3)/(n-1)]])
            vec = np.stack((g, g*h), axis=1)
            close(full, 1+p*p*(vec@k@vec.T))
            close(np.linalg.det(k), 5.*(n-4)/(8*(n-1)))
            assert np.linalg.eigvalsh(full).min() > -1.e-10
            count += m*m*len(maps)*2
    # Both time orientations share the same random vector of cutoffs.
    n, width = 4, 3
    maps = np.stack(list(partial_maps(n)))
    observations = rng.integers(len(maps), size=(6, width))
    rows = np.array(list(product(range(n), repeat=width)))
    mixture = np.zeros((len(observations), len(observations)))
    for d in product((.2, .8), repeat=width):
        kernel = np.ones((len(observations), len(rows)))
        for i in range(width):
            m = maps[observations[:, i, None], rows[:, i], rows[:, (i+1)%width]]
            kernel *= 1.+.93*d[i]*d[(i+1)%width]*(m-1.)
        v = kernel.mean(axis=1)
        direct = (kernel[:, None, :, None]*kernel[None, :, None, :]).mean(axis=(2, 3))
        close(direct, np.outer(v, v))
        mixture += direct/2**width
    assert np.linalg.eigvalsh(mixture).min() > -1.e-10
    print('ER26-27', count, 'smooth kernel entries,', 2**width, 'shared time cutoff profiles')


def transfer_costs():
    checks = 0
    for n in range(4, 86, 2):
        lam = F(n-2, n-1)
        for steps in range(1, 17):
            q = (lam/2)**steps
            assert F(1, 1+q) >= 1-F(1, 2**steps)
            assert 1+q <= 1+F(1, 2**steps)
            assert (F(2**steps, n)+F(n-1, n)*lam**steps)*F(n, 2**steps)-1 == (n-1)*q
            checks += 1
    # Thermal and physical controls on the same algebraic parameter grid.
    for m in (2, 4, 8, 16, 32, 64):
        a = np.arange(-10*m, 10*m+1)
        w = np.exp(-(a/m)**2)
        assert w.sum()**2/(w@w) >= m
    for side in (16, 32, 64, 128, 256, 512, 1024):
        fixed = 2*side*math.asinh(math.sin(math.pi/side))
        long = 2*side*math.asinh(math.sin(math.pi/side**2))
        assert 0 < 2*math.pi-fixed < 25/side**2
        assert 0 < long < 2*math.pi/side
        assert 4*math.sin(math.pi/side)**2 < 1/math.log(side) < 2
        assert 0 < 1/(2*side) < 1/side
    print('ER15-18,28', checks, 'rational bounds, rotor and Maxwell scale controls')


def scalar_green():
    def lap(n):
        a = np.roll(np.eye(n), 1, axis=1)
        return 2*np.eye(n)-a-a.T

    def det(q, loc):
        ids = sorted(loc)
        if not ids:
            return 0.
        sign, val = np.linalg.slogdet(q[np.ix_(ids, ids)])
        assert sign > 0.
        return val

    def entropy(q, a, b, c):
        left = set(range(len(q)))-c
        return .5*(det(q, left-a)+det(q, left-b)-det(q, left)-det(q, left-a-b))

    def modes(w, m):
        return 2*np.arcsinh(.5*np.sqrt(m*m+4*np.sin(np.pi*np.arange(w)/w)**2))

    def logdet(w, h, m):
        a = h*modes(w, m)
        return np.sum(a+2*np.log(-np.expm1(-a)))

    count = splits = sw = 0
    for w, h, mass in product((4, 5, 7), (4, 6, 8), (.15, .43, 1.2)):
        q = np.kron(lap(h), np.eye(w))+np.kron(np.eye(h), lap(w))
        q += mass**2*np.eye(h*w)
        close(det(q, range(h*w)), logdet(w, h, mass))
        close(det(q, range(h*w)), logdet(h, w, mass))
        count += 1
        for i, j in product(range(1, w), range(1, h)):
            a, b = set(range(i+1)), {j*w+r for r in range(i+1)}
            c = {t*w+x for t in range(1, j) for x in (0, i)}
            base = entropy(q, a, b, set())
            conditioned = entropy(q, a, b, c)
            assert -1.e-11 < conditioned <= base+1.e-11
            splits += 1
        # Open strip Schur complement and true periodic covariance,
        # both computed in real space before the sine transform.
        half = h//2
        t = np.arange(1, half)
        sine = np.sqrt(2/half)*np.sin(np.pi*np.outer(t, t)/half)
        om = modes(h, mass)[1:half]
        interior = [w*i+x for x in range(w) for i in t]
        chain = q[np.ix_(interior, interior)]
        s = len(t)
        var = 2*np.linalg.inv(chain)[:s, :s]
        close(sine.T@var@sine, np.diag(1/(np.sinh(om)*np.tanh(w*om/2))))
        for k in range(1, w):
            if k == 1:
                kernel = np.eye(s)
            else:
                bulk = chain[s:k*s, s:k*s]
                kernel = np.linalg.inv(bulk)[:s, -s:]
            close(sine.T@kernel@sine, np.diag(np.sinh(om)/np.sinh(k*om)))
            close(np.trace(kernel@var), np.sum(1/(np.tanh(w*om/2)*np.sinh(k*om))))
            sw += 1
    # The logarithmic lower bound at fixed shape survives large T.
    tests = 0
    for mu, size, t in product((.1, .4, 1.), (8, 16, 32, 64, 128), (1, 2, 5, 11, 29)):
        gamma = -math.log1p(-math.exp(-4*math.sqrt(mu*mu+4*math.pi**2)))
        heat = np.sum(-np.log(-np.expm1(-4*size*modes(size*t, mu/size))))
        assert heat >= gamma*t
        tests += 1
    print('ER30-34,46', count, 'Gaussian determinants,', splits,
          'conditionings,', sw, 'open Schur kernels,', tests, 'thermal lower bounds')


def scalar_row(states, m):
    inside = np.sum((np.roll(states, 1, axis=1)-states)**2+m*m*states**2, axis=1)
    between = ((states[:, None, :]-states[None, :, :])**2).sum(axis=2)
    return np.exp(-.5*between-.25*(inside[:, None]+inside[None, :]))/len(states)


def scalar_transfers():
    # Work in the actual nonzero column space d,o of the letters.
    # All p^2 ordered pairs of auxiliary spins remain independent.
    total = coeff = 0
    p, h = 2, 3
    alphabet = np.array([-.4, .4])
    columns = np.array(list(product(range(p), range(p), range(2))))
    idx = np.array(list(product(range(len(columns)), repeat=h)))
    xrows = columns[idx]
    a, b, level = xrows.transpose(2, 0, 1)
    equal = np.all((a == b)&(level == 0), axis=1)
    u, v = alphabet[a], alphabet[b]
    across = np.sum((u[:, None, :]-u[None, :, :])**2
                    +(v[:, None, :]-v[None, :, :])**2, axis=2)
    vertical = np.sum((u-np.roll(v, -1, axis=1))**2, axis=1)
    for mass, r in product((.13, .9), (2, 7, 64, 10**4)):
        n = 16*r**2
        q = F(n-r, n-1)
        s0 = 1+F(4*r, n)
        assert F(1, n*r)+F(n-1, n)/q == 1+F((r-1)**2, r*(n-r)) <= s0
        lam = float(s0*r/p)
        c = np.array([1/math.sqrt(n), math.sqrt(1-1/n)])
        same, diff = float(s0)*np.diag([r, float(q)]), np.outer(c, c)
        assert np.linalg.eigvalsh(same-diff).min() >= -1.e-11
        local = (columns[:, 0] == columns[:, 1])
        ix = np.ix_(columns[:, 2], columns[:, 2])
        row = np.where(np.outer(local, local), same[ix], diff[ix])/p**2
        assert np.linalg.eigvalsh(row).min() > -1.e-11
        xy = np.ones((len(idx), len(idx)))
        for pos in range(h):
            xy *= row[np.ix_(idx[:, pos], idx[:, pos])]
        energy = .5*vertical+.25*mass**2*(u*u+v*v).sum(axis=1)
        xy *= np.exp(-.25*across-.5*(energy[:, None]+energy[None, :]))/lam**h
        hidden = scalar_row(u[equal], mass)
        projected = np.zeros_like(xy)
        projected[np.ix_(equal, equal)] = hidden
        close(xy[np.ix_(equal, equal)], hidden)
        assert np.linalg.norm(xy-projected) <= (1.+3./lam)**h-1.+1.e-11
        roots = np.linalg.eigvalsh(xy)
        assert roots[0] >= -1.e-11
        # Independently contract the other direction via A* A.
        for width in (3, 4, 5):
            rows = np.array(list(product(alphabet, repeat=width)))
            target = scalar_row(rows, mass)
            entries = np.ones((len(rows), len(rows), 2, 2))*np.eye(2)
            agree = rows[:, None, :] == rows[None, :, :]
            for slot in range(width):
                match = agree[:, :, slot] & agree[:, :, (slot+1)%width]
                entries = entries@np.where(match[:, :, None, None], same, diff)
            tt = np.trace(entries, axis1=2, axis2=3)/len(rows)/lam**width
            assert np.linalg.norm(tt-np.eye(len(rows)), ord=2) <= (
                float(q/r)**width+p**width/(float(s0)*r)+1.e-11)
            assert np.linalg.eigvalsh(tt).min() > -1.e-10
            close(np.sum(roots**width), np.trace(np.linalg.matrix_power(tt@target, h)))
            close(np.trace(np.linalg.matrix_power(hidden, width)),
                  np.trace(np.linalg.matrix_power(target, h)))
            total += 1
            coeff += len(rows)**2
    print('ER35-39', total, 'two-axis contractions,', coeff, 'word pairs')


def bank_bounds():
    checked = moments = 0
    for r, multiple in product(range(2, 45), (16, 25, 101)):
        n = r*multiple
        s = 1+F(4*r, n)
        q = F(n-r, n-1)
        assert F(1, n*r)+F(n-1, n)/q == 1+F((r-1)**2, r*(n-r)) <= s
        assert (F(1)+6*(s-1)+(s-1)**2)/s**2 == 1+4*(s-1)/s**2
        for length in (1, 2, 3, 5, 8, 13):
            moment = F(r**length, n)+(1-F(1, n))*q**length
            assert 1 <= moment <= 1+F(r**length, n)
            assert (moment-1) <= F(r**length, n)
            moments += 1
        checked += 1
    # Upper bound for any false word by cutting the constant projection.
    patterns = 0
    for r in (2, 5, 17):
        n = 16*r
        diag = np.diag([r, (n-r)/(n-1)])
        const = np.sqrt([1/n, 1-1/n])
        one = np.outer(const, const)
        for k in range(3, 10):
            for disagreement in product((0, 1), repeat=k):
                if not any(disagreement):
                    continue
                val = np.eye(2)
                for i in range(k):
                    if disagreement[i] or disagreement[(i+1)%k]:
                        val = val@one
                    else:
                        val = val@diag
                assert np.trace(val) <= r**(k-1)*(1+1.e-12)
                patterns += 1
    print('ER38-42', checked, 'exact PSD tests,', moments, 'exact row moments,',
          patterns, 'periodic disagreements')


def twisted_spectra():
    # Build a real y,z operator, before identifying the two fields with C.
    def shift(n):
        return np.roll(np.eye(n), 1, axis=1)

    def modes(n, offset=0):
        return 4*np.sin(np.pi*(np.arange(n)/n-offset))**2

    def thermal(h, freq):
        a = 2*h*np.arcsinh(np.sqrt(freq)/2)
        return np.sum(a+2*np.log(-np.expm1(-a)))

    angle = 2*np.pi/3
    rot = np.array([[np.cos(angle), -np.sin(angle)],
                    [np.sin(angle), np.cos(angle)]])
    panels = dets = 0
    for y, z, mass in product((4, 5, 7, 8, 10, 11), (2, 3, 4), (.05, .4)):
        d = np.kron(shift(y), np.eye(2))-np.kron(np.eye(y), rot)
        e = shift(z)-np.eye(z)
        q = (np.kron(d.T@d, np.eye(z))+np.kron(np.eye(2*y), e.T@e)/64
             +mass**2*np.eye(2*y*z))
        m = modes(y, 1/3)[:, None]+modes(z)[None, :]/64+mass**2
        close(np.linalg.eigvalsh(q), np.sort(np.repeat(m.ravel(), 2)))
        close(np.sort(modes(y, 1/3)), np.sort(modes(y, 1/(3*y))))
        panels += 1
        for h, w in product((4, 6), (3, 5)):
            f = np.linalg.eigvalsh(q)
            direct = np.log(f[:, None, None]+modes(h)[None, :, None]
                            +modes(w)[None, None, :]).sum()/2
            close(direct, thermal(h, m[:, :, None]+modes(w)))
            close(direct, thermal(w, m[:, :, None]+modes(h)))
            dets += 1
    print('ER47-50', panels, 'real transverse spectra,', dets, 'two-axis determinants')


def winding_pressure():
    # The Poisson walk derivation uses no Fourier coefficients.
    def kernel(c, v, j):
        j = abs(j)
        x = c*v
        term = math.exp(-2*x+j*math.log(x)-math.lgamma(j+1))
        result = term
        for r in range(1, 190):
            term *= (x/r)*(x/(j+r))
            result += term
            if term < 1.e-23:
                break
        return result

    panels = 0
    for c, n, v, offset in product((1., 1/64), (4, 5, 7, 8, 10, 11),
                                    (.01, .13, .4, 1., 3., 11.), (0., 1/3)):
        direct = np.exp(-4*c*v*np.sin(np.pi*(np.arange(n)/n-offset))**2).mean()
        wound = kernel(c, v, 0)+2*sum(math.cos(2*math.pi*n*r*offset)*kernel(c, v, r*n)
                                      for r in range(1, 26))
        close(direct, wound, 2.e-13)
        panels += 1

    def theta(w, twist):
        j = np.arange(-32, 33)
        offset = twist/3.
        real = np.cos(2*np.pi*offset*j)@np.exp(-j[:, None]**2/(4*w))
        freq = np.sqrt(4*np.pi*w)*np.exp(-4*np.pi**2*(j[:, None]-offset)**2*w).sum(0)
        common = (.05 < w)&(w < .6)
        assert np.any(common)
        close(real[common], freq[common], 5.e-13)
        return np.where(w < .17, real, freq)

    # The large w tail of the subtracted constant is integrated exactly.
    # Compare the two series on their overlap only.
    # Use the full quadrature mesh to retain overlap when splitting the tails.
    def composite(count):
        nodes, weights = np.polynomial.legendre.leggauss(count)
        xs, ws = [], []
        for left, right in ((-7., -3.), (-3., 0.), (0., 12.)):
            xs.append(.5*(right+left)+.5*(right-left)*nodes)
            ws.append(.5*(right-left)*weights)
        w, v = np.exp(np.concatenate(xs)), np.concatenate(ws)
        f = theta(w, 0)**2*theta(w, 1)-1
        return (v@(f/w**2)-.5*math.exp(-24))/(4*np.pi)**2

    pressure = composite(80)
    close(pressure, composite(128), 2.e-11)
    assert F(1, 4)+F(1, 16)+F(1, 24) == F(17, 48)
    assert 16*(4-F(4, 3)-4*F(17, 48)) == 20
    assert pressure > 20/(4*np.pi)**2
    print('ER51-53', panels, 'walk and winding sums, b_mod =', f'{pressure:.10f}')


def volume_cost():
    # At an arbitrarily deleted edge the joint row kernel is constant.
    row_patterns = 0
    for r in (2, 5, 17):
        n = 16*r
        q, s = F(n-r, n-1), 1+F(4*r, n)
        pair = float(s)*np.diag([r, float(q)])
        col = np.sqrt([1/n, 1-1/n])
        deleted = np.outer(col, col)
        for k in range(3, 7):
            for pattern in product(range(4), repeat=k):
                val = np.eye(2)
                count = 0
                for i in range(k):
                    count += pattern[i]&1
                    val = val@(deleted if pattern[i] or (pattern[(i+1)%k]&1) else pair)
                assert np.trace(val) <= float((s*r)**(k-count)*(1+q/r))*(1+2.e-12)
                row_patterns += 1
    budgets = 0
    for l, v, a, b in product((8, 16, 32, 64), (1, 9, 71, 803), range(-2, 3), range(-2, 3)):
        eps = F(1, l**7)
        residue = (v*a*eps-v*b*eps)/(F(8*v, l**4))
        assert abs(residue) <= F(l**4, 2)*eps
        budgets += 1
    print('ER54-57', row_patterns, 'arbitrary row deletions,', budgets, 'volume budgets')


def binary_strips(rng):
    r = 1/math.sqrt(2)
    c = r/(1+r*r)
    eta, xi = 1-(1-2*c)/4, math.sqrt(1-(1-2*c)/4)
    # The two-letter transfer in the nonorthogonal word coordinates d,u.
    pair = np.array([[1., c, c, 0.], [0.]*4, [0.]*4, [0., c, c, 1.]])
    pin = np.array([[1., r], [0., 0.]])
    erased = np.array([[0., 0.], [r, 1.]])
    # All 24 permutations of the four two-bit strings are affine.
    gates = 0
    for m in (1, 2):
        n = 2**m
        direct = np.zeros((n*n, n*n))
        for perm in permutations(range(n)):
            assert all(perm[a ^ b] == perm[a] ^ perm[b] ^ perm[0]
                       for a, b in product(range(n), repeat=2))
            mat = np.eye(n)[list(perm)]
            direct += np.kron(mat, mat)/math.factorial(n)
            gates += 1
        words = np.array(list(product((0, 1), repeat=m)))
        embedding = []
        for x in words:
            embedding.append(np.prod(np.where(x, 1., np.sqrt(2)*(
                words[:, None, :] == words[None, :, :])), axis=2).ravel()/n)
        emb = np.array(embedding).T
        close(direct@emb, emb@(np.eye(2) if m == 1 else pair))
        close(direct@direct, direct)

    def matching(m, key, delete=0):
        value = delta = np.ones((1, 1))
        i = 0
        while i < m:
            chosen = (key >> i) & 1
            kernel = pair if chosen else np.eye(2)
            mode = np.eye(2)
            if chosen:
                mode = np.zeros((4, 4))
                mode[0, 0] = 1.
                mode[1:, 1:] = 1/3
            if (delete >> i) & 1:
                kernel = np.kron(erased, erased) if chosen else erased
            value, delta = np.kron(value, kernel), np.kron(delta, mode)
            i += chosen+1
        return value, delta

    spectra = paths = defects = messages = 0
    for m in range(2, 9):
        n = 2**m
        key_counts = {}
        for coin in product((0, 1), repeat=m):
            key = sum((coin[i] and not coin[i+1]) << i for i in range(m-1))
            key_counts[key] = key_counts.get(key, 0)+1
        p = np.zeros((n, n))
        dual = np.zeros_like(p)
        for key, count in key_counts.items():
            g, d = matching(m, key)
            p += g*(count/n)
            dual += d*(count/n)
            paths += count
        words = np.array(list(product((0, 1), repeat=m)))
        walls = (words[:, 1:] != words[:, :-1]).sum(axis=1)
        aug = walls+words[:, 0]
        assert np.all(p.sum(0) <= xi**walls+1.e-12)
        assert not np.any((walls[:, None] > walls[None, :])&(p > 0))
        assert not np.any((aug[:, None] > aug[None, :])&(p > 0))
        pin0 = np.kron(pin, np.eye(n//2))
        gram = np.ones((1, 1))
        for _ in range(m):
            gram = np.kron(gram, np.array([[1., r], [r, 1.]]))
        ortho = np.linalg.cholesky(gram).T
        inverse = np.linalg.inv(ortho)
        for lam in (.01, .14, .51, .99):
            b = (1-lam)*np.eye(n)+lam*pin0
            s = b@p@b
            adj = ortho@s@inverse
            close(adj, adj.T)
            eig = np.linalg.eigvalsh(adj)
            close(eig[-1], 1.)
            rho = max(xi, 1-lam*(1-r))
            assert eig[0] >= -1.e-11 and eig[-2] <= rho+1.e-10
            for k in (1, 3, 17, 100, 511, 1333):
                assert sum(eig**k) <= 1+rho**k+2*((1+xi**k)**(m-1)-1)+1.e-10
                spectra += 1
        # Independent enumeration on F_2^M differences. A pin kills all
        # discrepancies with a one in the first position.
        for gap in (1, 4, 31, 77, 150, 241):
            step = pin0@np.linalg.matrix_power(p, gap)
            other = np.linalg.matrix_power(dual, gap)
            vec, vec2 = pin0[:, -1], 1.-words[:, 0].astype(float)
            for k in range(1, 13):
                count = n*(gram[-1]@vec)
                close(count, vec2.sum(), 1.e-9)
                assert count-1 <= n*(.5+eta**gap)**(k-1)+1.e-10
                vec, vec2 = step@vec, (other@vec2)*(1.-words[:, 0])
                messages += 1
        for key in key_counts:
            mask = int(rng.integers(n))
            g, _ = matching(m, key, mask)
            assert np.all(g.sum(0) <= 1.+1.e-12)
            assert not np.any((aug[:, None] > aug[None, :]+2*mask.bit_count())&(g > 0))
            defects += 1
    scales = 0
    for f, u, v in product((.15, .5, 1., 10.), (.01, .1, 1.), (.01, .2, 5.)):
        need = f/(f+min(u, v))
        gap = 1
        while .5+eta**gap >= 2**(-.5*(1+need)):
            gap *= 2
        rate = min(.1, 1/(2*f))
        while (1-rate)**gap*(-math.log2(.5+eta**gap)) <= need:
            rate /= 2
        gamma = (f*rate+min(1., rate*(1-rate)**gap*
                                  (-math.log2(.5+eta**gap))*(f+min(u, v))))/2
        assert rate*f < gamma < 1.
        assert gamma < rate*(1-rate)**gap*(-math.log2(.5+eta**gap))*(f+min(u, v))
        scales += 1
    print('ER58-67', gates, 'affine gates,', paths, 'proposal words,', spectra,
          'spectral bounds,', messages, 'pin counts,', defects,
          'deletion masks,', scales, 'collinear layouts')


def short_arms(rng):
    # Shared reflection planes mix two conditionally independent half circles.
    # Short walls and the base are one-sided, long walls involve both halves.
    words = np.array(list(product(range(2), repeat=4)))
    count = checks = 0
    for _ in range(35):
        d = rng.dirichlet(np.ones(6))
        raw = np.exp(rng.uniform(-9., 9., size=(6, len(words))))
        raw /= raw.sum(axis=1, keepdims=True)
        p2 = raw.T@(d[:, None]*raw)
        p = p2.reshape((2,)*8)
        a, c, b, e = [0, 1, 4, 5], [2, 6], [3], [7]
        j, t = info(p, a, c, b), info(p, a, c, e)
        short, top = info(p, [0], [2], b), info(p, [4], [6], e)
        gap = info(p, b, e)
        cross = info(p, a, c, b+e)
        both = info(p, b, e, a+c)
        tails = (info(p, a, c), info(p, b, e, a), info(p, b, e, c))
        close(cross, both+j+t+gap-sum(tails))
        # Integrate the half-circle factor separately, before forming the square.
        law = lambda f: (p*f).sum()
        for x in (-2., -.1, 0., .5, 1., 2.):
            event, mirror = short <= x, top <= x
            rate = law(event)
            cond = raw@np.broadcast_to(event, p.shape).reshape(16, 16)[:, 0]
            close(law(event & mirror), d@(cond*cond))
            assert law(event & mirror) >= rate*rate-1.e-11
            for v in (.25, 1., 2., 4.):
                b0 = x-2*v
                long = law(j <= b0)
                assert law((j <= b0)&~event) <= 2*math.exp(-v)
                diff = rate-long+2*math.exp(-v)
                assert law(event & (j > b0)) <= diff+1.e-11
                rhs = (2*(rate-long)+7*math.exp(-v)+law(both > .3)+law(gap > .4)
                       +law(cross <= 2*b0+.3+.4+3*v))
                assert rate**2 <= rhs+1.e-11
                checks += 1
        count += p.size
    print('ER12h-j', count, 'reflection atoms,', checks, 'short and long thresholds')


def main():
    rng = np.random.default_rng(20260213)
    finite_channels(rng)
    reflect(rng)
    integrals()
    group_trials(np.random.default_rng(2132026))
    group_force()
    short_arms(rng)
    single_transfer()
    closed_tables()
    projected_rings(rng)
    gauge(rng)
    smooth(rng)
    transfer_costs()
    scalar_green()
    scalar_transfers()
    bank_bounds()
    twisted_spectra()
    winding_pressure()
    volume_cost()
    binary_strips(rng)
    if '--lean' in sys.argv:
        lean()


if __name__ == '__main__':
    main()
