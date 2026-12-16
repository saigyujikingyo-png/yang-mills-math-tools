"""Offline finite examples for AC156. No data files or project imports."""
import os

for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"

from fractions import Fraction as Fr
from math import cosh, exp, lcm, log, pi, sinh, sqrt, tanh
import numpy as np


def verify(predicate, detail):
    if not predicate:
        raise AssertionError(detail)


def close(lhs, rhs, tol=2e-10):
    if not np.allclose(lhs, rhs, atol=tol, rtol=tol):
        raise AssertionError((np.max(np.abs(np.asarray(lhs) - rhs)), lhs, rhs))


def bound(lhs, rhs, tol=2e-10):
    verify(lhs <= rhs + tol * (1 + abs(rhs)), (lhs, rhs))


def tri(p, q):
    den = p + q
    return .5 * np.sum((p - q) ** 2 / np.where(den > 0, den, 1))


def var(p, f):
    return np.sum(p * (f - np.sum(p * f)) ** 2)


def q8():
    """Two loops on one vertex, Q8 cutdown, magnetic factor and Gauss average."""
    one = np.eye(4, dtype=int)
    g = np.vstack((one, -one))

    def mul(x, y):
        return np.r_[x[0] * y[0] - x[1:] @ y[1:],
                     x[0]*y[1:] + y[0]*x[1:] + np.cross(x[1:], y[1:])]

    def conj(x):
        return x * np.array((1, -1, -1, -1))

    idx = {tuple(v): i for i, v in enumerate(g)}
    action = []
    for x in g:
        p = [idx[tuple(mul(mul(x, y), conj(x)))] for y in g]
        action.append(np.eye(8)[p])
    pg = sum(np.kron(p, p) for p in action) / 8
    close(pg @ pg, pg)
    comm = np.array([mul(mul(x, y), mul(conj(x), conj(y)))[0]
                     for x in g for y in g])
    beta = 2.25
    m = np.exp(.5 * beta * (comm - 1))
    elec = np.exp(beta * (g @ g.T - 1))
    raw = np.kron(elec, elec)
    close(raw @ pg, pg @ raw)
    t = (m[:, None] * (raw @ pg)) * m[None, :]
    close(t, t.T)
    ev, vec = np.linalg.eigh(t)
    bound(0, ev.min())
    verify(t.min() > 0, "positive Q8 kernel")
    t /= ev[-1]
    return t, np.maximum(ev, 0) / ev[-1], vec


def toy():
    # Positive definite, all entries positive, square root with a negative entry.
    t = np.array([[1., .4, .002], [.4, 1., .43], [.002, .43, 1.]])
    lam, u = np.linalg.eigh(t)
    verify(lam[0] > 0 and ((u * np.sqrt(lam)) @ u.T).min() < -.01,
           "integer positivity does not imply fractional kernel positivity")
    return t / lam[-1], lam / lam[-1], u


def eval_kernel(u, spectrum):
    return (u * spectrum) @ u.T


def test_complex(data, scale):
    t, eig, u = data
    t = scale * t
    eig = scale * eig
    ell = .5 * (eig * eig - 1.)
    real_gen = .5 * (t @ t - np.eye(len(t)))
    close(real_gen, eval_kernel(u, ell))
    ncase, closest = 0, 0.
    for a, b, d in [(4, 9, 2), (6, 5, 3), (8, 8, 5), (9, 15, 4)]:
        f0 = np.linalg.matrix_power(t, a-d)
        hb = np.linalg.matrix_power(t, b)
        z0, z1 = np.sum(f0*f0), np.sum(hb*hb)

        def op(s):
            return eval_kernel(u, np.exp(s * ell))

        f = op(d) @ f0
        m = np.sum(f * hb)
        p = f * hb / m
        score = (real_gen @ f) / f
        mu = np.sum(p * score)
        spec = eig ** (a - d + b) * np.exp(d * ell)
        close(m, spec.sum())
        close(mu, np.sum(ell * spec) / m)
        sig2 = var(spec / m, ell)
        penalty = (log(z0*z1 / m**2) + 2*d*mu) / (2*d*d)
        bound(var(p, score), sig2 + penalty)
        if penalty > 1.e-7:
            closest = max(closest, (var(p, score)-sig2) / penalty)
        for theta in [.001, -.2, .8, 2., -3.]:
            c = sqrt(1+theta**2)
            pp, qq = 2*c/(1+c), 2/(1+c)
            old = None
            for s in np.linspace(0., d, 13):
                ft, ht = op(s*(1+1j*theta)) @ f0, op(c*(d-s)) @ hb
                verify(ht.min() > 0, "backward real kernel")
                new = np.sum(abs(ft)**pp * ht**qq, axis=0)
                if old is not None:
                    bound(np.max(new-old), 0., 2.e-9 * (1 + old.max()))
                old = new
            mc = np.sum((op(c*d) @ f0) * hb)
            bound(np.sum(abs(ft)*hb), mc**(1/c)*(z0*z1)**((1-1/c)/2))
            ncase += 1
        # Check the theta^2 coefficient via finite differences.
        th = 3.e-4
        coeff = (np.sum(abs(op(d*(1+1j*th)) @ f0)*hb)/m - 1) * 2/th**2
        close(coeff, d*d*(var(p, score)-sig2), 5.e-6)
    return ncase, closest


def test_pairwise():
    theta = np.r_[-100., -3., -.1, .001, .25, 1., 4., 15.]
    t, z = np.meshgrid(theta, np.linspace(-5, 5, 199))
    c = np.sqrt(1+t*t)
    p = 2*c/(1+c)
    a, b = np.exp(z), np.exp(-z)
    x, y = a**(p-1)*b, b**(p-1)*a
    bound(np.max(np.hypot(x+y, t*(x-y))/(a**p+b**p)), 1.)
    close(np.hypot(x+y, t*(x-y))/2, np.sqrt(1+c*c*np.sinh((2-p)*z)**2))
    return z.size


def test_smoothing(data):
    """Use (1-1/k)I+T/k. Compare smoothed laws and signed densities."""
    t, eig, u = data
    errors = []
    for k in (32, 128, 512, 2048):
        a, b, d = 5*k//8, 9*k//8, k//4
        lt = np.log1p((eig-1)/k)
        m = .5*k*np.expm1(2*lt)
        energy = -k*lt
        f = np.exp((a-d)*lt + (d/k)*m)
        f0 = np.exp(a*lt)
        h = np.exp(b*lt)
        hm = eval_kernel(u, h)
        z = (h*f0).sum()
        expected = var(h*f0/z, energy)
        vals = []
        signed = []
        for item in (f, f0):
            raw = eval_kernel(u, item)*hm
            prob = raw / raw.sum()
            val = eval_kernel(u, m*item)*hm/raw.sum()
            signed.append(val - prob*val.sum())
            vals.append(prob)
        err = [np.sum(abs(vals[0]-vals[1])),
               np.sum(abs(signed[0]-signed[1])),
               abs(np.dot(m, f*h)/(f*h).sum()+np.dot(energy, f0*h)/z),
               abs(var(f*h/(f*h).sum(), m)-expected)]
        errors.append(max(err))
        bound(k*max(err), 100)
    bound(errors[-1], errors[0]/30.)
    return errors


def test_bridge(data):
    """Two independently constructed opening ratios and conditional pushforwards."""
    t = data[0]
    t = .90*np.eye(len(t))+.1*t
    close(t, t.T)
    def k(j):
        return np.linalg.matrix_power(t, j)
    def z(j):
        return np.trace(k(j))
    def law(a, b):
        p = k(a)*k(b)/z(a+b)
        close(p.sum(), 1.)
        return p
    def channel(a, r, p):
        return k(a-2*r)*(k(r)@(p/k(a))@k(r))
    s, ell = 23, 24
    p0, p1 = law(s, s), law(s, s+ell)
    mixture = .5*(p0+p1)
    posterior = (p1-p0)/(p1+p0)
    d0 = tri(p0, p1)
    prod = 1.
    al = (s/2)*(k(s+2)/k(s)*z(2*s)/z(2*s+2)-1)
    clip = np.clip(al, -.001, .001)
    vs = var(p0, al)
    for r in range(1, ell//8+1):
        a, b = s-2*r, s+2*r
        q0, q1 = law(a, b), law(a, b+ell)
        for orig, goal in [(p0, q0), (p1, q1)]:
            close(channel(s, r, orig), goal)
        pred = (q1-q0)/(q1+q0)
        mixed = .5*(q1+q0)
        close(channel(a+2, 1, mixture*posterior), mixed*pred)
        theta = np.sum(channel(a+2, 1, mixture*posterior**2)-mixed*pred**2)
        theta /= np.sum(mixture*posterior**2)
        bound(0, theta)
        prod *= 1-theta
        close(d0*prod, tri(q0, q1))
        mixture, posterior = mixed, pred
        mu = z(2*s+2)/z(2*s)
        fs = (s/2)*(k(b+2)/k(b)/mu-1)
        gs = (s/2)*(k(a+2)/k(a)/mu-1)
        fc = channel(s, r, p0*clip)/q0
        close(channel(s, r, p0*al), q0*fs)
        close(np.sum(q0*fs*gs), vs)
        close(np.sum(q0*fc*gs), np.sum(p0*clip*al))
        bound(var(q0, fs), vs)
    return d0, prod


def zdata(e, x):
    lt = -x*e
    weights = np.exp(lt)
    return log(weights.sum()), np.dot(-e, weights)/weights.sum(), var(weights/weights.sum(), e)


def test_continuum(data):
    """For a positive continuous semigroup integrate AC31 in the true time variable."""
    _, lam, u = data
    nodes, weights = np.polynomial.legendre.leggauss(72)
    ratios = []
    for const in (.019, .33, 3., 8.):
        e = const*(1-lam)
        def kern(a, deriv=0):
            return eval_kernel(u, (-e)**deriv*np.exp(-a*e))
        def z(x):
            return zdata(e, x)[0]
        j = .5*(z(1)+z(32))-z(16.5)
        integral = proj = penalty = 0.
        for mid in [8.75, 24.25]:
            for x, wgt in zip(mid+7.75*nodes, weights*7.75):
                w = min(x-1, 32-x)
                a, b, d = x/2-w/64, x/2+w/64, w/8
                zx, mu, v = zdata(e, x)
                o, p = kern(a), kern(b)
                law = o*p/exp(zx)
                close(law.sum(), 1.)
                f, g = kern(b, 1)/p, kern(a, 1)/o
                close(np.sum(f*law), mu)
                close(np.sum(g*law), mu)
                close(np.sum((f-mu)*(g-mu)*law), v)
                q, bval = var(law, g), var(law, f)
                cost = (z(2*(a-d))+z(2*b)-2*zx+2*d*mu)/(2*d*d)
                bound(q, v+cost, 5.e-8)
                bound(v*v, bval*(v+cost))
                bound(bval, v)
                integral += w*wgt*v/2
                proj += w*wgt*bval/2
                penalty += w*wgt*cost/2
        cstar = 1 + 32*(log(1024/713)-5/16)
        close(integral, j)
        bound(penalty, (cstar-1)*j)
        bound(j, cstar*proj)
        ratios.append(proj/j)
    return ratios


def check_cell(p_r0, p_r1, p_00, p_01, masses):
    mi = masses[1]
    hi = sum(masses)
    d, d0 = tri(p_r0, p_r1), tri(p_00, p_01)
    bound(d, d0)
    bound(d0, min(1., masses[1]+masses[2]))
    bound(mi*mi, 81*max(hi, hi*hi)*d)
    if d0 > 1.e-12 and hi > 1.e-10:
        bound((mi/hi)**2/81, d/d0)
    return d0, d


def test_chords(data):
    _, lam, u = data
    n = 0
    for scale in (.03, .5, 1.7, 4.):
        e = (1-lam)*scale
        def k(t):
            return eval_kernel(u, np.exp(-t*e))
        def z(x):
            return zdata(e, x)
        for h in (.01, .04, .1):
            for x in (.98, 1., 1.7, 7., 13., 29.):
                def law(r, j):
                    a, b = x/2-2*r, x/2+2*r+j*h
                    raw = k(a)*k(b)
                    close(raw.sum(), exp(z(x+j*h)[0]))
                    return raw / raw.sum()
                masses = h*np.diff([z(x+j*h)[1] for j in range(-1, 4)])
                bound(h*h*max(z(x)[2], z(x+h)[2]), 4*max(sum(masses), sum(masses)**2))
                check_cell(law(h/8, 0), law(h/8, 1), law(0, 0), law(0, 1), masses)
                n += 1
    return n


def test_spike():
    """D huge identical roots at E=log(D)/x*. Use diagonal/off-diagonal masses."""
    L = 7
    h = 1/(4*L)
    rows = []
    for x, frac, bits in [(1., 0., 8192), (1., .5, 8192), (16.5, .13, 16384),
                          (1., .5, 100), (7., .5, 4096)]:
        xstar = x+h*frac
        ld = bits*log(2.)
        e = ld/xstar
        def occ(t):
            return exp(-np.logaddexp(0., e*(t-xstar)))
        def law(r, j):
            a, b = x/2-2*r, x/2+2*r+j*h
            logp = np.logaddexp(0., ld-a*e)+np.logaddexp(0., ld-b*e)
            logp -= np.logaddexp(0., ld) + np.logaddexp(0., ld-(a+b)*e)
            logq = ld+np.log(-np.expm1(-a*e))+np.log(-np.expm1(-b*e))
            logq -= np.logaddexp(0., ld) + np.logaddexp(0., ld-(a+b)*e)
            out = np.exp([logp, logq])
            close(out.sum(), 1.)
            return out
        masses = -h*e*np.diff([occ(x+j*h) for j in range(-1, 4)])
        d0, d = check_cell(law(h/8, 0), law(h/8, 1), law(0, 0), law(0, 1), masses)
        v_ends = max(e*e*occ(t)*(1-occ(t)) for t in (x, x+h))
        bound(h*h*v_ends, 4*max(sum(masses), sum(masses)**2))
        if x == 1 and frac == .5 and bits == 8192:
            verify(v_ends < 1.e-25 and d > .999, (v_ends, d))
        rows.append((masses[1], v_ends, d0, d))
    return rows


def test_grid():
    n = 0
    for L in (3, 6, 9, 15):
        h = 1/(4*L)
        ii = np.arange(-L, 125*L)
        core = (ii >= 0) & (ii < 124*L)
        dist = np.maximum(0, np.maximum(-ii, ii-(124*L-1)))
        x = 1+ii*h
        for p in (.5, .8, .12):
            w = p**dist
            R = 1+2/p+1/p**2
            for c in (.75, 1., 1.15, 8., 16.5, 32., 32.25):
                for width in (h/100, h, 6*h, 1., 100.):
                    # A continuous bump of compact size with positive tails.
                    masses = h*(np.arctan((x+h-c)/width)-np.arctan((x-c)/width))
                    H = np.convolve(masses, np.ones(4), mode="valid")
                    valid = slice(1, -2)
                    bound(np.dot(w[valid], H), R*np.dot(w, masses))
                    best = np.argmax(w*masses)
                    bound(31*L*masses[core].sum(), 3844*L*L*w[best]*masses[best])
                    if best == 0 or best >= len(w)-2:
                        bound(w[best], p**(L-1))
                    else:
                        bound(H[best-1], R*masses[best])
                    good = H <= 2*R*masses[valid]
                    bound(np.dot(w, masses), 2*masses[valid][good].sum() +
                          2*p**(L-1)*masses.sum())
                    n += 1
    return n


def test_three_times(data):
    """AC25a-c, including the complementary long bridge in row 2."""
    _, eig, u = data
    count = 0
    for k in (16, 32, 64):
        a, b = k//2, 16*k
        t = k//4
        for speed in (.25, 1., 4.):
            lt = np.log1p(speed*(eig-1)/k)
            def K(m):
                return eval_kernel(u, np.exp(m*lt))
            def z(m):
                return log(np.exp(m*lt).sum())
            def P(i, j):
                return K(i)*K(j)/exp(z(i+j))
            final = []
            for common, l, r in ((a+t, a-t, b-t), (b+t, a-t, b-t)):
                init = [P(common, x) for x in (l, r)]
                end = [P(common-t, x+t) for x in (l, r)]
                step = K(t//2)
                for p, q in zip(init, end):
                    close(K(common-t)*(step @ (p/K(common)) @ step), q)
                bound(tri(*end), tri(*init))
                final.extend(end)
            p, m, w, q = final
            close(m, w)
            j = .5*(z(k)+z(32*k))-z(33*k//2)
            close(np.sum(np.sqrt(p*q)), exp(-j))
            bound((1-exp(-j))*max(.5, (3-exp(j))*.5), tri(p, m)+tri(w, q))
            close(m, exp(j)*np.sqrt(p*q))
            lhs = ((p-m)**2/(p+m)+(q-m)**2/(q+m))
            rhs = (np.sqrt(p)-np.sqrt(q))**2*(3-exp(j))*.5
            bound(np.max(rhs-lhs), 0.)
            count += 1
    return count


def test_cross_ratio(data):
    t, eg, u = data
    # Bare powers, not powers inferred from one half-circle density.
    n = 0
    for rate in (.05, .8):
        a = (1-rate)*np.eye(len(t))+rate*t
        def kern(s):
            return np.linalg.matrix_power(a, s)
        def z(s):
            return log(np.trace(kern(s)))
        for k in (16, 32, 64):
            for a0 in (2, k//4, k//2):
                a1, b0, b1 = 2*a0, k-a0, 32*k-2*a0
                p = [kern(i)*kern(j)/exp(z(i+j)) for i, j in
                     ((a0, b0), (a1, b0), (a0, b1), (a1, b1))]
                c = z(k)+z(32*k)-z(k+a0)-z(32*k-a0)
                j = .5*(z(k)+z(32*k))-z(33*k//2)
                bound(4*a0/(31*k)*j, c)
                bound(c, 2*j)
                base = p[0]
                # The first endpoint plays the role of the entire prefix.
                sig = [-1, 1, 1, -1]
                l0, l1 = 0., 0.
                for sgn, prob in zip(sig, p):
                    prefix = prob.sum(axis=1, keepdims=True)
                    l0 += sgn*np.log(prefix)
                    l1 += sgn*np.log(prob/prefix)
                    for tau in (1/1024, .5):
                        rhs = np.sum(base*(base/prob)**tau)
                        basepref = base.sum(axis=1, keepdims=True)
                        bound(np.sum(basepref*(basepref/prefix)**tau), rhs)
                close(l0+l1, c)
                close(np.sum(base*l0)+np.sum(base*l1), c)
                # AC45. Independent posterior draw with the first label retained.
                mixture = sum(p) / 4
                q00, q10, q01, q11 = [prob/(4*mixture) for prob in p]
                pos = 2*np.sum(mixture*q10*q01)
                neg = 2*np.sum(mixture*q00*q11)
                close((pos-neg)/(pos+neg), tanh(c/2))
                bound(.25*np.sum(np.sqrt(base*p[3]))**2, pos+neg)
                # Positive three-step path, used with every partial doubling.
                for start, end in ((a0, a1), (b0, b1)):
                    loops = 0
                    while start < end:
                        nxt = min(2*start, end)
                        delta = (nxt-start)//2
                        left = (start-delta)//2
                        right = start-delta-left
                        diag = np.outer(np.diag(kern(2*left)), np.diag(kern(2*right)))
                        bound(np.max(kern(start)**3 - kern(nxt)*diag), 0.)
                        start = nxt
                        loops += 1
                    verify(loops <= 6, "at most six doublings")
                n += 1
    return n


def test_paths(data):
    t, _, _ = data
    n = len(t)
    count = 0
    for alpha in (.37, 1., 1.09):
        op = alpha*t
        for tilt in (.5, 1., 4.):
            f = np.exp(tilt*np.cos(.31*np.arange(n)))
            g = np.exp(tilt*np.sin(.47*np.arange(n)))
            norm = np.linalg.norm(f)*np.linalg.norm(g)
            for m in (1, 2, 5, 9, 14):
                fronts = [f]
                backs = [g]
                for j in range(m+2):
                    fronts.append(op @ fronts[-1])
                    backs.append(op @ backs[-1])
                mass = f @ backs[m]
                ratio = (f @ backs[m+2])/mass
                prev, first = None, None
                for i in range(m+1):
                    fi, gi = fronts[i], backs[m-i]
                    rho = fi*gi/mass
                    close(rho.sum(), 1.)
                    ri = rho @ np.log(fi/gi)
                    if i:
                        old, other = fronts[i-1], backs[m-i+1]
                        joint = (old[:, None]*op*gi[None, :])/mass
                        close(joint.sum(axis=0), rho)
                        z = np.outer(other/old, fi/gi)
                        close(np.sum(joint*z), ratio)
                        close(np.sum(joint*np.log(z)), ri-prev)
                        bound(ri-prev, log(ratio))
                    else:
                        first = ri
                    prev = ri
                bound(2*log(mass/norm), prev-first)
                bound(log(mass/norm)/m, log((f@backs[m+2])/norm)/(m+2))
                count += 1
    return count


def test_true_logs(data):
    """Approximate AC47-51 for increasingly many lattice steps."""
    _, eig, u = data
    logerrors = []
    for k in (64, 256, 1024, 4096):
        lam = np.log1p((eig-1)/k)
        def K(m):
            return eval_kernel(u, np.exp(m*lam))
        def z(m):
            return log(np.exp(m*lam).sum())
        a, b, d = 3*k//4, 7*k//4, k//4
        f, g = K(a), K(b)
        p = f*g / np.exp(z(a+b))
        ca = 2*(a//8)
        diag = np.diag(K(ca))
        D = np.sqrt(np.outer(diag, diag))
        y, yp = f/D, K(a+2)/D
        m = a//2
        bound(np.max(np.log(y)*2/m - np.log(yp/y)), 0.)
        for loss in range(0, a//8+1, 2):
            bound(np.max(np.log(K(a-loss)/D) - np.log(y)*m/(m+loss)), 0.)
        bound(np.max(y*np.abs(k*np.log(yp/y))**4), 1.e5)
        la = .5*k*np.log(K(a+2)/f)
        lb = .5*k*np.log(K(b+2)/g)
        a_raw = .5*k*(K(a+2)/f-1)
        err = np.linalg.norm(f*(la-a_raw))
        bound(err*k, 1.e3)
        mu = -k*lam
        w = np.exp((a+b)*lam-z(a+b))
        v = var(w, mu)
        cov = np.sum(p*la*lb)-np.sum(p*la)*np.sum(p*lb)
        cost = (z(2*(a-d))+z(2*b)-2*z(a+b)-2*d/k*np.dot(mu, w))/(2*(d/k)**2)
        bound(var(p, la), v+cost+4/k)
        logerrors.append(max(err, abs(v-cov), abs(np.sum(p*la)+w@mu)))
    bound(logerrors[-1], logerrors[0]/20)
    return logerrors


def test_shared_strip(data):
    """AC51a. Recover the same local bridge observable in both circles."""
    t, eig, u = data
    errors = []
    for k in (64, 256, 1024, 4096):
        lt = np.log1p((eig-1)/k)
        def K(j):
            return eval_kernel(u, np.exp(j*lt))
        def z(j):
            return log(np.exp(j*lt).sum())
        def zp(j):
            return k*lt @ np.exp(j*lt-z(j))
        slope = zp(32*k)-zp(k)
        J = .5*(z(32*k)+z(k))-z(33*k//2)
        bound(4*J/31, slope)
        one = np.eye(len(t))+(t-np.eye(len(t)))/k
        ratio = np.linalg.matrix_power(one, 3)/one
        err = 0.
        for un in (1, 2, 4):
            a = k//(4*un)
            i = a//2
            f = K(a)
            local = K(i) @ (one*ratio) @ K(a-i-1)
            close(local, K(a+2))
            energy = .5*k/un*np.log(K(a+2)/f)
            v = 0.
            for total, sign in ((k, -1), (32*k, 1)):
                p = f*K(total-a)/exp(z(total))
                close(np.sum(p), 1.)
                v += un*sign*np.sum(p*energy)
            err = max(err, abs(slope-v))
        errors.append(err)
    bound(errors[-1], errors[0]/20)
    return errors


def test_split(data):
    """AC52-53 with the four laws normalized separately in each cell."""
    _, eig, u = data
    checks = 0
    for exponent in range(1, 15):
        alpha, r = Fr(1, 2**exponent), Fr(15, 8)
        delta = (r-1)*alpha
        num = 6 if alpha <= Fr(1, 4) else 7
        a = [alpha, alpha+delta]
        b = [1-alpha+(r**j-1)*(31-delta)/(r**num-1) for j in range(num+1)]
        verify(b[0]+a[0] == 1 and b[-1]+a[-1] == 32, "whole-time endpoints")
        verify(all(x < y <= r*x for x, y in zip(b, b[1:])), "arc step")
        k = 32*lcm(*(v.denominator for v in a+b))
        verify(all(v*k % 32 == 0 for v in a+b), "alignment")
        lt = float(k)*np.log1p(1.4*(eig-1)/float(k))
        def kernel(t):
            return eval_kernel(u, np.exp(float(t)*lt))
        def z(t):
            return log(np.exp(float(t)*lt).sum())
        coeff = 0.
        for j in range(num):
            pack = [kernel(r)*kernel(s)/exp(z(r+s))
                    for r in a for s in (b[j], b[j+1])]
            ref = pack[0]
            terms = np.log((pack[1]*pack[2])/(pack[0]*pack[3]))
            close(terms, terms[0, 0])
            coeff += np.sum(ref*terms)
            for p in pack:
                p1, r1 = p.sum(axis=1), ref.sum(axis=1)
                tau = 15/14
                bound(np.sum(r1*(r1/p1)**tau), np.sum(ref*(ref/p)**tau))
            for x, y in ((a[0], a[1]), (b[j], b[j+1])):
                eta = float(16*(y-x)/(15*x))
                bound(eta, 14/15)
                dx = np.diag(kernel(x/16))
                rhs = (1+eta)*np.log(kernel(x))-.5*eta*np.log(np.outer(dx, dx))
                bound(np.max(rhs-np.log(kernel(y))), 0.)
            checks += 1
        close(coeff, z(1)+z(32)-z(1+delta)-z(32-delta))
    return checks


def test_osc():
    n = 0
    for s in (.15, .5, 1., 5., 12.):
        for e in (.01, .3, 1.3):
            for alpha in (.009, .1, .24, .4):
                r = s*alpha
                a, b = s-2*r, s+2*r
                # Independent even/odd coordinates for a split circle.
                vp = 1/(e*(tanh(e*a/2)+tanh(e*b/2)))
                vm = 1/(e*(1/tanh(e*a/2)+1/tanh(e*b/2)))
                def centered(t):
                    return np.array([-e*e*vp/(4*cosh(t*e/2)**2),
                                      e*e*vm/(4*sinh(t*e/2)**2)])
                f, g = centered(b), centered(a)
                v = (e/(2*sinh(e*s)))**2
                close(2*f@g, v)
                ratio = .5*((cosh(e*a/2)/cosh(e*b/2))**2+
                            (sinh(e*a/2)/sinh(e*b/2))**2)
                close((2*f@f)/v, ratio)
                d = a/3
                def z(x):
                    return -log(-np.expm1(-e*x))
                mu = -e/np.expm1(2*e*s)
                C = (z(2*(a-d))+z(2*b)-2*z(2*s)+2*d*mu)/(2*d*d)
                bound(2*g@g, v+C)
                n += 1
    for w in (pi, pi/2, .1, 1.e-6):
        jpair = log((-np.expm1(-16.5*w))**2/((-np.expm1(-w))*(-np.expm1(-32*w))))
        verify(jpair > 0, "oscillator curvature")
    close(jpair, log(33**2/128), 1e-9)
    return n


def main():
    q, a = q8(), toy()
    print("AC9 phase pairs", test_pairwise())
    for name, data in (("Q8", q), ("positive 3-state", a)):
        sc = [test_complex(data, m) for m in (.84, 1., 1.08)]
        print(name, "AC8-11 cases", sum(x for x, _ in sc),
              "largest (q-v)/positive penalty", "%.5g" % max(y for _, y in sc))
        print("AC13 errors", ["%.4g" % x for x in test_smoothing(data)])
        print("AC3,7,27,29 initial D and product", ["%.6g" % x for x in test_bridge(data)])
        print("AC31 integrated projection/J", ["%.6g" % x for x in test_continuum(data)])
        print("AC25a-c three circles", test_three_times(data))
        print("AC18-20 cells", test_chords(data), "AC41-45 tests", test_cross_ratio(data))
        print("AC46 path tests", test_paths(data), "AC47-51 errors",
              ["%.4g" % x for x in test_true_logs(data)])
        print("AC51a shared strip errors", ["%.4g" % x for x in test_shared_strip(data)])
    print("AC52-53 telescoping cells", test_split(a))
    print("AC17-20 narrow peak (mass, endpoints v, D0, D*)",
          [["%.4g" % x for x in row] for row in test_spike()])
    print("AC21-24 grids", test_grid(), "oscillators", test_osc())
    print("C*", 1+32*(log(1024/713)-5/16), "1/6561", 1/6561)
    print("All finite tests passed.")


if __name__ == "__main__":
    main()
