"""Offline SM161 checks. No production sampling and no files written."""

import os

for variable in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[variable] = "1"

from fractions import Fraction
from math import ceil, comb, cos, exp, expm1, log, log1p, pi, sin, sqrt, tanh

import numpy as np


def verify(condition, detail):
    if not condition:
        raise AssertionError(detail)


def close(a, b, tol=2e-10):
    if not np.allclose(a, b, rtol=tol, atol=tol):
        raise AssertionError((np.max(np.abs(a - b)), np.shape(a), np.shape(b)))


def bound(a, b, tol=2e-10):
    verify(a <= b + tol * (1. + abs(b)), (a, b))


def exponents_and_weights():
    f = Fraction
    bound(f(7, 400) + f(1, 64) - f(31, 832), -f(3, 800), 0)
    verify(f(12, 400) - f(1, 30) == -f(1, 300), "RP37")
    for k in (1., 0.1, 0.001, 1.e-6):
        # RP42. z never vanishes, even the d,d entries have a common z^6.
        def d(i, j):
            return 4 * k ** 6 + k ** (i+j-2)

        values = [8*k**6 / d(i, j) for i, j in ((2, 2), (2, 64), (64, 64))]
        dj = values[0] + values[2] - 2*values[1]
        dx = 4/3 - 8*k**6 / d(4, 4)
        close(dx, -4/15)
    close(dj, -2.)
    print("RP4,37 exponents and RP42 limits", round(dj, 8), round(dx, 8))


def q8_graph(beta):
    # Two vertices with three parallel links. A face compares two links.
    # The left and right gauge actions have 28 orbits on 8^3 triples.
    eye = np.eye(4, dtype=int)
    g = np.vstack((eye, -eye))
    idx = {tuple(x): i for i, x in enumerate(g)}

    def mul(x, y):
        return idx[tuple(np.r_[x[0]*y[0] - x[1:] @ y[1:],
                               x[0]*y[1:] + y[0]*x[1:] + np.cross(x[1:], y[1:])])]

    table = np.array([[mul(x, y) for y in g] for x in g])
    inv = np.array([idx[tuple(x * [1, -1, -1, -1])] for x in g])
    actions = np.array([table[table[i, :], inv[j]] for i in range(8) for j in range(8)])
    verify(np.any(table.T != table), "noncommuting test group")
    triples = np.indices((8, 8, 8)).reshape(3, -1).T
    canonical = np.min(actions[:, triples] @ [64, 8, 1], axis=0)
    rep, which, count = np.unique(canonical, return_inverse=True, return_counts=True)
    verify(len(rep) == 28, count)
    lift = np.eye(len(rep))[which] / np.sqrt(count)
    close(lift.T @ lift, np.eye(len(rep)))
    orbits = triples[rep]
    rooted = table[inv[orbits[:, 0], None], orbits]
    verify(np.all(rooted[:, 0] == 0), "tree gauge")
    x = g[rooted]
    hx = g[actions[:, rooted]].transpose(1, 0, 2, 3)
    h1 = g[actions[:, np.zeros(3, dtype=int)]]
    # Magnetic coupling beta/8 keeps several roots visible on this tiny graph.
    # Both factors are represented in the orthonormal orbit basis.
    magnetic = 3 - np.sum(x * np.roll(x, 1, axis=1), axis=(1, 2))
    v = np.exp(-0.5*(beta/8)*magnetic)
    masses = v * np.sqrt(count / len(triples))
    single = np.exp(-beta * (1 - g @ g.T))
    raw = np.kron(np.kron(single, single), single)
    trans = (v[:, None] * (lift.T @ raw @ lift) * v[None, :]) / len(triples)
    close(trans, trans.T)
    values = np.linalg.eigvalsh(trans)
    verify(values[0] > 0 and trans.min() > 0, "strict transfer")
    scale = values[-1]
    trans = trans / scale
    # The two terms entering the group-integrated Gram matrix of SM6.
    elec = 3 - np.einsum("ief,jgef->ijg", x, hx)
    flat = 3 - h1[:, :, 0].sum(axis=1)
    vm = np.outer(masses, masses) / scale

    def coincident(r, l, rp, lp):
        w = np.exp(-r*r*elec - l*l*flat)
        wdot = w * (-2*r*rp*elec - 2*l*lp*flat)
        return vm * w.mean(axis=2), vm * wdot.mean(axis=2)

    close(coincident(sqrt(beta), 0., 0., 0.)[0], trans)
    # Four different fixed midpoint observations. The Gaussian factors
    # exp(-|z|^2) and exp(-|w|^2) are independent of the path parameter.
    data = np.arange(48).reshape(4, 3, 4)
    z = 0.47 * np.cos(0.7*data + .1)
    w = 0.37 * np.sin(1.2*data + .4)
    ox = np.einsum("igef,zef->izg", hx, z)
    oi = np.einsum("gef,zef->zg", h1, w)

    def feature(r, l, rp, lp):
        weight = np.exp(2*r*ox + 2*l*oi - 3*(r*r+l*l))
        score = 2*rp*(ox-3*r) + 2*lp*(oi-3*l)
        return (masses[:, None] * weight.mean(axis=2),
                masses[:, None] * (weight*score).mean(axis=2))

    return trans, coincident, feature


def power(t, i):
    return np.linalg.matrix_power(t, i)


def switches(a, d, name):
    # SM4, SM15, SM16. The entries are ordered x1,x2,y1,y2.
    p = np.trace(a@a) * np.trace(d@d)
    qcap = np.trace(a@d)**2
    r = np.trace((a@a)@(d@d))
    total = p + qcap + 2*r
    f1 = a[:, None, :, None] * d[None, :, None, :]
    f2 = f1.swapaxes(2, 3)
    f3 = f1.swapaxes(0, 1)
    f4 = f3.swapaxes(2, 3)
    fs = (f1, f2, f3, f4)
    matrix = np.array([[np.sum(x*y) for y in fs] for x in fs])
    close(matrix, np.array([[p, r, r, qcap], [r, p, qcap, r],
                            [r, qcap, p, r], [qcap, r, r, p]]))
    lp, lm = f1 + f4, f2 + f3
    s = lp + lm
    alpha = lp/s
    rho = lm/s
    delta = np.log(f1/f4)
    eta = np.log(f2/f3)
    t1, t2 = np.tanh(delta/2), np.tanh(eta/2)
    b1 = (f1 + f2 - f3 - f4)/s
    b2 = (f1 + f3 - f2 - f4)/s
    close(b1, alpha*t1 + rho*t2)
    close(b2, alpha*t1 - rho*t2)
    w = ((f1-f4)**2 + (f2-f3)**2)/(lp*lm)
    close(w, alpha*t1**2/rho + rho*t2**2/alpha)
    ell = (p-qcap)/r
    close(np.sum(f1*f2*w)/r, ell)
    nu = s*s/(4*total)
    close(nu.sum(), 1.)
    for diff in (b1, b2):
        close(np.sum(nu*diff**2), (p-qcap)/total)
    q = np.sum(nu*alpha*rho)
    close(q, r/total)
    close(np.sum(nu*b1**2)/q, ell)
    h = alpha**2 * np.minimum(1, delta**2/4) + rho**2 * np.minimum(1, eta**2/4)
    clipped = np.sum(nu*h)/q
    bound(ell, clipped)
    bound(clipped, ell/tanh(1)**2)
    print(name, "states", len(a), "L", round(ell, 9), "q", round(q, 9))
    return ell


def ordinary_posteriors(a, d, spectral=None):
    # SM32–37. All integrals use the two independently prescribed circles.
    a, d = a / np.linalg.norm(a), d / np.linalg.norm(d)
    f = a[:, None, :, None] * d[None, :, None, :]
    f2 = f.swapaxes(2, 3)
    f4 = f2.swapaxes(0, 1)
    p = f*f
    close(p.sum(), 1.)
    m4 = np.sum(p * ((p - f4*f4)/(p + f4*f4))**2)
    d2 = np.sum(p * (2*f*f2 / (p+f2*f2))**2)
    h = np.sum(f*f2)
    q = np.sum(f*f4)
    close(h, np.trace(a@a@d@d))
    close(q, np.trace(a@d)**2)
    bound(1-q, m4)
    bound(m4, 2*(1-q))
    bound(h*h, d2)
    bound(d2, h)
    bound((1-q)/h, m4/d2)
    pa, pd = np.diag(a@a), np.diag(d@d)
    masses = np.outer(pa, pd)
    affinity = (a @ d) / np.sqrt(masses)
    b = a / np.sqrt(masses)
    close(np.sum(masses*b*b), 1.)
    close(np.sum(masses*affinity**2), h)
    bound(np.sum(masses*affinity**4), d2)
    # Verify the conditional cosh identity for every pair of left slices.
    y1 = np.log(a[:, None, :]/d[None, :, :])
    yprob = a[:, None, :] * d[None, :, :] / (a @ d)[:, :, None]
    term = (yprob[:, :, :, None]*yprob[:, :, None, :]
            / np.cosh(y1[:, :, :, None]-y1[:, :, None, :]))
    via_cosh = affinity**2 * np.sum(term, axis=(2, 3))
    direct = np.sum(2*p*f2**2/(p+f2**2), axis=(2, 3)) / masses
    close(via_cosh, direct)
    close(np.sum(masses*direct), d2)
    bound(h / (8*np.cosh(1.)*(1+log(32/h))), d2)
    if spectral is not None:
        k1, k2, k165, k17, k32, k33 = spectral
        j = 0.5*log(k1*k32/k165**2)
        r = k2/k1
        bound(np.sum(masses*b), 1/sqrt(k1))
        close(np.sum(masses*b*affinity), k17/(k1*sqrt(k32)))
        bound(r*r*exp(-4*j), k17**4/(k1**2*k32*k33))
        bound(k17**4/(k1**2*k32*k33), d2/h)
        bound(m4/d2, 2*exp(4*j)/r**2 * (1-q)/h)
        print("SM32–37 T*", "%.8g" % (m4/d2), "D2/H", "%.8g" % (d2/h))


def short_pair(a):
    # SM40–48, converted to Euclidean coordinates by multiplying by sqrt(pi).
    a = a / np.linalg.norm(a)
    wop = a @ a.T
    pi0 = np.diag(wop)
    roots = np.maximum(np.linalg.eigvalsh(wop), 0.)
    close(roots.sum(), 1.)
    scale = np.sqrt(np.outer(pi0, pi0))
    w = wop/scale
    bound(0., w.min())
    bound(w.max(), 1.)
    g = np.minimum(1., w*w)
    gop = g*scale
    eop = wop-gop
    ell = g @ pi0
    h = pi0 @ ell
    close(h, roots @ roots)
    d = pi0 @ (g*(1-g)) @ pi0
    s2 = pi0 @ ((ell-h)**2)
    xi = d/h**2 + s2/h**3
    v = (roots @ (roots/h-1)**2)/h
    close(v, (np.trace(power(wop, 3))-h**2)/h**3)
    factor = np.minimum(1., h/ell)
    cop = np.outer(factor, factor)*gop
    rop = wop-cop
    theta = np.linalg.norm(rop@rop)**2 / h**4
    bound(np.linalg.norm(cop, 2), h)
    bound(np.linalg.norm(gop-cop)**2, 4*s2/h)
    bound(np.linalg.norm(gop, 2), h+2*sqrt(s2/h))
    gap = (g*(1-w)) @ pi0
    bound(np.trace(gop@gop@eop), 4*pi0 @ (gap*ell))
    bound(pi0 @ (gap*ell), 2*h*d+s2)
    bound(v, 27*xi+7*xi**1.5)
    bound(roots[-1]/h-1, theta**.25)
    bound(theta**.25, 3*sqrt(xi))
    y = roots/h
    deviation = (roots @ (y**31))/(roots @ (y**15.5))**2 - 1
    bound(deviation, 15.5**2*(1+sqrt(v))**29*h*v)
    return xi, theta, v


def split_tables():
    runs = 0
    for n in (4, 8, 12, 32, 64, 128):
        classes = np.r_[np.ones(n//2), -np.ones(n//2)]
        lam = (1+classes/sqrt(n))/n
        xi, theta, v = short_pair(np.diag(np.sqrt(lam)))
        close(xi, (1-1/n)/(1+1/n)**3)
        close(v, xi)
        bound(n*theta, 8.)
        for z in (.21, .44, .7, .95):
            lam = np.r_[1., np.full(n-1, z)]
            xi, theta, v = short_pair(np.diag(np.sqrt(lam)))
            close(xi, v)
            bound(lam.sum()/(lam @ lam)-1, theta**.25)
            # Strictly positive definite with strictly positive entries.
            for e in (.000001, .001, .1):
                short_pair(np.diag(np.sqrt(lam)) + e/n)
                runs += 1
    for n in (3, 7, 13, 51):
        x = np.arange(n, dtype=float)
        for width in (.5, 1., 4., n/3, n, n**2):
            a = np.exp(-((x[:, None]-x[None, :])/width)**2)
            short_pair(a)
            runs += 1
    print("SM40–48 split diagonal families and other positive kernels", runs)


def path_checks(beta):
    t, kernel, feature = q8_graph(beta)
    a, d = 2, 64
    ta, td = power(t, a-1), power(t, d-1)
    z4, z128, z66, z132 = [np.trace(power(t, n)) for n in (4, 128, 66, 132)]
    ell = switches(power(t, a), power(t, d), "Q8 ordinary")
    close(ell, (z4*z128-z66**2)/z132)
    ordinary_posteriors(power(t, a), power(t, d),
                        [z4, np.trace(power(t, 8)), z66,
                         np.trace(power(t, 68)), z128, z132])
    ordinary_posteriors(power(t, a), power(t, a))
    short_pair(power(t, a))
    b0 = beta**(1/12)

    def params(leg, v):
        if leg == 0:
            r, l = sqrt(b0)*sin(v), sqrt(b0)*cos(v)
            return r, l, l, -r
        r = exp(.5*v)
        return r, 0., .5*r, 0.

    def at(leg, v):
        args = params(leg, v)
        c, cp = kernel(*args)
        close(c, c.T)
        bound(0., np.linalg.eigvalsh(c)[0])
        u, up = feature(*args)
        values = []
        for mid in (ta, td):
            k = u.T @ mid @ u
            kp = up.T @ mid @ u + u.T @ mid @ up
            values.append((k, kp/k))
        # Differentiating the Gram table on the full two-cut geometries.
        def ld(i, j):
            z = np.trace(i @ c @ j @ c)
            return np.trace(i @ cp @ j @ c + i @ c @ j @ cp) / z

        response = ld(ta, ta) + ld(td, td) - 2*ld(ta, td)
        return values[0][0], values[1][0], values[0][1]-values[1][1], response

    endpoint = at(1, log(beta))
    start = at(0, 0.)
    close(start[0]/start[1], start[0][0, 0]/start[1][0, 0])
    for j in range(2):
        close(at(0, pi/2)[j], at(1, log(b0))[j])
    f, g = at(0, .51)[:2]
    commutator = np.linalg.norm(f@g-g@f)/(np.linalg.norm(f)*np.linalg.norm(g))
    verify(commutator > 1.e-6, ("intermediate matrices commute", commutator))
    switches(f, g, "Q8 four fixed midpoint values")
    ordinary_posteriors(f, g)
    nodes, weights = np.polynomial.legendre.leggauss(48)
    score, response = np.zeros((4, 4)), 0.
    for leg, (l, r) in enumerate(((0., pi/2), (log(b0), log(beta)))):
        for x, mass in zip(nodes, weights):
            item = at(leg, .5*(l+r)+.5*(r-l)*x)
            score += .5*(r-l)*mass*item[2]
            response += .5*(r-l)*mass*item[3]
    close(response, log(z4*z128/z66**2))
    logratio = np.log(endpoint[0]/endpoint[1])
    close(score-score[0, 0], logratio-logratio[0, 0])
    verify(np.ptp(logratio) > 1.e-6, "nonzero conditional contrast")
    print("SM6–10 beta", beta, "2J", round(response, 9),
          "max error", "%.2g" % np.max(np.abs(score-score[0, 0]-logratio+logratio[0, 0])))


def spectra():
    # Check SM11–13 and SM19–23 with explicit C0 under X<=C0 (n+1).
    runs = 0
    for n in (1, 2, 5, 12, 24, 80, 257):
        for z in (.006, .11, .4, .75, .999, 1.):
            for tail in (0., .13, .95, 1.):
                p = np.array([1., z, tail, z*tail])
                count = np.array([1, n+1, n//2, 5])

                def k(t):
                    return (p**t) @ count

                def x(t):
                    return k(t)**2/k(2*t)

                j = .5*log(k(1)*k(32)/k(16.5)**2)
                jp = .5*log(k(1)*k(3)/k(2)**2)
                bound(jp, j)
                r, r32 = k(2)/k(1), k(33)/k(32)
                u = 1-r
                ell = max(0., (k(1)*k(32)-k(16.5)**2)/k(33))
                gram = sum(count[i]*count[h]*p[i]*p[h]*(p[i]**15.5-p[h]**15.5)**2
                           for i in range(len(p)) for h in range(i))
                close(ell, gram/k(33))
                close(ell, -x(1)*r/r32*expm1(-2*j))
                close(ell, x(16.5)*expm1(2*j))
                bound(ell, 2*x(1)*j)
                upper = 1+ell/2+sqrt(ell+ell**2/4)
                bound(1/r, upper)
                bound(2*x(1)*j, upper*(1+ell)*log1p(ell))
                bound(u*u/r, ell)
                moment = (p*(p-r)**2) @ count
                close(moment, k(1)*r*r*expm1(2*jp))
                bound(moment, (1+ell)*ell)
                hi = p > 1-u/2
                bound(count[hi].sum()*u**2, 8*(1+ell)*ell)
                c0 = 6.
                bound(x(1), c0*(n+1))
                rho, em, mass = 0., 0., 0.
                for m in range(1, n+1):
                    wt = 1/m**2 - (1/(m+1)**2 if m < n else 0.)
                    t = 1+ceil(m*log(n+2))
                    mass += wt
                    em += m*wt
                    rho += wt/(1+x(t))
                    bound(x(t), x(1))
                    if m*u >= 2:
                        bound((p[~hi]**t) @ count[~hi], c0)
                        bound(x(t), 2*count[hi].sum()+2*c0*c0)
                close(mass, 1.)
                bound(em, 2.)
                # C1 from SM23. The second branch needs at most 4*C0.
                c1 = 16*(1+ell)+2*c0*c0
                bound(u**4, 9*(1+c1)*ell*rho)
                runs += 1
    print("SM11–13,19–23 spectra", runs)


def exact_bit_prob(length, j, prob):
    """Exact binomial P[|mean|^2 >= 2^-j] for a rational bit bias."""
    a, b = prob.numerator, prob.denominator
    top = sum(comb(length, i)*a**i*(b-a)**(length-i)
              for i in range(length+1) if (2*i-length)**2 * 2**j >= length**2)
    return Fraction(top, b**length)


def stratified():
    f = Fraction
    biases = [f(1, 2), f(5, 8), f(13, 16), f(1), f(1, 8)]
    mixing = [f(9, 16), f(1, 16), f(2, 16), f(1, 16), f(3, 16)]
    m = sum(w*(2*p-1)**2 for p, w in zip(biases, mixing))
    terms = 0
    for delta in (f(1), f(3, 4), f(1, 2), f(1, 4), f(1, 8)):
        j, a, star, var = 0, f(1), f(0), f(0)
        while True:
            length = ceil(8/a*log(64/delta))
            pj = f(0)
            for p, w in zip(biases, mixing):
                v = (2*p-1)**2
                chance = exact_bit_prob(length, j, p)
                if v <= a/4:
                    verify(chance <= delta/32, "low signal")
                if v >= 4*a:
                    verify(chance >= 1-delta/32, "high signal")
                pj += w*chance
                terms += 1
            nj = ceil(128*a/delta)
            star += a*pj
            var += a*a*pj*(1-pj)/nj
            if a <= delta:
                break
            j += 1
            a /= 2
        verify((m-4*delta)/16 <= star <= 8*m+delta/16, "SM29")
        verify(var <= delta*star/128, "SM30")
        verify(4*var/(star+delta)**2 <= f(1, 128), "Chebyshev")
    print("SM28–30 exact rational binomial probabilities", terms)


def controls():
    # Two examples of different positive spectra.
    for n in (10, 100, 1000, 10000):
        k = lambda t: 1.+n**(2-t)
        ell = (k(1)*k(32)-k(16.5)**2)/k(33)
        close(ell/n, (1-n**(-15.5))**2/(1+n**(-31)))
        close(k(1)**2/k(2), (n+1)**2/2)
        z = .75
        k = lambda t: 1.+n*z**t
        ell = (k(1)*k(32)-k(16.5)**2)/k(33)
        close(ell, n*z*(1-z**15.5)**2/(1+n*z**33))
    # A single event whose contribution to E_R W^2 diverges.
    values = []
    for e in (1.e-2, 1.e-3, 1.e-4, 1.e-5):
        t = np.array([[1., e], [e, .97]])
        a, d = power(t, 2), power(t, 64)
        f1, f4, f2 = a[0, 0]*d[1, 1], a[1, 1]*d[0, 0], a[0, 1]*d[1, 0]
        w = (f1-f4)**2/((f1+f4)*2*f2)
        mass = f1*f2/np.trace(power(t, 132))
        values.append([mass*w, e*e*mass*w*w, mass*w*w])
    close(values[-1][0], values[-2][0], 2.e-5)
    close(values[-1][1], values[-2][1], 2.e-5)
    verify(values[-1][2] > 1.e5 * values[0][2], values)
    print("SM4 second-moment contribution", ["%.3g" % row[2] for row in values])
    f, g = np.array([1., 2.])/sqrt(5), np.array([2., 1.])/sqrt(5)
    a, d = np.outer(f, f), np.outer(g, g)
    verify(np.trace(a@d)**2 < np.trace(a@a@d@d), "noncommuting Q<R")
    switches(a, d, "noncommuting rank-one test")
    ordinary_posteriors(a, d)
    for w in (pi, pi/2, 1.e-6):
        j = log((-expm1(-16.5*w))**2/((-expm1(-w))*(-expm1(-32*w))))
        ell = expm1(2*j)/tanh(33*w/4)**2
        if w == pi:
            close(j, .04417544, 5.e-9)
        if w == pi/2:
            close(j, .23304185, 5.e-9)
        if w < 1.e-4:
            close(j, log(33**2/128))
        print("Maxwell w", "%.7g" % w, "J", "%.9g" % j, "L", "%.9g" % ell)


if __name__ == "__main__":
    exponents_and_weights()
    for coupling in (1.55, 2.4, 3.3):
        path_checks(coupling)
    spectra()
    stratified()
    split_tables()
    controls()
    print("SM161 PASS")
