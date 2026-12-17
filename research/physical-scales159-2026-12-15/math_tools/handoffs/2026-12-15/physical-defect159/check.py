"""DX159 deterministic cross-checks. No network, random numbers, or file output."""
import os

for name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[name] = "1"

from fractions import Fraction
from itertools import product
from math import comb, exp, log, pi, sqrt
import numpy as np
from scipy.special import roots_jacobi


ERR = 0.


def check(x, y, tol=2e-10):
    global ERR
    err = np.max(np.abs(np.asarray(x)-y) / np.maximum(1., np.abs(y)))
    assert err < tol, (err, x, y)
    ERR = max(ERR, float(err))


def cut_constant():
    # log(10) = 3 log(2)+log(5/4). Both series and all tails are rational.
    def logbounds(x, n=25):
        z = (x-1)/(x+1)
        low = sum(2*z**(2*j+1)/(2*j+1) for j in range(n))
        return low, low+2*z**(2*n+1)/((2*n+1)*(1-z*z))

    m = 48
    acc = Fraction()
    for j in range(1, m+1):
        moment = sum(comb(2*j, j)*comb(j, i)**2*comb(j-i, k)**2
                     for i in range(j+1) for k in range(j-i+1))
        acc += Fraction(moment, 2*j*10**(2*j))
    lo2, hi2 = logbounds(Fraction(2))
    lo5, hi5 = logbounds(Fraction(5, 4))
    u = Fraction(3, 5)
    rem = u**(2*m+2)/((2*m+2)*(1-u*u))
    lo = Fraction(3, 2)*(3*lo2+lo5-acc-rem)
    hi = Fraction(3, 2)*(3*hi2+hi5-acc)
    assert Fraction("3.40493075927463") < lo < hi < Fraction("3.40493075927465")
    c0 = float((lo+hi)/2)
    theta = (np.arange(32)+.5)*(2*pi/32)
    lam = sum(2-2*np.cos(q) for q in np.ix_(theta, theta, theta))
    check(1.5*np.log(4+lam).mean(), c0)
    p = 1-np.sqrt(lam/(lam+4))
    # Integrate the strong-seam response and the transported Fisher integral.
    x, w = np.polynomial.legendre.leggauss(96)
    integ = sum(v*.5*np.mean(p/(1-p+t*p)) for v, t in zip(w, .5*(1+x)))
    fisher = sum(v*.5*np.mean(t*(p/(1-p+t*p))**2) for v, t in zip(w, .5*(1+x)))
    check(1.5*np.log(lam).mean()+3*integ, c0)
    check(fisher, integ-p.mean())
    shift = -2**1.5*(2/pi)**(1/6)*exp(-c0/3)
    print("DX21 rational enclosure (3.40493075927463, 3.40493075927465),"
          " DX22 shift %.12f" % shift)


def grid_differences(shape):
    n = np.prod(shape)
    idx = np.arange(n).reshape(shape)
    return [np.eye(n)[np.roll(idx, -1, axis=j).ravel()]-np.eye(n)
            for j in range(len(shape))]


def hodge():
    # The temporal seam has one row at time 0, in each electric component.
    from itertools import combinations
    shape = (5, 2, 3, 2)
    n, v = np.prod(shape), np.prod(shape[1:])
    eye = np.eye(n)
    zero = np.zeros_like(eye)
    forms = [list(combinations(range(4), r)) for r in range(5)]
    diff0 = grid_differences(shape)
    idx = np.concatenate([np.arange(k*n, k*n+v) for k in range(3)])
    x = [2*pi*np.arange(L)/L for L in shape]
    lam = sum(2-2*np.cos(i) for i in np.ix_(*x[1:])).ravel()
    f0 = 2-2*np.cos(x[0])
    roots = []
    for l in lam:
        # At the one fully constant mode the periodic exact form is zero.
        den = f0+l
        p = np.divide(f0, den, out=np.zeros_like(f0), where=den > 1e-13).mean()
        roots += [p, p, 1. if l else p]
    roots = np.array(roots)
    for t in (1., .71, .19, .025, .001):
        r = np.ones(n)
        r[:v] = t
        diff = [np.sqrt(r[:, None])*diff0[0], *diff0[1:]]

        def exterior(k):
            out = []
            for target in forms[k+1]:
                row = []
                for src in forms[k]:
                    elem = zero
                    for j, axis in enumerate(target):
                        if target[:j]+target[j+1:] == src:
                            elem = (-1)**j*diff[axis]
                    row.append(elem)
                out.append(row)
            return np.block(out)

        d1, d2 = exterior(1), exterior(2)
        check(d2@d1, 0.)
        lap = d1@d1.T+d2.T@d2
        lsp = sum(d.T@d for d in diff[1:])
        le = lsp+diff[0]@diff[0].T
        lm = lsp+diff[0].T@diff[0]
        check(lap, np.kron(np.diag([1]*3+[0]*3), le) +
              np.kron(np.diag([0]*3+[1]*3), lm))
        p = d1@np.linalg.pinv(d1, rcond=1e-12)
        check(p, p.T)
        check(p@p, p)
        c = p[np.ix_(idx, idx)]
        check(np.linalg.eigvalsh(c), np.sort(t*roots/(1-roots+t*roots)))
        if t == 1:
            c1 = c
        check(c, t*c1@np.linalg.inv(np.eye(3*v)-(1-t)*c1))
        phi = 1/np.sqrt(r)
        lazy = eye-le/16
        stochastic = lazy*phi[None, :]/phi[:, None]
        check(stochastic.sum(axis=1), np.ones(n))
        assert stochastic.min() >= -1e-14
        check(lazy@phi, phi)
        h = np.eye(lap.shape[0])-lap/16
        e = np.zeros(len(h))
        e[0] = 1.
        z, accum = e, 0.
        for _ in range(13):
            accum = accum+z/16
            z = h@z
        check(d1@(d1.T@accum), p@(e-z))
        assert 0 <= np.dot(e, p@z) < z[0]+1e-13
        assert np.linalg.norm(z, 1) <= 1/sqrt(t)+1e-12
    print("DX9-14 weighted complexes and finite Fourier seams", len(roots)*5)


def block_laplacian(shape):
    n = int(np.prod(shape))
    k = np.arange(n).reshape(shape)
    rows = []
    for axis in range(3):
        j, h = np.swapaxes(k, 0, axis)[:-1], np.swapaxes(k, 0, axis)[1:]
        rows.append(np.eye(n)[h.ravel()]-np.eye(n)[j.ravel()])
    g = np.concatenate(rows)
    inner = k[1:-1, 1:-1, 1:-1].ravel()
    return g, inner


def determinants():
    for shape in ((3, 4, 6), (5, 5, 5), (6, 4, 5), (4, 5, 7)):
        g, inner = block_laplacian(shape)
        lap = g.T@g
        free = [np.arange(L)*pi/L for L in shape]
        fixed = [np.arange(1, L-1)*pi/(L-1) for L in shape]
        roots = [sum(2-2*np.cos(q) for q in np.ix_(*table)).ravel()
                 for table in (free, fixed)]
        check(np.linalg.slogdet(lap[1:, 1:])[1],
              sum(np.log(roots[0][1:]))-log(np.prod(shape)))
        check(np.linalg.slogdet(lap[np.ix_(inner, inner)])[1], sum(np.log(roots[1])))
    print("DX19 vertex-pin and Dirichlet determinants", 8)


def quaternion(x):
    r = np.linalg.norm(x, axis=-1, keepdims=True)
    return np.concatenate([np.cos(r), x*np.sinc(r/pi)], axis=-1)


def multiply(x, y):
    scalar = x[..., 0]*y[..., 0]-np.sum(x[..., 1:]*y[..., 1:], axis=-1)
    vec = x[..., :1]*y[..., 1:]+x[..., 1:]*y[..., :1]+np.cross(x[..., 1:], y[..., 1:])
    return np.concatenate([scalar[..., None], vec], axis=-1)


def flow(x, q, alpha):
    u = np.sum(x*q, axis=-1, keepdims=True)
    a, b = np.cosh(alpha/2), np.sinh(alpha/2)
    den = a+b*u
    return ((a*u+b)*q+x-u*q)/den, den[..., 0]**-3


def box_flow():
    g, inside = block_laplacian((5, 4, 5))
    src, dst = np.argmin(g, 1), np.argmax(g, 1)
    g0 = g[:, inside]
    rel = []
    for k in (1, 2, 3, 4, 5):
        eps = .03*(.5**k)

        def wave(n, freq):
            return quaternion(eps*np.sin(freq*np.arange(n*3).reshape(n, 3)))

        x, y, h = wave(len(g), .41), wave(len(g), .86), wave(g.shape[1], .131)
        # Verify DX15 before choosing any special coordinate paths.
        p, q = wave(len(h), .79), wave(len(h), .35)
        conjugate = np.array([1., -1., -1., -1.])
        def transform(left, link, right):
            return multiply(multiply(left, link), right*conjugate)
        xp, yp = transform(p[src], x, p[dst]), transform(q[src], y, q[dst])
        hp = transform(p, h, q)
        def face(u, v, w):
            return np.sum((multiply(u, w[dst])-multiply(w[src], v))**2, axis=1)
        check(face(x, y, h), face(xp, yp, hp))
        root = hp[0]
        check(face(x, y, h), face(xp, transform(root, yp, root),
                                   multiply(hp, root*conjugate)))
        a = (x-y)[:, 1:]
        ext = h[:, 1:].copy()
        ext[inside] = 0
        z = np.linalg.solve(g0.T@g0, -g0.T@(g@ext+a))
        ext[inside] = z
        check(g0.T@(g@ext+a), 0.)
        d = h[:, 1:]-ext
        cost = .5*np.sum((g@d)**2)/eps**2
        q = quaternion(z)
        h1, jac = flow(h[inside], q, -1.35)
        h0, jac0 = flow(h1, q, 1.35)
        check(h0, h[inside])
        check(jac*jac0, 1.)
        # Finite differences of the nonlinear energy, at fixed frame.
        def work(t):
            ht = h.copy()
            ht[inside], jt = flow(h[inside], q, t)
            v = multiply(x, ht[dst])-multiply(ht[src], y)
            return np.array([.5*np.sum(v*v)/eps**2, np.log(jt).sum()])

        delta = .005
        plus, neg = work(delta), work(-delta)
        plus2, neg2 = work(2*delta), work(-2*delta)
        v1 = (8*(plus-neg)+neg2-plus2)/(12*delta)
        v2 = (16*(plus+neg)-30*work(0)-plus2-neg2)/(12*delta**2)
        dot = (h[inside]*q).sum(1)
        check(v1[1], -1.5*dot.sum(), 2e-9)
        check(v2[1], -.75*(1-dot**2).sum(), 4e-8)
        rel.append(max(abs(v1[0]+cost), abs(v2[0]-cost))/cost)
    assert rel[-1] < rel[0]/8
    print("DX24-30 local Q minimizer, inverse, directional remainder %.6g -> %.6g" %
          (rel[0], rel[-1]))


def sphere():
    # Exact weight sin(theta)^2 dtheta. A single radial staple is enough to
    # check the signs of every summand in the transported score.
    z, w = roots_jacobi(384, .5, .5)
    w = w/w.sum()
    for alpha in (-3., -.2, 0., 1.4, 4.):
        a, b = np.cosh(alpha/2), np.sinh(alpha/2)
        u = (a*z+b)/(a+b*z)
        j = (a+b*z)**-3
        check(np.array([w@(j*u**i) for i in range(5)]),
              np.array([w@(z**i) for i in range(5)]))
    for s in (.25, 1., 3., 20., 100., 500., 2000.):
        h = s*(1-z)
        prob = w*np.exp(-h)
        prob /= prob.sum()
        vh = -.5*s*(1-z*z)
        vvh = .5*s*z*(1-z*z)
        vdiv = -.75*(1-z*z)
        div = -1.5*z
        score = div-vh
        centered = h-prob@h
        check(prob@score, 0.)
        check(prob@(h*score), -prob@vh)
        check(prob@((centered-score)**2),
              prob@(centered**2+2*vh-vdiv+vvh))
    print("DX25-27 integrated S3 scores, last raw and residual",
          round(prob@(centered**2), 8), round(prob@((centered-score)**2), 8))



def finite_group():
    # A single vertex and two noncommuting loops with a genuine magnetic
    # commutator. The independent seam key averages simultaneous conjugation.
    basis = np.vstack([np.eye(4), -np.eye(4)])
    mult = np.argmax(multiply(basis[:, None, :], basis[None, :, :])@basis.T, axis=-1)
    inv = np.argmin(mult, axis=1)
    assert np.all(mult[np.arange(8), inv] == 0)
    assert mult[1, 2] != mult[2, 1]
    x = np.array(list(product(range(8), repeat=2)))
    orbit = mult[mult[np.arange(8)[:, None, None], x[None]], inv[:, None, None]]
    idx = (orbit @ np.array([8, 1])).min(0)
    uniq, counts = np.unique(idx, return_counts=True)
    assert len(uniq) == 28 and counts.sum() == 64
    u, v = x.T
    comm = mult[mult[mult[u, v], inv[u]], inv[v]]
    beta = 3.1
    mag = np.exp(-beta*(1-basis[comm, 0])/2)
    c = np.exp(-beta*(1-basis[:, 0])).mean()
    # Shape is g,x,y where g ranges over all 8 non-Abelian time keys.
    f = np.sum(1-basis[mult[x[None, :, None], inv[orbit][:, None]], 0], axis=-1)
    ev = mag[uniq]*np.sqrt(counts/64)

    def seam(b, power=0):
        avg = (np.exp(-b*f)*f**power).mean(0)
        return np.outer(ev, ev)*avg[np.ix_(uniq, uniq)]

    check(seam(0), np.outer(ev, ev))
    t = seam(beta)/c**2
    check(t, t.T)
    assert np.linalg.eigvalsh(t).min() > -1.e-14
    # Explicit orbit transfer compared against the uncompressed sum.
    direct = np.outer(mag, mag)*np.exp(-beta*f).mean(0)/(64*c**2)
    z = lambda h: np.trace(np.linalg.matrix_power(t, h))
    jlist = [3, 3, 6, 6]
    for h in (1, 2, 5, 9):
        check(z(h), np.trace(np.linalg.matrix_power(direct, h)))
    for lengths, order1, order2 in [
        ([4, 4], ((0,), (1,)), ((0, 1),)),
        (jlist, ((0, 1), (2, 3)), ((0, 2), (1, 3))),
        ([4, 5, 6, 7], ((0, 1), (2, 3)), ((0, 3), (2, 1))),
    ]:
        bands = [np.linalg.matrix_power(t, j-1) for j in lengths]

        def partition(b, cycles):
            def one(cycle):
                u, du, ddu = np.eye(len(ev)), np.zeros_like(t), np.zeros_like(t)
                for j in cycle:
                    a, da, dda = [bands[j]@seam(b, l)*(-1)**l for l in range(3)]
                    u, du, ddu = u@a, du@a+u@da, ddu@a+2*du@da+u@dda
                return np.array([np.trace(mat) for mat in (u, du, ddu)])

            val, derivative, second = 1., 0., 0.
            for cycle in cycles:
                w, dw, ddw = one(cycle)
                val, derivative, second = (val*w, val*dw+derivative*w,
                                          val*ddw+2*derivative*dw+second*w)
            assert second/val >= (derivative/val)**2-1.e-10
            return val, derivative/val

        end = []
        for order in (order1, order2):
            start, _ = partition(0., order)
            total, _ = partition(beta, order)
            check(start, np.prod([ev@b@ev for b in bands]))
            check(total/c**(2*len(bands)),
                  np.prod([z(sum(lengths[i] for i in cycle)) for cycle in order]))
            end.append(total)
        x0, w0 = np.polynomial.legendre.leggauss(56)
        slope = lambda b: partition(b, order1)[1]-partition(b, order2)[1]
        check(sum(w*slope((x+1)*beta/2)*beta/2 for x, w in zip(x0, w0)),
              log(end[0]/end[1]))
    print("DX1, DX2, DX48 Q8 Gauss orbits and closure comparisons", len(uniq), 3)


def inward(target, near):
    # Independence MH followed by a partially refreshing, invariant full sweep.
    a = np.minimum(near[None, :], target[None, :]*(near/target)[:, None])
    a += np.diag(1-a.sum(1))
    return a@(.7*np.eye(len(target))+.3*np.broadcast_to(target, a.shape))


def products():
    n, m = 4, 6
    word = np.array(list(product(range(n), repeat=m)))
    grid = np.arange(n)
    for case in range(21):
        freq = (case+1)*.27
        u = .24*np.cos(grid+freq)
        v = .27*np.sin(2*grid-freq)
        d = .07
        data = [u, u+d*.5*np.sin(grid), u*.6+v*.4, .5*(u+v)+.17*np.sin(grid*freq),
                u*.35+v*.65, v+d*.5*np.cos(grid), v]
        w = np.exp(data)
        w[-1] *= 10**(-(case % 8))*w[0].sum()/w[-1].sum()
        pi0 = w/w.sum(1, keepdims=True)
        r = w[-1].sum()/w[0].sum()
        i = np.arange(m)
        f = np.prod(pi0[i, word], axis=1)
        g = np.prod(pi0[i+1, word], axis=1)
        rat = np.prod(w[i+1, word]/w[i, word], axis=1)
        check(f.sum(), 1.)
        check(g.sum(), 1.)
        check(f*rat/r, g)
        check(np.sqrt(f*g).sum(), np.prod(np.sqrt(pi0[:-1]*pi0[1:]).sum(1)))
        p = np.prod(pi0[i[1:-1], word[:, 1:-1]], axis=1)
        q = np.prod(pi0[i[1:-1]+1, word[:, 1:-1]], axis=1)
        eta = .5*abs(p-q).sum()/n**2
        accepted = f*rat/(1+rat)
        check(accepted/r, g/(1+rat))
        mh = f@np.minimum(1., rat)
        assert (1-.5*abs(f-g).sum())*r-1.e-12 <= mh <= r+1.e-12
        flow = np.zeros((n, n))
        np.add.at(flow, (word[:, 0], word[:, -1]), accepted)
        pq, qp = flow/pi0[0, :, None], flow.T/(r*pi0[-1, :, None])
        nu = np.r_[pi0[0], r*pi0[-1]]/(1+r)
        bot = exp(-d)*(1-eta)
        assert (pq >= bot*nu[None, n:]-1.e-12).all()
        assert (qp >= bot*nu[None, :n]-1.e-12).all()
        ex = np.block([[np.diag(1-pq.sum(1)), pq], [qp, np.diag(1-qp.sum(1))]])
        k0 = inward(pi0[0], pi0[1])
        km = inward(pi0[-1], pi0[-2])
        z = np.zeros_like(k0)
        stage = np.block([[k0, z], [z, km]])
        rev = stage.T*nu[None, :]/nu[:, None]
        chain = rev@ex@stage
        check(chain.sum(1), np.ones(2*n))
        check(chain.T*nu, chain*nu[:, None])
        assert np.min(chain/nu[None, :]) >= exp(-2*d)*(1-eta)-2.e-7
    print("DX33-44 path weights, reversible minorization", 21, "x", n**m)


def thermal():
    def pair(w):
        a = lambda t: -np.expm1(-t)
        return 1/np.tanh(w/2)**2, np.log(a(16.5*w)**2/(a(w)*a(32*w)))
    results = [pair(w) for w in (pi, pi/2, 1.e-8)]
    check(results[0][1], .04417544, 1.e-8)
    check(results[1][1], .23304185, 1.e-8)
    check(results[2][1], log(33**2/128))
    check(results[2][0]*1.e-16, 4.)
    for x, j in product((1., 1.5, 9., 50.), (.0001, .3, 3.)):
        r = 1/x
        a = exp(-2*j)
        check(sum(r*(1-r)**(i-1)*a**i for i in range(1, 3001)),
              1/(1+x*np.expm1(2*j)))
    print("DX47 and Maxwell pair curvatures", [round(row[1], 9) for row in results])


if __name__ == "__main__":
    cut_constant()
    hodge()
    determinants()
    box_flow()
    sphere()
    finite_group()
    products()
    thermal()
    print("OK, maximum scaled numerical residual %.3g" % ERR)

