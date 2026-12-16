"""Offline checks for SC. No histories are sampled or written."""
import os
from itertools import product
from math import comb, exp, log, pi, sqrt

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
import numpy as np


def close(x, y, tol=1e-10):
    np.testing.assert_allclose(x, y, atol=tol, rtol=tol)


def supports():
    # All connected sets of at most five edges through a specified edge of Z^4.
    origin, unit = (0, 0, 0, 0), (1, 0, 0, 0)
    def incident(vertex):
        for i in range(4):
            for sign in (-1, 1):
                x = list(vertex)
                x[i] += sign
                y = tuple(x)
                yield (vertex, y) if sign > 0 else (y, vertex)
    families = {frozenset([(origin, unit)])}
    count, loops = 0, []
    for k in range(1, 6):
        new = set()
        for edges in families:
            count += 1
            deg = {}
            for edge in edges:
                for v in edge:
                    deg[v] = deg.get(v, 0) + 1
            if min(deg.values()) >= 2:
                assert k == 4 and len(deg) == 4 and max(deg.values()) == 2
                loops.append(edges)
            if k < 5:
                for v in deg:
                    for edge in incident(v):
                        if edge not in edges:
                            new.add(edges | {edge})
        families = new
    assert len(loops) == 6
    return count, len(loops)


def mult(a, b):
    v, w = a[..., 1:], b[..., 1:]
    c = a[..., :1] * b[..., :1] - (v*w).sum(-1, keepdims=True)
    d = a[..., :1]*w + b[..., :1]*v + np.cross(v, w)
    return np.concatenate([c, d], axis=-1)


def conjugate(x):
    return x * np.array([1., -1., -1., -1.])


def trace_loop(x):
    return 2 * mult(mult(x[..., 0, :], x[..., 1, :]),
                    mult(x[..., 2, :], x[..., 3, :]))[..., 0]


def quaternion_checks():
    # Signed coordinate axes integrate degree <=2 per independent S^3
    # exactly. They also annihilate odd powers at the centre-flipped vertex.
    axes = np.vstack([np.eye(4), -np.eye(4)])
    g = axes[np.array(list(product(range(8), repeat=4)))]
    rng = np.random.default_rng(154)
    def uniform(count):
        z = rng.normal(size=(count, 4))
        return z / np.linalg.norm(z, axis=1, keepdims=True)
    for _ in range(8):
        x, y = uniform(4), uniform(4)
        z = mult(mult(g, x), conjugate(np.roll(g, -1, axis=1)))
        close(trace_loop(z), trace_loop(x))
        tr = 2 * (z*y).sum(2)
        first = 2*tr
        close(np.prod(first, axis=1).mean(), trace_loop(x)*trace_loop(y))
        close(np.prod(first[:, :3], axis=1).mean(), 0.)
        for i in range(4):
            mixed = first.copy()
            mixed[:, i] = 3*(tr[:, i]**2-1)
            close(mixed.prod(1).mean(), 0.)
        # Given the outside of one plaquette, each other incident
        # plaquette reads a single free edge with a fixed multiplier.
        side = 2 * (g * uniform(4)).sum(2)
        F = np.column_stack([trace_loop(g), side])
        close(F.mean(0), 0.)
        close((F[:, :1]*F).mean(0), [1, 0, 0, 0, 0])
        w, v = rng.uniform(-1, 1, size=(2, 5))
        for tau in (.1, .04, .01, .003):
            law = np.exp(tau * (F @ w))
            law /= law.sum()
            psi = np.exp(tau * (F @ v))
            err = law @ ((F[:, 0]-tau*w[0])*psi-tau*v[0]*psi)
            assert abs(err) < 18*tau**2
    return 8, 32


def haar(n):
    angle = pi * np.arange(1, n+1)/(n+1)
    return np.cos(angle), 2*np.sin(angle)**2/(n+1)


def characters(v, n=22):
    U, D, E = np.zeros((3, len(v), n))
    U[:, 0], U[:, 1], D[:, 1] = 1, 2*v, 2
    for k in range(2, n):
        U[:, k] = 2*v*U[:, k-1]-U[:, k-2]
        D[:, k] = 2*v*D[:, k-1]+2*U[:, k-1]-D[:, k-2]
        E[:, k] = 2*v*E[:, k-1]+4*D[:, k-1]-E[:, k-2]
    return U, D, E


def loop_kernel(x, y, t):
    # Gauge-averaged heat of a single plaquette. x,y are the half-traces.
    # Each of its four heat factors contributes the rate l(l+2).
    U, D, E = characters(y)
    l = np.arange(U.shape[1])
    rates = 4*l*(l+2)
    ct = characters(x)[0].T*np.exp(-t*rates[:, None])
    return U @ ct, D @ ct, E @ ct, (-U*rates) @ ct


def posterior_test():
    x = np.array([-.86, -.19, .42, .91])
    y, w = haar(48)
    G = 1-y*y
    p = np.array([.24, .36, .11, .29])
    u = 2*x
    W = 2*y[:, None]
    noise, nw = np.polynomial.hermite.hermgauss(64)
    noise, nw = sqrt(2)*noise, nw/sqrt(pi)
    tests = 0
    for t in (.09, .14, .2, .34, .5, .8):
        tau = exp(-12*t)
        dens, d, e, dt = loop_kernel(x, y, t)
        close(w @ dens, 1.)
        close(dt, 4*(G[:, None]*e-3*y[:, None]*d))
        assert dens.min() > 0
        q = dens @ p
        post = dens*p/q[:, None]
        score = d/dens
        assert abs(score-4*tau*x).max() < 40*tau**2
        observed = (d @ p)/q
        direct = e/dens-score**2
        cond_var = np.sum(post*(score-observed[:, None])**2, axis=1)
        close((e @ p)/q-observed**2, cond_var+(post*direct).sum(1))
        information_derivative = -np.sum((w[:, None]*p)*dt*np.log(dens/q[:, None]))
        close(information_derivative, w @ (4*q*G*cond_var))
        # Normalization and direction of KL in SC29.
        logz = np.log(w @ np.exp(tau * W*u))
        mu = np.exp(tau * W*u-logz)
        assert np.max(abs(logz-.5*tau**2*u**2)) < 4*tau**3
        kl = w @ (mu*np.log(mu/dens))
        assert kl.min() > -2e-14 and kl.max() < 8*tau**3
        # Posterior prediction of the class by the true heat experiment
        # and the Gaussian observation, each with its own marginal.
        def power(mass, probs):
            joint = probs * p
            return mass @ ((joint*joint).sum(1)/joint.sum(1))
        likelihood = np.exp(noise[:, None]*tau*u-.5*tau**2*u**2)
        close(nw @ likelihood, 1.)
        assert abs(power(w, dens)-power(nw, likelihood)) <= 12*tau**1.5
        for centre in (-.55, 0, .61):
            v = tau*(u-centre)
            shifted = np.exp(noise[:, None]*v-.5*v**2)
            close((shifted.T*nw) @ shifted, np.exp(np.outer(v, v)))
            collision = np.dot(p, np.exp(v*v))
            for d0 in (1.25, 2., 3.5):
                moment = p @ np.exp(d0*np.outer(v, v)) @ p
                factor = np.sum(p**(2-d0/(d0-1)))
                assert collision <= moment**(1/d0)*factor**(1-1/d0)+1e-12
        tests += 1
    return tests


def heat_data(x, p, T, ny=24, nt=15):
    # r = exp(-12(s-T)), so d rho = 2 r dr and ds = |dr|/(12 r).
    y, w = haar(ny)
    r, weights = np.polynomial.legendre.leggauss(nt)
    r, weights = (1+r)/2, weights/2
    tau = exp(-12*T)
    start = loop_kernel(x, y, T)[0]
    qT = start @ p
    K = np.sqrt(w/qT)[:, None]*start*np.sqrt(p)
    centred = K.T @ K - np.outer(np.sqrt(p), np.sqrt(p))
    data, scales = [], []
    for ri, wi in zip(r, weights):
        D, dx, _, _ = loop_kernel(x, y, T-log(ri)/12)
        q = D @ p
        ell = 2*np.sqrt(1-y*y)[:, None]*dx/D
        U = 8*np.sqrt(1-y*y)[:, None]*x
        rem = ell - tau*ri*U
        data.append(np.stack([D, ell, U, rem]))
        scales.append(np.stack([q, wi*w/(12*ri), 2*ri*wi*w, ri*np.ones(ny)]))
    dens, ell, U, rem = np.concatenate(data, axis=1)
    q, ds, drho, decay = np.concatenate(scales, axis=1)
    def vectors(value):
        return dens*(value-((value*dens) @ p/q)[:, None])
    def frame(value):
        return np.sqrt(drho/q)[:, None]*vectors(value)*np.sqrt(p)
    R0 = frame(ell)/(sqrt(12)*decay[:, None])
    R = frame(U)*tau/sqrt(12)
    close(R0.T @ R0, centred, 5e-9)
    assert np.linalg.norm(R0-R, 2) < 8*exp(-18*T)
    close(drho @ q, 1.)
    rem_cost = ds @ ((dens*rem**2) @ p)
    return (start, w, dens, q, ell, U, rem, ds, drho, vectors(U), R, R0, rem_cost)


def mixed():
    x = np.array([-.78, -.26, .36, .94])
    z = np.array([.83, -.47, .21, -.84])
    a = np.array([.29, .15, .25, .31])
    cases = 0
    for T in (.13, .21, .32):
        tau = exp(-12*T)
        for law in (.89*np.diag(a)+.11*np.outer(a, a),
                    np.array([[5., 2., 2., .1], [.3, 4., 3., 2.],
                              [.1, 4., .7, .6], [4., 1., .2, 2.]])):
            law = law/law.sum()
            p, q = law.sum(1), law.sum(0)
            (A0, w, A, ay, L, U, E, ds, d1, ac, R, R0, c1) = heat_data(x, p, T)
            (B0, v, B, bz, K, V, F, dt, d2, bc, S, S0, c2) = heat_data(z, q, T)
            ratios = (A0 @ law @ B0.T) / np.outer(A0 @ p, B0 @ q)
            mi = w @ ((A0 @ law @ B0.T)*np.log(ratios)) @ v
            chi = w @ (np.outer(A0 @ p, B0 @ q)*(ratios-1)**2) @ v
            C = law / np.sqrt(np.outer(p, q))
            close(np.sum((R0 @ C @ S0.T)**2), chi, 1e-9)
            joint = A @ law @ B.T
            def covariance(l, k):
                left, right = (A*l) @ law, (B*k).T
                return left @ right/joint - (left @ B.T)*(A @ law @ right)/(joint*joint)
            likelihood = np.sqrt(np.outer(d1/ay, d2/bz))*(ac @ law @ bc.T)
            close(likelihood, 12/tau**2*(R @ C @ S.T))
            H = covariance(L, K)
            close(2*ds @ (joint*H**2) @ dt, mi, 1e-9)
            err1, err2 = covariance(E, K), covariance(L, F)
            assert 2*ds @ (joint*err1**2) @ dt <= c1+1e-13
            assert 2*ds @ (joint*err2**2) @ dt <= c2+1e-13
            cross = covariance(U, V)
            scaled = H-err1-err2+covariance(E, F)
            close(ds @ (joint*scaled**2) @ dt,
                  tau**4/576 * (d1 @ (joint*cross**2) @ d2), 1e-9)
            # The true-joint-law covariance is distinct from the
            # marginal-centred integral kernel in SC20.
            assert abs(cross*joint-ac @ law @ bc.T).max() > 1e-9
            cases += 1
    return cases


def binary():
    for err in (.03, .16, .3):
        denom = err**2+(1-err)**2
        post = np.array([err**2, (1-err)**2])/denom
        x = np.array([-1., 1.])
        mu, single = x @ post, 1-2*err
        variance = (x-mu)**2 @ post
        close(variance, 4*err**2*(1-err)**2/denom**2)
        close((x-single)**2 @ post, variance+((1-2*err)/denom-single)**2)
        assert abs(mu-single) > .01
    return 3


def walsh():
    nodes, weights = np.polynomial.legendre.leggauss(112)
    for j in (4, 6, 8):
        size = 1 << j
        xi = 1/log(size)
        V = np.array([[(-1)**((a & b).bit_count()) for b in range(1, size)]
                      for a in range(size)], float)
        close(V.mean(0), 0.)
        close(V.T @ V, size*np.eye(size-1))
        close(V @ V.T, size*np.eye(size)-1)
        overlaps = xi*xi*(V @ V.T)
        close(overlaps.var(), (size-1)*xi**4)
        end = 9*log(size)/(size*xi**2)
        moments = np.exp(end*overlaps).mean()
        close(moments, (exp(end*xi**2*(size-1))+(size-1)*exp(-end*xi**2))/size)
        r = end*(1+nodes)/2
        odds = (size-1)*np.exp(-r*size*xi**2)
        var = size**2*xi**4*odds/(1+odds)**2
        close((end/2)*(weights @ ((end-r)*var)), log(moments), 3e-9)
    return 3


def kl(p, q):
    return (p*np.log(p/q)).sum(axis=-1)


def thinning():
    # Independent local inputs given an exterior A. All sign masks and
    # all signs, with two pairs of forbidden adjacent locations.
    count = 6
    a = np.array([.19, .36, .45])
    rng = np.random.default_rng(15435)
    means = rng.uniform(.6, 3.4, (3, count))
    spread = rng.uniform(.05, .54, (3, count))
    bits = np.array(list(product((-1., 1.), repeat=count)))
    B = (means[:, None]+bits*spread[:, None]).reshape(-1, count)
    weights = np.repeat(a/len(bits), len(bits))
    exterior = np.repeat(np.eye(3), len(bits), axis=0)
    omega = (1 << count)-1
    left, right = 7, 56
    neighbours = [3, 3, 4, 8, 48, 48]
    def good(mask):
        return (mask & 3) != 3 and (mask & 48) != 48
    def submasks(mask):
        j = mask
        while True:
            yield j
            if not j:
                break
            j = (j-1) & mask
    def selected(mask):
        return [i for i in range(count) if mask >> i & 1]
    def experiments(level):
        results = {}
        for mask in range(omega+1):
            locations = selected(mask)
            if locations:
                signs = np.array(list(product((-1., 1.), repeat=len(locations))))
                law = np.prod((1+level*B[:, None, locations]*signs)/2, axis=2)
            else:
                law = np.ones((len(B), 1))
            close(law.sum(1), 1.)
            mass = weights @ law
            post = law.T*weights/mass[:, None]
            guess = post @ exterior
            gain = mass @ (guess**2).sum(1)
            information = mass @ kl(guess, a)
            entropy = -mass @ np.log(mass)
            results[mask] = (mass, post, gain, information, entropy)
        return results
    tests = pairs = 0
    for s, q in ((.04, .15), (.12, .34), (.20, .51)):
        data = experiments(s)
        weak = experiments(s*sqrt(q))
        full_power = expected = 0.
        cmi, cost = {}, {}
        for mask, (mass, post, gain, info, entropy) in data.items():
            allowance = s*s/(2*(1-16*s*s))
            between = a @ ((means - a @ means)**2)
            assert info <= allowance*between[selected(mask)].sum()+1e-12
            power_weight = q**mask.bit_count()*(1-q)**(count-mask.bit_count())
            full_power += power_weight*gain
            local = post @ B
            for i in selected(omega ^ mask):
                new = mask | (1 << i)
                cov = (post * B[:, i]) @ exterior - local[:, i, None]*(post @ exterior)
                jump = (cov**2).sum(1)*s**2/(1-(s*local[:, i])**2)
                close(data[new][2]-gain, mass @ jump)
                tests += 1
            for i in selected(left & ~mask):
                for j in selected(right & ~mask):
                    ii, jj = 1 << i, 1 << j
                    key = (mask, i, j)
                    cmi[key] = (data[mask | ii][4]+data[mask | jj][4]
                                - data[mask | ii | jj][4]-entropy)
                    cov = post @ (B[:, i]*B[:, j]) - local[:, i]*local[:, j]
                    cost[key] = mass @ (cov*cov)
                    # Exact four cell entropy and a uniform quadratic upper.
                    mv, mw = s*local[:, i], s*local[:, j]
                    test = np.zeros_like(mass)
                    for u, v in product((-1, 1), repeat=2):
                        ref = (1+u*mv)*(1+v*mw)/4
                        obs = ref + u*v*s*s*cov/4
                        test += obs*np.log(obs/ref)
                    close(cmi[key], mass @ test)
                    if 4*s*s < (1-4*s)**2:
                        factor = .5/((1-16*s*s)**2*(1-4*s*s/(1-4*s)**2))
                        assert cmi[key] <= factor*s**4*cost[key]+1e-12
                    pairs += 1
        assert full_power + 1e-13 >= weak[omega][2]
        for mask in range(omega+1):
            ml, mr = mask & left, mask & right
            target = data[ml][4]+data[mr][4]-data[mask][4]
            if good(mask):
                expected += target*q**mask.bit_count()*(1-q)**(count-mask.bit_count())
            # Integrate the two mixed inclusion derivatives by exact
            # monomial beta integrals. No independence among latent roots.
            value = 0.
            for i in selected(ml):
                for j in selected(mr):
                    rest = mask ^ (1 << i) ^ (1 << j)
                    l, r = ml.bit_count(), mr.bit_count()
                    for sub in submasks(rest):
                        a1 = (sub & left).bit_count()
                        a2 = (sub & right).bit_count()
                        value += cmi[sub, i, j]/(l*r*comb(l-1, a1)*comb(r-1, a2))
            close(value, target)
        # Dropping restrictions on preselected sites can only enlarge
        # the right hand side. Reintroduce i,j in one common mask law.
        pts, wt = np.polynomial.legendre.leggauss(4)
        pts, wt = q*(1+pts)/2, wt/2
        prob = [wt @ (pts**k*(1-pts)**(3-k)) for k in range(4)]
        total = 0.
        for (mask, i, j), value in cmi.items():
            if good(mask) and not (mask & (neighbours[i] | neighbours[j])):
                total += value*prob[(mask & left).bit_count()]*prob[(mask & right).bit_count()]
        assert expected <= q*q/(1-q)**2 * total+1e-12
    return tests, pairs


def erasure():
    x = np.array([-.92, -.54, .07, .33, .88])
    y, w = haar(40)
    rng = np.random.default_rng(15443)
    tests = 0
    for t in (1., 1.5, 2., 3.):
        # One edge started at a fixed polarity relative to the input
        # axis, then Haar-averaged over transverse directions.
        density = loop_kernel(x, y, t/4)[0]
        close(w @ density, 1.)
        d = abs(density-1).max()
        assert 0 < d < .5
        for _ in range(12):
            p, q = rng.dirichlet(np.ones(5), size=2)
            out, ref = w*(density @ p), w*(density @ q)
            tv = abs(p-q).sum()/2
            assert kl(out, ref) <= 4*d*d*tv*tv/(1-d)+1e-13
            assert kl(out, ref) <= 2*d*d/(1-d)*kl(p, q)+1e-13
            tests += 1
    return tests


def seeded_noise():
    # Conditional on the top field, pairs share one seed, while the
    # two colour classes each consist of independent observations.
    bits = np.array(list(product((-1., 1.), repeat=3)))
    centered = np.repeat(bits, 2, axis=1)*np.array([1.1, .8, -.4, .7, .6, .9])
    close(centered.mean(0), 0.)
    paired = centered @ centered.T
    for tau in (.01, .09, .15, .25):
        cross = np.exp(tau**2*paired).mean()
        # Gaussian likelihood inner product, also quadrature in
        # the one-dimensional span of each shared pair of shifts.
        x, w = np.polynomial.hermite.hermgauss(26)
        measured = 1.
        for j in range(3):
            t = tau*np.linalg.norm(centered[0, 2*j:2*j+2])
            lr = np.exp(-t*t/2)*np.cosh(sqrt(2)*t*x)
            measured *= w @ (lr*lr)/sqrt(pi)
        close(measured, cross)
        a = centered[0, ::2]**4
        b = centered[0, 1::2]**4
        assert log(cross) <= tau**4 * (a+b).sum()+1e-13
        # Uniform log-likelihood remainder of weak binary reports.
        u = centered+2
        signs = np.array(list(product((-1., 1.), repeat=6)))
        exact = np.prod(1+tau*signs[:, None, :]*u, axis=2)
        quadratic = np.exp(tau*(signs @ u.T)-.5*tau**2*(u*u).sum(1))
        assert abs(np.log(exact/quadratic)).max() <= 6*4**3*2*tau**3
    return 4


def last_step():
    # Two vMF channels on S^3 with correlated signs of the predictors.
    # This checks the finite window identities, with both endpoint terms.
    y, w = haar(30)
    U, G, _ = characters(y, 22)
    k = np.arange(U.shape[1])
    rates = k*(k+2)
    law = np.array([[.24, .04], [.1, .62]])
    p, q = law.sum(1), law.sum(0)
    cross = law/np.sqrt(np.outer(p, q))
    tests = 0
    for a, end in ((.75, .21), (1.7, .42), (2.4, .5)):
        f = np.exp(a*y[:, None]*np.array([-1., 1.]))
        f /= w @ f
        coeff = U.T @ (w[:, None]*f)
        def at(t):
            vals = coeff*np.exp(-rates*t)[:, None]
            kernel = U @ vals
            grad = np.sqrt(1-y*y)[:, None]*(G @ vals)
            return kernel, grad
        g = at(end)[0]
        close(at(0)[0], f)
        def mi(left, right):
            joint = left @ law @ right.T
            return w @ (joint*np.log(joint/np.outer(left @ p, right @ q))) @ w
        def chi(left, right):
            joint = left @ law @ right.T
            ref = np.outer(left @ p, right @ q)
            return w @ ((joint-ref)**2/ref) @ w
        target = mi(f, f)-mi(f, g)-mi(g, f)+mi(g, g)
        truncated = chi(f, f)-chi(f, g)-chi(g, f)+chi(g, g)
        pts, weights = np.polynomial.legendre.leggauss(16)
        pts, weights = end*(1+pts)/2, end*weights/2
        A, deriv = [np.concatenate(t) for t in zip(*(at(t) for t in pts))]
        dw = np.kron(weights, w)
        bound = np.repeat(pi*a/(1+2*a*pts), len(y))
        assert (abs(deriv/A) <= bound[:, None]).all()
        Z = dw @ (bound**2)
        close(Z, pi*pi*a*a*end/(1+2*a*end))
        omega = dw*bound**2/Z
        def frame(prior):
            m = A @ prior
            cen = deriv - A*((deriv @ prior)/m)[:, None]
            R = np.sqrt(2*dw/m)[:, None]*cen*np.sqrt(prior)
            close(R, np.sqrt(2*Z*omega/m)[:, None]*cen*np.sqrt(prior)/bound[:, None])
            def gram(den):
                mat = den*np.sqrt(prior)*np.sqrt(w/(den @ prior))[:, None]
                return mat.T @ mat
            close(R.T @ R, gram(f)-gram(g), 8e-9)
            return R, cen, m
        R, c1, m = frame(p)
        S, c2, n = frame(q)
        direct = 2*np.sqrt(np.outer(dw/m, dw/n))*(c1 @ law @ c2.T)
        close(direct, R @ cross @ S.T)
        close((direct**2).sum(), truncated, 8e-9)
        # Both predictor alphabets here have size two, hence centred
        # rank at most one. The Hilbert-Schmidt norm is the top value.
        sig, top = sqrt(truncated), sqrt(chi(f, f))
        assert sig <= top and (top-sig)**2 <= top**2-sig**2+1e-13
        density = A @ law @ A.T
        mixed_grad = ((deriv @ law @ deriv.T)/density
                      -(deriv @ law @ A.T)*(A @ law @ deriv.T)/density**2)
        close(2*dw @ (density*mixed_grad**2) @ dw, target, 8e-9)
        normalized = mixed_grad/np.outer(bound, bound)
        close(2*Z*Z*omega @ (density*normalized**2) @ omega, target, 8e-9)
        tests += 1
    return tests


if __name__ == "__main__":
    for label, test in (("connected supports, cycles", supports),
                        ("quaternion, cavity", quaternion_checks),
                        ("plaquette heat", posterior_test),
                        ("two-band posterior", mixed),
                        ("two centering choices", binary),
                        ("replica tilt", walsh),
                        ("thinning, mixed mask", thinning),
                        ("edge erasure", erasure),
                        ("seeded Gaussian noise", seeded_noise),
                        ("finite vMF window", last_step)):
        print(label, test())
