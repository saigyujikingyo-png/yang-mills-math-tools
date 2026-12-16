"""Offline finite checks for KY.  Run with python3 -B check.py."""
from itertools import product
from math import comb, exp, expm1, pi
import numpy as np


def close(x, y, tol=3e-10):
    np.testing.assert_allclose(x, y, atol=tol, rtol=tol)


def walls():
    # Inside cells satisfy t < h.  A removed cell must have no outside
    # neighbour even through a corner when it belongs to the inside.
    side, tests = 72, 0
    base = np.arange(-5, 6)
    for t in range(-39, 40):
        centres = [(t, 0, 2, 71), (4, 35, 0, 71), (-5, 2, 35, 71),
                   (5, 35, 35, 69), (-6, 65, 71, 35)]
        h = np.zeros((side,) * 3, np.int16)
        changed = 0
        for z, *xyz in centres:
            if -5 <= z <= 4:
                idx = np.ix_(*[(base + x) % side for x in xyz])
                h[idx] = z + 6
                changed += 1
        for z, *xyz in centres:
            section = h[np.ix_(*[(base + x) % side for x in xyz])]
            assert section.min() >= z + 6 or section.max() <= z - 5
            tests += 1
        area = side**3 + sum(np.abs(h - np.roll(h, 1, axis=k)).sum()
                             for k in range(3))
        assert area == side**3 + 6 * 11**2 * sum(z + 6 for z, *xyz in centres
                                                 if -5 <= z <= 4)
        assert area <= side**3 + changed * 6 * 11**2 * 10
    return tests


def conditional(fields, prob, removed):
    keep = (len(prob) - 1) ^ removed
    idx = np.arange(len(prob)) & keep
    joint = np.zeros_like(fields)
    np.add.at(joint, idx, prob[:, None] * fields)
    return joint[idx] / np.bincount(idx, prob, minlength=len(prob))[idx, None]


def occupation(adj):
    # Conditional on k clocks having sounded, their order is uniform.
    # Compute their accepted set exactly by a recursion on ordered prefixes.
    n = len(adj)
    states = {(0, 0): 1.0}
    law = np.zeros((n + 1, 1 << n))
    for k in range(n + 1):
        nxt = {}
        for (seen, S), p in states.items():
            law[k, S] += p
            for v in range(n):
                if (seen >> v) & 1:
                    continue
                new = S if S & adj[v] else S | (1 << v)
                key = seen | (1 << v), new
                nxt[key] = nxt.get(key, 0) + p / (n - k)
        states = nxt
    close(law.sum(1), 1)
    def average(start):
        integ = []
        for k in range(n + 1):
            val = 0
            for j in range(k + 1):
                r = n - k + j
                piece = exp(-r*start)*(-expm1(-r*(1-start)))/r if r else 1-start
                val += (-1)**j * comb(k, j) * piece
            integ.append(comb(n, k) * val / (1-start))
        return np.array(integ) @ law
    occupation_prob = average(0)
    late = average(.5)
    close(occupation_prob.sum(), 1)
    close(late.sum(), 1)
    assert occupation_prob.min() >= 0
    support = np.where(occupation_prob > 0)[0]
    for t in (.07, .51, 1.0):
        r = exp(-t)
        at_t = np.array([comb(n, k) * (1-r)**k * r**(n-k)
                         for k in range(n+1)]) @ law
        for S in support:
            R = S
            while R:
                forced = R
                for v in range(n):
                    if (R >> v) & 1:
                        forced |= adj[v]
                assert at_t[S] <= exp(t * int(forced).bit_count()) * at_t[S ^ R] + 1e-13
                k = int(R).bit_count()
                odds = (1-r)**k * r**(int(forced).bit_count()-k)
                assert at_t[S] + 1e-13 >= odds * at_t[S ^ R]
                R = (R-1) & S
    return support, occupation_prob, late, at_t


def masks():
    rng = np.random.default_rng(153)
    checked = 0
    for n in (5, 6, 7):
        for ring in (True, False):
            adj = [sum(1 << j for j in range(n)
                       if abs(j-i) == 1 or (ring and abs(j-i) == n-1))
                   for i in range(n)]
            support, time_avg, late, final = occupation(adj)
            for trial in range(8):
                # A true joint table with overlapping sets of reports.
                raw = np.exp(rng.normal(size=(1 << n, 3)) * 2)
                raw /= raw.sum()
                p = raw.sum(1)
                q = raw / p[:, None]
                blocks = [(1 << v) | (1 << ((v+trial) % n)) for v in range(n)]
                def norm(f):
                    return np.sum(p[:, None] * f**2)
                values, g = np.zeros(1 << n), {}
                for S in support:
                    erased = 0
                    for v in range(n):
                        if S & (1 << v):
                            erased |= blocks[v]
                    g[S] = conditional(q, p, erased)
                    values[S] = norm(g[S])
                total = path_cost = 0
                for S in support:
                    for v in range(n):
                        bit = 1 << v
                        if not (S & (bit | adj[v])):
                            diff = values[S] - values[S | bit]
                            close(diff, norm(g[S] - g[S | bit]))
                            total += time_avg[S] * diff
                        if S & bit:
                            continue
                        T = S
                        moved = 1
                        cost = 0
                        for w in range(n):
                            if (S & adj[v]) >> w & 1:
                                cost += values[T ^ (1 << w)] - values[T]
                                T ^= 1 << w
                                moved += 1
                        cost += values[T] - values[T | bit]
                        local = norm(g[S] - conditional(g[S], p, blocks[v]))
                        assert local <= moved * cost + 1e-12
                        path_cost += time_avg[S] * moved * cost
                        checked += 1
                close(total, values[0] - final @ values)
                avg = sum(late[S] * g[S] for S in support)
                energy = sum(norm(avg - conditional(avg, p, b)) for b in blocks)
                assert energy <= 2 * path_cost + 1e-11
                assert path_cost <= 3**2 * 4 * exp(6) * total + 1e-11
                for v in range(n):
                    w = (v + 2) % n
                    targets = (1 << v) | (1 << w)
                    neighbours = adj[v] | adj[w]
                    skip = blocks[v] | blocks[w]
                    cost = 0
                    for S in support:
                        T = S & ~neighbours
                        dist = int(S ^ T).bit_count() + int(targets & ~T).bit_count()
                        step = values[T]-values[S] + values[T]-values[T | targets]
                        cost += late[S] * dist * step
                    assert norm(avg - conditional(avg, p, skip)) <= cost + 1e-11
    return checked


def prediction():
    rng = np.random.default_rng(199)
    count = 0
    for _ in range(7):
        law = np.diag([.23, .33, .44])  # A and inner boundary
        loss, costs, sum_leak = 0., 0., 0.
        def channel(n):
            w = rng.random((3, n))**2
            return w / w.sum(1)[:, None]
        def power(x):
            return ((x*x).sum(0) / x.sum(0)).sum()
        def info(aob):
            ratio = aob * aob.sum((0, 1))[None, None, :] / (
                aob.sum(1)[:, None, :] * aob.sum(0)[None, :, :])
            positive = aob > 0
            return np.sum(aob[positive] * np.log(ratio[positive]))
        for _ in range(6):
            next_step = .9 * np.eye(3) + .1 * channel(3)
            nxt = law @ next_step
            table = channel(8)
            vals, leak = [], []
            for mask in range(8):
                read = np.unique(np.arange(8) & mask, return_inverse=True)[1]
                obs = table @ np.eye(read.max()+1)[read]
                aob = np.einsum("ar,ro,rb->aob", law, next_step, obs)
                arb = np.einsum("ar,rb->arb", law, obs)
                assert info(aob) <= info(arb) + 1e-12
                v = power(law @ obs)
                assert power(nxt) - 2*info(aob) <= v+1e-11 <= power(law)+2e-11
                vals.append(v)
                leak.append(info(aob))
                count += 1
            costs += max(vals) - min(vals)
            sum_leak += max(leak)
            loss += power(law) - power(nxt)
            law = nxt
        close(loss, 1-power(law))
        assert costs <= loss + 2*sum_leak + 1e-10
    return count


def bands():
    # Enumerate a hidden Markov chain and the two noisy observations per band.
    # The time ordering is increasing outwards as in KY39.
    m = 4
    table = np.array(list(product((0, 1), repeat=3*m+1))).T
    bare = table[:m+1]
    left, right = table[m+1:m+1+m], table[m+1+m:]
    label = bare[0].astype(float)
    tests = 0
    for flip in (.003, .04, .13):
        for noise in (.014, .085, .22):
            law = np.where(bare[0], .36, .64)
            for j in range(m):
                law *= np.where(bare[j] != bare[j+1], flip, 1-flip)
                law *= np.where(bare[j] != left[j], noise, 1-noise)
                law *= np.where(bare[j] != right[j], .7*noise, 1-.7*noise)
            close(law.sum(), 1)
            def cond(value, bits):
                return np.bincount(bits, law*value)[bits]/np.bincount(bits, law)[bits]
            def norm(value):
                return np.sum(law*value**2)
            Y = [cond(label, z) for z in bare]
            g, alt, drift, increments, errors = [], [], [], [], []
            for j in range(m):
                a, b, z = left[j], right[j], bare[j+1]
                guesses, extras = [], []
                for mask in (a, b, a+2*b):
                    raw = cond(label, mask)
                    info = norm(raw-cond(label, mask+4*z))
                    assert norm(cond(raw, z)-Y[j+1]) <= info+1e-11
                    guesses.append(raw)
                    extras.append(info)
                g.append((guesses[0]+guesses[2])/2)
                alt.append(guesses[1])
                change = g[j]-alt[j]
                drift.append(cond(change, z))
                increments.append(change-drift[j])
                errors.append(norm(Y[j])-norm(Y[j+1])+max(extras))
                assert norm(g[j]-Y[j]) <= errors[j]+1e-11
                assert norm(drift[j]) <= 4*max(extras)+1e-11
                tests += 1
            gram = (np.array(increments)*law) @ np.array(increments).T
            close(gram, np.diag(np.diag(gram)))
            f = sum(g)/m
            cut = sum(b << i for i, b in enumerate(right))
            assert norm(f-cond(f, cut)) <= norm(f-sum(alt)/m)+1e-11
            for mask in range(1, 1 << m):
                indices = [i for i in range(m) if mask & (1 << i)]
                actual = norm(sum(g[i]-alt[i] for i in indices)/m)
                estimate = 2 / m**2 * (sum(norm(increments[i]) for i in indices)
                            + len(indices)**2 * max(norm(drift[i]) for i in indices))
                assert actual <= estimate+1e-11
                tests += 1
            for i, j in product(range(m), repeat=2):
                assert norm(g[i]-g[j]) <= 3*(errors[i]+errors[j]
                                 +abs(norm(Y[i])-norm(Y[j])))+1e-11
                tests += 1
    return tests


def sphere():
    # Zonal functions on S^3, using Haar's exact coordinate weight.
    n = 36
    angles = pi * np.arange(1, n+1)/(n+1)
    w = 2 * np.sin(angles)**2 / (n+1)
    x, y = np.meshgrid(np.cos(angles), np.cos(angles), indexing='ij')
    x, y = x.ravel(), y.ravel()
    weights = np.outer(w, w).ravel()
    g, h = 1-x*x, 1-y*y
    z = np.array(list(product((-1, 1), repeat=2)), dtype=float)
    bin_id = 2 * (x > 0) + (y > 0)
    emb = np.eye(4)[bin_id]
    tests = 0
    for a in (.1, .7, 2.3, 5.1):
        kernel = np.exp(a * np.column_stack([x, y]) @ z.T)
        kernel *= weights[:, None]
        kernel /= kernel.sum(0)
        # Conditional on t=x_0, any one transverse coordinate has variance
        # (1-t^2)/3.  A test linear in that coordinate has nonzero derivative
        # at the pole of the predictor sphere.
        close(a*a * (kernel.T @ g)/3, a*z[:, 0]*(kernel.T @ x))
        close(a*a * (kernel.T @ h)/3, a*z[:, 1]*(kernel.T @ y))
        for scale, phi in ((g/3, 1+x*y+y), (h/3, 1-x*x+y)):
            gradient = a * (kernel.T @ (scale*phi))
            cost = a * (kernel.T @ (scale*phi*phi))
            assert np.all(gradient**2 <= cost + 1e-10)
        for prior in ([.12, .38, .12, .38], [.49, .01, .01, .49],
                      [.01, .35, .51, .13]):
            prior = np.array(prior)
            joint = kernel * prior
            q = joint.sum(1)
            post = joint/q[:, None]
            mx, my = (post @ z).T
            cxy = a*a * (post @ (z[:, 0]*z[:, 1]) - mx*my)
            cxx, cyy = a*a*(1-mx*mx), a*a*(1-my*my)
            def mean(F):
                return q @ F
            for c, d in ((.3, 1.), (.7, -.5), (0., .2)):
                # u=x + c y + d x y + x^2 y
                ux, uy = 1 + d*y + 2*x*y, c + d*x + x*x
                uxx, uxy = 2*y, d + 2*x
                Lx = -g*uxx + (3*x-a*g*mx)*ux
                Ly = (3*y-a*h*my)*uy
                f = Lx+Ly
                close(mean(f), 0.)
                mixed = 2*g*h*uxy**2
                diag_hess = (g*uxx-x*ux)**2 + 2*(x*ux)**2 + 3*(y*uy)**2
                A = mean(diag_hess + mixed + (2+a*x*mx)*g*ux**2 + (2+a*y*my)*h*uy**2)
                off = 2 * g*h * ux*uy * cxy
                C = mean(cxx*(g*ux)**2 + cyy*(h*uy)**2 + off)
                B = mean(Lx*Lx+Ly*Ly)
                close(mean(f*f), A-C)
                close(mean(f*f), B+mean(mixed-off))
                energy = mean(f*f)
                r = prior @ ((kernel.T @ f)**2) / energy
                assert C + 1e-10 >= r*A
                yp = emb.T @ q
                for mask in (1, 2):
                    qpart = conditional(np.eye(4), yp, mask)
                    value = Ly if mask == 1 else Lx
                    close(qpart.T @ (emb.T @ (q*value)), 0.)
                tests += 1
            W = emb.T @ joint
            HH = sum(np.eye(4) - conditional(np.eye(4), yp, mask) for mask in (1, 2))
            lower = np.diag(yp) - (W / prior) @ W.T
            assert np.linalg.eigvalsh(np.diag(yp) @ HH - lower).min() > -1e-11
            assert np.linalg.eigvalsh(lower).min() > -1e-11
    return tests


def heat():
    # Radial heat flow on S^3.  Project the vMF density onto U_l(cos(theta)).
    # Check derivatives from the spectral coefficients and from the heat PDE.
    n, modes = 64, 25
    angles = pi * np.arange(1, n+1)/(n+1)
    w = 2 * np.sin(angles)**2 / (n+1)
    x = np.cos(angles)
    G = 1-x*x
    L = np.arange(modes)
    rates = L*(L+2)
    U, D, E = np.zeros((3, n, modes))
    U[:, 0], U[:, 1], D[:, 1] = 1, 2*x, 2
    for j in range(2, modes):
        U[:, j] = 2*x*U[:, j-1] - U[:, j-2]
        D[:, j] = 2*x*D[:, j-1] + 2*U[:, j-1] - D[:, j-2]
        E[:, j] = 2*x*E[:, j-1] + 4*D[:, j-1] - E[:, j-2]
    tests = 0
    for a in (.2, 1., 2.5):
        k = np.exp(a*x[:, None]*np.array([-1., 1.]))
        k /= w @ k
        coeff = U.T @ (w[:, None]*k)
        for t in (0., .004, .03, .09, .21, .5, .9, 1., 1.5, 2., 4.):
            ct = np.exp(-t*rates)[:, None] * coeff
            density, dx, dxx, dt = [B @ ct for B in (U, D, E, -U*rates)]
            close(dt, G[:, None]*dxx-3*x[:, None]*dx)
            if not t:
                close(density, k)
            score = dx/density
            transverse = -x[:, None]*score
            radial = G[:, None]*(dxx/density-score**2) + transverse
            cap = a/(1+2*a*t) if t <= 1 else 50*exp(-3*t)
            assert min(radial.min(), transverse.min()) >= -cap - 1e-7
            for p0 in (.25, .5, .8):
                p = np.array([p0, 1-p0])
                m = np.array([-.8, .95])
                q, qx, qxx, qt = [B @ p for B in (density, dx, dxx, dt)]
                post = density*p/q[:, None]
                h = post @ m
                hx = (dx @ (p*m)-h*qx) / q
                variance = post @ (m*m) - h*h
                M = w @ (q*variance)
                dM = w @ (h*h*qt-2*h*(dt @ (p*m)))
                close(dM, 2*w @ (q*G*hx**2))
                cov = G*((post*score**2).sum(1) - (qx/q)**2)
                B = -x*qx/q
                A = G*(qxx/q-(qx/q)**2) + B
                close(cov, A - (post*radial).sum(1))
                assert dM <= 2*w @ (q*cov*variance) + 1e-11
                K = np.maximum(0, np.maximum(A, B))
                assert np.max(cov-K) <= cap + 1e-7
                for r in (1, 2, 8, 32):
                    P = (w @ (q*K**r))**(1/r)
                    assert dM <= 2*(cap*M + P*M**(1-1/r)) + 1e-8
                tests += 1
    return tests


def rare():
    for e in (.001, .04, .27):
        p = np.array([1-e, e, e, 1-e])/2
        H = sum(np.eye(4)-conditional(np.eye(4), p, mask) for mask in (1, 2))
        f = np.array([2, 0, 0, -2])
        close(H @ f, 2*e*f)
        close(conditional(f[:, None], p, 3), 0.)
    return 3


if __name__ == "__main__":
    for name, test in (("walls", walls), ("deletion paths", masks),
                       ("prediction", prediction), ("bands", bands), ("sphere", sphere),
                       ("heat", heat), ("rare", rare)):
        print(name, test())
