"""Finite identities for BA155, independent of the project code and network."""
import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
from math import atanh, cosh, exp, log, pi, sqrt
import numpy as np


def verify(bound, detail):
    if not bound:
        raise AssertionError(detail)


def close(left, right, tol=1e-10):
    if not np.allclose(left, right, atol=tol, rtol=tol):
        raise AssertionError(float(np.max(np.abs(np.array(left)-np.array(right)))))


def norm2(value):
    return np.sqrt(np.sum(np.abs(value)**2))


def variance(law, value):
    return np.sum(law * (value - np.sum(law * value))**2)


def triangular(p, q):
    return np.sum((p-q)**2/(2*(p+q)))


def su2_example(rng, n=6):
    """A point quadrature of the electric kernel, with a half-weight on each side."""
    pts = rng.normal(size=(n, 4))
    pts /= np.linalg.norm(pts, axis=1)[:, None]
    mag = np.exp(.35*pts[:, 0] + .15*pts[:, 1]**2)
    raw = mag[:, None]*np.exp(1.4*(pts@pts.T - 1))*mag[None, :]
    eig, vec = np.linalg.eigh(raw)
    verify(eig.min() > 0 and raw.min() > 0, "quadrature")
    return raw/eig.max(), eig/eig.max(), vec


class Example:
    """Lazification at k and a positive self-adjoint transfer matrix."""
    def __init__(self, eg, k, scale):
        raw, eig, self.vec = eg
        self.k = k
        self.log_eig = np.log1p((eig-1)*scale/k)
        self.T = np.eye(len(eig))*(1-scale/k) + raw*(scale/k)
        close(self.power(1), self.T)

    def power(self, time):
        return (self.vec*np.exp(time*self.log_eig))@self.vec.T

    def z(self, time):
        return np.sum(np.exp(time*self.log_eig))

    def logz(self, time):
        return log(self.z(time))

    def j(self, a, b):
        return .5*(self.logz(2*a)+self.logz(2*b))-self.logz(a+b)


def audit(eg, rng):
    raw, _, _ = eg
    a, b = 4, 11
    A, B = (np.linalg.matrix_power(raw, r) for r in (a, b))
    za, zb, zm = (np.trace(np.linalg.matrix_power(raw, r)) for r in (2*a, 2*b, a+b))
    p, q, mid = A*A/za, B*B/zb, A*B/zm
    j = log(sqrt(za*zb)/zm)
    close(mid, np.sqrt(p*q)*exp(j))
    close(np.sum(mid), 1)
    close(.5*np.sum(mid*np.log(mid**2/(p*q))), j)
    # Midpoint bridge densities and arbitrary mixtures as in PM39 and PM42.
    arc = raw@raw
    rows = (arc[:, None, :]*arc[None, :, :]).reshape(-1, len(raw))
    rows /= rows.sum(axis=1, keepdims=True)
    osc = 0.
    for x in rows:
        for y in rows:
            d = triangular(x, y)
            ratio = np.log(x/y)
            verify(d <= np.tanh((ratio.max()-ratio.min())/4)**2 + 1e-14, "PM42")
            osc = max(osc, d)
    for _ in range(32):
        f, g = rng.dirichlet(np.ones(len(rows))*.1, size=2)@rows
        verify(triangular(f, g) <= osc + 1e-14, "PM39")
    close(12*15/1024, 45/256)
    close((15/1024)/(2048*pi*pi/16), 15/(2**17*pi*pi))
    print("PM2, PM39, PM42, PM44  ok")


def moved(T, s, r, score, explicit=False):
    """Joint propagation of the two ends of ONE arc."""
    P = T.power
    ar, al = P(s+2*r), P(s-2*r)
    p, q = ar*al/T.z(2*s), ar*P(s-2*r+2)/T.z(2*s+2)
    L = P(r) if r else np.eye(len(ar))
    out = (L@(P(s)*score)@L)/ar
    if explicit:
        # Four indices a,x,y,b, independently enumerating both bridge cuts.
        joint = np.einsum("ax,xy,yb->abxy", L, P(s), L)/ar[:, :, None, None]
        close(joint.sum(axis=(2, 3)), 1)
        close(np.einsum("abxy,ab->xy", joint, p), P(s)**2/T.z(2*s))
        close(np.einsum("abxy,ab->xy", joint, q), P(s)*P(s+2)/T.z(2*s+2))
        close(out, np.einsum("abxy,xy->ab", joint, score))
    return p, q, out


def score_of(T, s):
    K = T.power
    p = K(s)**2/T.z(2*s)
    u = K(s+2)/K(s)
    mean = np.sum(p*u)
    return p, u, (T.k/2)*(u/mean-1)


def bridge_checks(T):
    k = T.k
    count = 0
    for s in (k//2, k, 2*k, 3*k):
        p, raw, f = score_of(T, s)
        K = T.power
        # Integrate the insertion at an interior step, i.e. K3/K1.
        i = s//3
        close((K(i)@(K(1)*(K(3)/K(1)))@K(s-1-i))/K(s), raw)
        V = np.sum(p*f*f)
        close(V, k*k/4*np.expm1(T.logz(2*s)+T.logz(2*s+4)-2*T.logz(2*s+2)), 2e-9)
        for r in (1, k//8, s//3):
            pr, qr, g = moved(T, s, r, f, True)
            close(np.sum(pr*g), 0)
            close(np.sum(qr*g)*k/2, V, 2e-9)
            verify(variance(pr, g) <= V+1e-11, "BA3")
            for clip in (.1, .5, sqrt(k)):
                h = np.clip(f, -clip, clip)
                _, _, out = moved(T, s, r, h)
                lhs = np.sum(p*f*h)*2/k
                close(lhs, np.sum((qr-pr)*out))
                H = norm2(np.sqrt(pr)-np.sqrt(qr))
                ub = 2*H*sqrt(variance(pr, out))+2*clip*H**2
                verify(lhs <= ub+1e-12, "BA11 before the limit")
            count += 1
        # Separately compute each annular conditional variance in BA23.
        prev, weight, before, ratio = f, p, V, 1.
        for j in range(1, 5):
            r = j*k//64
            pr, _, direct = moved(T, s, r, f)
            delta = r - (j-1)*k//64
            L = K(delta)
            cond = np.einsum("ax,xy,yb->abxy", L, K(s+2*(r-delta)), L)
            cond /= cond.sum(axis=(2, 3), keepdims=True)
            close(np.einsum("abxy,ab->xy", cond, pr), weight)
            pred = np.einsum("abxy,xy->ab", cond, prev)
            close(pred, direct)
            loss = np.einsum("abxy,abxy,ab->", cond, (prev-pred[:, :, None, None])**2, pr)
            ratio *= 1-loss/before
            close(ratio, variance(pr, direct)/V)
            before, weight, prev = variance(pr, pred), pr, pred
    return count


def summed(T):
    k = T.k
    K = T.power
    a, b = k//2, 16*k
    J = T.j(a, b)
    check, full, moved_cost, fixed_cost, log_distance = np.zeros(5)
    M = np.empty(b-a)
    mags = []
    for s in range(a, b):
        p, u, f = score_of(T, s)
        g = k/2*np.log(u)
        M[s-a] = np.sum(p*f**2)
        if s == a:
            continue
        w = min(s-a, b-s)
        check += .5*w*np.log1p(4*M[s-a-1]/k**2)
        full += 2*w*M[s-a]/k**2
        log_distance += 2*w*np.sum(p*(f-g+np.sum(p*g))**2)/k**2
        for r in (w//64, k//64):
            F = K(r) if r else np.eye(len(p))
            H = K(s+2*r)
            Q = H*K(s-2*r)/T.z(2*s)
            v = variance(Q, (F@(K(s)*f)@F)/H)
            verify(v <= M[s-a]+3e-12, "conditioned variance")
            mags.append(2*w*v/k**2)
    moved_cost, fixed_cost = np.sum(np.reshape(mags, (-1, 2)), axis=0)
    close(check, J, 2e-9)
    verify(max(moved_cost, fixed_cost) <= full + 1e-10, "BA5")
    # Verification of the overlap and normalization constants for BA19.
    depth, total = 0, 0.
    while True:
        h = (b-a)/2**(depth+2)
        if h < 1:
            break
        R = h/8
        for j in range(4):
            for c in (a+h+(2*j+1)*R, b-h-(2*j+1)*R):
                verify(c-4*R >= a and c+4*R <= b, "contained")
                total += T.j(c-4*R, c+4*R)
        depth += 1
    verify(total <= 20*J+1e-10, "BA19 overlap")
    print(f"BA5,8,9  k={k:3d}  J={J:.8f}  V={full:.8f}  "
          f"B={moved_cost:.8f}  fixed={fixed_cost:.8f}  "
          f"log rms={sqrt(log_distance):.6g}")
    return abs(J-full), log_distance


def check_glaeser(rng):
    tested = 0
    # Include examples positive on the mesh, negative between its vertices.
    for m in (5, 9, 17, 65):
        x = np.arange(-m, m+1)/m
        for _ in range(90):
            f = np.polynomial.Polynomial(rng.normal(size=8))
            f -= min(f(x))
            g = f(x)
            M = max(sum(abs(f.deriv(j).coef)) for j in (1, 2))
            verify((sqrt(abs(g[m+1]))-sqrt(abs(g[m])))**2 <= 20*M/m**2, "BA15")
            tested += 1
        g = (x-.5/m)**2-.24/m**2
        verify(min(g) > 0 and -.24/m**2 < 0, "mesh")
        verify((sqrt(g[m+1])-sqrt(g[m]))**2 < 10/m**2, "BA15 mesh")
    print(f"BA15  {tested} polynomial grids and 4 sign-changing interiors")


def analytic_examples(T):
    """Tensor powers test the affine invariance and the large-curvature branch."""
    c, R = 3*T.k//2, T.k//4
    X = T.j(c-4*R, c+4*R)
    lo, hi = T.logz(2*(c-4*R)), T.logz(2*(c+4*R))
    ell = lambda x: .5*(lo+hi)+(hi-lo)*x/8
    def G(v):
        return np.exp(-ell(v)/2)*T.power(c+R*v)
    def f(t):
        return T.logz(2*(c+R*t))-ell(t)
    def curvature(t):
        u = 2*R*T.log_eig
        p = np.exp(2*(c+R*t[:, None])*T.log_eig)
        p /= p.sum(axis=1)[:, None]
        return (p@(u*u))-(p@u)**2
    nodes, weights = np.polynomial.legendre.leggauss(32)
    y = (nodes+1)*18
    z, integrator = np.exp(-y), 18*weights*y*np.exp(-y)
    cnt, high, max_ratio = 0, 0, 0.
    for offset in range(-R, R+1, R//8):
        x = offset/R
        s = c+offset
        r = R//4
        p, q, _ = moved(T, s, r, np.ones_like(T.T))
        affinity = min(1., float(np.sum(np.sqrt(p*q))))
        for eta in (0, .2+.3j, -.6+.1j):
            u, v = x+.5, x-.5+eta
            close(norm2(G(v))**2, exp(f(v.real)))
            verify(np.sum(abs(G(u)*G(v))) <= 1+1e-12, "BA14")
            if eta == 0:
                close(np.sum(G(u)*G(v)), exp(f(x)))
        integral = integrator@(curvature(x+z)+curvature(x-z))
        for d in (1, 4, 64, 512, 4096):
            Xd = d*X
            H = sqrt(-2*np.expm1(d*log(affinity)))
            scale = sqrt(Xd) if Xd <= 1 else d*(X+integral)
            max_ratio = max(max_ratio, R*H/scale)
            high += int(Xd > 1)
            cnt += 1
    verify(0 < high < cnt and np.isfinite(max_ratio), "both BA13 regimes")
    print(f"BA13-18  {cnt} tensor points, {high} with X>1, sample max R H/L={max_ratio:.6g}")


def alternating(s):
    # Full circle of 2s sites, even and odd coordinates in distinct arrays.
    M = np.array([[1., .25], [.25, .95]])
    bits = np.array([[(i>>j)&1 for j in range(s)] for i in range(1<<s)])
    p = np.ones((1<<s, 1<<s))
    for j in range(s):
        p *= M[bits[:, j, None], bits[None, :, j]]
        p *= M[bits[:, (j+1)%s, None], bits[None, :, j]]
    p /= p.sum()
    pe, po = p.sum(axis=1), p.sum(axis=0)
    norm = p/np.sqrt(pe[:, None]*po[None, :])
    B = norm@norm.T
    # Restrict the spectral calculation to F's symmetry sector for the larger ring.
    # The propagation identities below still use all states, including the outer G.
    if s == 10:
        indices = np.arange(1<<s)
        refl = bits[:, -np.arange(s)]@(1<<np.arange(s))
        half = np.roll(bits, s//2, axis=1)@(1<<np.arange(s))
        labels = np.minimum.reduce([indices, refl, half, half[refl]])
        _, ids, counts = np.unique(labels, return_inverse=True, return_counts=True)
        d = len(counts)
        compact = np.bincount((ids[:, None]*d+ids).ravel(), weights=B.ravel())
        compact = compact.reshape(d, d)/np.sqrt(counts[:, None]*counts[None, :])
        eig, small_vec = np.linalg.eigh(compact)
        vec = small_vec[ids]/np.sqrt(counts[ids, None])
    else:
        eig, vec = np.linalg.eigh(B)
    close(eig[-1], 1.)
    close(B@np.sqrt(pe), np.sqrt(pe))
    gap = 1-eig[-2]
    if s == 4:
        # Compute the local generator on all 256 states before any projection.
        mass = p.reshape(-1)
        H = np.zeros((mass.size, mass.size))
        ids = np.arange(mass.size)
        for j in range(2*s):
            other = ids ^ (1<<j)
            z = mass[ids]+mass[other]
            H[ids, ids] += mass[other]/z
            H[ids, other] -= np.sqrt(mass[ids]*mass[other])/z
        gamma = np.linalg.eigvalsh(H)[1]
        b = 4.  # self and two neighbours, plus one
        g0 = (1+sqrt(b/(2*gamma)))**(-2)
        verify(gap >= g0 and gamma > 0, "BA28")
        print(f"BA28  full heat-bath gap={gamma:.6g}, B gap={gap:.6g}, bound={g0:.6g}")
        return
    m = (s-1)//4
    r = 2*m
    P = lambda t: np.linalg.matrix_power(M, t)
    F = (P(s+2)/P(s))[bits[:, 0], bits[:, s//2]]
    F -= pe@F
    f = np.sqrt(pe)*F
    close(vec@(vec.T@f), f)
    W = 2*bits[:, -r//2]+bits[:, (s+r)//2]
    G = (np.bincount(W, weights=pe*F)/np.bincount(W, weights=pe))[W]
    g = np.sqrt(pe)*G
    close((P(r)@(P(s)*(P(s+2)/P(s)-np.trace(P(2*s+2))/np.trace(P(2*s))))@P(r)
           /P(s+2*r)).reshape(-1)[W], G)
    c = (g@g)/(f@f)
    v = f.copy()
    for _ in range(m+1):
        close(g@v, g@g)
        v = B@v
    for eps in (.08, .12, .25, .5, .7):
        mass = np.sum((vec[:, eig >= 1-eps].T@f)**2)/(f@f)
        verify(c <= mass + cosh(2*m*atanh(sqrt(eps)))**(-2)+1e-11, "BA26")
    verify(c <= cosh(2*m*sqrt(gap))**(-2)+1e-12, "B spectral bound")
    for q in (1, 2, 3, 7):
        v = f.copy()
        for _ in range(q):
            v = B@v
        rho = (v@v)/(f@f)
        verify(sqrt(c) <= sqrt(rho)+4*exp(-m*m/q)+1e-11, "BA27")
    print(f"BA26-27  2s={2*s}, exact fraction={c:.6g}, degree={m}")


def su2_forces(rng):
    # Product quadrature for Haar on S^3. Six prescribed staples give a genuine
    # Wilson conditional heat bath, without a model for the law of the staples.
    theta = np.arange(1, 25)*pi/25
    z, wz = np.polynomial.legendre.leggauss(12)
    phi = np.arange(24)*2*pi/24
    t, y, h = (v.ravel() for v in np.meshgrid(theta, z, phi, indexing="ij"))
    weights = np.broadcast_to((2*np.sin(theta)**2/25)[:, None, None]
                              *wz[None, :, None]/48, (24, 12, 24)).ravel()
    a = np.sin(t)*np.sqrt(1-y**2)
    x = np.stack([np.cos(t), np.sin(t)*y, a*np.cos(h), a*np.sin(h)], axis=1)
    close(weights.sum(), 1.)
    close(np.sum(x*x, axis=1), 1.)
    energies = []
    for _ in range(8):
        staples = rng.normal(size=(6, 4))
        staples /= np.linalg.norm(staples, axis=1)[:, None]
        W = 1.1*staples.sum(axis=0)
        p = weights*np.exp(x@W)
        p /= p.sum()
        u = staples[0]
        value = (x@u)+.35*(x@u)**2
        # For v_i=grad(x_i), div v_i=-3 x_i.
        D = (3+x@W)[:, None]*x-W
        grad = (1+.7*(x@u))[:, None]*(u-(x@u)[:, None]*x)
        close(p@D, 0, 1e-11)
        close((p*value)@D, p@grad, 1e-11)
        # Include a dependent direction and a bounded, non-polynomial residual.
        test = np.tanh(x@staples[2])
        D = np.column_stack((D, D[:, 1]+D[:, 2], test-p@test))
        D = D/np.sqrt(p@(D*D))
        M, q = D.T@(p[:, None]*D), (p*value)@D
        best = q@np.linalg.pinv(M)@q
        lower = (q@q)/np.max(np.sum(abs(M), axis=1))
        verify(lower <= best+1e-12 and best <= variance(p, value)+1e-12, "BA31-33")
        energies.append(best/variance(p, value))
    print(f"BA30-31,33  8 S^3 heat baths, min captured fraction={min(energies):.6g}")

    # Endpoints vary on S^3. Only interior integrations use a discrete quadrature.
    pts = rng.normal(size=(9, 4))
    pts /= np.linalg.norm(pts, axis=1)[:, None]
    x0, y0, v = pts[:3]
    v = v - x0*(v@x0)
    v /= np.linalg.norm(v)
    mag = np.exp(.3*pts[:, 0])
    T = mag[:, None]*np.exp(2.2*(pts@pts.T))*mag[None, :]
    scale = np.linalg.eigvalsh(T)[-1]
    T /= scale
    P = lambda d: np.linalg.matrix_power(T, d)
    end = lambda z: np.exp(.3*z[0]+2.2*(pts@z))*mag/scale
    s = 3
    A = P(s+2)/P(s)
    force = .3*v[0]+2.2*(pts@v)
    phi = lambda h: np.cos(h)*x0+np.sin(h)*v
    outer = lambda m: (end(x0)*force)@P(m-2)@end(y0)/(end(x0)@P(m-2)@end(y0))
    raw = lambda h: end(phi(h))@P(s)@end(y0)/(end(phi(h))@P(s-2)@end(y0))
    eps = 2.e-5
    close((raw(eps)-raw(-eps))/(2*eps), raw(0)*(outer(s+2)-outer(s)), 1e-8)
    for r in (1, 2, 3):
        pred = P(r-1)@(P(s)*A)@P(r-1)@end(y0)
        baseline = P(2*r+s-2)@end(y0)
        value = lambda h: (end(phi(h))@pred)/(end(phi(h))@baseline)
        cov = (end(x0)*force)@(pred-value(0)*baseline)/(end(x0)@baseline)
        close((value(eps)-value(-eps))/(2*eps), cov, 1e-8)
    print("BA32  4 moving endpoint derivatives ok")


def physical_diagnostics():
    # BA35: a narrow two-level peak makes a coarser physical grid unreliable.
    xstar = 33/4
    def peak(M, m):
        x = .5+(16-.5)*(np.arange(m)+.5)/m
        z = M*abs(x-xstar)
        return M*np.mean(np.exp(-2*z)/(1+np.exp(-2*z))**2)
    coarse, fine = [], []
    for n in (2, 3, 4, 5):
        coarse.append(peak(4**n, 2**n))
        fine.append(peak(4**n, 4**n))
    verify(max(np.diff(coarse)) < 0 and min(fine) > 0, "BA35 narrow peak")
    # BA37 from a direct four-point Gaussian conditional covariance.
    for w in (.001, .2, pi/2, pi, 10.):
        for alpha in (.01, .08, .2, .4):
            times = np.array([0., 1., -alpha, 1+alpha])
            distance = abs(times[:, None]-times)
            cov = np.cosh(w*(1-distance))/np.sinh(w)/(2*w)
            U = np.array([[1, 1], [1, -1]])/sqrt(2)
            form = U.T@np.diag([-1, 1]/np.diag(U@cov[:2, :2]@U.T))@U
            observed = cov[:2, 2:]@np.linalg.solve(cov[2:, 2:], cov[2:, :2])
            var = lambda c: 2*np.trace(form@c@form@c)
            plus = np.cosh(w*(.5-alpha))/np.cosh(w*(.5+alpha))
            minus = np.sinh(w*(.5-alpha))/np.sinh(w*(.5+alpha))
            close(var(observed)/var(cov[:2, :2]), (plus**2+minus**2)/2, 2e-8)
    def jpair(w):
        return log(np.expm1(-16.5*w)**2/(np.expm1(-w)*np.expm1(-32*w)))
    close(jpair(1e-7), log(33**2/128), 1e-10)
    print(f"BA35,37  coarse peak/M={coarse[-1]:.3g}, fine={fine[-1]:.3g}, "
          f"20 oscillator projections, Jpair(pi)={jpair(pi):.8f}")


def tests():
    rng = np.random.default_rng(155)
    eg = su2_example(rng)
    audit(eg, rng)
    print("BA2-4, BA10-11, BA23  bridge cases",
          sum(bridge_checks(Example(eg, k, scale))
              for k in (64, 128, 256) for scale in (.12, 1.3, 3.1)))
    err = [summed(Example(eg, k, .54)) for k in (64, 128, 256)]
    verify(np.all(np.diff(np.array(err), axis=0) < 0), "refinement")
    check_glaeser(rng)
    analytic_examples(Example(eg, 4096, 1.05))
    for s in (4, 6, 10):
        alternating(s)
    su2_forces(rng)
    physical_diagnostics()
    print("Finite checks passed. The physical low-temperature bound remains open.")


if __name__ == "__main__":
    tests()

