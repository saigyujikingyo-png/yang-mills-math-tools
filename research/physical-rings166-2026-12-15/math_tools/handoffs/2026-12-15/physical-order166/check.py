"""OD166 independent arithmetic checks.  No files, sampling of lattice fields or network."""

from fractions import Fraction as F
from itertools import combinations, product
import math

import numpy as np


rng = np.random.default_rng(1660319)


def close(a, b, tol=2e-11):
    np.testing.assert_allclose(a, b, rtol=tol, atol=tol)


def norm2(a):
    return float(np.vdot(a, a).real)


def cross(a):
    x, y, z = a
    return np.array([[0, -z, y], [z, 0, -x], [-y, x, 0]])


def mult(a, b, *tail):
    """Hamilton product in scalar-first coordinates."""
    c = np.r_[a[0]*b[0] - a[1:] @ b[1:],
              a[0]*b[1:] + b[0]*a[1:] + cross(a[1:]) @ b[1:]]
    return mult(c, *tail) if tail else c


def inv(q):
    return q * [1, -1, -1, -1]


def unitq():
    q = rng.normal(size=4)
    return q / np.linalg.norm(q)


def qi(z):
    return np.r_[0., z]


def check_plaquette():
    # OD14–15. Work directly with the four links, varying their original frames.
    # All differentiations use different spheres, so first-order insertions suffice.
    n = 96
    min_ratio = np.inf
    for l in range(n):
        a, b, r, s = (unitq() for _ in range(4))
        if l % 3:
            s = mult(inv(a), r, b) * (-1 if l % 3 == 2 else 1)
        p = mult(a, s, inv(b), inv(r))
        c, f = p[0], p[1:]
        z, v = rng.normal(size=(2, 3))
        if l % 5 == 0:
            v = -mult(inv(r), qi(z), r)[1:]
        y = mult(r, qi(v), inv(r))[1:]
        az = mult(qi(z), a)
        bv = -mult(inv(b), qi(v))
        # Spatial cross Hessian of 1 - Re(a s b^{-1} r^{-1}).
        mixed = -mult(az, s, bv, inv(r))[0]
        close(mixed, -z @ (c*y + cross(f) @ y))
        matrix = np.empty((3, 3))
        for j, h in enumerate(np.eye(3)):
            dr = -mult(inv(r), qi(h))
            for k, u in enumerate(np.eye(3)):
                ds = mult(qi(u), s)
                matrix[j, k] = -(mult(az, ds, inv(b), dr)[0]
                                  + mult(a, ds, bv, dr)[0])
        d, bsum = z-y, z+y
        direct = norm2(matrix)
        close(direct, norm2(d) + 2*norm2(bsum) - norm2(c*d + cross(bsum) @ f))
        lower = norm2(bsum) + norm2(f)*norm2(d)
        assert direct + 2e-12 >= lower/3
        if lower > 1e-16:
            min_ratio = min(min_ratio, direct/lower)
        if l % 3:
            close(direct, 2*norm2(bsum))
    # A U(1) face at the identity loses the bracket. Compare with SU(2).
    z = np.array([1., 0., 0.])
    close(norm2(cross(2*z)), 8.)
    close(z @ cross(2*z) @ z, 0.)
    print(f"OD15  {n} mixed link derivatives including ±1, min ratio {min_ratio:.6f}")


def kron4(A):
    return np.kron(A, np.eye(3))


def symbol(k, a, v):
    """Centered symbols with an explicit three-dimensional color factor."""
    s, u = 2*np.sin(k/2), np.cos(k/2)
    r = s @ s
    S = np.kron(s[:, None], np.eye(3))
    T = np.vstack([-2j*ui*cross(vi) for ui, vi in zip(u, v)])
    A = kron4(np.diag(a))
    K = r*np.eye(12) - S @ S.T
    W = np.kron(np.eye(4), S.T @ T)
    H = (S @ T.conj().T + T @ S.T - W)/r
    dot = 2*np.kron(np.eye(4), S.T @ A @ T) - S @ T.conj().T @ A - A @ T @ S.T
    D = K @ A @ H + H @ A @ K + dot
    P = K / r
    close(H @ S, T)
    close(K @ A @ T + dot @ S, 0)
    close(D @ S, 0)
    close(D, D.conj().T)
    close(K @ D @ K, r*r*D)
    close(D, P @ (A @ S @ T.conj().T + T @ S.T @ A - 2*W @ A
                  + 2*np.kron(np.eye(4), S.T @ A @ T)) @ P)
    return D


def check_symbol():
    n = 18
    for _ in range(n):
        k = rng.uniform(-np.pi, np.pi, size=4)
        a = rng.normal(size=4)
        v = rng.normal(size=(4, 3))
        D = symbol(k, a, v)
        close(symbol(k, np.ones(4), v), 0)
        close(symbol(k, a+2.5, v), D)
        # Sign averaging in momentum eliminates off-axis input cross terms.
        total = sum(norm2(symbol(k*eps, a, v)) for eps in product([-1, 1], repeat=4))/16
        s, u = 2*np.sin(k/2), np.cos(k/2)
        r = s @ s
        b = s / np.sqrt(r)
        diagonal = 0.
        for i in range(4):
            vi = np.zeros_like(v)
            vi[i] = v[i]
            D_i = symbol(k, a, vi)
            diagonal += norm2(D_i)
            axial = 4*b[i]**2 * norm2(a-a[i])
            transverse = 2*sum((b[j]*b[l]*(a[j]-a[l]))**2
                               for j, l in combinations([h for h in range(4) if h != i], 2))
            close(norm2(D_i), 8*r*u[i]**2*norm2(v[i])*(axial+transverse))
        close(diagonal, total)
        # Restore the start rather than midpoint phases and shift each period.
        def uncenter(k):
            phase = np.repeat(np.exp(.5j*k), 3)
            return phase[:, None]*symbol(k, a, v)*phase.conj()[None, :]
        for e in np.eye(4):
            close(uncenter(k+2*np.pi*e), uncenter(k))
        close(uncenter(-k), uncenter(k).conj())
        # Check finite Laurent support in each variable, along nonzero sections.
        for e in np.eye(4):
            rows = []
            for t in 2*np.pi*np.arange(13)/13:
                k1 = k + e*t
                r1 = norm2(2*np.sin(k1/2))
                rows.append(r1*uncenter(k1))
            close(np.fft.fft(rows, axis=0)[4:-3]/13, 0)
    print(f"OD24–25,31  {n} full color symbols, transversality, parity, finite support")


def integrate(n):
    """Split [0,pi]^4 by its largest coordinate, then remove the radial singularity."""
    g, w = np.polynomial.legendre.leggauss(n)
    g, w = (g+1)/2, w/2
    y, z, t = g[:, None, None], g[None, :, None], g[None, None, :]
    W = w[:, None, None]*w[None, :, None]*w[None, None, :]
    total = np.zeros(8)
    for q, weight in zip(g, w):
        Q, Y, Z, T = [4*np.sin(np.pi*q*x/2)**2 for x in (1, y, z, t)]
        r = Q+Y+Z+T
        density = W*weight*q**3
        for i, j, l in ((Q,Y,Z), (Y,Q,Z), (Y,Z,Q), (Y,Z,T)):
            terms = (1/r, 16*(1-i/4)*i/r**2, 8*(1-i/4)*j*l/r**3,
                     i*i/r**3, j*l/r**3, (1-j/4)*j*l/r**3, j*l/r**2, 1.)
            total += np.array([np.sum(density*u) for u in terms])
    return total


def check_integrals():
    one = integrate(16)
    two = integrate(22)
    close(one, two, 1e-13)
    g, A, B = two[:3]
    close(two, [.154933390231060, 8*g-1, (g+np.pi**-2)/6,
                g/8-1/(32*np.pi**2), g/24+1/(96*np.pi**2), g/48, g/3, 1.], 2e-13)
    assert g > 9/64 and A > B > 0
    gram = np.eye(4)-np.ones((4, 4))/4
    for i in range(4):
        M = np.zeros((4,4))
        for j, k in combinations(range(4), 2):
            diff = np.eye(4)[j]-np.eye(4)[k]
            M += (A if i in (j, k) else B)*np.outer(diff, diff)
        close(M, (A+3*B)*gram + 4*(A-B)*np.outer(gram[i], gram[i]))
        close(np.linalg.eigvalsh(M), [0., A+3*B, A+3*B, 4*A])
    print(f"OD30–31  g4={g:.14f}, A={A:.12f}, B={B:.12f}, "
          f"transverse floor={A+3*B:.12f}")


def sym(a):
    return .5*(a + a.T)


def gaussian_setup(n):
    # Independent deterministic Gauss-Hermite product integration up to degree five.
    grid = np.array(list(product(range(3), repeat=n)))
    x = np.array([-np.sqrt(3.), 0., np.sqrt(3.)])[grid]
    weight = np.prod((np.array([1., 4., 1.])/6)[grid], axis=1)
    return x, weight


def check_gaussian():
    # Exact flat derivative model with noncommuting B, T, U and diagonal A.
    # Its use is limited to checking index order and factors of two in OD27–29.
    n = 5
    z, weight = gaussian_setup(n)
    for _ in range(20):
        root = rng.normal(size=(n,n))
        B = root @ root.T/n + .3*np.eye(n)
        x = np.linalg.solve(np.linalg.cholesky(B).T, z.T).T
        T, U = [sym(rng.normal(size=(n,n))) for _ in range(2)]
        A = np.diag(rng.normal(size=n))

        def psi(T):
            # Two applications of -div + B x.
            return ((x @ B @ T)*(x @ B)).sum(axis=1) - np.trace(B @ T)

        def act(T):
            # Apply -tr(A Hessian) + (B x)^T A grad directly.
            H = 2*B @ T @ B
            return ((x @ H)*(x @ B @ A)).sum(axis=1) - np.trace(A @ H)

        def pushed(T):
            return T @ B @ A + A @ B @ T

        def inner(T, U):
            return 2*np.trace(T @ B @ U @ B)

        close(psi(T) @ weight, 0.)
        close(act(T), psi(pushed(T)))
        close((weight*psi(T)) @ psi(U), inner(T, U))
        close((weight*psi(T)) @ act(U), inner(T, pushed(U)))
        close((weight*act(T)) @ act(U), inner(pushed(T), pushed(U)))
    print("OD27–29  20 Gaussian identities by 5D Gauss-Hermite quadrature")


def hats(n, d):
    # n translated triangular windows on a periodic chain.
    i = np.arange(n)
    m = ((i[:, None]-i[None,:]) % n)
    weights = np.where(m < d, np.minimum(m+1, d-m), 0.)
    if d == n:
        weights[:] = 1.
    return weights/weights.sum(axis=0)


def check_windows():
    # Exact OU generator on the entire second Gaussian chaos.
    # B couples adjacent sites. J_y need not commute with the update generator.
    for n in (7, 11):
        for coupled in (True, False):
            L = np.eye(n) - np.roll(np.eye(n), 1, axis=0)
            B = np.eye(n) + .42*L.T @ L if coupled else np.eye(n)
            root = np.linalg.cholesky(B)
            f, g = [sym(rng.normal(size=(n,n))) for _ in range(2)]

            def act(mask, p):
                C = root.T @ np.diag(mask) @ root
                return C @ p + p @ C

            def energy(mask, p, s):
                C = root.T @ np.diag(mask) @ root
                lam, V = np.linalg.eigh(C)
                lam[abs(lam) < 1e-11] = 0.
                assert lam.min() >= 0.
                rates = lam[:,None] + lam[None,:]
                if s == np.inf:
                    scale = rates > 0.
                elif s == -1:
                    scale = np.divide(1., rates, where=rates > 0., out=np.zeros_like(rates))
                else:
                    scale = -np.expm1(-s*rates)
                return 2*np.sum(scale*(V.T @ p @ V)**2)

            Jg = act(np.ones(n), g)
            prod = 2*np.vdot(Jg, g)
            dot = 2*np.vdot(Jg, f)
            for d in (1, 2, 3, n-1, n):
                phi = hats(n, d)
                cd = norm2(phi[0])
                close(phi.sum(axis=0), 1.)
                close((phi**2).sum(axis=0), cd)
                assert .99/d < cd < 2/d
                step = norm2(phi[0]-phi[1])
                assert step < 13*cd/d**2
                Jyg = [act(w, g) for w in phi]
                close(sum(Jyg), Jg)
                sqsum = 2*sum(norm2(p) for p in Jyg)
                inverse = sum(energy(w>0., p, -1) for w, p in zip(phi, Jyg))
                assert inverse <= cd*prod + 1e-9
                # Exact difference identity before the bound in OD33.
                atoms = np.array([act(w, g).ravel() for w in np.eye(n)])
                gram = 2*atoms @ atoms.T
                difference = -np.sum((cd-phi.T @ phi)*gram)
                close(sqsum-2*cd*norm2(Jg), difference)
                if coupled:
                    assert difference <= .42*step*prod + 1e-9
                    local = 6/d**2
                else:
                    assert difference < 1e-9
                    local = 0.
                for s in (1e-4, .3, 1., 47., np.inf):
                    update = sum(energy(w>0., f, s) for w in phi)
                    assert dot**2 <= update*(sqsum+inverse/s) + 1e-8
                    assert dot**2 <= update*cd*(2*norm2(Jg)+(local+1/s)*prod) + 1e-8
    x = np.logspace(-9, 9, 200)
    close((x/(1+x))**2 + x/(1+x)**2, x/(1+x))
    assert np.all(x/(1+x) >= -.5*np.expm1(-x))
    print("OD12,33–34a  100 window and time pairs, with and without interlayer coupling")


def check_powers():
    # SU20a and the enlarged p in BA58.
    assert 4*F(3,16)-1 == -F(1,4)
    assert F(29,48)-F(5,8) == -F(1,48)
    assert F(1,2)-F(7,12) < -F(1,14)
    p, q = F(1,48), F(1,128)
    alpha, box = F(7,4), F(3,16)
    tails = [F(5,8)-(alpha+2)*box, (2-alpha)*box-F(1,7),
             2*p-F(3,8), (6-alpha)*p-F(1,7), -(1+alpha)*p]
    assert tails[0] == -F(5,64) and tails[1] == F(3,64)-F(1,7)
    assert max(tails) < -2*p and q == 3*p/8
    assert -1 + F(15,8)*F(3,8) == -F(19,64)
    linear = (5*q/2-p, 7*q/2-3*p/2, 11*q/2-F(1,20))
    assert max(linear) == -F(1,768)
    assert 15*q-F(1,6) < -5*q
    # OD32 dyadic matrix sum. Include sub-unit and infinite update times.
    for top in (1, 27, 32, 257, 65531, 2**42+13):
        N = 2.**np.arange(top.bit_length())
        M, K = N[:, None], N[None, :]
        for t in (1e-5, .9, 1, 3.5, top/7, 1e18, np.inf):
            for d in (1., 2., 75., np.inf):
                a = 1./(1/N+1/t+1/d**2)
                R = min(t, d*d, top)
                target = R*(1+math.log(top/max(1, R)))
                assert .2*target <= sum(a) <= 4*target
                G = (np.minimum(M,K)/np.maximum(M,K))**4
                G *= 1/np.maximum(M,K) + 1/t + 1/d**2
                assert a @ G @ a <= (32/15+1e-12)*sum(a)
    print("SU20a, BA58, OD20–23,32–34  rational exponents and dyadic sums")


def check_phases():
    for side in (1., 3.):
        a = side/2**18
        em = lambda x: 2*math.asinh(math.sin(math.pi*a/x))/a
        pair = lambda x: 8*math.sin(math.pi*a/x)**2/a**2
        close(side*em(side), 2*math.pi, 2e-10)
        close(side**2*pair(side), 8*math.pi**2, 2e-10)
        assert side*em(side*2**14) < .001
        assert side**2*pair(side*2**14) < 1e-6
    v = 1/np.tanh(np.pi*np.array([1., 3.])/32)
    ratio = 2*np.sqrt(v[0]*v[1])/v.sum()
    assert 0 < ratio**6 < ratio**2 < 1
    for b in (1, 3):
        h = np.exp(-np.outer(np.arange(1, 4), [0., .7, 1.2, 3.33])).sum(axis=1)**b
        assert h[1]**2 < h[0]*h[2]
    def theta(t):
        if t < 1.:
            return theta(1/t)/np.sqrt(t)
        return np.exp(-np.pi*t*np.arange(-12,13)**2).sum()

    def flux(x,y,z=1.,rho=.73,g=1.23):
        return np.array([np.prod([(theta(j*rho*g**2*ell**2/(y*z))
                                   * theta(j*rho/g**2*ell**2/(y*z)))**3
                                  for ell in (x,y,z)]) for j in (1,2,3)])

    square = flux(200.,200.)
    close(square[0]*square[2]/square[1]**2,64/27)
    close(flux(200.,3.),flux(400.,3.))
    # A finite ferromagnetic Ising path between two monitored slices.
    spins = np.array([-1.,1.])
    for beta in (.12,.23,.41,.68):
        link = np.exp(beta*np.outer(spins,spins))
        P = np.eye(2)
        expected = 1.
        for field in (.4,-.3,.15,-.2,.6,.3):
            P = P @ link @ np.diag(np.exp(field*spins))
            expected *= 2*np.sinh(2*beta)
        assert np.linalg.det(P) > 0
        close(np.linalg.det(P),expected,1.e-9)
    print("Controls  compact circle, Maxwell orders and fluxes, heat convexity, Ising path")


def check_spatial_force():
    # OD39. Extract the full four-by-four coefficient of each electric force.
    I = np.eye(4)
    for _ in range(50):
        a, b = unitq(), unitq()
        z, v = rng.normal(size=(2, 3))
        az, bv = mult(qi(z), a), -mult(inv(b), qi(v))

        def electric(r, s):
            return -(mult(az, s, inv(b), inv(r))[0] + mult(a, s, bv, inv(r))[0])

        M = np.array([[electric(r, s) for s in I] for r in I])
        close(norm2(M), 4*(norm2(z)+norm2(v)))
        assert np.linalg.norm(M, 2)**2 <= norm2(M)/2 + 1e-12
        r, s = unitq(), unitq()
        close(r @ M @ s, electric(r, s))
        assert norm2(M @ (I - np.outer(s, s))) >= norm2(M)/2 - 1e-11
    # S^3 tilted by exp(t r_0), reduced to the polar angle with weight sin^2.
    y, w = np.polynomial.legendre.leggauss(180)
    q = np.pi*(1+y)/2
    cosine = np.cos(q)
    for t in (0., .1, 1., 2., 6., 30., 200., 1000.):
        mu = w*np.exp(t*(cosine-1))*np.sin(q)**2
        mu /= np.sum(mu)
        transverse = mu @ (1-cosine**2)
        close(t*transverse, 3*mu @ cosine, 1e-10)
        assert (1+t)*transverse >= .7
    print("OD37–40  50 electric forces, 8 tilted-sphere quadratures")


def mat_function(a, fun):
    vals, vecs = np.linalg.eigh(a)
    return (vecs*fun(vals)) @ vecs.T


def check_insertions():
    n = 12
    I = np.eye(n)
    # Reversible finite chain. Six raw labels are exactly fixed by a time-edge step.
    h = np.eye(n//2)[np.arange(n)//2]/np.sqrt(n)
    Pi = (n//2)*(h @ h.T)
    close(Pi @ Pi, Pi)
    close(Pi @ h, h)
    local = [np.outer(I[2*k]-I[2*k+1], I[2*k]-I[2*k+1])*.5 for k in range(n//2)]

    def mismatch(P):
        # Sum the endpoint pair probabilities, with uniform initial law.
        return np.sum(P*(1-(n//2)*2*h @ h.T))/n

    for _ in range(10):
        rates = sym(rng.random(size=(n,n)))/n
        H = np.diag(rates.sum(axis=1)) - rates + (I-Pi)
        assert norm2(Pi @ H-H @ Pi) > 1e-6
        a = float(rng.uniform(.25, 6))
        T = mat_function(H, lambda x: np.exp(-a*x))
        R = np.linalg.inv(I+a*H)
        close(np.vdot(h, (I-R) @ h), mismatch(R))
        close(Pi @ T @ T @ Pi - (Pi @ T @ Pi) @ (Pi @ T @ Pi),
              Pi @ T @ (I-Pi) @ T @ Pi)
        # OD38 limit by direct differentiation at t=0.
        small = 1.e-5
        T0 = mat_function(H, lambda x: np.exp(-small*x))
        close(norm2((I-Pi) @ T0 @ h)/small**2, norm2((I-Pi) @ H @ h), 5e-6)
        for s in (.05, 1., 15., np.inf):
            B = sum(local)*(-np.expm1(-s))
            M = I-B/len(local)
            close(M @ h, h)
            close(mismatch(T @ M @ T)-mismatch(T @ T),
                  np.vdot(T @ h, B @ T @ h)/len(local))
            for theta in (.01, 1., 20.):
                s0 = min(s, 1/theta)
                B0 = sum(local)*(-np.expm1(-s0))
                # Finite product clocks give the same generator as their sum.
                Rp = np.linalg.inv(I+a*(H+theta*B))
                close(mismatch(Rp)-mismatch(R), np.vdot(h, (R-Rp) @ h))
                order = R-Rp-.5*a*theta*R @ B0 @ R
                assert np.linalg.eigvalsh(order)[0] > -2.e-12
                # Independently verify integration over the exponential clock.
                K = mat_function(H+theta*B, lambda x: 1/(1+a*x))
                close(K, Rp)
    print("OD38,42–45  40 midpoint and 120 Poisson insertions on noncommuting kernels")


def check_label_space():
    # OD46–48. Check restriction of the minimization to a subspace, then a
    # nontrivial low-rank time projection on a noncommuting label table.
    n, k = 20, 7
    for _ in range(20):
        raw = rng.normal(size=(n,n))
        H = raw @ raw.T / n
        A = np.linalg.qr(rng.normal(size=(n,k)))[0]
        basis = np.linalg.qr(rng.normal(size=(n,n-5)))[0]
        Pi = basis @ basis.T
        a, theta = rng.uniform(.2, 3., size=2)
        R = np.linalg.inv(np.eye(n)+a*H)
        Rth = np.linalg.inv(np.eye(n)+a*(H+theta*(np.eye(n)-Pi)))
        Rsp = basis @ np.linalg.inv(basis.T @ (np.eye(n)+a*H) @ basis) @ basis.T
        Q = A.T @ (np.eye(n)-R) @ A
        Qth = A.T @ (np.eye(n)-Rth) @ A
        Qsp = A.T @ (np.eye(n)-Rsp) @ A
        assert np.linalg.eigvalsh(Qsp-Qth).min() > -1e-11
        assert np.linalg.eigvalsh(Qth-Q).min() > -1e-11
        for op, expected in ((R,Q), (Rsp,Qsp)):
            u = op @ A
            close((A-u).T @ (A-u) + a*u.T @ H @ u, expected)
        T = raw.T @ A / np.sqrt(n)
        W = raw.T @ R @ A / np.sqrt(n)
        S = T.T @ T
        close(W.T @ T, Q/a)
        # Evaluate the matrix lower bound before and after masking.
        for z in (np.ones(n), rng.random(n)):
            ZW = z[:,None]*W
            lower = ZW.T @ T @ np.linalg.inv(np.eye(k)+S) @ T.T @ ZW
            assert np.linalg.eigvalsh(ZW.T @ ZW-lower).min() > -1e-10
            if np.all(z == 1):
                close(lower, Q @ np.linalg.solve(np.eye(k)+S, Q)/a**2)
    print("OD46–48  20 label-space restrictions, weighted Gram comparisons")


def check_central():
    # OD49–50. Test both a perturbation dominated by H and a much larger one.
    for _ in range(12):
        M = rng.normal(size=(6,6))
        B1 = M.T @ M / 6
        M = rng.normal(size=(6,6))
        H = B1+M.T @ M / 6
        h = rng.normal(size=6)
        t = .37
        v = mat_function(H, lambda x: np.exp(-1.2*x)) @ h
        R = np.linalg.inv(np.eye(6)+t*H)
        TH = mat_function(H, lambda x: np.exp(-t*x))
        for B in (B1, 6*B1):
            TA = mat_function(H+B, lambda x: np.exp(-t*x))
            delta = v @ (TH-TA) @ v
            assert delta+1e-11 >= .5*t*(R @ v) @ B1 @ (R @ v)-t*t*norm2(H @ v)
            nodes, weights = np.polynomial.legendre.leggauss(28)
            duhamel, diagonal, cost = 0., 0., 0.
            for node, weight in zip(nodes, weights):
                r = t*(1+node)/2
                w = t*weight/2
                T = mat_function(H, lambda x: np.exp(-r*x)) @ v
                Tr = mat_function(H, lambda x: np.exp(-(t-r)*x)) @ v
                U = mat_function(H+B, lambda x: np.exp(-r*x)) @ v
                duhamel += w*Tr @ B @ U
                diagonal += w*T @ B @ U
                cost += w*(U @ B @ U + (T-U) @ H @ (T-U))
            close(duhamel, delta)
            close(diagonal, cost+.5*norm2((TH-TA) @ v))
    print("OD49–50  24 central intervals with exact matrix evolution")


def check_partition():
    # OD58. A finite first Gaussian chaos with possibly noncommuting blocks.
    for count in (1, 2, 4, 8, 16):
        n = 16
        frame = rng.normal(size=(n,n))/4
        H = frame @ frame.T
        groups = np.array_split(rng.permutation(n), count)
        blocks = [frame[:,D] @ frame[:,D].T for D in groups]
        close(sum(blocks), H)
        R = np.linalg.inv(np.eye(n)+H)
        B = sum(mat_function(block,lambda x:-np.expm1(-x)) for block in blocks)
        C = 1+np.linalg.norm(H, 2)
        assert np.linalg.eigvalsh(C*B-H @ R).min() > -1e-11
        assert np.linalg.eigvalsh(H-B).min() > -1e-11
        h = rng.normal(size=n)
        g = R @ h
        charge = sum(norm2(block @ g) for block in blocks) + g @ H @ g
        assert (h @ H @ g)**2 <= (h @ B @ h)*charge+1e-11
    print("OD58  5 partitions of a 16-coordinate Gaussian generator")


def normalized_sector(K, E):
    vals, V = np.linalg.eigh(E)
    keep = vals > 1e-9
    basis = V[:,keep]/np.sqrt(vals[keep])
    W = basis.T @ (np.eye(len(K))-K) @ basis
    return np.linalg.eigvalsh(sym(W))[0], np.linalg.norm(W, 2)


def capacity(K, root, A, B):
    # All matrices in the orthonormal representation, conjugated by sqrt(pi).
    n = len(K)
    C = ~(A|B)
    u = root*A
    u[C] = np.linalg.solve(np.eye(C.sum())-K[np.ix_(C,C)], (K @ u)[C])
    cap = u @ (np.eye(n)-K) @ u
    close(cap, (root*A) @ (np.eye(n)-K) @ u)
    # Direct probability of hitting B before returning to A.
    p = root*A
    hit = 0.
    for _ in range(300):
        p = K.T @ p
        hit += p @ (root*B)
        p = p*C
        if p @ root < 1.e-13:
            break
    close(cap, hit, 2e-10)
    return cap


def check_sweeps():
    # A finite, nonuniform binary nearest-neighbor Gibbs law. The reference
    # generator is a weighted sum of single-site forms. This test checks the
    # order and norm arguments, not the Wilson estimate in OD51.
    m = 6
    x = np.array(list(product((-1,1), repeat=m)))
    n = len(x)
    I = np.eye(n)
    pi = np.exp(.35*(x*np.roll(x, 1, axis=1)).sum(axis=1)+.13*x[:,0])
    pi /= pi.sum()
    root = np.sqrt(pi)
    cond = []
    for i in range(m):
        idx = np.arange(n) ^ (1 << (m-1-i))
        blocks = I + I[idx]
        P = blocks*np.outer(root,root)/(pi+pi[idx])[:,None]
        close(P @ root,root)
        close(P @ P,P)
        close(P,P.T)
        cond.append(P)
    for i,j in combinations(range(m),2):
        if (i-j)%m not in (1,m-1):
            close(cond[i] @ cond[j], cond[j] @ cond[i])
    G = sum(I-P for P in cond)
    H = sum(w*(I-P) for w,P in zip(rng.uniform(.5,2.,size=m),cond))
    A, B = x.sum(axis=1) >= 2, x.sum(axis=1) <= -2
    v = root*A
    low, high = np.inf, 0.
    for rounds in (1, 2, 5):
        T = mat_function(H, lambda t: np.exp(-rounds*t))
        E = I-T
        capT = capacity(T,root,A,B)
        for _ in range(4):
            sequence = []
            for step in range(5):
                K = I
                for _ in range(rounds):
                    order = rng.permutation(m).tolist()
                    order.insert(int(rng.integers(0,m+1)), int(rng.integers(m)))
                    S = I
                    losses = np.zeros((n,n))
                    for i in order:
                        diff = (I-cond[i]) @ S
                        losses += diff.T @ diff
                        S = cond[i] @ S
                    close(losses, I-S.T @ S)
                    # Degree two on this ring, each variable at most twice.
                    assert np.linalg.eigvalsh(8*losses - S.T @ G @ S)[0] > -1e-11
                    K = K @ S
                close(K @ root,root)
                c, C = normalized_sector(K,E)
                c2, _ = normalized_sector(K.T @ K,E)
                low = min(low, c,c2)
                high = max(high,C)
                assert min(c,c2) > .01 and C < 20
                sequence.append(K)
            ratio = capacity(sequence[0],root,A,B)/capT
            assert low-1e-10 <= ratio <= high**2/low+1e-10
            # OD57, both chronological probability and killed backward kernels.
            for schedule in (sequence, [T]*len(sequence)):
                y, p = v.copy(), v.copy()
                for K in reversed(schedule):
                    y = A*(K @ y)
                for K in schedule:
                    p = A*(K.T @ p)
                q = v @ (v-y)
                close(q, v @ (v-p))
                g = np.zeros(n)
                g[A] = np.linalg.solve((I+len(schedule)*E)[np.ix_(A,A)], v[A])
                trial = norm2(v-g)+len(schedule)*g @ E @ g
                assert trial <= (1+2/min(low,1.))*q+1e-10
                assert q <= (1+2*max(high,1.)**2/min(low,1.))*trial+1e-10
    print(f"OD51–57  60 schedule blocks, capacities, monitored exits, "
          f"sector bounds in [{low:.5f}, {high:.5f}]")


if __name__ == "__main__":
    check_plaquette()
    check_symbol()
    check_integrals()
    check_gaussian()
    check_windows()
    check_powers()
    check_spatial_force()
    check_insertions()
    check_label_space()
    check_central()
    check_sweeps()
    check_partition()
    check_phases()
    print("OD166 checks passed")

