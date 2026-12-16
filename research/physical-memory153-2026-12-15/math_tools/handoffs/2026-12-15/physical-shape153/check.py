"""Offline arithmetic and small-model checks for SH153. No output files."""
from fractions import Fraction as Q
from math import exp, log, pi, sqrt
import os
from pathlib import Path
import re

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import numpy as np


def document():
    root = Path(__file__).resolve().parent
    s = (root / "README.md").read_text(encoding="utf-8")
    assert [int(n) for n in re.findall(r"\\tag\{SH(\d+)\}", s)] == list(range(1, 48))
    assert s.count(r"\tag{SH44a}") == 1
    for left, right in [(r"\(", r"\)"), (r"\[", r"\]"), ("{", "}"),
                        (r"\begin{gathered}", r"\end{gathered}"),
                        (r"\begin{aligned}", r"\end{aligned}")]:
        assert s.count(left) == s.count(right), left
    links = re.findall(r"\]\(([^()\s]+)\)", s)
    for dest in links:
        if dest.startswith("#"):
            assert f'id="{dest[1:]}"' in s
        else:
            assert (root / dest).is_file(), dest
    print(f"SH1-47 document, {len(links)} links OK")


def product(p, q):
    """Third-order Taylor polynomials in angle x and logarithmic height y."""
    out = {}
    for (i, j), a in p.items():
        for (k, l), b in q.items():
            if i + j + k + l <= 3:
                key = i + k, j + l
                out[key] = out.get(key, 0) + a*b
    return out


def power(p, n):
    out = {(0, 0): Q(1)}
    for _ in range(n):
        out = product(out, p)
    return out


def modular_jets():
    # S(x+ie^y): x'=-x/(x^2+e^(2y)), y'=y-log(x^2+e^(2y)).
    z = {(1, 0): -1, (1, 1): 2, (3, 0): 1, (1, 2): -2}
    w = {(0, 1): -1, (2, 0): -1, (2, 1): 2}

    def pullback(p):
        out = {}
        for (i, j), c in p.items():
            for ix, term in product(power(z, i), power(w, j)).items():
                out[ix] = out.get(ix, 0) + c*term
        return {ix: c for ix, c in out.items() if c}

    # Test an arbitrary invariant 3-jet by symmetrizing each monomial.
    for a in range(4):
        for b in range(4-a):
            p = {(a, b): Q(1)}
            f = pullback(p)
            assert pullback(f) == p
            f[a, b] = f.get((a, b), 0) + 1
            assert not f.get((0, 1), 0) and not f.get((0, 3), 0)
            assert 2*f.get((0, 2), 0) == 4*f.get((2, 0), 0) + 2*f.get((2, 1), 0)

    # Independent recurrence for D^n(v^a K), representing K and D K formally.
    def differentiate(p, ell, a):
        out = {}

        def add(i, j, c):
            out[i, j] = out.get((i, j), 0) + c

        for (m2power, order), factor in p.items():
            add(m2power, order, (a + 2*m2power)*factor)
            if order == 0:
                add(m2power, 1, factor)
            else:
                add(m2power+1, 0, factor)
                add(m2power, 0, ell*ell*factor)
        return out

    xi, b = Q(27, 50), Q(11, 10)
    for ell in [Q(1), Q(9, 8), Q(5, 3), Q(2)]:
        alpha = (ell*ell-Q(1, 4))/2
        for a in [Q(0), ell/5, ell/2]:
            sig = a+ell
            vec = [{(0, 0): Q(1)}]
            for _ in range(3):
                vec.append(differentiate(vec[-1], ell, a))
            for m, q in [(Q(21, 5), 0), (Q("6.28"), Q("6.28")),
                         (Q(12), Q(7)), (Q(20), Q(0))]:
                L = m+Q(1, 2)+alpha/(m+b)
                residual = L*L-m*m-ell*ell-m*(1-alpha/(m+b)**2)
                assert residual == alpha*((2-2*b)*m+b-2*b*b+alpha)/(m+b)**2 < 0
                for R in [L, L+100]:
                    d = [sum(c*m**(2*i)*(-R)**j for (i, j), c in v.items()) for v in vec]
                    P = m*m*(R-2-3*a)-2*a*(ell-a)*(R+ell)
                    A = m*m+(ell-a)*(R+ell)-q*q*(R-a-2)
                    assert sig*sig*d[1]-d[3] == P
                    assert d[2]-sig*d[1]+q*q*(2*d[0]+d[1]) == A
                    assert P+xi*A > 0
    for m, mark, floor in [(Q("4.2"), 0, Q(".17")), (Q("6.28"), 1, Q(2))]:
        L = m+Q(1, 2)+Q(15, 8)/(m+b)
        bracket = L-5+xi-mark*xi*(L-3)
        assert bracket > 0 and m*m*bracket+(xi-2)*(L+2) > floor
    assert 2/(Q("4.2")+b)-Q(3, 2)+xi/2 < 0 and (1-xi)*Q("4.2")**2 > 2
    # Boost density and both derivatives from an independent rapidity integral.
    u = np.linspace(-6.5, 6.5, 9001)
    h = np.cosh(u)
    for ell in [1, 1.4, 1.7, 2]:
        for m in [4.2, 2*pi, 15]:
            e = np.exp(ell*u-m*h)
            R = m*(e @ h)/e.sum()
            assert R > m+.5+(ell*ell-.25)/2/(m+1.1)
            assert abs((e @ ((m*h)**2-m*h))/e.sum() - m*m-ell*ell) < 1e-10
            b, d = 1.73, .57
            a1 = np.exp(ell*u-m/2*(b*np.exp(-u)+d*np.exp(u)))
            a2 = np.exp(ell*u-m*sqrt(b*d)*h)
            assert abs(a1.sum()/a2.sum()-(b/d)**(ell/2)) < 1e-12
    print("SH2-5 modular 3-jets, Bessel derivatives, signs and bounds OK")


def real_bounds():
    def exp_pair(x):
        term = total = Q(1)
        for k in range(1, 73):
            term *= x / k
            total += term
        return total, total+term*x/(73*(1-x/74))

    def atan_bounds(q):
        terms = [(-1)**k*q**(2*k+1)/(2*k+1) for k in range(12)]
        return sum(terms), sum(terms[:-1])

    a, b = atan_bounds(Q(1, 5))
    c, d = atan_bounds(Q(1, 239))
    pl = Q("3.14159")
    assert 16*a-4*d > pl and 16*b-4*c < Q("3.14160")
    assert Q("1.41422")**2 > 2 and 3 > Q("1.73205")**2
    C = 7 + 2*Q("1.41422") + 1/exp_pair(pl)[0]
    w = 4/exp_pair(Q(21, 10))[1]/C**2
    assert C < Q("9.872") and w > Q(".00502")
    assert 1-2/exp_pair(pl*(Q("1.73205")-1))[0] > Q(".79")
    assert 2-1/exp_pair(pl)[0]-2/exp_pair(3*pl)[0] > Q(3, 2)

    # Basis changes are checked in the metric as well as in signed coordinates.
    for A, P, B in [([[1, 0], [1, 2]], [[1, -1], [0, 1]], [[1, -1], [1, 1]]),
                    ([[1, 0], [2, 4]], [[2, 1], [-1, 0]], [[2, 1], [0, 2]])]:
        A, P, B = map(np.asarray, (A, P, B))
        assert int(round(np.linalg.det(P))) == 1
        assert np.array_equal(A @ P, B) and np.array_equal(P.T @ A.T @ A @ P, B.T @ B)

    # Logarithmic recurrence, covering every intermediate longitudinal length.
    h = 11.0
    for j in range(20):
        assert abs(h/2**j - (11-2*(1-2**-j)*log(float(C)))) < 1e-13
        for lam in [1., 1.03, 1.5, 1.98, 2.]:
            assert .25 <= .5/lam <= .5
        h = 2*(h-log(float(C)))
    print(f"SH1,6-8 interval constants OK, w* > {float(w):.9f}")


def su2_faces():
    rng = np.random.default_rng(153)

    def group():
        a, b, c, d = rng.normal(size=4)
        return np.array([[a+1j*b, c+1j*d], [-c+1j*d, a-1j*b]])/sqrt(a*a+b*b+c*c+d*d)

    def loop(edges):
        a, b, c, d = edges
        return a @ b @ c.conj().T @ d.conj().T

    def cost(g):
        return 1-g.trace().real/2

    # Transport the far square across four temporal links. Noncommuting data.
    for _ in range(80):
        left = [group() for _ in range(4)]
        right = [group() for _ in range(4)]
        h = [group() for _ in range(4)]
        lifted = [h[i] @ x @ h[j].conj().T
                  for x, (i, j) in zip(right, [(0, 1), (1, 2), (3, 2), (0, 3)])]
        assert np.allclose(loop(lifted), h[0] @ loop(right) @ h[0].conj().T)
        sides = sum(cost(x @ y.conj().T) for x, y in zip(left, lifted))
        assert cost(loop(right)) <= 5*(cost(loop(left))+sides)+1e-12

    # Haar integral for the tilted one-link conditional distribution.
    theta = pi*np.arange(1, 1400)/1400
    z, wt = np.cos(theta), np.sin(theta)**2/700

    def radial(s):
        mass = wt*np.exp(s*(z-1))
        return log(mass.sum()), mass @ z/mass.sum()

    def random_axis():
        w = rng.normal(size=4)
        return w/np.linalg.norm(w)

    err = 0.
    for beta in [.12, 1.4, 5., 12.]:
        for u in [.012, .03, .081, .36, .86]:
            g = random_axis()
            # Outer magnetic coefficients depend on u, but are frozen in this
            # partial derivative. Their separate derivative is the magnetic term.
            c = beta*(random_axis()+(1+u)/2*sum(random_axis() for _ in range(4)))
            b = beta/u
            q = b*g+c
            r = np.linalg.norm(q)
            score = (b*b/beta)*(radial(b)[1]-radial(r)[1]*np.dot(q, g)/r)

            def partition(v):
                s = beta/v
                length = np.linalg.norm(s*g+c)
                return length-s+radial(length)[0]-radial(s)[0]

            dx = u*2e-4
            diff = (partition(u-2*dx)-8*partition(u-dx)+
                    8*partition(u+dx)-partition(u+2*dx))/(12*dx)
            err = max(err, abs(diff-score))
            assert abs(diff-score) < 2e-6
            if u < 1/12:
                assert abs(score) < 40*(1+beta)
            assert exp(radial(b/2)[0]-radial(b)[0]) < 4
    print(f"SH9-13 SU(2) faces and local conditional score, max error {err:.2g}")



def wilson_column(beta, size, order, r):
    """One SU(2) square with time, class-function quadrature on its holonomy.

    Each of four links has the original electric convolution, restricted to the
    Gauss sector. There is one spatial plaquette. This tests identities only.
    """
    j = np.arange(1, size+1)
    theta = pi*j/(size+1)
    P = sqrt(2/(size+1))*np.sin(np.outer(theta, j))
    potential = 1-np.cos(theta)
    assert np.linalg.norm(P.T @ P-np.eye(size)) < 1e-12

    def step(u):
        b = beta/u
        count = max(220, int(14*sqrt(b))+64)
        x = pi*np.arange(1, count)/count
        z = np.cos(x)-1
        w = (2/count)*np.sin(x)**2*np.exp(b*z)
        w /= w.sum()
        chi = np.sin(np.outer(x, j))/np.outer(np.sin(x), j)
        a = w @ chi
        da = (-beta/u**2)*(w*(z-w @ z)) @ chi
        electric = (P*a**4) @ P.T
        deriv = (P*(4*a**3*da)) @ P.T
        V = -beta*(potential[:, None]+potential[None, :])/2
        M = np.exp(u*V)
        return M*electric, M*(V*electric+deriv)

    raw, _ = step(1.)
    assert np.min(raw) > -1e-11
    top = np.linalg.eigvalsh(raw)[-1]
    T = raw/top
    # Open arc with equal ordinary powers on both sides.
    K = np.linalg.matrix_power(T, (r-1)//2)
    S0 = np.eye(size)
    endpoints = [K @ S0 @ K, K @ raw @ raw @ K]
    H0, H1 = endpoints
    assert np.min(H0) > 0 and np.min(H1) > 0

    def dot(x, y):
        return float(np.sum(x*y))

    z0, z1, z2 = dot(H0, H0), dot(H0, H1), dot(H1, H1)
    D = .5*log(z0*z2/z1**2)
    a, w = np.polynomial.legendre.leggauss(order)
    a, w = (1+a)/2, w/2
    H, dH = [], []
    for u in a:
        S, dS = step(u)
        H.append(K @ S @ S @ K)
        dH.append(K @ (S @ dS + dS @ S) @ K)
    h = np.array(H).reshape((order, -1))
    dh = np.array(dH).reshape((order, -1))
    F = h @ h.T
    F1 = dh @ h.T
    Cov = (dh @ dh.T)/F - (F1*F1.T)/(F*F)
    diagonal = np.diag(Cov)
    assert np.min(diagonal) > -1e-11
    integrated_D = float(w @ Cov @ w)/2
    upper = (w @ np.sqrt(diagonal.clip(min=0)))**2/2
    assert 1-exp(-D) <= upper+2e-12 <= .5*(w @ diagonal)+3e-12
    assert abs(integrated_D-D) < 2e-11
    # With a single probe the integrated vector is the exact endpoint chord.
    norms = np.linalg.norm(h, axis=1)
    tangents = dh - h * (np.diag(F1)/np.diag(F))[:, None]
    chord = w @ (tangents/norms[:, None])
    direct = (H1/sqrt(z2)-H0/sqrt(z0)).ravel()
    assert np.linalg.norm(chord-direct) < 1e-12
    assert abs(.5*(chord @ chord)-(1-exp(-D))) < 1e-14

    # Partition first derivative and open kernel derivative use the same dH.
    for base, ratio in [(H0, z1/z0), (H1, z2/z1)]:
        b0 = base.reshape(-1)
        deriv = (dh @ b0)/(h @ b0)
        assert abs(w @ deriv-log(ratio)) < 1e-10

    A = np.log(H1/H0)
    A1 = (w @ (dh/h)).reshape(H0.shape)
    assert np.max(abs(A1-A)) < 1e-9
    p, q = H0*H0/z0, H1*H1/z2
    mix = (p+q)/2
    score = (q-p)/(p+q)
    assert np.max(abs(np.tanh(A-.5*log(z2/z0))-score)) < 1e-12
    assert abs(dot(mix, np.sqrt(1-score**2))-exp(-D)) < 1e-13
    jeffreys_half = dot(q-p, A)
    var = dot(mix, (A-dot(mix, A))**2)
    assert 4*(1-exp(-D)) <= jeffreys_half+2e-12 <= 2*var+3e-12
    cutoff = abs(A-dot(mix, A)) <= 3*sqrt(var)
    assert 1-exp(-D) <= 4*mix[~cutoff].sum()+dot(mix, cutoff*(A-dot(mix, A))**2)+1e-13
    return D, integrated_D, upper


def gram_sites():
    # Translation-symmetric reflection insertions with a nonzero offset.
    rng = np.random.default_rng(20261216)
    dim, sites = 15, 5
    permutation = np.roll(np.eye(dim), dim//sites, axis=0)
    group = [np.linalg.matrix_power(permutation, j) for j in range(sites)]

    def orbit(matrix):
        return np.array([g @ matrix @ g.T for g in group])

    B = rng.random((dim, dim))
    K = orbit(B @ B.T).mean(axis=0)
    A = K @ K
    L = rng.normal(size=(dim, dim))
    insertion = orbit(L+L.T)
    mass = np.sum(A*A)
    means = np.einsum("ijk,jk->i", insertion, A)/mass
    c = np.einsum("ijk,ljk->il", insertion, insertion)/mass - np.outer(means, means)
    assert np.linalg.eigvalsh(c)[0] >= -1e-12
    assert 0 < c.mean() <= c[0, 0]+1e-13
    assert np.max(np.abs(np.diag(c)-c[0, 0])) < 1e-12
    total = insertion.sum(axis=0)
    gram = np.sum(total**2)/mass - (np.sum(total*A)/mass)**2
    assert abs(sites**2*c[0].mean()-gram) < 1e-13
    for beta, r in [(2.5, 3), (5., 3), (5., 5), (8., 5)]:
        d, here, upper = wilson_column(beta, 22, 44, r)
        d2, _, _ = wilson_column(beta, 32, 60, r)
        assert abs(d-d2) < 2e-11
        print(f"SH14,20-24 square column beta={beta:g}, r={r}, D={d:.9g}, "
              f"double-integral deviation {abs(here-d):.3g}, chord upper {upper:.9g}")


def integrated_gram():
    """Independent spatial/temporal Gram test with noncommuting matrices."""
    rng = np.random.default_rng(1533)
    n, sites, s = 9, 3, 2
    offsets = (-1, 0, 1)
    U = np.roll(np.eye(n), n//sites, axis=0)
    projections = [np.diag(np.roll(np.r_[np.ones(n//sites), np.zeros(n-n//sites)],
                                   i*n//sites)) for i in range(sites)]

    def invariant():
        A = rng.uniform(.05, 1., (n, n))
        A = A @ A.T
        M = sum(np.linalg.matrix_power(U, j) @ A @ np.linalg.matrix_power(U.T, j)
                for j in range(sites))/sites
        return M/np.linalg.norm(M)

    T = .58*np.eye(n)+.42*invariant()
    W = invariant()
    assert np.linalg.norm(T @ W-W @ T) > 1e-3
    powers = [np.linalg.matrix_power(T, j) for j in range(4*s+3)]
    delta = powers[2]-np.eye(n)

    def arc(i, u):
        A = np.eye(n)+u*delta+u*(1-u)*W
        derivative = delta+(1-2*u)*W
        left, right = powers[s+i], powers[s-i]
        H = left @ A @ right
        raw = np.array([left @ ((P @ derivative+derivative @ P)/2) @ right
                        for P in projections])
        norm = np.linalg.norm(H)
        mean = np.sum(raw[0]*H)/norm**2
        return A, H, raw, norm, mean

    def dot(A, B):
        return float(np.sum(A*B))

    ticks, weight = np.polynomial.legendre.leggauss(26)
    ticks, weight = (1+ticks)/2, weight/2
    vectors, energies = [], []
    for i in offsets:
        field = []
        for u in ticks:
            _, H, raw, norm, mean = arc(i, u)
            field.append((raw-mean*H)/norm)
        field = np.array(field)
        vectors.append(np.einsum("a,axij->xij", weight, field))
        energies.append((weight @ np.linalg.norm(field[:, 0], axis=(1, 2)))**2)
    vectors = np.asarray(vectors)
    final = powers[2*s+2]/np.linalg.norm(powers[2*s+2])
    initial = powers[2*s]/np.linalg.norm(powers[2*s])
    assert np.max(abs(vectors.sum(axis=1)-(final-initial))) < 1e-13
    K = np.einsum("ixab,jyab->ijxy", vectors, vectors)
    true = np.sum((final-initial)**2)/sites**2
    assert np.max(abs(K.mean(axis=(2, 3))-true)) < 1e-14
    local = K[:, :, 0, 0]
    assert np.linalg.eigvalsh(local)[0] > -1e-14
    v = np.linalg.solve(local+1e-13*np.eye(len(local)), np.ones(len(local)))
    v /= v.sum()
    assert true-1e-13 <= v @ local @ v <= local[1, 1]+1e-13 <= energies[1]+2e-13
    # The common radial path reconstructs R even for different ordinary gaps.
    for i in offsets:
        for j in offsets:
            u, v = .18, .82
            A, H, _, n1, _ = arc(i, u)
            B, G, _, n2, _ = arc(j, v)
            assert abs(dot(H, G)-np.trace(A @ powers[2*s+i+j] @
                                          B @ powers[2*s-i-j])) < 1e-13
            direct = dot(H, G)/(n1*n2)
            log_R = 0.
            for t, w in zip(ticks, weight):
                _, H, raw, _, mean1 = arc(i, t*u)
                _, G, raw2, _, mean2 = arc(j, t*v)
                f = dot(H, G)
                log_R += sites*w*(u*(dot(raw[0], G)/f-mean1)+
                                  v*(dot(raw2[0], H)/f-mean2))
            assert abs(exp(log_R)-direct) < 1e-13
    print("SH33-37 cross-normalization, shift signs, integrated Gram and chord OK")


def isotropic():
    """Ordinary three-circle Gram inequalities, with a noncommuting score."""
    rng = np.random.default_rng(15344)
    n, sites = 8, 2
    g = np.roll(np.eye(n), n//2, axis=0)
    y = rng.normal(size=(n, 4))
    y /= np.linalg.norm(y, axis=1)[:, None]
    m = rng.normal(size=n)/10
    local = y @ y.T+(m[:, None]+m[None, :])/2
    score = local+g @ local @ g.T
    beta = 3.

    def dot(a, b):
        return float(np.sum(a*b))

    def read(b, k, l):
        mid = (k+l)//2
        T = np.exp(b*score)
        T /= np.linalg.eigvalsh(T)[-1]
        D = local*T
        if b > .01:
            assert np.linalg.norm(T @ D-D @ T) > 1e-4
        lam, O = np.linalg.eigh(T)
        assert min(lam) > -1e-13

        def mat(t):
            return (O*lam.clip(min=0)**t) @ O.T

        h, U, p, C, z = {}, {}, {}, {}, {}
        for t in [k, mid, l]:
            z[t] = np.trace(mat(t))
            h[t] = mat(t/2)/sqrt(z[t])
            W = mat((t-2)/4)
            U[t] = W @ D @ W/sqrt(z[t])
            p[t] = dot(h[t], U[t])
            C[t] = np.linalg.norm(U[t]-p[t]*h[t])**2
            # Independent direct insertions using only integer powers.
            R = np.linalg.matrix_power(T, t//2-1)
            assert abs(np.trace(D @ R @ D @ R)/z[t]-C[t]-p[t]**2) < 3e-12
            assert abs(np.trace((score*T) @ R @ T @ R)/(sites*z[t])-p[t]) < 3e-12
        s = z[mid]/sqrt(z[k]*z[l])
        x = np.linalg.norm(h[k]-h[l])
        assert abs(x*x-2*(1-s)) < 2e-13
        assert abs(dot(U[k], U[l])-s*(C[mid]+p[mid]**2)) < 3e-13
        assert abs(dot(U[k], h[l])-s*p[mid]) < 3e-13
        f0, f1 = p[k]-p[mid], p[l]-p[mid]
        alpha = l/k
        R = U[k]-p[mid]*h[k]-alpha*(U[l]-p[mid]*h[l])
        A, B = C[k]+alpha**2*C[l], 2*alpha*C[mid]
        assert abs(dot(R, R)-(A-s*B+f0*f0+(alpha*f1)**2)) < 2e-10
        assert abs(dot(R, h[k]-h[l])-f0-alpha*f1) < 2e-13
        assert abs(dot(R, h[k]+h[l])-f0+alpha*f1) < 2e-13
        # Avoid dividing by the chord length at rank one.
        assert (s*(f0+alpha*f1))**2 <= x*x*(A-s*s*B)+3e-12
        assert A-s*s*B <= min(A, max(A-B, 0)+x*x*min(A, B))+2e-12
        return -log(s), x, k*sites/2*(f0+alpha*f1), A, B

    for k, l in [(6, 10), (4, 128)]:
        nodes, weights = np.polynomial.legendre.leggauss(116)
        rows = np.asarray([read(b, k, l) for b in (nodes+1)*beta/2])
        J, x, _, _, _ = read(beta, k, l)
        assert abs(weights @ rows[:, 2]*beta/2-J) < 3e-9
        A, B = rows[:, 3], rows[:, 4]
        wq = k*sites*beta/4*weights
        v = wq*np.sqrt(np.minimum(A, B))
        logs = np.cumsum(v[::-1])[::-1]-v/2
        simple = wq @ np.sqrt(A)
        mixed = wq @ (np.sqrt(np.maximum(A-B, 0))*np.exp(logs))
        assert x <= min(simple, mixed)+1e-7
        for delta in [.05, .15, .25, .75, 1.1]:
            until = wq @ np.sqrt(np.maximum(A-(1-.5*delta**2)**2*B, 0))
            if x >= delta:
                assert until >= delta-1e-7
        assert abs(J+np.log1p(-x*x/2)) < 1e-13
        print(f"SH39-44 ordinary times {k}/{(k+l)//2}/{l}, "
              f"x={x:.5g}, bounds={simple:.5g}, {mixed:.5g}")


def volumes():
    # Integer-valued, symmetric (otherwise arbitrary) function of the side lengths.
    def z(*sides):
        a, b, c, d = sorted(sides)
        return 7*a**3+11*b*c+13*c*d*d+3*b**4-27*a*d

    def force(r, *space):
        x, y, zed = space
        return Q(z(2*r, *space)-z(2*r-2, *space), x*y*zed)

    for L, J, K in [(8, 6, 9), (28, 97, 18), (100, 16, 21)]:
        left = sum(force(r, L//2, J, K) for r in range(L//2+1, L+1))/(L//2)
        right = sum(force(r, L, J, K) for r in range(L//4+1, L//2+1))/(L//4)
        lhs = z(L//2, 2*L, J, K)-z(L, L, J, K)
        assert lhs == L*L*J*K*(left-right)/4

    for k in [8, 12, 32, 52]:
        space = (4*k, 8*k, 32*k)
        V = 1024*k**3
        r0, r1 = k//2, 16*k
        d = (r1-r0)//2
        assert 2*(r0+d) == 33*k//2
        z0 = [z(i, *space) for i in range(32*k+1)]
        J = Q(z0[k]+z0[32*k], 2)-z0[33*k//2]
        W = {r: min(r-r0, r1-r) for r in range(r0+1, r1)}
        assert sum(W.values()) == d*d
        assert sum(w*(Q(z0[2*r-2]+z0[2*r+2], 2)-z0[2*r])
                   for r, w in W.items()) == J
        delta = sum(force(r+d, *space)-force(r, *space) for r in range(r0+1, r0+d+1))
        assert 3968*k**4*delta/d == J
        assert V**2*d**2 == 2*2**15*31**2*k**8
        bars = {j: sum(force(r, *space)
                       for r in range(j*k//2+1, (j+1)*k//2+1))/(k//2)
                for j in (1, 2, 3)}
        for j in (1, 2):
            second = Q(z0[j*k]+z0[(j+2)*k], 2)-z0[(j+1)*k]
            assert second == Q(k*V, 4)*(bars[j+1]-bars[j])
    assert Q(45, 2**23*31**2) * 2**15*31**2 == Q(45, 256)
    assert Q(2*18*3, 216) == Q(1, 2)
    for n in (1, 7, 200, 10000):
        delta_squared = Q(1, 4*n)
        assert (1-delta_squared/2)**2 == (1-Q(1, 8*n))**2
        assert -n*np.log1p(-float(delta_squared)/2) < 45/256
    assert 32**2 == 1024 and 2*32 == 64 and k*V//2 == 512*k**4
    print("SH15,28-32,38 shape volumes, time triangle and criterion constants OK")


def spectra():
    # Exact relative factors in the two growth regimes, with unrelated volumes.
    for f in [1.75, 23., 5e6]:
        for scale in [.1, 1., 8.]:
            dz, dz0 = .3*exp(-scale), .5
            b1, b0 = f+1/(1+scale), f+1
            ratio = np.log1p(dz/b1)/np.log1p(dz0/b0)
            assert dz/(b1+dz)*b0/dz0 <= ratio <= dz/b1*(b0+dz0)/dz0
            if f > 1e6:
                assert abs(ratio*dz0/dz-1) < 1e-6
    # The h->infinity pressure curvature retains a marked pair with both signs.
    y, t = 1.4, .7
    E = np.array([2*pi/y, 2*pi/y, 9., 12.])
    W = 2*np.exp(-t*E[:2]).sum()
    lim = .5*y*y*(E**2 @ np.exp(-t*E))
    assert lim >= pi*pi*W
    for h in [1, 7, 100, 100000]:
        def z(s):
            return h+np.exp(-s*E).sum()

        var = (E**2 @ np.exp(-t*E))/z(t)-(E @ np.exp(-t*E)/z(t))**2
        eps = 2/250.
        # A stable evaluation of the logarithmic three-point second difference.
        dp = exp(-t*E[0])
        assert abs(4*dp-W) < 1e-14
        shift = np.exp(-t*E)
        zplus = np.log1p((shift @ np.expm1(-eps*E))/z(t))
        zminus = np.log1p((shift @ np.expm1(eps*E))/z(t))
        D = (zplus+zminus)/2
        assert abs((250*y/2)**2*D/(.5*y*y*var)-1) < .001
        if h == 100000:
            assert abs(h*.5*y*y*var/lim-1) < 1e-5
    # Free longitudinal oscillator. Fixed spectators and dilated square differ.
    assert 4*exp(-pi) > .00502
    assert abs(4*pi*pi*exp(-pi)/(1-exp(-pi))**2 - (pi/np.sinh(pi/2))**2) < 1e-12
    for x in [2., 8., 512., 1e6]:
        assert abs((x/4)*(2*pi/x)-pi/2) < 1e-13
    print("SH16-19,25-27 pressure ratios and marked thermal curvature OK")


def curvature_ratio():
    # Include a positive leading exponent, two odd copies and a growing
    # multiplicity at zero. The elementary variance lower bound loses only h.
    lam = np.array([.75, 0., -1.25, -1.25])
    for h in (1, 11, 1000, 10000000):
        for t in np.linspace(1, 4, 31):
            p = np.exp(t*lam)*np.array([1, h, 1, 1])
            p /= p.sum()
            var = p @ ((lam-p @ lam)**2)
            assert min(p[0], p[2]) <= var+1e-15
            assert .001 < h*var < 20
        z = [np.log1p((exp(.75*j)+2*exp(-1.25*j))/h) for j in range(1, 5)]
        q1, q2 = np.diff(z, n=2)/2
        assert .001 < q2/q1 < 100
    # In the toy model with only one excited pair, the same ratio vanishes
    # if and only if its dimensionless energy tends to infinity.
    for E in (4, 15, 90, 150):
        z = np.log1p(2*np.exp(-E*np.arange(1., 5.)))
        q1, q2 = np.diff(z, n=2)
        assert .99 < (q2/q1)*exp(E) < 1.03
    print("SH45-47 variance, four-time differences and ratio controls OK")


if __name__ == "__main__":
    document()
    modular_jets()
    real_bounds()
    su2_faces()
    gram_sites()
    integrated_gram()
    volumes()
    spectra()
    isotropic()
    curvature_ratio()
    print("SH153 offline checks passed.")

