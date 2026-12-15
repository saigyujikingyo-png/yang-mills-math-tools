"""Finite checks for RK, KN, KT and KH. No continuum or spectral input is inferred."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import ceil, comb, exp, gcd, log
import os

for key in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np


exact_count = Counter()
numeric_count = Counter()
residual = Counter()


def exact(name, condition):
    if not condition:
        raise AssertionError(name)
    exact_count[name] += 1


def compare(name, lhs, rhs, *, upper=False, tolerance=2e-10):
    lhs, rhs = np.asarray(lhs), np.asarray(rhs)
    err = lhs - rhs
    err = np.maximum(err, 0.0) if upper else np.abs(err)
    value = float(np.max(err)) / max(1.0, float(np.max(np.abs(rhs))))
    if not value <= tolerance:
        raise ArithmeticError((name, value))
    numeric_count[name] += 1
    residual[name] = max(residual[name], value)


def geometry():
    # X=x+t modulo L. Use doubled tangential coordinates, hence no rounding.
    for L in (8, 16):
        for p, q in product(range(5), repeat=2):
            A = (6+p+q)*L
            exact("RK9 origins", (3+p)*L % L == 0 and A-(3+p)*L == (3+q)*L)
            exact("RK9 seam", 2*A//gcd(L, 2*A) == 2*(6+p+q))
            classes = set()
            for x, t in product(range(L), range(A)):
                k, X = divmod(x+t, L)
                Y2 = (t-x+k*L) % (2*A)
                classes.add((X, Y2))
                if (Y2-X) % 2:
                    raise AssertionError("diagonal parity")
            exact("RK9 quotient", len(classes) == L*A)
            for v in (L//2, 2*L):
                j = 2*A//v
                exact("RK10 untwist", -A+j*(v//2) == 0 and A+j*(v//2) == 2*A)
                exact("RK10 volume", v*A == (v//2)*(2*A))
    L, d, w, rho = 192, 72, 4, 5
    # Width 24 for each x support, centers 0 and L/2.
    exact("RK2 margin", L//2-24 == d and 2*w+12*rho < d)
    for tau in range(-w-2*rho, w+2*rho+1):
        sign = 1 if tau >= 0 else -1
        a, b = w+3*rho-abs(tau), w+4*rho-abs(tau)
        for v, r, r2 in product(range(b+1), (-1, 0, 1), (-1, 0, 1)):
            s = sign*v
            centers = (tau+r+s, -tau-r2+s)
            if v >= a:
                exact("RK8 exterior", abs(centers[0]) >= w+2*rho)
            for u0, v0 in product((-1, 0, 1), repeat=2):
                horizontal, normal = u0+v0, u0+2*v0
                left = d+min(centers)+normal-w
                right = d-max(centers)-normal-w
                exact("RK9 two gaps", min(d-abs(horizontal), left, right) > 0)
    # Shifting the second copy in the opposite physical direction is detectable.
    exact("RK6 sign witness", -3-1+2 != -3-1-2)


def convolve(a, b):
    out = {}
    for j, x in a.items():
        for k, y in b.items():
            out[j+k] = out.get(j+k, Q(0))+x*y
    return out


def polynomial(n, threshold):
    coeffs = {}
    for k in range(ceil(n*threshold), n+1):
        for j in range(n-k+1):
            coeffs[k+j] = coeffs.get(k+j, 0)+comb(n, k)*comb(n-k, j)*(-1)**j
    return coeffs


def evaluate(poly, z, degree=0):
    return sum(c*z**k*k**degree for k, c in poly.items())


def peak():
    # W_t = I + (2^t-1)P on h symbols. c=log(2), P the uniform projection.
    # The pile is h-1 copies of lambda=0. Nothing is sampled.
    for m in (4, 6, 8, 12, 16, 24):
        n, extra = m*m, m
        h, total = 2**n, n+extra
        exact("RK3 at peak", 1+(h-1)*Q(1, 2)**n >= Q(3, 2))
        exact("RK3 after peak", (h-1)*Q(1, 2)**total < Q(1, 2)**extra)
        exact("RK4 crude failure", 16*n-total > 0)
        for w, shift in product(range(3), range(-3, 4)):
            v = total//2+shift
            s = total-2*w-v
            if s <= 0:
                raise AssertionError("empty thermal arc")
            err2 = (h-1)*Q(1, 2)**(2*v)*(1+(h-1)*Q(1, 2)**(2*s))
            rhs = 2**7*Q(1, 2)**extra+2**(4*w)*Q(1, 2)**(2*extra)
            exact("RK4 through antipode", err2 <= rhs)


def dyadic_transfer():
    # A reversible four-state chain. Its characters are the columns of U.
    L, b, w = 8, 16, 2
    eigen = (Q(1), Q(31, 32), Q(3, 4), Q(31*3, 32*4))
    basis = np.array([[Q((-1)**((i&j).bit_count()), 2) for j in range(4)]
                      for i in range(4)], dtype=object)
    zstar = eigen[2]**L
    threshold = Q(11, 12)**L

    @lru_cache(None)
    def kernel(t):
        if t < 0:
            raise ValueError(t)
        return (basis*np.array([x**t for x in eigen], dtype=object)) @ basis.T

    exact("RK1 finite chain", min(kernel(1).flat) > 0)
    exact("RK5 selected roots", zstar**3 < threshold**8 < zstar**2 and
          [x**L >= threshold for x in eigen] == [1, 1, 0, 0])
    # A joint function of two oriented endpoint pairs. At |t|<=w they overlap.
    test = np.array([[Q(((i+2)*(j+1)+i*i+2*j) % 11-5, 5)
                      for j in range(4)] for i in range(4)], dtype=object)
    exact("RK6 joint rank", test[0, 0]*test[1, 1] != test[0, 1]*test[1, 0])

    @lru_cache(None)
    def insertion(t, reflected=False, span=b):
        center = span//2
        direction = -1 if reflected else 1
        ends = [center-direction, center+direction,
                center+t-direction, center+t+direction]
        times = sorted(set(ends))
        vals = np.full((4, 4), Q(0), dtype=object)
        for states in product(range(4), repeat=len(times)):
            path = dict(zip(times, states))
            x, y, z, v = [path[a] for a in ends]
            u = 2*((x % 2) ^ (x//2))+(y % 2)
            v = 2*(z//2)+(v//2)
            weight = test[u, v]
            for k in range(len(times)-1):
                weight *= kernel(times[k+1]-times[k])[states[k], states[k+1]]
            vals[states[0], states[-1]] += weight
        return kernel(times[0]) @ vals @ kernel(span-times[-1])

    for t in range(-6, 7):
        g = insertion(t)
        exact("RK6 true reflection", np.array_equal(g.T, insertion(-t, True)))
        exact("RK6 domination", np.all(abs(g) <= kernel(b)))
    exact("RK6 asymmetric pair", not np.array_equal(insertion(1), insertion(-1)))
    # A square without transposing the second matrix need not be positive.
    wrong = np.array([[0, 1], [-1, 0]], dtype=int)
    exact("RK6 no transpose", np.trace(wrong @ wrong) < 0 < np.trace(wrong @ wrong.T))

    for n in (1, 2, 3, 6, 9):
        p = polynomial(n, threshold)
        exact("RK5 coefficient sum", sum(abs(z) for z in p.values()) <= 3**n)
        coeff = convolve({0:zstar*zstar, 1:-2*zstar, 2:Q(1)}, p)
        filt = sum((x*kernel((j+1)*L) for j, x in coeff.items()),
                   np.full((4, 4), Q(0), dtype=object))
        weights = []
        for x in eigen:
            z = x**L
            tail = sum(comb(n, k)*z**k*(1-z)**(n-k)
                       for k in range(ceil(n*threshold), n+1))
            exact("RK5 evaluation", evaluate(p, z) == tail and 0 <= tail <= 1)
            weights.append(z*(z-zstar)**2*tail)
        exact("RK5 spectral identity", np.array_equal(filt, (basis*weights) @ basis.T))
        exact("RK5 pile", weights[2] == 0)
        for tau, s in product((-2, 0, 1), (-2, 0, 2)):
            # The first side shifts by +s. The second reflects tau+r-s.
            d = {-1:Q(1), 0:Q(-5, 2), 1:Q(1)}
            first = sum((x*insertion(tau+r+s) for r, x in d.items()))
            second = sum((x*insertion(-tau-r+s, True) for r, x in d.items()))
            actual = np.trace(first @ filt @ second @ filt)
            left = {j:first @ kernel((1+j)*L) for j in coeff}
            right = {j:second @ kernel((1+j)*L) for j in coeff}
            expanded = sum(x*y*np.sum(left[j]*right[k].T)
                           for j, x in coeff.items() for k, y in coeff.items())
            exact("RK7 double sum", actual == expanded)
            if s == 0:
                a = basis.T @ first @ basis
                expected = sum(weights[j]*weights[k]*a[j, k]**2
                               for j, k in product(range(4), repeat=2))
                exact("RK6 compressed square", expected == actual >= 0)

    # Independently obtain the two real-order spectral expressions by
    # disintegrating the single-band endpoints before inserting the middle root.
    words = np.full((2, 4, 4, 4), Q(0), dtype=object)
    for x, y in product(range(4), repeat=2):
        words[0, 2*((x % 2) ^ (x//2))+(y % 2), x, y] = kernel(w)[x, y]
        words[1, 2*(x//2)+(y//2), x, y] = kernel(w)[x, y]
    reports = basis.T @ words @ basis
    span, cap = 64, 31
    for m in (3, 4):
        d = {0:Q(1)}
        for x in eigen[:2]:
            root = x/eigen[2]
            for _ in range(m):
                d = convolve(d, {-1:Q(1), 0:-root-1/root, 1:Q(1)})
        for t in (-15, -12, 12, 15):
            direct = sum(x*insertion(t+r, False, span) for r, x in d.items())
            direct = basis.T @ direct @ basis
            nonzero_deleted = False
            for j, k in product(range(2), repeat=2):
                expected = Q(0)
                for i in range(4):
                    if t > 0:
                        weight = eigen[j]**cap*eigen[i]**(t-w)*eigen[k]**(cap-t)
                        ratio = eigen[i]/eigen[k]
                        value = reports[0, :, j, i] @ test @ reports[1, :, i, k]
                    else:
                        weight = eigen[j]**(cap+t)*eigen[i]**(-t-w)*eigen[k]**cap
                        ratio = eigen[j]/eigen[i]
                        value = reports[0, :, i, k] @ test @ reports[1, :, j, i]
                    if i == 2:
                        exact("RK14 removed mode", evaluate(d, ratio) == 0)
                        nonzero_deleted |= value != 0
                    expected += weight*value*evaluate(d, ratio)
                exact("RK14 caps and order", expected == direct[j, k])
            exact("RK14 nonvacuous", nonzero_deleted)


def finite_difference():
    for roots in [(Q(3, 2),), (Q(7, 5), Q(5, 3)), (Q(4, 3), Q(4, 3), Q(8, 5))]:
        for m in (3, 4, 6):
            d = {0:Q(1)}
            denominator = Q(1)
            for r in roots:
                for _ in range(m):
                    d = convolve(d, {-1:Q(1), 0:-r-1/r, 1:Q(1)})
                    denominator *= r+1/r-2
            exact("RK13 inverse denominator", abs(evaluate(d, Q(1))) == denominator > 0)
            for r in roots:
                for x in (r, 1/r):
                    for order in range(m):
                        exact("RK13 order", evaluate(d, x, order) == 0)
                for z in (Q(3, 4), Q(99, 100), Q(1), Q(167, 166)):
                    for x in (r/z, z/r):
                        val = Q(1)
                        for y in roots:
                            val *= ((x-y)*(x-1/y)/x)**m
                        exact("RK14 orientation", evaluate(d, x) == val)
            for cycle, step in ((4, 2), (6, 3), (9, 4), (13, 7)):
                s = np.roll(np.eye(cycle), step, axis=0)
                # Invert each second-order factor before forming powers.
                inv = np.eye(cycle)
                for r in roots:
                    b = s+s.T-float(r+1/r)*np.eye(cycle)
                    inv = inv @ np.linalg.matrix_power(np.linalg.inv(b), m)
                compare("RK13 cyclic inverse", np.max(np.abs(inv).sum(axis=1)),
                        float(1/denominator))


def analytic_bounds():
    rng = np.random.default_rng(1301701)
    for n in (6, 10, 12):
        # The elementary cyclic seam has order n, and commutes with D.
        seam = np.roll(np.eye(n), 1, axis=0)
        mu, vectors = np.linalg.eigh(seam+seam.T-1.81*np.eye(n))
        D = lambda g: (vectors*np.exp(g*mu)) @ vectors.T
        derivative = lambda g: (vectors*(mu*np.exp(g*mu))) @ vectors.T
        op = lambda g: exp(float(mu[-1])*g)
        a, b, g, h = 0.7, 0.94, 1.1, 1.4
        factor = op(a)*op(b)
        for _ in range(3):
            # The joint test does not factor into one insertion per band.
            H = rng.uniform(-1, 1, (n, n, n, n))
            table = np.einsum("ijkl,ij,kl->jkli", H, D(a), D(b))

            def form(M, N):
                return np.einsum("jkli,jk,li->", table, M, N @ seam)

            for z in (0.05j, -0.12+0.09j, 0.24+0.16j, -0.04j):
                d1, d2 = D(g+z)-D(g), D(h-z)-D(h)
                r1, r2 = d1-z*derivative(g), d2+z*derivative(h)
                change = form(D(g+z), D(h-z))-form(D(g), D(h))
                slope = form(derivative(g), D(h))-form(D(g), derivative(h))
                error = change-z*slope
                compare("RK11 affine identity", error,
                        form(r1, D(h))+form(D(g), r2)+form(d1, d2))
                bound = (np.linalg.norm(r1, ord="nuc")*op(h)
                         +np.linalg.norm(r2, ord="nuc")*op(g)
                         +np.linalg.norm(d1)*np.linalg.norm(d2))*factor
                compare("RK11 trace and HS", abs(error), bound, upper=True)
                for x, dz, delta, rem in ((g, z, d1, r1), (h, -z, d2, r2)):
                    v = x+np.where(mu*dz.real >= 0, dz.real, 0.0)
                    hsb = abs(dz)*np.linalg.norm(mu*np.exp(v*mu))
                    trb = 0.5*abs(dz)**2*np.sum(mu**2*np.exp(v*mu))
                    compare("RK11 difference", np.linalg.norm(delta), hsb, upper=True)
                    compare("RK11 remainder", np.linalg.norm(rem, ord="nuc"), trb, upper=True)
        for k in (1, 2, 3, 5):
            # The interpolation remainder at a very long time in KN13.
            r = 1+0.001*k
            s = (2+k)*r
            val = np.exp(s*mu)-(2-s/r)*np.exp(r*mu)-(s/r-1)*np.exp(2*r*mu)
            rhs = .5*(s-r)*(s-2*r)*mu**2*np.exp(r*mu+(s-r)*np.maximum(mu, 0))
            compare("KN13 interpolation", np.abs(val), rhs, upper=True)


def rank_and_sublaws():
    rng = np.random.default_rng(1301702)
    for m, n in ((3, 5), (5, 4), (6, 7)):
        for rank in (1, 2, 3):
            for _ in range(12):
                a = rng.integers(-3, 4, (m, rank)) @ rng.integers(-3, 4, (rank, n))
                total = int(abs(a).sum())
                weak = max(int(abs(np.array(z) @ a).sum()) for z in product((-1, 1), repeat=m))
                exact("RK18 signed tests", total <= rank*weak)
                mu, nu = abs(a).sum(axis=1), abs(a).sum(axis=0)
                hs2 = sum(Q(int(a[i, j])**2, int(mu[i]*nu[j]))
                          for i, j in product(range(m), range(n)) if a[i, j])
                exact("RK19 relative HS", hs2 <= rank)

    # Integer masses. Each joint dominating product has mass (2*sum(u))^2.
    # All inequalities are homogeneous in a common scaling of the measures.
    families = [((1, 2, 3), (3, 1, 2)), ((4, 1, 0), (0, 2, 3)), ((1, 1, 2), (1, 2, 1))]
    fixed = [np.outer(u, v) for u, v in families]
    roots = [2*sum(u) for u, _ in families]
    for _ in range(3):
        portions = [rng.integers(0, 5, (3, 3)) for _ in families]
        for flags in product((0, 1), repeat=9):
            E = np.array(flags).reshape(3, 3)
            components = [source*portion*E for source, portion in zip(fixed, portions)]
            joint = sum(components)
            for mat, root in zip(components, roots):
                ref = np.outer(mat.sum(axis=1), mat.sum(axis=0))
                exact("RK20 one product", int(mat.sum())**3 <= root**2*int((ref*E).sum()))
            reference = np.outer(joint.sum(axis=1), joint.sum(axis=0))
            exact("RK20 overlapping products", int(joint.sum())**3
                  <= sum(roots)**2*int((reference*E).sum()))
    for n in range(2, 32):
        retained = Q(n, n*n)
        self_product = Q(n, n**4)
        exact("RK20 sharp", retained**3 == self_product)
    # Two products already show the square-root barrier in RK19 for events.
    for n in (3, 10, 30, 100):
        p = Q(1, n)
        independent = p*p
        exact("RK19 rare atom", independent == p**2 and p**3 < independent)


def cosine():
    rng = np.random.default_rng(1301703)
    for n in (4, 8, 12, 17):
        p = np.arange(n)
        U = np.exp(2j*np.pi*np.outer(p, p)/n)/np.sqrt(n)
        E = 2-2*np.cos(2*np.pi*p/n)
        heat = lambda s: ((U*np.exp(-s*E)) @ U.conj().T).real
        outside = (0, 1, n-1)
        b, w = 3.0, 0.23
        for t in (0.31, 0.7, 1.2):
            A = heat(w)*rng.uniform(-1, 1, (n, n))
            ah = U.conj().T @ A @ U
            direct = []
            for shift in range(n):
                trans = np.roll(np.eye(n), -shift, axis=0)
                pos = A @ heat(t-w) @ trans @ A.T @ trans.T
                neg = trans @ A.T @ trans.T @ heat(t-w) @ A
                elem = U.conj().T @ ((pos+neg)/2) @ U
                direct.append(sum(elem[j, j]*exp(-(b-t-w)*E[j]) for j in outside))
            mass = np.zeros(n)
            for j, i in product(outside, range(n)):
                scale = exp(-(t-w)*E[i]-(b-t-w)*E[j])
                mass[(i-j) % n] += scale*(abs(ah[i, j])**2+abs(ah[j, i])**2)/2
            for k in range(n):
                cosine_k = np.cos(2*np.pi*k*p/n)/n
                projected = np.dot(direct, cosine_k)
                compare("KN4 all frequencies", projected, (mass[k]+mass[-k % n])/2)
                for r in range(1, n//2+1):
                    near = np.minimum(p, n-p) < r
                    cut = abs(np.dot(direct, cosine_k*near))
                    compare("KN4 removed arc", cut, near.mean()*mass.sum(), upper=True)
            for u in (0.01, .12, .3):
                # Positive integrated sine with no moment assumption.
                energies = E[1:]
                weight = mass[1:]
                x, wq = np.polynomial.legendre.leggauss(12)
                integral = np.sin(np.outer((x+1)*u/2, energies)).T @ wq * (u/2)
                compare("KN5 sine primitive", weight @ integral,
                        weight @ ((1-np.cos(u*energies))/energies))
                compare("KN5 positivity", 0.0, weight @ integral, upper=True)
    # An escaping mass vanishes on the open right half-plane but can survive
    # if one takes the imaginary-axis value on the original sequence first.
    for n in (10, 100, 1000):
        energy = 2*np.pi*n+np.pi/2
        compare("KN5 order witness", np.sin(energy), 1.0)
        compare("KN5 order witness", np.exp(-energy), 1e-24, upper=True)


def translation_checks():
    # A complex insertion on a cycle, extended by two invariant coordinates.
    for n in (4, 7, 10, 13):
        m = n+2
        idx = np.arange(n)
        p = np.r_[idx, 0, 0]
        basis = np.eye(m, dtype=complex)
        basis[:n, :n] = np.exp(2j*np.pi*np.outer(idx, idx)/n)/np.sqrt(n)
        E = 2-2*np.cos(2*np.pi*p/n)
        E[n:] = [.4, .6]
        heat = lambda s: ((basis*np.exp(-s*E)) @ basis.conj().T).real
        j, k = np.indices((m, m))
        A = heat(.25)*np.exp(1j*(.33*j*j+.57*k*j+.12*k))
        ah = basis.conj().T @ A @ basis
        sums = E[:, None]+E[None, :]
        diffs = (p[None, :]-p[:, None]) % n
        modes = np.minimum(diffs, n-diffs)
        terms = abs(ah)**2
        s = .38
        u = np.exp(-s*sums)
        for shift in range(n):
            trans = np.eye(m)
            trans[:n, :n] = np.roll(np.eye(n), -shift, axis=0)
            chi = np.exp(2j*np.pi*shift*diffs/n)
            centered = []
            for r in (1, 2, 3):
                K = heat(s*r)
                val = np.trace(A @ K @ trans @ A.conj().T @ trans.T @ K)
                compare("KT2 thermal trace", val, np.sum(terms*u**r*chi))
                compare("KT3 nonconstant", np.sum(terms*u**r*(diffs != 0)),
                        2*np.exp(-s*r*E[p != 0]).sum(), upper=True)
                centered.append(val-np.trace(A @ K @ A.conj().T @ K))
            compare("KT3 polynomial", centered[0]-2*centered[1]+centered[2],
                    np.sum(terms*u*(1-u)**2*(chi-1)))
            mask = E <= 3.2
            delta = basis.conj().T @ (trans @ A @ trans.T-A) @ basis
            compare("KT5 exact square", np.linalg.norm(delta[np.ix_(mask, mask)])**2,
                    np.sum(terms*abs(chi-1)**2*np.outer(mask, mask)))
            r = min(n-shift, shift)
            upper = (np.minimum(2., 2*np.pi*r*modes/n)**2*terms).sum()
            compare("KT5 increment", np.linalg.norm(delta)**2, upper, upper=True)
    for n in (8, 16, 32, 64):
        m = n//8
        k = np.arange(n)
        # The modulated autocorrelation is zero on the opposite arc, yet has
        # nonnegative Fourier coefficients and mass 1/8 at Nyquist.
        ind = (k < m).astype(int)
        corr = np.array([ind @ np.roll(ind, int(t)) for t in k])
        val = corr*(-1)**k
        exact("KT4 arc witness", max(abs(val[n//4:3*n//4+1])) == 0
              and 8*int(val @ ((-1)**k)) == n*m)
        spec = np.fft.fft(val)/(m*n)
        compare("KT4 nonnegative", spec, np.roll(abs(np.fft.fft(ind))**2, n//2)/(m*n))
        for p in range(1, n):
            y = np.exp(2j*np.pi*p*k/n)
            bound = .5/min(p, n-p)
            compare("KT4 geometric", abs(y[n//4:3*n//4+1].sum()/n), bound, upper=True)
    for d in (2, 3, 4, 6):
        # The regular permutation of d groups embeds in every such grid.
        for mult in (2, 3, 5, 7):
            n = mult*d
            labels = [j*mult for j in range(d)]
            for p, q in product(labels, labels):
                gap = min((p-q) % n, (q-p) % n)
                exact("KT6 torsion", d*p % n == 0 and (p == q or gap >= n//d))


def time_checks():
    # Round Chebyshev roots, keep the actual lattice throughout, then form
    # the annihilating test against one other lattice point. Everything in the
    # polynomial identities and in the variation upper bound is rational.
    den = 257
    offsets = [Q(k, den) for k in (-257, -231, -112, -31, 0, 125, 193, 249, 257)]
    for m in range(1, 15):
        ix = np.arange(1, m+1)
        roots = np.cos((2*ix-1)*np.pi/(2*m))
        nodes = [Q(round(float(z*den)), den) for z in roots]
        exact("KH1 distinct nodes", len(set(nodes)) == m)
        for y in offsets:
            slopes = []
            for i, x in enumerate(nodes):
                acc = Q(1)
                for j, yj in enumerate(nodes):
                    if i != j:
                        acc *= (y-yj)/(x-yj)
                slopes.append(acc)
            exact("KH1 finite variation", sum(map(abs, slopes)) <= 2*m*m)
            for j in range(m):
                exact("KH4 cancellation",
                      y**j == sum(w*x**j for x, w in zip(nodes, slopes)))
            # Analytic scalar at scaled radius 8, evaluated in a true
            # two-outcome probability law with bounded derivative.
            values = np.array([float(x)/8 for x in nodes])
            weights = np.array([float(x) for x in slopes])
            t = float(y)/8
            prob = lambda u: np.array([.5+.2*np.exp(-u), .5-.2*np.exp(-u)])
            err = np.linalg.norm(prob(t)-prob(values) @ weights, ord=1)
            compare("KH1 finite law", err, (1+abs(weights).sum())*8.**(-m),
                    upper=True, tolerance=1e-14)
    # Complex powers on a cyclic heat chain. c=1, lambda=1-E.
    for n in (5, 8, 11):
        k = np.arange(n)
        U = np.exp(2j*np.pi*np.outer(k, k)/n)/np.sqrt(n)
        E = 2-2*np.cos(2*np.pi*k/n)
        mu = 1-E
        r = .1
        for z in (.4+.2j, .6-.35j, 2+.15j, 18+.12j):
            rem = (np.exp(z*mu)-(2-z/r)*np.exp(r*mu)
                   -(z/r-1)*np.exp(2*r*mu))
            upper = .5*(abs(z-r)**2+r*abs(z-r))*mu**2*np.exp(
                r*mu+(z.real-r)*np.maximum(mu, 0))
            compare("KH3 complex interpolation", abs(rem), upper, upper=True)
            D = (U*np.exp(-z*E)) @ U.conj().T
            # Keep the exact finite high-lambda cost in this witness.
            short = (abs(2-z/r)*np.exp(r)+abs(z/r-1)*np.exp(2*r))
            bound = np.exp(-z.real)*(short+np.sum(abs(rem)))
            compare("KH3 entrywise modulus", np.linalg.norm(abs(D), ord=2),
                    bound, upper=True)
    # An entrywise phase can undo cancellations. The operator norm alone
    # can underestimate the required bound by an unbounded factor.
    for n in (2, 4, 8, 16, 32):
        H = np.array([[(-1)**((i&j).bit_count()) for i in range(n)]
                      for j in range(n)], dtype=int)
        exact("KH3 operator witness", np.array_equal(H.T @ H, n*np.eye(n, dtype=int))
              and np.array_equal(abs(H) @ abs(H), n*np.ones((n, n), dtype=int)))


def long_arcs():
    # W_s = I + (2^s-1)P, h=2^(m^2), with P the uniform projector.
    # At r=1, the three corrections to G_s=P are
    # 2^(-s) (I+P), 2^(-s) 2(s-1)P, and -2^(-s) 2s P.
    for m in (4, 6, 8, 12, 16, 24):
        h, T = 2**(m*m), m*m+m
        for slots in (3, 4, 5):
            gaps = [T//slots+int(j < T % slots) for j in range(slots)]
            exact("KH6 no half arc", sum(gaps) == T and 2*max(gaps) < T
                  and (h-1) > 2**max(gaps))
            for s in gaps:
                exact("KH7 exact correction", 2+2*(s-1)-2*s == 0)
            cap = (2*(1+T))**slots*2**(m*m//2)
            for selectors in product((0, 1), repeat=slots):
                # Trace times 2^T in each product of short and linear terms.
                value = 2**slots
                for use_linear, s in zip(selectors, gaps):
                    if use_linear:
                        value *= s-1
                if any(selectors):
                    exact("KH7 linear terms", value <= cap)
                else:
                    value += h-1
                    exact("KH7 constant terms", value <= 2*h)
    # A two-speed product with several long gaps and genuine switched labels.
    for d, k in ((2, 3), (3, 4), (4, 2)):
        n = d*k
        eps = .01
        for slots in (3, 4, 5):
            cells = np.indices((n,)*slots)
            actual = np.ones((n,)*slots)
            target = np.ones_like(actual)
            proportions = np.linspace(.9, 1.1, slots)/slots
            for j, t in enumerate(proportions):
                outer = exp(-t)*np.eye(d)+(1-exp(-t))*np.ones((d, d))/d
                r = exp(-t/eps**2)
                inner = r*np.eye(k)+(1-r)*np.ones((k, k))/k
                u, v = cells[j], cells[(j+1) % slots]
                actual *= np.kron(outer, inner)[u, v]
                target *= outer[u//k, v//k]
            actual /= actual.sum()
            target /= target.sum()
            compare("KH6 multiple phases", np.sum(abs(actual-target)), 0.)
            same = np.all(cells//k == cells[0]//k, axis=0)
            stay = d*np.prod((1+(d-1)*np.exp(-proportions))/d)
            stay /= 1+(d-1)*exp(-sum(proportions))
            compare("KH6 multiple switches", 1-stay, actual[~same].sum())


def prefix_projections():
    # Disjoint coordinate unit vectors and their l_infinity extensions.
    # Their prefix projections have norm <= 2 and need not commute.
    d, rank = 3, 2
    for slots in (3, 4, 5):
        vec, dual = {}, {}
        for j in range(1, slots):
            size = d**j
            ids = [(j+1) % size, (j+3) % size]
            vec[j] = np.eye(size, dtype=int)[ids]
            dual[j] = np.array([[(-1)**((u+i)*j+i*u) for u in range(size)]
                                for i in range(rank)])
            dual[j][:, ids] = np.eye(rank, dtype=int)
            exact("KH11 unit dual", np.array_equal(dual[j] @ vec[j].T,
                                                    np.eye(rank, dtype=int)))

        def project(j, tensor):
            piece = dual[j] @ tensor.reshape(d**j, -1)
            return (vec[j].T @ piece).reshape(tensor.shape)

        for index in range(7):
            u = np.arange(d**slots)
            tensor = ((u*u+(3+index)*u+11*index) % 17).reshape((d,)*slots)
            eps = max(int(abs(tensor-project(j, tensor)).sum()) for j in range(1, slots))
            projected = tensor
            for j in reversed(range(1, slots)):
                projected = project(j, projected)
            expanded = np.zeros_like(tensor)
            for path in product(range(rank), repeat=slots-1):
                block = vec[1][path[0]]
                for j in range(2, slots):
                    item = dual[j-1][path[j-2]] @ vec[j][path[j-1]].reshape(-1, d)
                    block = np.multiply.outer(block, item)
                last = dual[slots-1][path[-1]] @ tensor.reshape(-1, d)
                expanded += np.multiply.outer(block, last)
            exact("KH11 product paths", np.array_equal(expanded, projected))
            exact("KH11 telescoping", int(abs(tensor-expanded).sum())
                  <= sum(rank**j for j in range(slots-1))*eps)
        left = project(1, project(2, tensor))
        right = project(2, project(1, tensor))
        exact("KH11 noncommuting", not np.array_equal(left, right))
    # Three pairwise independent bits under a deterministic parity law.
    X = np.array([int(i^j == k) for i, j, k in product(range(2), repeat=3)])
    X = X.reshape((2, 2, 2))
    exact("KH10 parity witness", all(np.all(X.sum(axis=j) == 1) for j in range(3))
          and int(abs(2*X-1).sum()) == 8)


def sector_checks():
    rng = np.random.default_rng(1301704)
    for d, k in ((2, 3), (3, 4), (4, 2)):
        n = d*k
        G = np.kron(np.eye(d), np.ones((k, 1))/np.sqrt(k))
        block = G @ G.T
        perturb = rng.uniform(.1, .9, (n, n))
        perturb = (perturb+perturb.T)/(2*n)
        lap = np.diag(perturb.sum(axis=1))-perturb
        for eps in (.1, .01, .001, .0001):
            E, basis = np.linalg.eigh(np.eye(n)-block+eps*lap)
            P = basis[:, :d] @ basis[:, :d].T
            near = (basis*np.exp(-E/np.sqrt(eps))) @ basis.T
            delta = np.linalg.norm(P-near, ord=2)
            compare("KN7 positive time", 0., near.min(), upper=True)
            for _ in range(25):
                v = basis[:, :d] @ rng.normal(size=d)
                defect = np.linalg.norm((np.eye(n)-P) @ abs(v))**2
                compare("KN7 absolute value", defect, 2*delta*np.dot(v, v), upper=True)
            compare("KN7 block limit", np.linalg.norm(P-block, ord=2), 2*eps, upper=True)
        for i in range(d):
            shift = np.roll(np.eye(n), k*i, axis=0)
            compressed = G.T @ shift @ G
            compare("KN8 permutation", compressed, np.roll(np.eye(d), i, axis=0))
        # Exact phase and internal products in a two-speed heat kernel.
        def redraw(size, time):
            return exp(-time)*np.eye(size)+(1-exp(-time))*np.ones((size, size))/size

        eps = .01
        T = 1/eps
        for t in (.4, .75, T/3, T/2):
            u = T-t
            s1, s2 = redraw(d, eps*t), redraw(d, eps*u)
            k1, k2 = np.kron(s1, redraw(k, t/eps)), np.kron(s2, redraw(k, u/eps))
            circle = k1*k2.T
            circle /= circle.sum()
            weights = s1*s2.T
            weights /= weights.sum()
            compare("KN10 phase table", circle.reshape(d, k, d, k).sum(axis=(1, 3)), weights)
            compare("KN10 conditioned product", circle, np.kron(weights, np.ones((k, k))/(k*k)))
            if t == T/2:
                switched = (d-1)*(1-exp(-.5))**2/(d*(1+(d-1)*exp(-1)))
                compare("KN10 changing phase", 1-np.trace(weights), switched)
        # A selected sublaw of a product need not stay a product.
        independent = np.ones((n, n), dtype=int)
        diagonal = independent*np.eye(n, dtype=int)
        exact("KN12 sublaw witness", np.count_nonzero(np.diag(diagonal)) == n
              and np.count_nonzero(diagonal-np.diag(np.diag(diagonal))) == 0)


def row_checks():
    # The two row laws have one heavy atom each. The small-radius balls are
    # singletons. Half-period permutations are allowed independently by slot.
    rows = [(Q(4, 6), Q(0), Q(2, 6), Q(0)), (Q(0), Q(4, 6), Q(0), Q(2, 6))]
    selected = {j for row in rows for j, v in enumerate(row) if v > Q(1, 2)}
    for k in range(2, 9):
        for permutation in product(range(2), repeat=k):
            uncovered = Q(0)
            for a in (0, 1):
                for letter in set(range(4))-selected:
                    p = Q(1, 2)
                    for flip in permutation:
                        p *= rows[a ^ flip][letter]
                    uncovered += p
            exact("KN15 repeated agreement", uncovered <= Q(1, 2)**(k-1))
            if k == 2 and not any(permutation):
                exact("KN15 two-copy witness", uncovered == Q(1, 9))
    for m in (9, 20, 50):
        for b in (1, 2, 4):
            for groups in (1, 2, 3):
                admissible = [range(j, m, groups) for j in range(groups)]
                # Select the first b labels in each group.
                hit = sum(min(b, len(group)) for group in admissible)
                exact("KN16 linear list", Q(hit, m) <= Q(groups*b, m))


def main():
    geometry()
    peak()
    dyadic_transfer()
    finite_difference()
    analytic_bounds()
    rank_and_sublaws()
    cosine()
    translation_checks()
    time_checks()
    long_arcs()
    prefix_projections()
    sector_checks()
    row_checks()
    for name in sorted(exact_count):
        print(f"exact   {exact_count[name]:6d}  {name}")
    for name in sorted(numeric_count):
        print(f"float   {numeric_count[name]:6d}  {name}  {residual[name]:.3e}")
    print(f"PASS  exact={sum(exact_count.values())}  float={sum(numeric_count.values())}"
          f"  max_residual={max(residual.values()):.3e}")


if __name__ == "__main__":
    main()
