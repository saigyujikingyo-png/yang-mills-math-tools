#!/usr/bin/env python3
"""Finite checks for variance62. No file or network writes."""
import itertools
import math
import os
from pathlib import Path
import re

for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np
from numpy.linalg import norm, slogdet
from scipy.linalg import block_diag, qr
from scipy.special import roots_legendre
from scipy.spatial.transform import Rotation

HERE = Path(__file__).resolve().parent
RNG = np.random.default_rng(621212)


def close(a, b, tol=2e-10):
    err = np.max(np.abs(np.asarray(a) - np.asarray(b)))
    assert err <= tol, (err, tol)


def check_notes():
    groups = [
        ("RECT", 7), ("FOURIER", 16), ("GAUGE", 22), ("VOLUME", 30),
        ("STEIN", 40), ("WICK", 45), ("PRESSURE", 52), ("RESOLVENT", 62),
        ("MULTISCALE", 68), ("MOMENTS", 76), ("TAYLOR", 81),
        ("PARITY", 87), ("SHAPE", 91), ("BOOTSTRAP", 96),
        ("ATLAS", 99), ("THIN", 106), ("HORIZON", 110),
    ]
    first = 1
    for name, last in groups:
        text = (HERE / (name + ".md")).read_text()
        tags = [int(x) for x in re.findall(r"\\tag\{(\d+)\}", text)]
        assert tags == list(range(first, last + 1)), (name, tags)
        first = last + 1
    omitted = set()
    for doc in HERE.glob("*.md"):
        text = doc.read_text()
        for link in re.findall(r"\]\(([^)\s]+\.md(?:#[^)\s]+)?|check\.py)\)", text):
            if link.startswith(("http://", "https://")):
                continue
            dependency = HERE / link.split("#")[0]
            if link.startswith("../") and not dependency.parent.is_dir():
                omitted.add(dependency.parent.name)
                continue
            assert dependency.is_file(), (doc, link)
        for op, cl in [(r"\[", r"\]"), (r"\(", r"\)")]:
            assert text.count(op) == text.count(cl), (doc, op)
    print("Equations 1–110 and available local Markdown references checked")
    if omitted:
        print("External handoff folders not present in this copy", sorted(omitted))


def fourth_moment():
    for trial in range(20):
        x = RNG.normal(size=(13, 6))
        p = RNG.dirichlet(np.ones(len(x)))
        z = RNG.normal(size=x.shape[1])
        d = norm(x[:, None, :] - x[None, :, :], axis=2)**4
        assert p @ d @ p <= 8 * p @ (norm(x-z, axis=1)**4)
    # Equality for an antipodal two-point law around its midpoint.
    close(0.5*2**4, 8)
    print("Conditional iid fourth-moment inequality and its equality case checked")


def positive_arc():
    size = 7
    b = RNG.uniform(0.0, 1.0, (size, size))
    raw = b @ b.T + 0.55*np.eye(size)
    t = raw / np.linalg.eigvalsh(raw)[-1]
    f = RNG.normal(size=(size, 3))
    p = 6
    power = lambda n: np.linalg.matrix_power(t, n)
    dmat = norm(f[:, None, :] - f[None, :, :], axis=2)**p
    marked = dmat * t
    q = math.exp(0.14)
    maxratio = 0.0
    for length, r in [(12, 4), (13, 4), (12, 5), (14, 7)]:
        d, e = (length-r)//2, (length-r+1)//2
        psi = power(d) + power(e)
        assert np.min(psi @ psi.T - power(length-r)) >= -1e-13
        tail = np.linalg.solve(np.eye(size)-t/q, psi)
        close(tail-t@tail/q, psi)
        lhs = np.sum((power(r)*dmat)*power(length-r).T)
        unnorm = 0.0
        step_total = 0.0
        for h, u in zip(tail.T, psi.T):
            transition = t * h[None, :] / (q*h[:, None])
            pz = transition + np.diag(u/h)
            pi = h*h / (h@h)
            close(pz.sum(axis=1), 1)
            close(pi[:, None]*pz, (pi[:, None]*pz).T)
            close(np.diag(h*h) @ np.linalg.matrix_power(transition, r),
                  np.outer(h, h)*power(r)/q**r)
            increment = np.sum(pi[:, None]*dmat*pz)
            long = np.sum(pi[:, None]*dmat*np.linalg.matrix_power(pz, r))
            assert long <= (2*math.sqrt((p-1)*r)+1)**p * increment
            unnorm += q**r * (h@h) * long
            step_total += float(h @ marked @ h)
        bound = q**(r-1)*(2*math.sqrt((p-1)*r)+1)**p * step_total
        assert lhs <= unnorm <= bound
        maxratio = max(maxratio, lhs / unnorm)
        # Exact reconstruction from the lengthened true traces in (61).
        reconstruction = 0.0
        current = power(2*d) + 2*power(d+e) + power(2*e)
        for shift in range(380):
            reconstruction += (shift+1)/q**shift * np.trace(marked @ current)
            current = t @ current
        close(reconstruction, step_total, tol=2e-8)
    print(f"Resolvent stationary path, stops, both parities and true-circle sum, "
          f"max arc/chain bound={maxratio:.6g}")


def qexp(y):
    a = norm(y, axis=-1, keepdims=True)
    return np.concatenate((np.cos(a), y*np.sinc(a/np.pi)), axis=-1)


def qinv(u):
    return u*np.array([1., -1., -1., -1.])


def mul(u, v):
    s, a = u[..., :1], u[..., 1:]
    t, b = v[..., :1], v[..., 1:]
    return np.concatenate((s*t-np.sum(a*b, axis=-1, keepdims=True),
                           s*b+t*a+np.cross(a, b)), axis=-1)


def grid_frame():
    # Three axes suffice to exercise multidimensional corner interpolation.
    side, dim = 8, 3
    eye = np.array([1., 0., 0., 0.])
    links = qexp(2e-5*RNG.normal(size=(dim,)+(side+1,)*dim+(3,)))
    def path(start, end):
        u = eye.copy()
        x = list(start)
        for i in range(dim):
            while x[i] < end[i]:
                u = mul(u, links[(i, *x)])
                x[i] += 1
            while x[i] > end[i]:
                x[i] -= 1
                u = mul(u, qinv(links[(i, *x)]))
        return u
    def nodes(step):
        return itertools.product(range(0, side+1, step), repeat=dim)
    def error(frame, step):
        err = 0.0
        for x in nodes(step):
            for i in range(dim):
                if x[i]+step <= side:
                    y = tuple(z+step*(k==i) for k, z in enumerate(x))
                    err = max(err, norm(mul(frame[x], path(x, y))-frame[y]))
        return err
    corners = {x: qexp(RNG.normal(0.0, 0.02, 3)) for x in nodes(side)}
    err = error(corners, side)
    ratios = []
    for s in (8, 4, 2):
        finer = {}
        for x in nodes(s//2):
            bounds = [(v,) if v % s == 0 else (v-s//2, v+s//2) for v in x]
            samples = [mul(corners[z], path(z, x)) for z in itertools.product(*bounds)]
            avg = np.mean(samples, axis=0)
            finer[x] = avg/norm(avg)
        new = error(finer, s//2)
        ratios.append(new/err)
        assert new <= 0.51*err + 6*s*s*np.max(norm(links-eye, axis=-1))
        corners, err = finer, new
    print("Dyadic SU(2) frame error ratios", np.round(ratios, 6))


def adj(y):
    return Rotation.from_rotvec(2*y.reshape(-1, 3)).as_matrix()


def left(y):
    z = y.reshape(-1, 3)
    a = 2 * np.cross(z[:, None, :], np.eye(3)).transpose(0, 2, 1)
    r = 2 * norm(z, axis=1)
    aa = 0.5*np.sinc(r/(2*np.pi))**2
    bb = np.full_like(r, 1/6)
    mask = r > 1e-4
    bb[mask] = (1-np.sin(r[mask])/r[mask])/r[mask]**2
    return np.eye(3)+aa[:, None, None]*a+bb[:, None, None]*(a@a)


def root_and_volume():
    shape = (2, 2, 2, 2)
    n = math.prod(shape)
    x = np.arange(n).reshape(shape)
    shifts = [np.kron(np.eye(n)[np.roll(x, -1, i).ravel()], np.eye(3))
              for i in range(4)]
    def derivative(y):
        z = y.reshape(4, n, 3)
        return np.vstack([np.eye(3*n)-block_diag(*adj(z[i]))@shifts[i]
                          for i in range(4)])
    qv = qr(np.kron(np.ones((n, 1)), np.eye(3)), mode="full")[0]
    w = qv[:, 3:]
    a0 = derivative(np.zeros(12*n)) @ w
    eall = qr(a0, mode="full")[0][:, 3*(n-1):]
    y = eall @ RNG.normal(size=eall.shape[1])
    y *= 0.5 / norm(y)
    j = block_diag(*left(y))
    gauge = derivative(y)
    aug = np.column_stack((gauge@w, j@eall))
    fixed = np.column_stack((gauge[:, 3:], j@eall))
    close(slogdet(fixed)[1]-slogdet(aug)[1], -1.5*math.log(n))
    close(a0.T @ np.linalg.solve(j, gauge @ qv[:, :3]), 0)
    # Exact nonlocal determinant identity (29) with b=0.
    h = np.linalg.solve(a0.T @ a0, a0.T)
    r = h @ (np.linalg.solve(j, gauge @ w)-a0)
    base = np.column_stack((a0, eall))
    close(slogdet(aug)[1]-slogdet(base)[1],
          slogdet(j)[1]+slogdet(np.eye(r.shape[0])+r)[1])
    print("Root-vs-mean gauge N^(-3/2) and nonlinear volume identity checked")



def curved_hessian():
    # Actual noncommuting constant torons on a labelled 2^4 periodic grid.
    # Positive links with different base points remain distinct variables.
    shape = (2,)*4
    n = math.prod(shape)
    x = np.arange(n).reshape(shape)
    d = 3*n
    shifts = [np.roll(x, -1, i).ravel() for i in range(4)]
    eye = np.eye(3)
    temporal = [np.kron(np.eye(n)[s], eye) for s in shifts]
    qv = qr(np.kron(np.ones((n, 1)), eye), mode="full")[0]
    w = qv[:, 3:]
    low = block_diag(*([qv[:, :3]]*4))
    a0 = np.vstack([np.eye(d)-s for s in temporal]) @ w
    e = qr(np.column_stack((a0, low)), mode="full")[0][:, a0.shape[1]+12:]
    flat = np.vstack([np.eye(d)-s for s in temporal])
    scalar = flat.T @ flat
    inv = w @ np.linalg.inv(w.T @ scalar @ w) @ w.T
    covariance = block_diag(*([inv]*4))
    z = RNG.normal(size=(4, n, 3))
    z /= norm(z)
    base = RNG.normal(size=(4, 3))
    def matrices(t):
        b = t*base
        u = qexp(b)
        hess = np.zeros((4*d, 4*d))
        curl = []
        for i, j in itertools.combinations(range(4), 2):
            p = mul(mul(u[i], u[j]), qinv(mul(u[j], u[i])))
            ap = Rotation.from_quat(np.r_[p[1:], p[0]]).as_matrix()
            blocks = (eye, adj(b[i])[0], -ap@adj(b[j])[0], -ap)
            skew = np.cross(p[None, 1:], eye).T
            rows = np.zeros((d, 4*d))
            for site in range(n):
                links = [i*n+site, j*n+shifts[i][site],
                         i*n+shifts[j][site], j*n+site]
                for a, ka in enumerate(links):
                    sa = slice(3*ka, 3*ka+3)
                    rows[3*site:3*site+3, sa] = blocks[a]
                    for bidx, kb in enumerate(links):
                        sb = slice(3*kb, 3*kb+3)
                        core = p[0]*eye+np.sign(a-bidx)*skew
                        hess[sa, sb] += blocks[a].T@core@blocks[bidx]
            curl.append(rows)
        c = np.vstack(curl)
        gauge = np.vstack([np.eye(d)-np.kron(np.eye(n), ai)@si
                           for ai, si in zip(adj(b), temporal)]) @ w
        gram = gauge.T@gauge
        d_b = e.T@hess@e
        assert np.linalg.eigvalsh(d_b).min() > 1
        ratio = (slogdet(np.column_stack((gauge, e, low)))[1]
                 - 0.5*slogdet(d_b)[1] + slogdet(gram)[1])
        trace = np.trace((hess-c.T@c)@covariance)
        def action(eps):
            y = mul(qexp(eps*z), u[:, None, :])
            return sum(np.sum(1-mul(mul(y[i], y[j, shifts[i]]),
                                  qinv(mul(y[j], y[i, shifts[j]])))[:, 0])
                       for i, j in itertools.combinations(range(4), 2))
        step = 4.e-4
        fd = (action(step)+action(-step)-2*action(0.0))/step**2
        close(fd, z.ravel() @ hess @ z.ravel(), 5e-6)
        return trace, ratio
    large = matrices(0.025)
    small = matrices(0.0125)
    # A commutator is quadratic in t. Its first scalar-colour contraction
    # vanishes, so the absolute trace drops at least cubically.
    assert abs(large[0]) > 7*abs(small[0])
    print(f"Noncommuting SU(2) Hessian, colour trace ratio={large[0]/small[0]:.6g}, "
          f"log Gram correction={small[1]:.7g}")


def twisted_symbol():
    # Flat commuting background, per complex momentum and one joint colour.
    for _ in range(40):
        p = RNG.uniform(-np.pi, np.pi, size=4)
        b = RNG.uniform(-0.025, 0.025, size=4)
        d = 1-np.exp(1j*p)
        db = 1-np.exp(1j*(p+b))
        e = qr(d[:, None], mode="full")[0][:, 1:]
        curl = np.zeros((6, 4), dtype=complex)
        for row, (i, j) in enumerate(itertools.combinations(range(4), 2)):
            curl[row, i], curl[row, j] = db[j], -db[i]
        close(curl.conj().T @ curl + np.outer(db, db.conj()),
              np.eye(4)*norm(db)**2)
        m = np.column_stack((db, e))
        hess = (curl@e).conj().T@(curl@e)
        close(slogdet(m)[1]-0.5*slogdet(hess)[1], -math.log(norm(db)**2))
        pin = d.conj()/np.vdot(d, db)
        close(pin @ db, 1)
        close(pin @ e, 0)
    print("Complex twisted momentum Hodge, high gauge inverse and Gram determinant checked")


def abelian_pressure():
    # U(1): J_2 and the cubic vanish. The first correction is an exact sum
    # of the squared one-face variances divided by eight.
    errors = []
    for m in (4, 6, 8, 12):
        for shape in [(m, m, m, m), (m, 2*m, 2*m, 2*m)]:
            p = np.indices(shape, dtype=float).reshape(4, -1)
            w = 4*np.sin(np.pi*p/np.array(shape)[:, None])**2
            lap = w.sum(axis=0)
            lap[0] = 1
            variance = np.array([np.mean((w[i]+w[j])/lap)
                                 for i,j in itertools.combinations(range(4), 2)])
            size = math.prod(shape)
            close(variance.sum(), 3*(1-1/size))
            correction = np.sum(variance**2)/8
            errors.append(size * abs(correction - 3/16))
            if min(shape) == max(shape):
                close(correction, 3*(1-1/size)**2/16)
    assert max(errors) < 1
    print(f"Exact U(1) quartic Wick coefficient 3/16, max N-scaled error={max(errors):.7g}")


def parity_quadrature():
    # Invariant under rotation by 120 degrees, with no invariant linear form.
    # P = c Re (x+iy)^3 is harmonic.  Traces and the three homogeneity
    # identities can be evaluated independently in polar coordinates.
    nodes, weights = roots_legendre(140)
    r = 5*(1+nodes[:, None])
    angle = (2*np.pi/144)*np.arange(144)[None, :]
    weight = 5*weights[:, None]*r*np.exp(-0.5*r*r)/144
    c, a, b, u, v = 0.18, -0.11, 0.08, 0.03, -0.015
    p = c*r**3*np.cos(3*angle)
    aa = 9*c*c*r**4
    quartic = a*r**4
    quadratic = b*r*r
    odd = p*(u+v*r*r)
    # Gaussian value of U + P^2/2.
    coefficient = 8*a + 2*b + 12*c*c
    previous = None
    for tau in (0.04, 0.02, 0.01, 0.005):
        f = tau*p + tau**2*(quartic+quadratic) + tau**3*odd
        z = (weight*np.exp(f)).sum()
        err = math.log(z)-tau**2*coefficient
        if previous is not None:
            assert abs(previous/err-16) < 0.34
        previous = err
        for s in (0.0, 0.52, 1.0):
            ws = weight*np.exp(s*f)
            ws /= ws.sum()
            expect = lambda x: float((ws*x).sum())
            dot = (tau*aa + tau**2 * (12*a*r*r+6*b)*p
                    +tau**3*((u+v*r*r)*aa+6*v*p*p))
            close(3*expect(p), s*expect(dot))
            # A is quartic, Delta A = 144 c^2 r^2.
            radial = (3*tau*p + tau**2*(4*quartic+2*quadratic)
                      + tau**3*p*(3*u+5*v*r*r))
            close(4*expect(aa), expect(144*c*c*r*r) +
                  s*expect(36*c*c*r*r*radial), 2e-9)
            # U_4 has Delta U_4 = 16 a r^2.
            close(4*expect(quartic), expect(16*a*r*r) +
                  s*expect(4*a*r*r*radial))
    print(f"Harmonic cubic Stein identities, coefficient={coefficient:.8g}, "
          f"last error/tau^4={previous/tau**4:.8g}")


def near_commuting():
    # su(2) is R^3 with twice the cross product. Projection to the largest
    # vector's line is an explicit commuting approximation for this case.
    largest_ratio = 0.0
    for amplitude in (0.001, 0.04, 0.7, 15):
        for scale in (0.001, 0.03, 1.0):
            x = amplitude * (RNG.normal(size=(4, 1))*RNG.normal(size=(1, 3))
                             + scale*RNG.normal(size=(4, 3)))
            direction = x[np.argmax(norm(x, axis=1))]
            direction = direction/norm(direction)
            projection = (x @ direction[:, None]) * direction
            bracket = 2 * np.cross(x[:, None, :], x[None, :, :])
            epsilon = norm(bracket, axis=2).max()
            ratio = norm(x-projection)/math.sqrt(epsilon)
            assert ratio <= 2
            largest_ratio = max(largest_ratio, ratio)
            close(np.cross(projection[:, None, :], projection[None, :, :]), 0)
    # The gap pigeonhole is tested in exponents, without underflow.
    p, d, g = [1], 7, 8
    for _ in range(g+1):
        p.append((d+3)*(p[-1]+2))
    for trial in range(40):
        values = np.exp(RNG.uniform(0, math.log(p[-1]), g))
        gaps = [j for j in range(g+1) if not np.any((values >= p[j]) & (values < p[j+1]))]
        assert gaps and all(p[j+1] > d*(1+p[j]) for j in gaps)
    print(f"su(2) commuting approximation and empty angle interval, max ratio {largest_ratio:.5g}")


def thin_detector():
    # Free cyclic symbol identity and the difference between c_inf and c_n.
    for side in (6, 10, 14):
        grid = np.indices((side,)*3).reshape(3, -1)
        lam = (4*np.sin(np.pi*grid/side)**2).sum(axis=0)
        omega = 2*np.arcsinh(np.sqrt(lam[1:])/2)
        for n in (4, 8, 12):
            temporal = 4*np.sin(np.pi*np.arange(n)/n)**2
            f = np.log(lam[1:, None]+temporal[None, :]).sum(axis=1)
            close(f, n*omega+2*np.log(-np.expm1(-n*omega)), 1e-11)
    # A second-order cancellation for a conjugation-invariant two-colour sum.
    direction = RNG.normal(size=4)
    direction /= norm(direction)
    p = np.array([0.7, -0.42, 1.1, -0.4])
    def scalar(z):
        return 1/np.sum(4*np.sin(z/2)**2)
    def correction(t):
        return scalar(p+t*direction)+scalar(p-t*direction)-2*scalar(p)
    close(correction(0.003)/correction(0.0015), 4, 6e-4)
    print("Short-axis product and linear background cancellation checked")


def horizon():
    # Every Potts edge is nonnegative and positive definite. The spanning
    # tree upper bound is checked by enumeration on a four-site cycle.
    colour_count = 4
    field = np.exp(-0.4*np.linspace(0, 1, colour_count)**2)
    for penalty in (1e-5, 0.03, 0.7):
        kernel = (1-penalty)*np.eye(colour_count)+penalty*np.ones((colour_count,)*2)
        transfer = kernel*np.sqrt(np.outer(field, field))
        assert np.linalg.eigvalsh(transfer).min() > 0
        exact = np.trace(np.linalg.matrix_power(transfer, 4))
        const = np.sum(field**4)
        bound = colour_count*((1+(colour_count-1)*penalty)**3-1)
        assert 0 <= exact - const <= bound
        full = 0.0
        for z in itertools.product(range(colour_count), repeat=4):
            full += math.prod(field[i]*kernel[i, j] for i,j in zip(z, z[1:]+z[:1]))
        close(full, exact)
    # Evaluate the large-h limit using logarithms. For exp(u)>exp(40)
    # replacing log floor(exp(u)) by u changes it by less than 1e-16.
    radius, t = 2, 0.6
    def curvature(h):
        k = math.ceil(math.sqrt(h))
        y = np.arange(k+1)/k
        weight = h*(2*y-y*y)
        low = weight < 40
        weight[low] = np.log(np.floor(np.exp(weight[low])))
        def free(time):
            values = weight - radius**3*time*h*y*y
            return float(np.logaddexp.reduce(values))/h
        return free(t)+free(2*radius-t)-2*free(radius)
    limiting = lambda time: 1/(1+radius**3*time)
    expected = limiting(t)+limiting(2*radius-t)-2*limiting(radius)
    close(curvature(10**8), expected, 2e-7)
    assert expected > 0
    print(f"Positive Potts tree error and strict physical curvature verified, J/log beta={expected:.9f}")


def pressure_extension():
    def heat(shape):
        terms = np.indices(shape, dtype=float).reshape(4, -1)
        spectrum = (4*np.sin(np.pi*terms/np.array(shape)[:, None])**2).sum(axis=0)
        return -0.5*np.log(0.21**2+spectrum).sum()
    for m in (4, 6):
        big = 2*m
        entropy = lambda sides: 2*heat((m, *sides))-heat((big, *sides))
        sides = [big, big, big]
        bound = entropy(sides)
        for i, length in enumerate((big+1, 2*big-1, 2*big)):
            old = entropy(sides)
            sides[i] = length
            now = entropy(sides)
            assert now >= 0
            assert now <= (length/m-1)*old
            bound *= length/m-1
        assert entropy(sides) <= bound
    # The log losses in (63), (90), (93) have different origins.
    for log_beta in (100, 250, 400):
        h = log_beta
        log_m = 0.5*log_beta - 3.5*math.log(h)
        close(math.log(h) - 3*log_m, -1.5*log_beta+11.5*math.log(h))
        close(2*log_m+2*math.log(h)-log_beta, -5*math.log(h))
        close(4*log_m+3*math.log(h)-2*log_beta, -11*math.log(h))
    print("Three spatial extensions, m/4 bootstrap and logarithmic powers checked")


if __name__ == "__main__":
    check_notes()
    fourth_moment()
    positive_arc()
    grid_frame()
    root_and_volume()
    curved_hessian()
    twisted_symbol()
    abelian_pressure()
    parity_quadrature()
    pressure_extension()
    near_commuting()
    thin_detector()
    horizon()
    print("All finite tests passed. Uniform analytic claims require the proofs in the notes.")

