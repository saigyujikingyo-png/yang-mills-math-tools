#!/usr/bin/env python3
"""Finite controls for ETD30 W1--W5. No interacting Wilson Gibbs samples.

Run from any directory; results are written beside this script. Exact rational
tests are separated from floating-point diagnostics in the JSON report.
"""

from __future__ import annotations

from fractions import Fraction as F
from pathlib import Path
import json
import math
import random

import numpy as np


HERE = Path(__file__).resolve().parent
RNG = np.random.default_rng(2026120830)
FRNG = random.Random(2026120830)
COUNTS: dict[str, int] = {}
DIAG: dict[str, object] = {}
MAX_ERROR = 0.0
MAX_SCALED_EQUALITY_ERROR = 0.0


def count(name: str, n: int = 1) -> None:
    COUNTS[name] = COUNTS.get(name, 0) + n


def leq(lhs: float, rhs: float, name: str, tol: float = 3e-10) -> None:
    global MAX_ERROR
    err = float(lhs - rhs)
    MAX_ERROR = max(MAX_ERROR, err)
    if not err <= tol * max(1.0, abs(float(lhs)), abs(float(rhs))):
        raise AssertionError((name, lhs, rhs, err))


def close(lhs, rhs, name: str, tol: float = 3e-10) -> None:
    global MAX_SCALED_EQUALITY_ERROR
    x, y = np.asarray(lhs), np.asarray(rhs)
    err = float(np.max(np.abs(x-y)))
    scale = max(1.0, float(np.max(np.abs(x))), float(np.max(np.abs(y))))
    MAX_SCALED_EQUALITY_ERROR = max(MAX_SCALED_EQUALITY_ERROR, err/scale)
    if err > tol * scale:
        raise AssertionError((name, err))


def fmatmul(a, b):
    return [[sum((a[i][k] * b[k][j] for k in range(len(b))), F(0))
             for j in range(len(b[0]))] for i in range(len(a))]


def fmatvec(a, x):
    return [sum((aij*xj for aij, xj in zip(row, x)), F(0)) for row in a]


def fdot(p, x, y=None):
    if y is None:
        y = x
    return sum((pi*xi*yi for pi, xi, yi in zip(p, x, y)), F(0))


def exact_kernel():
    nx, ny = FRNG.choice((2, 3, 4)), FRNG.choice((2, 3, 4))
    z = [[FRNG.randint(1, 12) for _ in range(ny)] for _ in range(nx)]
    total = sum(map(sum, z))
    joint = [[F(v, total) for v in row] for row in z]
    px = [sum(row) for row in joint]
    py = [sum(joint[i][j] for i in range(nx)) for j in range(ny)]
    q = [[joint[i][j]/px[i] for j in range(ny)] for i in range(nx)]
    xi = [[F(FRNG.randint(-4, 4), 4) for _ in range(ny)] for _ in range(nx)]
    t = [[q[i][j]*xi[i][j] for j in range(ny)] for i in range(nx)]
    qs = [[joint[i][j]/py[j] for i in range(nx)] for j in range(ny)]
    ts = [[joint[i][j]*xi[i][j]/py[j] for i in range(nx)] for j in range(ny)]
    dmat, bmat = fmatmul(qs, q), fmatmul(ts, t)
    d = [1-sum(abs(v) for v in row) for row in bmat]
    delta = sum((pj*dj for pj, dj in zip(py, d)), F(0))
    kappa = min(dmat[j][k]/py[k] for j in range(ny) for k in range(ny))
    s = max(F(1), 1/kappa)
    good = list(range(1, ny))
    mass = sum(py[j] for j in good)
    kg = min(dmat[j][k]/py[k] for j in good for k in good)
    sg = max(F(1), 1/(kg*mass))
    rem = 1-mass
    return px, py, t, dmat, d, delta, s, sg, rem


def exact_profile_controls():
    for _ in range(32):
        px, py, t, dmat, d, delta, s, sg, rem = exact_kernel()
        assert 0 <= delta <= 1
        for _ in range(32):
            f = [F(FRNG.randint(-4, 4), 4) for _ in py]
            g = list(map(abs, f))
            m, mp = fdot(py, f), fdot(px, fmatvec(t, f))
            mean = sum((p*x for p, x in zip(py, g)), F(0))
            var = m-mean*mean
            dg = fmatvec(dmat, g)
            energy = m-fdot(py, g, dg)
            assert var <= s*energy
            assert var <= sg*energy+rem
            loss = m-mp
            assert loss >= energy
            assert loss >= sum((p*dd*gg*gg for p, dd, gg in zip(py, d, g)), F(0))
            r = delta*m/8
            affine = (1-delta/(8*s))*m+r/(2*s)
            assert mp <= affine
            assert mp <= m-delta*m/(16*s)
            full = min(m, (1-delta/(8*s))*m,
                       (1-delta/(8*sg))*m+rem/(2*sg))
            assert mp <= full
            count("W1_exact_actual_weighted_kernel_cap_cases")


def operator_data(px, q, xi):
    py = px @ q
    qs = (q.T*px[None, :])/py[:, None]
    t = q*xi
    ts = (t.T*px[None, :])/py[:, None]
    dm, bm = qs@q, ts@t
    d = 1-np.sum(np.abs(bm), axis=1)
    delta = float(py@d)
    sym = np.sqrt(py)[:, None]*dm/np.sqrt(py)[None, :]
    ev = np.linalg.eigvalsh((sym+sym.T)/2)
    gamma = max(1e-15, 1-float(ev[-2]))
    sall = max(1.0, 1/gamma)
    good = np.arange(1, len(py))
    mass = float(np.sum(py[good]))
    density = dm/py[None, :]
    kg = float(np.min(density[np.ix_(good, good)]))
    sgood = max(1.0, 1/(kg*mass))
    close(q@np.ones(len(py)), np.ones(len(px)), "actual row normalization")
    close(py@qs, px, "actual adjoint normalization")
    close(py@dm, py, "actual stationary marginal")
    leq(float(-np.min(d)), 0.0, "row loss nonnegative")
    return dict(px=px, py=py, q=q, xi=xi, t=t, dmat=dm, bmat=bm,
                delta=max(0.0, delta), sall=sall, sgood=sgood, rem=1-mass)


def random_chain(nsteps=5, min_dim=3, max_dim=8):
    nx = int(RNG.integers(min_dim, max_dim+1))
    pi = RNG.dirichlet(np.ones(nx)*1.5)
    pi0 = pi.copy()
    ops = []
    prod = np.eye(nx)
    for _ in range(nsteps):
        ny = int(RNG.integers(min_dim, max_dim+1))
        q = RNG.gamma(1.3, 1.0, (len(pi), ny))+.03
        q /= q.sum(axis=1, keepdims=True)
        xi = RNG.uniform(-1, 1, q.shape)
        op = operator_data(pi, q, xi)
        ops.append(op)
        prod = prod@op["t"]
        pi = op["py"]
    return pi0, pi, prod, ops


def numeric_inhomogeneous_profiles():
    for _ in range(80):
        pi0, pin, prod, ops = random_chain(int(RNG.integers(2, 9)))
        for _ in range(5):
            f = RNG.uniform(-1, 1, len(pin))
            actual = float(pi0@np.abs(prod@f)**2)
            upper = float(pin@np.abs(f)**2)
            for op in reversed(ops):
                dd, sa, sg, rr = (op[x] for x in ("delta", "sall", "sgood", "rem"))
                upper = min(upper, (1-dd/(8*sa))*upper,
                            (1-dd/(8*sg))*upper+rr/(2*sg))
            leq(actual, upper, "ordered profile majorant")
            count("W1_numeric_inhomogeneous_profile_products")
            for u in (.001, .03, .2, .7):
                reserve = 0.0
                for op in ops:
                    dd, sa, sg, rr = (op[x] for x in ("delta", "sall", "sgood", "rem"))
                    s = min(sa, sg if dd*u/8 >= rr else math.inf)
                    reserve += dd/(16*s)
                bound = max(u, float(pin@np.abs(f)**2)*math.exp(-reserve))
                leq(actual, bound, "target tolerance reserve")
                count("W1_numeric_target_tolerance_bounds")
            m0 = float(pin@np.abs(f)**2)
            for alpha in (.5, 1.0, 2.0):
                aa = [alpha**alpha*op["delta"]**(1+alpha)/
                      (8*4**alpha*(1+alpha)**(1+alpha)*op["sall"]) for op in ops]
                bound = (m0**(-alpha)+alpha*sum(aa))**(-1/alpha)
                leq(actual, bound, "polynomial actual profile bound")
                count("W1_numeric_polynomial_profile_bounds")
    # Nonlinear worst-case sequences exercise the exact rate conversion itself.
    for _ in range(120):
        alpha = float(RNG.choice((.25, .5, 1, 2, 3)))
        m0 = float(RNG.uniform(.05, 1))
        aa = RNG.uniform(.0001, .08, int(RNG.integers(2, 120)))
        m = m0
        for a in aa:
            m *= 1-a*m**alpha
        bound = (m0**(-alpha)+alpha*float(aa.sum()))**(-1/alpha)
        leq(m, bound, "nonlinear profile rate")
        count("W1_numeric_nonlinear_rate_sequences")


H4 = np.array([[1, 1, 1, 1], [1, -1, 1, -1],
               [1, 1, -1, -1], [1, -1, -1, 1]], dtype=float)


def trap(p, eps, amp=1-1e-12):
    pi = np.array([p]+[(1-p)/4]*4)
    q0 = np.zeros((5, 5)); q0[0, 0] = 1; q0[1:, 1:] = .25
    q = (1-eps)*q0+eps*np.tile(pi, (5, 1))
    xi = np.ones((5, 5)); xi[1:, 1:] = H4
    return pi, operator_data(pi, q, amp*xi)


def rare_profile_controls():
    rows = []
    checkpoints = {0, 10, 100, 1000, 10000, 100000}
    for eps in (.01, .001, .0001):
        p = .01
        pi, op = trap(p, eps)
        delta = op["delta"]
        sg, sa = (1-eps)**-2, (2*eps-eps*eps)**-1
        upper = 1.0
        for n in range(100001):
            if n in checkpoints:
                s = np.linalg.matrix_power(op["t"], n)
                actual = float(pi@np.abs(s@np.ones(5))**2)
                fixed_floor = 4*p/delta
                leq(actual, upper, "rare profile exact power")
                rows.append(dict(epsilon=eps, n=n, delta=delta,
                                 marker_squared_norm=actual, profile_upper=upper,
                                 inherited_fixed_floor=fixed_floor))
                count("W1_rare_profile_checkpoints")
            if n < 100000:
                upper = min(upper, (1-delta/(8*sg))*upper+p/(2*sg),
                            (1-delta/(8*sa))*upper)
    DIAG["rare_profile_no_artificial_floor"] = rows


def kl_bernoulli(t, p):
    def term(x, y):
        return 0.0 if x == 0 else x*math.log(x/y)
    return term(t, p)+term(1-t, 1-p)


def kl_event_upper(p, h):
    if h >= math.log(1/p):
        return 1.0
    lo, hi = p, 1.0
    for _ in range(80):
        mid = (lo+hi)/2
        if kl_bernoulli(mid, p) <= h:
            lo = mid
        else:
            hi = mid
    return hi


def source_tilt_controls():
    for _ in range(240):
        n = int(RNG.integers(3, 15))
        rho = RNG.dirichlet(np.ones(n)*1.1)
        w = np.exp(RNG.normal(0, 2, n)); w /= rho@w
        mask = RNG.uniform(size=n) < .35
        mask[0], mask[-1] = True, False
        eps, t = float(rho@mask), float(rho@(w*mask))
        h = float(rho@(w*np.log(w)))
        leq(kl_bernoulli(t, eps), h, "binary entropy data processing")
        leq(t, kl_event_upper(eps, h), "binary entropy inverse")
        leq(t, min(1, (h+math.log(2))/math.log(1/eps)), "coarse entropy bound")
        for p in (1.25, 2.0, 4.0):
            lp = float(rho@w**p)**(1/p)
            leq(t, min(1, lp*eps**(1-1/p)), "source Holder event")
        a = float(RNG.uniform(0, .6))
        b = RNG.uniform(-1, 1, n)*np.where(mask, 1, a)
        leq(abs(float(rho@(w*b))), a+(1-a)*t, "source exceptional mixture")
        count("W2_numeric_normalized_source_tilts")
    exact = []
    for den in (2, 10, 100, 10000, 100000000):
        p = F(1, den)
        event_weight = 1/p
        assert p*event_weight == 1
        h = math.log(den)
        close(kl_bernoulli(1.0, float(p)), h, "conditioning entropy equality")
        count("W2_numeric_rare_conditioning_entropy_checks")
        exact.append(dict(probability=str(p), normalized_event_mass="1", entropy=h))
        count("W2_exact_rare_event_normalization_controls")
    DIAG["rare_event_source_cost"] = exact


def lux_norm(f, pi, phi):
    hi = max(1.0, float(np.max(np.abs(f))))
    while float(pi@phi(np.abs(f)/hi)) > 1:
        hi *= 2
    lo = 0.0
    for _ in range(90):
        mid = (lo+hi)/2
        if float(pi@phi(np.abs(f)/mid)) > 1:
            lo = mid
        else:
            hi = mid
    return hi


def source_tail_controls():
    phi = lambda x: x*x*np.log(math.e+x)
    for _ in range(100):
        pi0, pin, prod, ops = random_chain(int(RNG.integers(2, 7)))
        f = RNG.normal(size=len(pin))+1j*RNG.normal(size=len(pin))
        f[int(RNG.integers(len(pin)))] *= 25
        cur = f.copy()
        for op in reversed(ops):
            nxt = op["t"]@cur
            for p in (1.0, 2.0, 3.0, 6.0):
                leq(float(op["px"]@np.abs(nxt)**p),
                    float(op["py"]@np.abs(cur)**p), "actual Lp contraction")
                count("W3_numeric_actual_Lp_steps")
            leq(float(op["px"]@phi(np.abs(nxt))),
                float(op["py"]@phi(np.abs(cur))), "actual Orlicz Jensen")
            count("W3_numeric_actual_Orlicz_steps")
            cur = nxt
        actual = math.sqrt(float(pi0@np.abs(prod@f)**2))
        bounded_cert = float(pi0@np.sum(np.abs(prod), axis=1)**2)
        for a in (.05, .5, 2, 10, 50):
            tail = float(pin@(np.abs(f)**2*(np.abs(f)>a)))
            leq(actual, a*math.sqrt(bounded_cert)+math.sqrt(tail), "terminal clipping")
            count("W3_numeric_terminal_clipping_bounds")
        for p in (2.5, 3.0, 4.0, 6.0):
            norm = float(pin@np.abs(f)**p)**(1/p)
            leq(actual, 2*norm*bounded_cert**(.5-1/p), "terminal Lp lift")
            count("W3_numeric_terminal_Lp_lifts")
        k = lux_norm(f, pin, phi)
        for mult in (.5, 1, 2, 5):
            a = mult*k
            leq(actual, a*math.sqrt(bounded_cert)+a/math.sqrt(float(phi(a/k))),
                "terminal Orlicz lift")
            count("W3_numeric_terminal_Orlicz_lifts")
        f /= math.sqrt(float(pin@np.abs(f)**2))
        b = RNG.uniform(-1, 1, len(pin))
        tau = math.sqrt(float(pin@(b*b)))
        response = abs(float(pin@(b*np.abs(f)**2)))
        for p in (2.5, 3.0, 4.0, 6.0):
            norm = float(pin@np.abs(f)**p)**(1/p)
            expo = 2*(p-2)/p if p <= 4 else 1
            leq(response, norm*norm*tau**expo, "exterior quadratic Lp lift")
            count("W3_numeric_exterior_Lp_lifts")
        for kk in (.5, 1, 2, 5, 20):
            tail = float(pin@(np.abs(f)**2*(np.abs(f)**2>kk)))
            leq(response, kk*tau+tail, "uniform integrability envelope")
            count("W3_numeric_square_tail_bounds")
    rows = []
    for den in (2, 10, 100, 10000, 1000000):
        p = F(1, den)
        assert p*(1/p) == 1
        assert p <= 1/F(den)
        pp = float(p)
        ff = np.array([math.sqrt((1-pp)/pp), -math.sqrt(pp/(1-pp))])
        pi = np.array([pp, 1-pp])
        moments = {}
        for r in (3, 4, 6):
            formula = pp*((1-pp)/pp)**(r/2)+(1-pp)*(pp/(1-pp))**(r/2)
            close(float(pi@np.abs(ff)**r), formula, "normalized Bernoulli source")
            moments[str(r)] = formula**(1/r)
            count("W3_numeric_normalized_Bernoulli_Lp_checks")
        rows.append(dict(event_probability=pp, bounded_marker_L2=math.sqrt(pp),
                         rare_square_source_bias=1, centered_source_Lp=moments))
        count("W3_exact_UI_failure_source_mass_cases")
    DIAG["uniform_integrability_failure"] = rows


def source_matrices(pi, phi):
    gram = phi.conj().T@(pi[:, None]*phi)
    ev, u = np.linalg.eigh((gram+gram.conj().T)/2)
    if np.min(ev) <= 0:
        raise AssertionError("unexpected source nullspace")
    gi = (u/np.sqrt(ev)[None, :])@u.conj().T
    e = phi@gi
    k = np.sum(np.abs(e)**2, axis=1)
    return gram, gi, e, k


def exact_rare_span():
    rows = []
    for p in (F(1, 2), F(1, 10), F(1, 100), F(1, 10000)):
        for eps in (F(1, 2), F(1, 7)):
            g00, g01, g11 = F(1), 1+eps*p, 1+2*eps*p+eps*eps*p
            det = g00*g11-g01*g01
            assert det == eps*eps*p*(1-p)
            def leverage(x):
                v = 1+eps*x
                return (g11-2*g01*v+g00*v*v)/det
            assert leverage(1) == 1/p
            assert leverage(0) == 1/(1-p)
            bare0 = p
            bare1 = p*(1+eps)**2/g11
            assert bare0 < 1 and bare1 < 1
            rows.append(dict(p=str(p), basis_epsilon=str(eps), gram_det=str(det),
                             two_bare_biases=[str(bare0), str(bare1)], span_bias="1",
                             envelope_event=str(1/p)))
            count("W4_exact_rare_span_Gram_controls")
    DIAG["rare_span_normalization"] = rows


def numeric_source_matrices():
    for _ in range(160):
        n, d = int(RNG.integers(9, 18)), int(RNG.integers(2, 6))
        pi = RNG.dirichlet(np.ones(n)*1.2)
        phi = RNG.normal(size=(n, d))+1j*RNG.normal(size=(n, d))
        phi[:, 0] = 1
        gram, gi, e, k = source_matrices(pi, phi)
        close(float(pi@k), d, "actual envelope dimension")
        mask = RNG.uniform(size=n) < .25; mask[0], mask[-1] = True, False
        a = float(RNG.uniform(0, .6))
        b = RNG.uniform(-1, 1, n)*np.where(mask, 1, a)
        h = phi.conj().T@((pi*b)[:, None]*phi)
        ae = phi.conj().T@((pi*mask)[:, None]*phi)
        qv = float(np.max(np.abs(np.linalg.eigvalsh(gi@h@gi))))
        theta = float(np.max(np.linalg.eigvalsh(gi@ae@gi)))
        leq(qv, a+(1-a)*theta, "full source Gram bound")
        for sign in (-1, 1):
            psd = a*gram+(1-a)*ae+sign*h
            leq(-float(np.min(np.linalg.eigvalsh(psd))), 0, "Hermitian source order")
        leq(theta, min(1, float(pi@(mask*k))), "envelope event trace")
        tau = math.sqrt(float(pi@(b*b)))
        for rr in (d/2, d, 2*d, 8*d):
            tail = float(pi@(k*(k>rr)))
            leq(theta, min(1, rr*float(pi@mask)+tail), "event envelope tail")
            leq(qv, min(1, rr*tau+tail), "integrated source envelope")
        for _ in range(5):
            c = RNG.normal(size=d)+1j*RNG.normal(size=d)
            c /= math.sqrt(float(np.real(c.conj()@gram@c)))
            f = phi@c
            leq(float(np.max(np.abs(f)**2-k)), 0, "unit span pointwise envelope")
            leq(abs(float(pi@(b*np.abs(f)**2))), qv, "full span Rayleigh quotient")
        count("W4_numeric_complex_source_Gram_cases")
    for _ in range(80):
        pi0, pin, prod, ops = random_chain(5, 6, 10)
        phi = RNG.normal(size=(len(pin), 3))+1j*RNG.normal(size=(len(pin), 3))
        gram, gi, _, k = source_matrices(pin, phi)
        image = prod@phi
        htr = image.conj().T@(pi0[:, None]*image)
        actual = math.sqrt(max(0, float(np.max(np.linalg.eigvalsh(gi@htr@gi)))))
        bcert = float(pi0@np.sum(np.abs(prod), axis=1)**2)
        leq(actual, min(1, math.sqrt(bcert*float(np.max(k)))), "terminal Gram bounded envelope")
        for aa in (.2, .5, 1, 2, 4):
            tail = float(pin@(k*(k>aa*aa)))
            leq(actual, min(1, aa*math.sqrt(bcert)+math.sqrt(tail)), "terminal Gram tail")
        count("W4_numeric_terminal_Gram_cases")


def coverage_controls():
    for _ in range(120):
        n = int(RNG.integers(7, 16)); d = int(RNG.integers(2, n-1))
        pi = RNG.dirichlet(np.ones(n)*1.4)
        # Weighted orthonormal basis, obtained without changing pi.
        z = RNG.normal(size=(n, n))+1j*RNG.normal(size=(n, n))
        u, _ = np.linalg.qr(z)
        basis = u/np.sqrt(pi)[:, None]
        b = RNG.uniform(-1, 1, n)
        vd = basis[:, :d]
        hd = vd.conj().T@((pi*b)[:, None]*vd)
        qd = float(np.max(np.abs(np.linalg.eigvalsh(hd))))
        eta = float(RNG.uniform(0, .4))
        head = RNG.normal(size=d)+1j*RNG.normal(size=d)
        tail = RNG.normal(size=n-d)+1j*RNG.normal(size=n-d)
        head *= math.sqrt(1-eta*eta)/np.linalg.norm(head)
        tail *= eta/np.linalg.norm(tail)
        f = basis@np.concatenate((head, tail))
        projected = vd@head
        close(float(pi@np.abs(f)**2), 1, "source normalization")
        close(math.sqrt(float(pi@np.abs(f-projected)**2)), eta, "actual projection error")
        response = abs(float(pi@(b*np.abs(f)**2)))
        leq(response, min(1, qd+2*eta), "paid source coverage")
        count("W5_numeric_actual_projection_coverage_cases")
    rows = []
    for den in (10, 100, 1000, 10000, 100000):
        p = 1/den
        pi, op = trap(p, 1e-10)
        prod = np.linalg.matrix_power(op["t"], 100)
        bcert = float(pi@np.sum(np.abs(prod), axis=1)**2)
        sym = np.sqrt(pi)[:, None]*prod/np.sqrt(pi)[None, :]
        norm = float(np.linalg.svd(sym, compute_uv=False)[0])
        rare = np.zeros(5); rare[0] = 1/math.sqrt(p)
        retained = math.sqrt(float(pi@np.abs(prod@rare)**2))
        leq(retained, norm, "rare normalized operator source")
        assert bcert < 1.001*p+1e-12 and norm > .99999
        rows.append(dict(trap_mass=p, bounded_cap_squared_certificate=bcert,
                         odd_L2_operator_norm=norm, rare_source_output_norm=retained,
                         rare_source_envelope=1/p))
        count("W5_strictly_positive_even_kernel_rare_source_cases")
    DIAG["bounded_cap_versus_all_source_norm"] = rows


def su2(q):
    a, b, c, d = q
    return np.array([[a+1j*d, c+1j*b], [-c+1j*b, a-1j*d]])


def physical_source_diagnostics():
    for _ in range(80):
        raw = RNG.normal(size=(8, 4)); raw /= np.linalg.norm(raw, axis=1, keepdims=True)
        links = [su2(q) for q in raw[:4]]
        gauge = [su2(q) for q in raw[4:]]
        moved = [gauge[j]@links[j]@gauge[(j+1)%4].conj().T for j in range(4)]
        def loop(xs):
            out = np.eye(2, dtype=complex)
            for x in xs:
                out = out@x
            return np.trace(out)/2
        f, fm = loop(links), loop(moved)
        close(f, fm, "closed retained graph gauge invariance")
        leq(abs(f), 1, "bounded Wilson trace")
        count("W5_numeric_continuous_SU2_gauge_source_cases")
    x, weights = np.polynomial.legendre.leggauss(256)
    theta = math.pi*(x+1)/2
    base = weights*np.sin(theta)**2  # (2/pi) sin^2 theta dtheta
    close(float(base.sum()), 1, "continuous SU2 class Haar normalization")
    ct = np.cos(theta)
    chis = [np.ones_like(ct), 2*ct]
    for j in range(2, 4):
        chis.append(2*ct*chis[-1]-chis[-2])
    phi = np.stack([v/(j+1) for j, v in enumerate(chis)], axis=1)
    rows = []
    for beta in (0, 1, 3, 8, 15, 30):
        rho = base*np.exp(beta*(ct-1)); rho /= rho.sum()
        gram, gi, _, k = source_matrices(rho, phi)
        if beta == 0:
            close(gram, np.diag([1/(j+1)**2 for j in range(4)]), "Haar character Gram")
        close(float(rho@k), 4, "weighted continuous source envelope dimension", 2e-7)
        rows.append(dict(beta=beta, actual_Gram_condition=float(np.linalg.cond(gram)),
                         maximum_envelope_at_quadrature_nodes=float(np.max(k)),
                         normalized_character_Gram=gram.real.tolist()))
        count("W5_numeric_weighted_SU2_Haar_Gram_quadratures")
    DIAG["one_holonomy_weighted_Haar_source_Gram"] = rows


def main():
    exact_profile_controls()
    numeric_inhomogeneous_profiles()
    rare_profile_controls()
    source_tilt_controls()
    source_tail_controls()
    exact_rare_span()
    numeric_source_matrices()
    coverage_controls()
    physical_source_diagnostics()
    result = dict(status="ALL CHECKS PASS", seed=2026120830,
                  exact_counts={k:v for k,v in COUNTS.items() if "exact" in k},
                  numeric_counts={k:v for k,v in COUNTS.items() if "exact" not in k},
                  maximum_positive_inequality_residual=MAX_ERROR,
                  maximum_scaled_equality_residual=MAX_SCALED_EQUALITY_ERROR,
                  diagnostics=DIAG,
                  scope=("Finite exact rational and floating-point controls; no interacting "
                         "Wilson Gibbs samples, no proof-kernel run, no uniform Wilson profile, "
                         "source-tail estimate, or physical mass-gap conclusion."))
    (HERE/"checks.json").write_text(json.dumps(result, indent=2)+"\n")
    print(result["status"])
    for k, v in COUNTS.items():
        print(f"{k}: {v}")
    print(f"maximum_positive_inequality_residual: {MAX_ERROR:.3e}")
    print(f"maximum_scaled_equality_residual: {MAX_SCALED_EQUALITY_ERROR:.3e}")
    print("Scope: finite controls only; no interacting Wilson Gibbs simulation or formal verification.")


if __name__ == "__main__":
    main()
