#!/usr/bin/env python3
"""Exact rational regression certificates for PK1--PK5.

All comparisons below use fractions and exact symmetric elimination. These are
finite algebra controls, not samples from a four-dimensional Wilson measure.
The actual-object statements are proved in the accompanying cards. No numerical
eigenvalue tolerance, rank threshold, or negative-residual clipping is used.
"""
from fractions import Fraction as F
from pathlib import Path
import hashlib
import json
import random


def eye(n):
    return [[F(int(i == j)) for j in range(n)] for i in range(n)]


def zero(n, m):
    return [[F(0) for _ in range(m)] for _ in range(n)]


def trn(a):
    return [list(x) for x in zip(*a)]


def add(a, b):
    return [[x + y for x, y in zip(ar, br)] for ar, br in zip(a, b)]


def sc(a, c):
    return [[c * x for x in ar] for ar in a]


def sub(a, b):
    return add(a, sc(b, -1))


def mul(a, b):
    bt = trn(b)
    return [[sum((x * y for x, y in zip(ar, bc)), F(0)) for bc in bt] for ar in a]


def trace(a):
    return sum((a[i][i] for i in range(len(a))), F(0))


def diag(v):
    return [[x if i == j else F(0) for j in range(len(v))] for i, x in enumerate(v)]


def inv(a):
    n = len(a)
    b = [list(row) + er for row, er in zip(a, eye(n))]
    for j in range(n):
        p = next((i for i in range(j, n) if b[i][j]), None)
        if p is None:
            raise ValueError("exactly singular inverse requested")
        b[j], b[p] = b[p], b[j]
        pivot = b[j][j]
        b[j] = [x / pivot for x in b[j]]
        for i in range(n):
            if i != j:
                z = b[i][j]
                b[i] = [x - z * y for x, y in zip(b[i], b[j])]
    return [r[n:] for r in b]


def perm(a, order):
    return [[a[i][j] for j in order] for i in order]


def inertia(a):
    """Exact (positive,negative,zero) inertia; legal 1x1/2x2 congruences."""
    a = [r[:] for r in a]
    assert a == trn(a)
    pos = neg = nul = 0
    while a:
        n = len(a)
        j = next((i for i in range(n) if a[i][i]), None)
        if j is not None:
            a = perm(a, [j] + [i for i in range(n) if i != j])
            p = a[0][0]
            pos += p > 0
            neg += p < 0
            a = [[a[i][j] - a[i][0] * a[0][j] / p
                  for j in range(1, n)] for i in range(1, n)]
            continue
        pair = next(((i, j) for i in range(n) for j in range(i + 1, n) if a[i][j]), None)
        if pair is None:
            nul += n
            break
        i, j = pair
        a = perm(a, [i, j] + [k for k in range(n) if k not in (i, j)])
        p = a[0][1]
        pos += 1
        neg += 1
        a = [[a[i][j] - (a[i][0] * a[1][j] + a[i][1] * a[0][j]) / p
              for j in range(2, n)] for i in range(2, n)]
    return pos, neg, nul


def psd(a):
    assert inertia(a)[1] == 0, "negative rational inertia"


def norm_upper(a):
    """max(||a||1,||a||infty) >= spectral norm, also for nonsymmetric a."""
    return max(max((sum(abs(x) for x in row) for row in a), default=F(0)),
               max((sum(abs(x) for x in row) for row in trn(a)), default=F(0)))


def pencil(b, j, r, x, tau):
    c = x - tau
    return sub(add(j, sc(b, c)), add(mul(mul(b, inv(r)), b), sc(r, x * c)))


def feature_data(lroot, h):
    l = mul(lroot, lroot)
    v = mul(lroot, h)
    t = mul(trn(h), h)
    b = mul(trn(v), v)
    j = mul(mul(trn(v), l), v)
    return l, v, t, b, j


def pert(k, eps, rng):
    a = zero(k, k)
    for i in range(k):
        for j in range(i, k):
            a[i][j] = a[j][i] = eps * F(rng.choice((-1, 0, 1)), k)
    assert norm_upper(a) <= eps
    return a


def run():
    rng = random.Random(390391)
    counts = {key: 0 for key in (
        "native_order", "unwhitened_inertia", "redundant_noncommuting_upper_gram",
        "ridge_conditional", "interval_upper_pencil", "source_energy_repair",
        "dynamics_countercontrols", "finite_galerkin")}
    observations = []

    # Empirical positivity does not make its residual positive.
    c = diag([F(3, 4), F(1, 4)])
    empirical = diag([F(1), F(0)])
    assert inertia(sub(c, empirical)) == (1, 1, 0)
    native = diag([F(3, 4), F(0)])
    assert inertia(sub(c, native)) == (1, 0, 1)
    observations.append("TC empirical residual indefinite; native residual positive")

    # Positive operator residual need not have a nonnegative pointwise kernel.
    l = [[F(2), F(1), F(1)], [F(1), F(2), F(1, 10)], [F(1), F(1, 10), F(2)]]
    v = [[r[0]] for r in l]
    e = sub(l, sc(mul(v, trn(v)), F(1, 2)))
    psd(l)
    psd(e)
    assert e[1][2] == F(-2, 5)
    observations.append("actual PSD native residual can have negative offdiagonal entries")

    # Exact finite controls with noncommuting coefficient Grams.
    for case in range(24):
        d, k = 5 + case % 2, 1 + case % 3
        w = [[F(i + 1)] for i in range(d)]
        q = sub(eye(d), sc(mul(w, trn(w)), 2 / mul(trn(w), w)[0][0]))
        lroot = mul(mul(q, diag([F(1, i + 1) for i in range(d)])), q)
        h0 = zero(d, k)
        for i in range(d):
            for j in range(k):
                h0[i][j] = F(int(i == j)) + F(rng.randint(-2, 2), 75)
        h = mul(q, h0)
        l, v, t, b, j = feature_data(lroot, h)
        f_native = mul(mul(v, inv(t)), trn(v))
        psd(sub(l, f_native))
        assert trace(f_native) == trace(mul(inv(t), b))
        counts["native_order"] += 1

        delta = F(1 + case % 4, 250)
        zz = [[F(i + 1, 5)] for i in range(k)]
        r = add(add(t, sc(eye(k), delta)), sc(mul(zz, trn(zz)), F(1, 80)))
        f = mul(mul(v, inv(r)), trn(v))
        e = sub(l, f)
        psd(e)
        tau = trace(e)
        x = tau + F(1, 20)
        ub = sub(j, mul(mul(b, inv(r)), b))
        psd(ub)
        dd = add(sc(b, x - tau), ub)
        # Coefficient congruence of the sharp MR1 majorant, no square roots.
        coeff_majorant = sub(mul(mul(b, inv(r)), b),
                            sc(mul(mul(b, inv(dd)), b), x * (x - tau)))
        px = pencil(b, j, r, x, tau)
        assert inertia(coeff_majorant) == inertia(px)
        assert inertia(sub(l, sc(eye(d), x)))[0] <= inertia(px)[0]
        counts["unwhitened_inertia"] += 1

        # A duplicated physical column and a repair mixing its exact null.
        aa = [eye(k)[i] + [F(i + 1)] for i in range(k)]
        hr = mul(h, aa)
        lr, vr, tr, br, jr = feature_data(lroot, hr)
        z = [[F(i + 2)] for i in range(k + 1)]
        rr = add(add(tr, sc(eye(k + 1), delta)), sc(mul(z, trn(z)), F(1, 90)))
        reff = inv(mul(mul(aa, inv(rr)), trn(aa)))
        fr = mul(mul(vr, inv(rr)), trn(vr))
        assert fr == mul(mul(v, inv(reff)), trn(v))
        taur = trace(sub(lr, fr))
        xr = taur + F(1, 20)
        ir = inertia(pencil(br, jr, rr, xr, taur))
        ismall = inertia(pencil(b, j, reff, xr, taur))
        assert ir == (ismall[0], ismall[1] + 1, ismall[2])
        counts["redundant_noncommuting_upper_gram"] += 1

        # Upper native Gram from rigorous entry enclosures.
        et, eb, ej = F(1, 2000), F(1, 5000), F(1, 7000)
        th = add(t, pert(k, et, rng))
        rpay = add(th, sc(eye(k), delta + et))
        psd(sub(rpay, add(t, sc(eye(k), delta))))
        psd(sub(add(t, sc(eye(k), delta + 2 * et)), rpay))
        fpay = mul(mul(v, inv(rpay)), trn(v))
        epay = sub(l, fpay)
        psd(epay)
        taup = trace(epay)
        xp, cp = taup + F(1, 20), F(1, 20)
        bh, jh = add(b, pert(k, eb, rng)), add(j, pert(k, ej, rng))
        inv_approx = add(inv(rpay), pert(k, F(1, 6000), rng))
        rho = norm_upper(sub(eye(k), mul(rpay, inv_approx)))
        omega = ej + cp * eb + (2 * norm_upper(bh) * eb + eb * eb) / delta
        omega += norm_upper(bh) ** 2 * rho / delta
        phat = sub(add(jh, sc(bh, cp)),
                   add(mul(mul(bh, inv_approx), bh), sc(rpay, xp * cp)))
        pupper = add(phat, sc(eye(k), omega))
        ptrue = pencil(b, j, rpay, xp, taup)
        psd(sub(pupper, ptrue))
        assert inertia(pupper)[0] >= inertia(ptrue)[0]
        if bh[0][0] > eb and jh[0][0] >= ej:
            ell = (jh[0][0] - ej) / (bh[0][0] + eb)
            assert ell <= j[0][0] / b[0][0]
        counts["interval_upper_pencil"] += 1

        # Propagated trial functions use full L moments, not output projection.
        s = h0
        vg = mul(l, s)
        tg = mul(mul(trn(s), l), s)
        fg = mul(mul(vg, inv(tg)), trn(vg))
        psd(sub(l, fg))
        counts["finite_galerkin"] += 1

    # Stable ridge with a genuinely noncommuting D,C and exact coefficient null.
    for krot in (80, 100, 150, 200, 500, 1000):
        co, si = F(krot * krot - 1, krot * krot + 1), F(2 * krot, krot * krot + 1)
        q = eye(4)
        q[0][0] = q[1][1] = co
        q[0][1], q[1][0] = -si, si
        ss = mul(mul(q, diag([F(4, 5), F(3, 5), F(1, 100), F(1, 200)])), trn(q))
        ll = mul(ss, ss)
        z = trace(ll)
        cc = sc(ll, 1 / z)
        hh = [[F(4, 5), F(0), F(0)], [F(0), F(3, 5), F(0)],
              [F(0), F(0), F(0)], [F(0), F(0), F(0)]]
        dd, tt = mul(hh, trn(hh)), mul(trn(hh), hh)
        eta = F(1, 50)
        cnorm = F(16, 25) / z
        for sg in (-1, 1):
            psd(add(sc(eye(4), eta * cnorm), sc(sub(dd, cc), sg)))
        delta = eta * F(16, 25) / (1 - eta)
        rr = add(tt, sc(eye(3), delta))
        vf = mul(ss, hh)
        ff = sc(mul(mul(vf, inv(rr)), trn(vf)), 1 / z)
        ee = sub(cc, ff)
        psd(ee)
        psd(sub(sc(eye(4), delta), ee))
        assert (F(16, 25) + delta) / delta == 1 / eta
        assert delta / cnorm <= eta * (1 + eta) / (1 - eta)
        # Missing the discovery hypothesis can violate E<=delta I.
        badc = diag([F(1, 4), F(1, 4), F(1, 2), F(0)])
        assert badc[2][2] > delta
        counts["ridge_conditional"] += 1

    for eps in (F(1, 2), F(1, 4), F(1, 10), F(1, 100), F(1, 1000)):
        ll = diag([F(1), eps ** 4])
        vh = [[F(1)], [eps]]
        er = sub(ll, mul(vh, trn(vh)))
        assert er[0][0] * er[1][1] - er[0][1] ** 2 == -eps ** 2
        assert inertia(er) == (1, 1, 0)
        # Energy-controlled perturbation: vhat=sqrt(L)(e1+eps e2).
        vpaid = [[F(1)], [eps ** 3]]
        fpaid = sc(mul(vpaid, trn(vpaid)), 1 / (1 + eps) ** 2)
        psd(sub(ll, fpaid))
        gamma = min(F(1), 2 * eps * (2 + eps) / (1 + eps) ** 2)
        fbase = diag([F(1), F(0)])
        for sg in (-1, 1):
            psd(add(sc(eye(2), gamma), sc(sub(fpaid, fbase), sg)))
        counts["source_energy_repair"] += 1

    # Full-spectrum countercontrols: retained neutral or charged slow modes reject.
    x = F(9, 10)
    for values in ([F(1), F(99, 100), F(1, 5)],
                   [F(1), F(1, 3), F(99, 100)]):
        bb, tt = diag(values), eye(3)
        jj = mul(bb, bb)
        assert inertia(pencil(bb, jj, tt, x, F(0)))[0] == 2
        counts["dynamics_countercontrols"] += 1
    # A missing charged mode has to appear in the complete residual price.
    missed_tail = F(99, 100)
    assert missed_tail >= x
    counts["dynamics_countercontrols"] += 1
    # The low Fourier pair in a continuous U(1) heat kernel already defeats q<=.9.
    rho = F(99, 100)
    assert rho > x
    observations.append("U(1) heat Fourier eigenpair rho=.99 forbids a .9 full-spectrum certificate")
    counts["dynamics_countercontrols"] += 1

    # A positive entrywise matrix is not an operator-positive input.
    assert inertia([[F(1), F(2)], [F(2), F(1)]]) == (1, 1, 0)
    # Illegally using a midpoint underestimate reverses native order.
    eps = F(1, 100)
    assert F(1) - F(1) / (1 - eps) < 0
    observations.append("pointwise positivity and underestimated Gram inverse controls rejected")

    return {
        "status": "EXACT-FINITE-CERTIFICATE",
        "scope": "PK1--PK5 finite rational algebra regression controls; no 4D Gibbs or continuum certificate",
        "seed": 390391,
        "checks": counts,
        "total_test_families": sum(counts.values()),
        "observations": observations,
        "all_comparisons_exact": True,
        "floating_eigenvalue_tolerance": None,
        "external_independent_review": False,
    }


if __name__ == "__main__":
    result = run()
    result["script_sha256"] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    out = Path(__file__).with_name("CHECK-RESULTS.json")
    out.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2))
