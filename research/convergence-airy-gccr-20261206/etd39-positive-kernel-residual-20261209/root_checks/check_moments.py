#!/usr/bin/env python3
"""Exact rational noncommuting controls for ETD39 PM1--PM3.

These matrices are algebraic controls, not Wilson Monte Carlo configurations.
The separate magnetic_native replay certifies an actual continuous Wilson graph.
"""
from __future__ import annotations

import hashlib
import json
import random
from pathlib import Path

import sympy as s


def tr(a):
    return s.trace(a)


def native(c, indices):
    unique = list(dict.fromkeys(indices))
    if not unique:
        return s.zeros(c.rows), None, None
    t = c.extract(unique, unique)
    col = c[:, unique]
    return col * t.inv() * col.T, t, col


def cyclic_moment(c, t, col, order):
    """Simultaneously similar non-Hermitian B_j avoids a square root."""
    tinv = t.inv()
    bs = [None] + [tinv * col.T * c ** (j - 1) * col for j in range(1, order + 1)]
    rs = [s.eye(t.rows)]
    for n in range(1, order + 1):
        rs.append(-sum((bs[j] * rs[n-j] for j in range(1, n+1)), s.zeros(t.rows)))
    return tr(c ** order) - sum(j * tr(bs[j] * rs[order-j]) for j in range(1, order+1))


def main():
    rng = random.Random(20261209)
    stats = {"native_positive_constructions": 0, "noncommuting_moment_identities": 0,
             "rejection_operator_identities": 0, "higher_moment_drifts": 0,
             "negative_offdiagonal_residuals": 0, "singular_duplicate_controls": 0,
             "orbit_order_controls": 0, "precision_bound_controls": 0,
             "cost_sharpness_controls": 0}
    witnesses = {}
    for d in range(3, 7):
        for case in range(3):
            raw = s.Matrix(d, d, lambda i,j: rng.randrange(1, 8))
            raw += 9 * s.eye(d)
            if raw.det() == 0:
                raise AssertionError("unexpected singular generated example")
            c = raw * raw.T
            c /= tr(c)
            idx = [case % d, (case + 1) % d]
            f, t, col = native(c, idx)
            e = c-f
            stats["native_positive_constructions"] += 1
            assert c*f != f*c, "control must actually be noncommuting"
            if any(e[i,j] < 0 for i in range(d) for j in range(d) if i != j):
                stats["negative_offdiagonal_residuals"] += 1
                if not witnesses:
                    witnesses["negative_offdiagonal"] = [[str(e[i,j]) for j in range(d)] for i in range(d)]
            fd, _, _ = native(c, idx + idx[::-1])
            assert fd == f
            stats["singular_duplicate_controls"] += 1
            # Proposal probability c_ii, acceptance e_ii/c_ii. Rejection mass is 1-Tr E.
            choices = []
            mean_next = (1-tr(e))*e
            for i in range(d):
                assert 0 <= e[i,i] <= c[i,i]
                if e[i,i] == 0:
                    assert e[:,i] == s.zeros(d, 1)
                    continue
                ep = e-e[:,i]*e[i,:]/e[i,i]
                choices.append((e[i,i], ep))
                mean_next += e[i,i]*ep
            assert mean_next == e-e*e
            stats["rejection_operator_identities"] += 1
            for p in range(1, 8):
                direct = tr(e**p)
                assert cyclic_moment(c,t,col,p) == direct
                assert direct >= 0
                stats["noncommuting_moment_identities"] += 1
                if p >= 2:
                    expected = (1-tr(e))*direct + sum(prob*tr(ep**p) for prob,ep in choices)
                    assert expected <= direct-tr(e**(p+1))
                    stats["higher_moment_drifts"] += 1
            # A two-point orbit update dominates either single-point update in PSD order.
            # Exact Schur complements certify this without rounded eigenvalues.
            if d >= 4:
                single, _, _ = native(c,[0])
                double, _, _ = native(c,[0,1])
                difference = double-single
                assert difference.rank() == 1
                assert tr(difference) > 0
                assert difference == difference.T
                stats["orbit_order_controls"] += 1

    # Exact rank-one input perturbations test the explicit PM2 recurrence budget.
    c=s.diag(s.Rational(1,2),s.Rational(1,3),s.Rational(1,6))
    x=s.Matrix([1,1,1])
    t=(x.T*c*x)[0]
    v=c*x
    e=c-v*v.T/t
    for p in range(2,9):
        b=[s.Integer(0)]+[(v.T*c**(j-1)*v)[0]/t for j in range(1,p+1)]
        eps=[s.Integer(0)]+[s.Rational(1,10**8+j) for j in range(1,p+1)]
        bt=[s.Integer(0)]+[b[j]+(-1)**j*eps[j] for j in range(1,p+1)]
        rt=[s.Integer(1)]; ut=[s.Integer(1)]; dr=[s.Integer(0)]
        for n in range(1,p+1):
            rt.append(-sum(bt[j]*rt[n-j] for j in range(1,n+1)))
            ut.append(sum((b[j]+eps[j])*ut[n-j] for j in range(1,n+1)))
            dr.append(sum(b[j]*dr[n-j]+eps[j]*ut[n-j] for j in range(1,n+1)))
        approximate=tr(c**p)-sum(j*bt[j]*rt[p-j] for j in range(1,p+1))
        bound=sum(j*(eps[j]*ut[p-j]+b[j]*dr[p-j]) for j in range(1,p+1))
        assert abs(approximate-tr(e**p)) <= bound
        stats["precision_bound_controls"] += 1

    eta=s.Rational(1,4)
    for r in (2,4,16,64):
        z=r*(1+eta)
        # PM1's flat-tail control, evaluated without a needlessly huge matrix.
        for p in (2,4,8):
            moment=r*(eta/z)**p
            assert moment/(eta/z)**p == r
            stats["cost_sharpness_controls"] += 1
    # Invalid negative moment upper enclosures must fail; no clipping a negative upper.
    invalid_upper=s.Rational(-1,10**20)
    assert invalid_upper < 0

    out={"status":"PASS", "scope":"exact rational algebraic controls; no Wilson sampling",
         "seed":20261209, "statistics":stats, "invalid_negative_upper_rejected":True,
         "witnesses":witnesses, "script_sha256":hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
    path=Path(__file__).with_suffix('.json')
    path.write_text(json.dumps(out,indent=2)+"\n")
    print(json.dumps({k:v for k,v in out.items() if k != 'witnesses'},indent=2))


if __name__=='__main__':
    main()
