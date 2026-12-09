#!/usr/bin/env python3
"""Scoped TC6/TC7 controls, not Wilson Gibbs or an interval physical gap."""
from fractions import Fraction as F
import json
from pathlib import Path
import mpmath as mp

mp.mp.dps = 90
rows = []
assertions = 0
for L in (8, 16, 32, 64, 128):
    L = mp.mpf(L)
    energy = mp.mpf('0.5')
    angle = mp.exp(-2 * L)
    z = 1 + mp.exp(-L)
    p = (mp.sin(angle)**2 + mp.exp(-L)*mp.cos(angle)**2) / z
    u = (mp.sqrt(1-energy/L)*mp.sin(angle) + mp.sqrt(energy/L)*mp.cos(angle))**2
    kl = u*mp.log(u/p) + (1-u)*mp.log((1-u)/(1-p))
    B = energy + mp.log(z)
    rare_bound = (B+mp.log(2))/mp.log(1/p)
    false_envelope = mp.exp(energy)*z*p
    assert 0 < p < u < 1
    assert 0 < kl <= B
    assert u <= rare_bound
    assert u > false_envelope
    assertions += 4
    rows.append({"L": int(L), "mean_energy": str(energy), "thermal_event": mp.nstr(p, 28),
                 "source_event": mp.nstr(u, 28), "classical_KL": mp.nstr(kl, 28),
                 "quantum_budget": mp.nstr(B, 28), "rare_event_bound": mp.nstr(rare_bound, 28),
                 "violation_ratio_for_false_pointwise_envelope": mp.nstr(u/false_envelope, 28)})

budgets = []
for zstar in (1, 2, 10, 1000):
    for eta in (mp.mpf('0.1'), mp.mpf('0.25'), mp.mpf('0.5'), mp.mpf('0.9')):
        for delta in (mp.mpf('0.01'), mp.mpf('0.1')):
            n = int(mp.ceil(3*zstar/eta**2*mp.log(4*zstar/delta)))
            theta_s = n*eta**2/(zstar*(1+eta/3))
            failure = 4*zstar*mp.exp(-theta_s/2)
            assert theta_s >= 2 and failure <= delta
            assertions += 2
            budgets.append({"Z_star": zstar, "eta": str(eta), "delta": str(delta),
                            "n": n, "failure_upper": mp.nstr(failure, 20)})

# A PSD-order comparison cannot bound the effective rank in that direction.
c = (F(3,4), F(1,4))
v = (F(1,4), F(1,4))
assert all(0 <= x <= y for x,y in zip(v,c))
assert sum(v)/max(v) == 2 > sum(c)/max(c) == F(4,3)
exact_assertions = 2

result = {"status": "PASS", "scope": "Two-state positive-transfer entropy controls, scalar budget diagnostics, and one exact PSD effective-rank countercontrol; no four-dimensional Wilson computation.",
          "high_precision_assertions": assertions, "exact_fraction_assertions": exact_assertions,
          "TC6": rows, "TC7_budgets": budgets,
          "effective_rank_countercontrol": {"V": [str(x) for x in v], "C": [str(x) for x in c], "r_V": "2", "r_C": "4/3"}}
Path(__file__).with_name('ENTROPY-BUDGET-CHECKS.json').write_text(json.dumps(result, indent=2)+'\n')
print(json.dumps(result, indent=2))
