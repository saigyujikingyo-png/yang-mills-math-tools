#!/usr/bin/env python3
"""PB1–PB3 exact finite replay. No MC and no continuum probability certificate.

Exact Fraction arithmetic checks algebra and rational exponential/Bessel tails.
Optional numerical quadrature checks are explicitly diagnostic, not interval proofs.
"""
import hashlib
import json
import math
import os
from fractions import Fraction as F
from pathlib import Path
from random import Random

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
OUT = Path(__file__).resolve().parent
rng = Random(2026120717)
counts = {}


def record(key, condition):
    assert condition, key
    counts[key] = counts.get(key, 0) + 1


def qmul(a, b):
    x, y, z, t = a
    u, v, w, s = b
    return (x*u-y*v-z*w-t*s, x*v+y*u+z*s-t*w,
            x*w-y*s+z*u+t*v, x*s+y*w-z*v+t*u)


def qconj(a):
    return (a[0], -a[1], -a[2], -a[3])


def qscale(c, a):
    return tuple(c*x for x in a)


def qsum(aa):
    aa = list(aa)
    return tuple(sum(a[i] for a in aa) for i in range(4))


def unitq():
    t = [F(rng.randrange(-6, 7), rng.randrange(1, 7)) for _ in range(3)]
    s = sum(x*x for x in t)
    q = ((1-s)/(1+s),) + tuple(2*x/(1+s) for x in t)
    assert sum(x*x for x in q) == 1
    return q


def reterm(g, b, h, c):
    return qmul(qmul(qmul(qconj(g), b), h), c)[0]


basis = [tuple(F(int(i == j)) for i in range(4)) for j in range(1, 4)]

# PB1 exact original-energy decomposition, including the same mark in H and D.
for trial in range(96):
    width = 1 + trial % 8
    g, h = unitq(), unitq()
    bs, cs = [unitq() for _ in range(width)], [unitq() for _ in range(width)]
    mark = (-1) ** (trial % 2)
    H = qsum(qscale(b[0], c) for b, c in zip(bs, cs))
    Ds = [qsum(qscale(b[a+1], c) for b, c in zip(bs, cs)) for a in range(3)]
    original = mark * sum(reterm(g, b, h, c) for b, c in zip(bs, cs))
    split = mark * (qmul(qmul(qconj(g), h), H)[0]
                    + sum(reterm(g, basis[a], h, Ds[a]) for a in range(3)))
    record("PB1_original_corrected_energy_identity", original == split)
    deficit = width - original
    record("PB1_deficit_range", 0 <= deficit <= 2*width)

# Exact witness-count implications, deliberately not labeled new ETD cycles.
for w in range(1, 513):
    for m in range(w+1):
        if F(w, 8) + F(15*m, 8) > F(w, 4):
            record("PB1_witness_count", m >= (w+15)//16)
        if F(w, 4) + F(7*m, 4) > F(w, 2):
            record("PB2_witness_count", m >= (w+7)//8)

# Fully rational finite consequence of the inherited ETD11 analytic tail.
beta, n, w = 4096, 16, 256
p_bound = F(3, 8)**80 * F(132, 7)**4 * beta**6 * 64
delta = n * 2**w * p_bound**((w+15)//16)
record("PB1_p_less_one", p_bound < 1)
record("PB1_tail_rational", delta + F(1, 2**100) < F(1, 4_000_000_000))
record("PB1_stiffness_half", F(3*n, beta*w+3) < F(1, 2))
# log 2 > 1/2 by its integral, and e > 2, hence the discarded exponential
# 2 exp(-beta*w/2) is less than 2^(1-beta*w/2) < 2^-100.
record("PB1_exponential_rational", 1-beta*w//2 < -100)

# PB2 exact checkerboard patch-center involution for actual quaternion edges.
for trial in range(16):
    L0 = L1 = 4
    gs = {(x, y): unitq() for x in range(L0) for y in range(L1)}
    fields = []
    for x in range(L0):
        for y in range(L1):
            for xx, yy in [((x+1) % L0, y), (x, (y+1) % L1)]:
                fields.append(((x, y), (xx, yy), unitq(), unitq(),
                               (-1)**rng.randrange(2)))
    original = sum(s*reterm(gs[x], b, gs[y], c) for x, y, b, c, s in fields)
    flipped = {xy: qscale((-1)**sum(xy), q) for xy, q in gs.items()}
    changed = sum(s*reterm(flipped[x], b, flipped[y], c)
                  for x, y, b, c, s in fields)
    record("PB2_exact_interface_center_flip", changed == -original)
    for xy in gs:
        b, c = unitq(), unitq()
        record("PB2_exact_internal_invariance",
               reterm(gs[xy], b, gs[xy], c) == reterm(flipped[xy], b, flipped[xy], c))

for N0, N1, h, layers in [(8, 8, 2, 4), (16, 8, 2, 8), (16, 16, 4, 2)]:
    crossing = 0
    for x in range(N0):
        for y in range(N1):
            if x//h != ((x+1) % N0)//h:
                crossing += 1
            if y//h != ((y+1) % N1)//h:
                crossing += 1
    record("PB2_exact_interface_geometry", layers*crossing == 2*layers*N0*N1//h)

# PB3 quaternion commutator identity, no random statistical inference.
for trial in range(128):
    a, b = unitq(), unitq()
    comm = qmul(qmul(qmul(a, b), qconj(a)), qconj(b))
    aa = sum(x*x for x in a[1:])
    bb = sum(x*x for x in b[1:])
    ab = sum(x*y for x, y in zip(a[1:], b[1:]))
    record("PB3_exact_commutator_identity", comm[0] == 1-2*(aa*bb-ab*ab))


def exp_interval(x, N):
    term = total = F(1)
    for k in range(1, N+1):
        term *= x / k
        total += term
    nxt = term * x / (N+1)
    ratio = x / (N+2)
    assert 0 <= ratio < 1
    return total, total + nxt/(1-ratio)


def i0_interval(x, N):
    term = total = F(1)
    y = x*x/4
    for k in range(1, N+1):
        term *= y/(k*k)
        total += term
    nxt = term*y/((N+1)**2)
    ratio = y/((N+2)**2)
    assert 0 <= ratio < 1
    return total, total+nxt/(1-ratio)


def decimal_bound(q, digits=18, upper=False):
    scale = 10**digits
    numerator = q.numerator*scale
    i = (numerator+q.denominator-1)//q.denominator if upper else numerator//q.denominator
    return str(i//scale) + "." + str(i % scale).zfill(digits)


certificates = []
for b in [1, 4, 16, 64]:
    x, N = F(b), 4*b+120
    el, eu = exp_interval(x, N)
    il, iu = i0_interval(x, N)
    eml, emu = 1/eu, 1/el
    record("PB3_scalar_numerators_positive", il > emu and el > iu)
    lo = (il-emu)/(eu-il)
    hi = (iu-eml)/(el-iu)
    record("PB3_scalar_interval", 0 < lo <= hi < 1)
    record("PB3_scalar_interval_precision", hi-lo < F(1, 10**25))
    record("PB3_nonabelian_gt_U1", lo > 1/(el*el))
    certificates.append({"beta": b, "terms_in_each_positive_series": N+1,
                         "ratio_lower_outward_decimal": decimal_bound(lo),
                         "ratio_upper_outward_decimal": decimal_bound(hi, upper=True),
                         "rational_internal_width_less_than": "1e-25"})

# Independent continuous-Haar integration diagnostics, never called certificates.
diagnostics = []
try:
    import scipy.integrate as si
    import scipy.special as sp
    for b in [1., 4., 16., 64.]:
        # Normalize by exp(beta); theta is A's conjugacy angle.
        funp = lambda theta: -math.expm1(-2*b*math.sin(theta)**2)/(math.pi*b)
        funm = lambda theta: funp(theta)*math.exp(-2*b*math.cos(theta)**2)
        zp, ep = si.quad(funp, 0, math.pi, epsabs=1e-13)
        zm, em = si.quad(funm, 0, math.pi, epsabs=1e-13)
        formula = (sp.i0e(b)-math.exp(-2*b))/(1-sp.i0e(b))
        diagnostics.append({"beta": b, "continuous_integral_ratio": zm/zp,
                            "bessel_closed_formula": float(formula),
                            "absolute_difference": abs(zm/zp-formula),
                            "quad_reported_errors": [ep, em]})
except ImportError:
    diagnostics.append({"status": "scipy unavailable; rational certificates complete"})

result = {"date": "2026-12-07", "seed": 2026120717,
          "baseline": "cd345b45b030d20de2c8f64762bc9dc0a29a729c",
          "cycle_count": 3, "exact_assertion_counts_not_cycles": counts,
          "PB1_conditional_rational_certificate": {
              "beta": beta, "n": n, "w": w,
              "tail_plus_exponential_upper": "1/4000000000",
              "p_upper_outward_decimal": decimal_bound(p_bound, upper=True),
              "delta_upper_outward_decimal": decimal_bound(delta, upper=True),
              "scope": "conditional on reviewed ETD11 corrected-face joint tail, admitted untilted coordinate-H dyadic law"},
          "PB3_exact_rational_scalar_certificates": certificates,
          "PB3_floating_quadrature_diagnostics_not_certificates": diagnostics,
          "source_uniformity": False, "production_MC": False, "Lean": False,
          "physical_mass_gap": "OPEN"}
serialized = json.dumps(result, indent=2, ensure_ascii=False) + "\n"
(OUT / "CHECKS.json").write_text(serialized)
print(serialized)
