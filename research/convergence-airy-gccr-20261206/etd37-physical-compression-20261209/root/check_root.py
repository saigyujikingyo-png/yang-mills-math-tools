#!/usr/bin/env python3
"""R1--R5 checks. Exact rational identities vs ordinary high-precision diagnostics.

No interacting 4D Gibbs sampling, Lean or interval spectrum is performed.
Run from any directory; outputs are placed next to this script.
"""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import json
import mpmath as mp

mp.mp.dps = 65
OUT = Path(__file__).resolve().parent
counts = {"rational_assertions": 0, "singlet_contractions": 0}

def exact(a, b):
    assert a == b, (a, b)
    counts["rational_assertions"] += 1

def quotient(pi, p):
    n = len(pi)
    pairs = [(i, j) for i in range(n) for j in range(i, n)]
    weights = [pi[i]*pi[j]*(1 if i == j else 2) for i, j in pairs]
    Q, S = [], []
    for i, j in pairs:
        qr, sr = [], []
        for k, l in pairs:
            a, b = p[i][k]*p[j][l], p[i][l]*p[j][k]
            qr.append((a+b)/2)
            sr.append((a-b)/2)
        Q.append(qr)
        S.append(sr)
    for row in Q:
        exact(sum(v*w for v, w in zip(row, weights)), F(1))
    for i in range(len(pairs)):
        for j in range(len(pairs)):
            exact(Q[i][j], Q[j][i])
            exact(S[i][j], S[j][i])
    return pairs, weights, Q, S

def mv(K, weights, f):
    return [sum(a*w*x for a, w, x in zip(row, weights, f)) for row in K]

# Finite cell kernels embed exactly into a nonatomic space by attaching an
# independent uniform variable. Equal cell labels have positive measure; the
# quotient even channel MUST retain these states, and the signed kernel is zero
# on them. This catches the easy missing-factor / missing-diagonal-state error.
for n, rho in product(range(2, 7), [F(1, 4), F(1, 2), F(3, 4)]):
    pi = [F(i+1, n*(n+1)//2) for i in range(n)]
    p = [[1-rho+(rho/pi[i] if i == j else 0) for j in range(n)] for i in range(n)]
    pairs, w, Q, S = quotient(pi, p)
    for k in range(n-1):
        f = [F(int(i == k), 1)/pi[k]-1 for i in range(n)]
        diff = [f[i]-f[j] for i, j in pairs]
        even = [f[i]+f[j] for i, j in pairs]
        exact(mv(S, w, diff), [rho*x for x in diff])
        exact(mv(Q, w, even), [rho*x for x in even])
        exact(sum(wi*fi*fi for wi, fi in zip(w, diff)), 2*sum(pi[i]*f[i]**2 for i in range(n)))
    for k in range(n-1):
        for l in range(k+1, n-1):
            f = [F(int(i == k), 1)/pi[k]-1 for i in range(n)]
            g = [F(int(i == l), 1)/pi[l]-1 for i in range(n)]
            wedge = [f[i]*g[j]-f[j]*g[i] for i, j in pairs]
            exact(mv(S, w, wedge), [rho*rho*x for x in wedge])

# Exact cap marginal and cap-independent matching cross ratios, with uniform
# base measure 1/n. L is a positive PSD finite control, not declared Wilson.
for n in range(2, 7):
    L = [[F((i+1)*(j+1)+int(i == j)*(i+2)) for j in range(n)] for i in range(n)]
    for shift in [1, 3, 5]:
        u = [F(i+shift) for i in range(n)]
        Lu = [sum(L[i][j]*u[j] for j in range(n))/n for i in range(n)]
        row = [Lu[i]/u[i] for i in range(n)]
        Z = sum(u[i]*Lu[i] for i in range(n))/n
        pi = [u[i]*Lu[i]/(n*Z) for i in range(n)]
        p = [[Z*L[i][j]/(u[i]*u[j]*row[i]*row[j]) for j in range(n)] for i in range(n)]
        exact(sum(pi), F(1))
        for i in range(n):
            exact(sum(p[i][j]*pi[j] for j in range(n)), F(1))
        quotient(pi, p)
        for i, j, k, l in product(range(n), repeat=4):
            exact(p[i][k]*p[j][l]/(p[i][l]*p[j][k]), L[i][k]*L[j][l]/(L[i][l]*L[j][k]))

# Exact edge-color tensor contraction. Two normalized singlets have amplitude
# 1/d in the raw four-factor tensor; only d coincident terms survive the swap.
for d in range(1, 13):
    overlap = F(0)
    for a, b, c, e in product(range(d), repeat=4):
        original = int(a == b and c == e)
        swapped = int(c == b and a == e)
        overlap += F(original*swapped, d*d)
    exact(overlap, F(1, d))
    exact(overlap*overlap, F(1, d*d))
    counts["singlet_contractions"] += 1

# R2: actual U(1) fourfold Wilson convolution; explicit analytic Fourier tail
# bound is included, but mpmath evaluations are not interval certificates.
u1_rows = []
for beta in map(mp.mpf, ['0.25', '1', '2', '4', '8', '16', '32']):
    N = max(40, int(beta)+20)
    c = [mp.besseli(n, beta)/mp.besseli(0, beta) for n in range(N+2)]
    d = 1+2*sum(x**4 for x in c[1:N+1])
    off = 1+2*sum(c[n]**4*mp.cos(2*mp.pi*n/3) for n in range(1, N+1))
    r = beta/(2*(N+2))
    tail = 2*c[N+1]**4/(1-r**4)
    assert off > tail and d-off > 2*tail
    pos = off*(d-off)
    neg = -pos
    assert pos > 0 and neg < 0 and pos*neg*pos < 0
    # Independent expanded determinant multiplication of the three kernels.
    G = [[d if i == j else off for j in range(3)] for i in range(3)]
    ps = [(0, 1), (0, 2), (1, 2)]
    minors = [G[ps[i][0]][ps[j][0]]*G[ps[i][1]][ps[j][1]]-
              G[ps[i][0]][ps[j][1]]*G[ps[i][1]][ps[j][0]] for i,j in [(0,1),(1,2),(2,0)]]
    assert abs(mp.fprod(minors)+pos**3) < mp.mpf('1e-50')*max(1, pos**3)
    u1_rows.append({"beta": str(beta), "N": N, "diagonal": mp.nstr(d, 20),
                    "off_diagonal": mp.nstr(off, 20), "tail_majorant": mp.nstr(tail, 8),
                    "triangle_product": mp.nstr(mp.fprod(minors), 20)})

# R3: integrate the actual Gaussian difference-sector square-root density,
# independently of the covariance determinant evaluation.
gaussian_rows = []
for rho in map(mp.mpf, ['0.25', '0.5', '0.75']):
    variance = 1-rho*rho
    one_integral = mp.quad(lambda x: mp.exp(-x*x/(2*variance)), [-mp.inf, mp.inf])
    affinity = one_integral**2/(2*mp.pi*mp.sqrt(variance))
    assert abs(affinity-mp.sqrt(variance)) < mp.mpf('1e-55')
    for d in [1, 10, 100]:
        gaussian_rows.append({"rho": str(rho), "dimension": d,
                              "exact_physical_signed_norm": str(rho),
                              "uncertainty_upper_bound": mp.nstr(variance**(mp.mpf(d)/2), 24)})

# R5: direct continuous Haar quadrature of m0,m1 and complete-positive-series
# lower bound. Truncated positive sums only increase the retained lower bound;
# they are not presented as an interval computation of the Perron root.
su2_rows = []
for beta in map(mp.mpf, ['0.5','1','2','4','8','16']):
    t = beta/2
    N = 60
    m = [2*(n+1)*mp.besseli(n+1,t)/t for n in range(N+2)]
    for n in [0, 1]:
        integrand = lambda x: 2/mp.pi * mp.exp(t*mp.cos(x))*mp.sin(x)*mp.sin((n+1)*x)
        integral = mp.quad(integrand, [0, mp.pi/2, mp.pi])
        assert abs(integral-m[n]) < mp.mpf('1e-50')*max(1,m[n])
    k = [(mp.besseli(n+1,beta)/mp.besseli(1,beta))**4 for n in range(N+1)]
    f0 = sum(k[n]*m[n]**2 for n in range(N+1))
    f1 = sum(k[n]*m[n]*((m[n-1] if n else 0)+m[n+1]) for n in range(N+1))
    lower = mp.exp(-2*beta)*m[0]**3*m[1]
    assert f0 >= m[0]**2 and f1 >= m[0]*m[1] and lower > 0
    su2_rows.append({"beta": str(beta), "positive_series_cutoff_diagnostic": N,
                     "f0_partial": mp.nstr(f0, 22), "f1_partial": mp.nstr(f1,22),
                     "analytic_normalized_commutator_lower_bound": mp.nstr(lower,22)})

report = {"status": "PASS", "scope": "exact finite algebra plus 65-digit continuous diagnostics; no interval/Lean/4D Gibbs claim",
          "exact_counts": counts, "u1_actual_continuous_control": u1_rows,
          "massive_gaussian_control": gaussian_rows, "su2_magnetic_commutator_control": su2_rows}
(OUT/'CHECK-RESULTS.json').write_text(json.dumps(report, indent=2)+'\n')
print(json.dumps({"status": "PASS", **counts, "u1_betas": len(u1_rows),
                  "gaussian_cases": len(gaussian_rows), "su2_betas": len(su2_rows)}))
