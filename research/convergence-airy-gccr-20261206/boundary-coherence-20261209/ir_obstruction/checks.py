#!/usr/bin/env python3
"""IR1--IR4 scoped checks; no Wilson Gibbs sampling or interval assertion."""
import itertools
import json
import math
import platform
from fractions import Fraction as F

import numpy as np
import scipy
from scipy.linalg import block_diag, eigh
from scipy.special import ive
import sympy as sp

SEED = 2026120917
rng = np.random.default_rng(SEED)
report = {"status": "PASS", "seed": SEED, "scope": "finite exact algebra and separately labeled floating continuous-group/Gaussian diagnostics", "versions": {"python": platform.python_version(), "numpy": np.__version__, "scipy": scipy.__version__, "sympy": sp.__version__}}


def geometry():
    count = 0
    rows = []
    for L in (8, 16):
        def step(x, mu):
            y = list(x); y[mu] = (y[mu] + 1) % L; return tuple(y)
        selected = [(L // 2, j, k) for j in range(0, L, 2) for k in range(L)]
        flipped = []
        faces = []
        for x in selected:
            incident_left = set()
            for mu in range(3):
                y = list(x); y[mu] = (y[mu] - 1) % L; y = tuple(y)
                if x[0] < L // 2: incident_left.add((x, mu))
                if y[0] < L // 2: incident_left.add((y, mu))
            assert len(incident_left) == 1
            flipped.append(incident_left)
            base = ((x[0] - 1) % L, x[1], x[2])
            faces.append({(base, 0), (step(base, 0), 1), (step(base, 1), 0), (base, 1)})
        for i, a in enumerate(flipped):
            for j, f in enumerate(faces):
                assert len(a & f) % 2 == int(i == j)
                count += 1
        rows.append({"periods": [L] * 3, "selected_switches": len(selected), "independent_selected_face_signs": True})
    return {"label": "EXACT-INTEGER original spatial torus incidence", "checks": count, "geometries": rows}


def wilson_square():
    rows = []
    overlap_checks = 0
    for beta in (2., 4., 8., 16., 32., 64.):
        cutoff = max(24, math.ceil(12 * math.sqrt(beta) + 10))
        n = np.arange(cutoff + 1)
        c = ive(n + 1, beta) / ive(1, beta)
        coeff = 2 * (np.arange(2 * cutoff + 1) + 1) * ive(np.arange(2 * cutoff + 1) + 1, beta) / beta
        parity_prefix = [np.r_[0., np.cumsum(coeff[p::2])] for p in (0, 1)]
        magnetic = np.empty((cutoff + 1, cutoff + 1))
        for i in range(cutoff + 1):
            for j in range(cutoff + 1):
                lo, hi = abs(i - j), i + j
                p = lo % 2
                magnetic[i, j] = parity_prefix[p][(hi - p) // 2 + 1] - parity_prefix[p][(lo - p) // 2]
        gram = c[:, None] ** 2 * magnetic * c[None, :] ** 2
        ev, vec = eigh(gram)
        lam, vacuum = ev[-1], vec[:, -1]
        z = (-1.) ** n
        flipped = z * vacuum
        assert np.array_equal(vacuum ** 2, flipped ** 2)
        W = np.diag(np.full(cutoff, .5), 1) + np.diag(np.full(cutoff, .5), -1)
        assert np.array_equal(z[:, None] * W * z[None, :], -W)
        d = np.eye(cutoff + 1) - W
        grids = (.9, .1, .01, .001)
        windows = {t: vec[:, ev >= t * lam] for t in grids}
        Cgrid = max(t * beta * np.linalg.eigvalsh(v.T @ d @ v)[-1] for t, v in windows.items())
        for eta in grids:
            for theta in grids:
                x = windows[eta].T @ (z[:, None] * windows[theta])
                actual = np.linalg.svd(x, compute_uv=False)[0]
                bound = min(1., math.sqrt(Cgrid / beta) * (eta ** -.5 + theta ** -.5))
                assert actual <= bound + 2e-12, (beta, eta, theta, actual, bound)
                overlap_checks += 1
        mu = float(flipped @ gram @ flipped / lam)
        assert mu >= -3e-12
        tail = 2 * float(ive(cutoff + 2, beta) / ive(1, beta)) ** 2
        rows.append({"beta": beta, "character_cutoff": cutoff, "perron": float(lam), "second_ratio": float(ev[-2] / lam), "center_phase_rayleigh_raw": mu, "vacuum_phase_overlap_squared": float((vacuum @ flipped) ** 2), "all_charge_probabilities_bitwise_identical": True, "window_dimensions": {str(k): v.shape[1] for k, v in windows.items()}, "grid_only_occupation_constant": float(Cgrid), "analytic_omitted_norm_cap_evaluated_floating": tail, "roundoff_caveat": "A raw Rayleigh value of order1e-14 is a floating floor, not a certified positive rate."})
    return {"label": "NUMERICAL-DIAGNOSTIC actual continuous SU2 character Gram; all full-tail inequalities analytic, coefficients evaluated floating", "cross_window_checks": overlap_checks, "rows": rows}


def parity_algebra():
    assertions = 0
    rows = []
    for b in range(1, 6):
        size = 1 << b
        for q in (F(1, 3), F(1, 100), F(1, 10**6)):
            G = [[(1 + q) ** (b - (i ^ j).bit_count()) * (1 - q) ** (i ^ j).bit_count() / size for j in range(size)] for i in range(size)]
            dephased_diagonal = (1 + q) ** b / size
            for i in range(size):
                for j in range(size):
                    twirl = sum(F((-1) ** ((a & i).bit_count() + (a & j).bit_count())) * G[i][j] for a in range(size)) / size
                    assert twirl == (dephased_diagonal if i == j else 0)
                    assertions += 1
            for a in range(size):
                phase_rayleigh = sum(F((-1) ** ((a & i).bit_count() + (a & j).bit_count())) * G[i][j] for i in range(size) for j in range(size)) / size
                assert phase_rayleigh == q ** a.bit_count()
                assertions += 1
            # Here beta=1/q and C_*=2 pay the exact whole-window occupation.
            excess = (dephased_diagonal - F(1, size)) / 3
            assert excess ** 3 <= 2 * q
            assertions += 1
            rows.append({"b": b, "q": str(q), "exact_dephased_rayleigh": str(dephased_diagonal)})
    return {"label": "EXACT-FRACTION center Fourier/spectral algebra on an explicitly synthetic PSD tensor model, not a Wilson replacement", "assertions": assertions, "rows": rows}


def schmidt_checks():
    exact = 0
    floating = 0
    for case in range(48):
        s = 1 + case % 3
        labels = [tuple(int(x) for x in row) for row in rng.integers(0, 4, size=(5, s))]
        raw = [int(x) for x in rng.integers(1, 10, size=5)]
        p = [F(x, sum(raw)) for x in raw]
        k = max(1, s - 1)
        threshold = 3
        eigenweights = []
        bad = F(0)
        for pm, label in zip(p, labels):
            dim = math.prod(x + 1 for x in label)
            good = sum(x + 1 >= threshold for x in label) >= k
            if not good: bad += pm
            mix = [int(x) for x in rng.integers(1, 6, size=3)]
            for m in mix: eigenweights += [pm * F(m, sum(mix)) / dim] * dim
        eigenweights.sort(reverse=True)
        assert sum(eigenweights) == 1
        for rank in (1, 2, 5, 10, 20, 40):
            capture = sum(eigenweights[:rank])
            assert capture <= min(F(1), bad + F(rank, threshold ** k))
            exact += 1
    for case in range(16):
        coeff_blocks = []
        reduced_blocks = []
        probs = rng.random(3); probs /= probs.sum()
        for p, d in zip(probs, (2, 3, 4)):
            X = rng.normal(size=(2, 3)) + 1j * rng.normal(size=(2, 3))
            X /= np.linalg.norm(X)
            coeff_blocks.append(np.sqrt(p / d) * np.kron(np.eye(d), X))
            reduced_blocks.append((p / d) * np.kron(np.eye(d), X @ X.conj().T))
        C = block_diag(*coeff_blocks)
        expected = block_diag(*reduced_blocks)
        assert np.linalg.norm(C @ C.conj().T - expected) < 2e-14
        ev = np.linalg.eigvalsh(expected)
        sv = np.linalg.svd(C, compute_uv=False) ** 2
        assert np.max(abs(np.sort(sv) - ev)) < 2e-14
        floating += 2
    return {"exact_Fraction_rank_capture_checks": exact, "floating_explicit_pure_Gauss_singlet_partial_trace_checks": floating, "scope": "Schur/Schmidt mechanism on finite allowed representation and multiplicity spaces; actual full-window thermal input is analytic and inherited, not sampled"}


def phase_determinants():
    exact = 0
    for d in range(1, 5):
        for trial in range(8):
            sigma = sp.diag(*[sp.Rational(int(x), 7) for x in rng.integers(1, 8, size=d)])
            R = sp.diag(*[sp.Rational(int(x), 9) for x in rng.integers(1, 9, size=d)])
            raw = sp.Matrix(rng.integers(-3, 4, size=(d, d)).tolist())
            A = (raw + raw.T) / 11
            joint = sigma.row_join(sigma * R).col_join((R * sigma).row_join(sigma))
            phase = (-A).row_join(sp.zeros(d)).col_join(sp.zeros(d).row_join(A))
            direct = (sp.eye(2 * d) - sp.I * joint * phase).det()
            blocked = (sp.eye(d) + sigma * (sp.eye(d) + R) * A * sigma * (sp.eye(d) - R) * A).det()
            assert sp.simplify(direct - blocked) == 0
            assert blocked >= 1
            exact += 2
    numerical = 0
    for d in (1, 2, 3, 5, 8):
        for trial in range(12):
            r = rng.uniform(.05, .95, size=d)
            q = max(r)
            raw = rng.normal(size=(d, d)) / math.sqrt(d)
            B = (raw + raw.T) / 2
            K = np.sqrt(1 + r)[:, None] * B * np.sqrt(1 - r)[None, :]
            sv = np.linalg.svd(K, compute_uv=False)
            loss = .5 * np.log1p(sv ** 2).sum()
            fro2 = float((sv ** 2).sum()); op2 = float(sv[0] ** 2)
            assert fro2 / (2 * (1 + op2)) <= loss + 1e-13
            assert loss <= fro2 / 2 + 1e-13
            assert (1 - q) * np.linalg.norm(B, 'fro') ** 2 <= fro2 + 1e-12
            assert fro2 <= (1 + q) * np.linalg.norm(B, 'fro') ** 2 + 1e-12
            numerical += 4
    # Independent positive conditional Gaussian quadrature, genuinely noncommuting A,R.
    nodes, weights = np.polynomial.hermite.hermgauss(64)
    mesh = np.array(list(itertools.product(nodes, repeat=2)))
    quadweights = np.array([a * b for a, b in itertools.product(weights, repeat=2)]) / math.pi
    for i in range(8):
        sigma = np.diag([.3 + .05 * i, .9])
        R = np.diag([.2, .6])
        A = np.array([[.4, .2 + i * .02], [.2 + i * .02, -.3]])
        Cplus = sigma @ (np.eye(2) + R); Cminus = sigma @ (np.eye(2) - R)
        S = math.sqrt(2) * mesh @ np.linalg.cholesky(Cplus).T
        exponent = np.einsum('ni,ij,nj->n', S, A @ Cminus @ A, S) / 2
        quadrature = float(quadweights @ np.exp(-exponent))
        determinant = float(np.linalg.det(np.eye(2) + Cplus @ A @ Cminus @ A) ** -.5)
        assert abs(quadrature - determinant) < 3e-13
        numerical += 1
    scaling = []
    for d in (1, 4, 16, 64, 256):
        r, eps = .6, .2
        mu_fixed = (1 + (1 - r*r) * eps*eps) ** (-d/2)
        mu_budgeted = (1 + (1 - r*r) * eps*eps/d) ** (-d/2)
        scaling.append({"modes": d, "fixed_phase_rayleigh": mu_fixed, "fixed_total_phase_budget_rayleigh": mu_budgeted})
    soft = []
    for omega in (1., .3, .1, .03, .01, .003, .001):
        r, s = math.exp(-omega), .7
        fidelity = (1+s*s) ** -.5
        mu2 = (1+(1-r**4)*s*s) ** -.5
        reserve = (1-mu2) / (1-fidelity)
        assert 1-r**4 <= reserve + 1e-13 <= 1+1e-13
        soft.append({"frequency": omega, "complete_centered_phase_source_loss": reserve, "quadratic_small_phase_loss": 1-r**4})
        numerical += 1
    return {"exact_rational_complex_determinant_assertions": exact, "floating_bounds_quadrature_and_source_checks": numerical, "growing_boundary_phase_budget": scaling, "massless_soft_mode": soft, "scope": "complete exactly defined Gaussian/OU comparator, no comparison theorem to interacting Wilson"}


report['geometry'] = geometry()
report['continuous_Wilson_phase'] = wilson_square()
report['center_Fourier'] = parity_algebra()
report['Schmidt'] = schmidt_checks()
report['Gaussian_phase'] = phase_determinants()
with open('checks.json', 'w') as f:
    json.dump(report, f, indent=2, allow_nan=False)
    f.write('\n')
print(json.dumps(report, indent=2, allow_nan=False))
