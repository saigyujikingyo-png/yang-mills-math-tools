"""ETD40 all-mode Gaussian controls; floating diagnostics, not Wilson certification.

Run with OPENBLAS_NUM_THREADS=1 python checks.py.  No stochastic sampling,
representation truncation, or omitted oscillator mode is used in finite arrays.
"""
from pathlib import Path
import json
import math
import platform

import numpy as np
import scipy
from scipy.linalg import eigh
from scipy.integrate import quad
from scipy.optimize import minimize_scalar
from scipy.special import kv

OUT = Path(__file__).resolve().parent
rng = np.random.default_rng(403909)


def ld(a):
    sign, value = np.linalg.slogdet(a)
    assert sign > 0
    return float(value)


def symfun(a, f):
    w, u = eigh(a)
    assert w[0] > 0
    return (u * f(w)) @ u.T


def fidelity_log(gamma, trial):
    d = gamma.shape[0]
    return d * math.log(2) + 0.5 * (ld(gamma) + ld(trial)) - ld(gamma + trial)


def squeeze_rayleigh_log(gamma, energy, trial, time):
    # gamma and energy commute, but trial need not commute with either.
    gm = symfun(gamma, lambda x: 1 / np.sqrt(x))
    c = gm @ trial @ gm
    cw, cu = eigh(c)
    z = (cu * ((1 - cw) / (1 + cw))) @ cu.T
    qh = symfun(energy, lambda x: np.exp(-time * x / 2))
    zt = qh @ z @ qh
    return 0.5 * (ld(np.eye(len(z)) - z @ z)
                  - ld(np.eye(len(z)) - zt @ zt))


def direct_mehler_log(gamma, energy, trial, time):
    ew, eu = eigh(energy)
    gw = np.diag(eu.T @ gamma @ eu)
    minus = (eu * (gw * np.tanh(time * ew / 2))) @ eu.T
    plus = (eu * (gw / np.tanh(time * ew / 2))) @ eu.T
    d = len(ew)
    return (d * math.log(2) + 0.5 * (ld(trial) + ld(gamma))
            - 0.5 * np.log(-np.expm1(-2 * time * ew)).sum()
            - 0.5 * (ld(trial + minus) + ld(trial + plus)))


def grid(n, length, mass, dimension=3):
    a = length / n
    k = np.fft.fftfreq(n) * n
    s = np.zeros((n,) * dimension)
    for i in range(dimension):
        shape = [1] * dimension
        shape[i] = n
        s += np.sin(np.pi * k / n).reshape(shape) ** 2
    omega = np.sqrt(mass * mass + 4 * s / (a * a))
    epsilon = 2 * np.arcsinh(a * omega / 2)
    energy = epsilon / a
    gamma = omega * np.sqrt(1 + (a * omega) ** 2 / 4)
    return a, omega.ravel(), energy.ravel(), gamma.ravel()


def slab_logs(energy, ell, time):
    lp = np.log(-np.expm1(-4 * ell * energy))
    lq = np.log(-np.expm1(-(4 * ell + 2 * time) * energy))
    return float(0.5 * lp.sum()), float(0.5 * (lp - lq).sum())


def schr_trial(gamma, kept):
    d = len(gamma)
    n = d // 2
    aa, bb, cc = gamma[:n, :n], gamma[:n, n:], gamma[n:, n:]
    ah = symfun(aa, np.sqrt)
    ch = symfun(cc, np.sqrt)
    ai = symfun(aa, lambda x: 1 / np.sqrt(x))
    ci = symfun(cc, lambda x: 1 / np.sqrt(x))
    u, sigma, vh = np.linalg.svd(ai @ bb @ ci)
    mu = np.sqrt(1 - sigma ** 2)
    trans = np.zeros_like(gamma)
    trans[:n, :n] = u.T @ ah
    trans[n:, n:] = vh @ ch
    pair = np.diag(np.concatenate([mu, mu]))
    for j in range(min(kept, n)):
        pair[j, j] = pair[n + j, n + j] = 1
        pair[j, n + j] = pair[n + j, j] = sigma[j]
    trial = trans.T @ pair @ trans
    predicted = float(np.log(2 * mu[kept:] / (1 + mu[kept:])).sum())
    return trial, predicted, sigma


def main():
    result = {"scope": "NUMERICAL-DIAGNOSTIC; finite exact-formula evaluations, no interval certificate",
              "versions": {"python": platform.python_version(), "numpy": np.__version__, "scipy": scipy.__version__}}

    errors = []
    bounds = []
    for dimension in [1, 2, 4, 7]:
        for _ in range(12):
            q, _ = np.linalg.qr(rng.normal(size=(dimension, dimension)))
            ew = np.exp(rng.uniform(-1.4, 1.8, dimension))
            gw = np.exp(rng.uniform(-1.2, 1.6, dimension))
            energy = (q * ew) @ q.T
            gamma = (q * gw) @ q.T
            b = rng.normal(size=(dimension, dimension))
            trial = b @ b.T + np.eye(dimension) * 0.2
            time = float(rng.uniform(0.2, 2.5))
            fs = fidelity_log(gamma, trial)
            rs = squeeze_rayleigh_log(gamma, energy, trial, time)
            rd = direct_mehler_log(gamma, energy, trial, time)
            errors.append(abs(rs - rd))
            budget = float(-0.5 * np.log(-np.expm1(-2 * time * ew)).sum())
            bounds.append(max(fs - rs, rs - fs - budget, 0.0))
    assert max(errors) < 2e-11
    assert max(bounds) < 2e-11
    result["noncommuting_mehler_checks"] = {"cases": len(errors), "maximum_absolute_log_error": max(errors),
                                           "maximum_heat_budget_violation": max(bounds)}

    # Independent direct one-coordinate quadrature of the actual heat kernel.
    qerrors = []
    for omega, b, t in [(0.7, 2.1, 0.6), (1.0, 0.3, 1.3), (3.0, 1.1, 0.2)]:
        norm = (b / math.pi) ** 0.25
        pref = math.exp(t * omega / 2) * math.sqrt(omega / (2 * math.pi * math.sinh(t * omega)))
        c = omega / math.tanh(t * omega)
        d = omega / math.sinh(t * omega)
        def outer(x):
            val = quad(lambda y: norm ** 2 * pref * math.exp(-0.5 * b * (x*x+y*y)
                       -0.5*c*(x*x+y*y)+d*x*y), -np.inf, np.inf, epsabs=2e-10)[0]
            return val
        direct = quad(outer, -np.inf, np.inf, epsabs=2e-9)[0]
        alpha = b / omega
        formula = (1 + (-math.expm1(-2*t*omega)) * (alpha-1)**2/(4*alpha)) ** -0.5
        qerrors.append(abs(direct-formula))
    assert max(qerrors) < 2e-8
    result["independent_heat_kernel_quadrature"] = {"cases": 3, "maximum_absolute_error": max(qerrors)}

    # All modes of an actual periodic spatial harmonic chain, including k=0.
    spatial = []
    for n in [16, 32, 64, 128]:
        a, _, ev, gv = grid(n, 8.0, 1.0, 1)
        # Real circulants from their full Fourier multipliers.
        eye = np.eye(n)
        gamma = np.fft.ifft(np.fft.fft(eye, axis=0)*gv[:, None], axis=0).real
        energy = np.fft.ifft(np.fft.fft(eye, axis=0)*ev[:, None], axis=0).real
        rows = []
        for kept in sorted(set([0, 1, 2, 4, min(8, n//2), n//2])):
            trial, predicted, sigma = schr_trial(gamma, kept)
            actual = fidelity_log(gamma, trial)
            assert abs(actual-predicted) < 2e-10
            rows.append({"retained_joint_Schmidt_pairs": kept,
                         "fidelity_squared": float(math.exp(actual)),
                         "physical_time_Rayleigh": float(math.exp(squeeze_rayleigh_log(gamma, energy, trial, 1.0)))})
        spatial.append({"sites": n, "a": a, "mass": 1.0, "length": 8.0,
                        "physical_gap": float(ev.min()), "all_modes": n,
                        "largest_canonical_cut_singular_value": float(sigma[0]), "trials": rows})
    result["spatial_coherent_joint_repair"] = spatial

    # Integer lattice time steps, all n^3 modes retained. This is not a k cutoff.
    slab = []
    local = []
    for n in [8, 16, 24, 32, 48, 64]:
        a, omega, ev, gv = grid(n, 4.0, 1.0)
        time = math.ceil(1.0/a) * a
        for steps in sorted(set([1, 2, max(1, math.ceil(0.5/a))])):
            ell = steps*a
            lf, lr = slab_logs(ev, ell, time)
            # Width may use tanh or coth: direct scalar formula checks both.
            for ratio in [np.tanh(ell*ev), 1/np.tanh(ell*ev)]:
                mismatch = (ratio-1)**2/(4*ratio)
                check = float(-0.5*np.log1p((-np.expm1(-2*time*ev))*mismatch).sum())
                assert abs(check-lr) < 5e-10*max(1, abs(lr))
            slab.append({"sites_per_axis": n, "all_modes": n**3, "a": a,
                         "layers": steps, "physical_thickness": ell, "physical_time": time,
                         "log_fidelity_squared": lf, "log_Rayleigh": lr,
                         "physical_gap": float(ev.min())})
        def loss(log_alpha):
            b = math.exp(log_alpha) * a * omega**2
            r = 0.5*np.log(b/gv)
            return float(np.logaddexp(r, -r).sum()-len(r)*math.log(2))
        opt = minimize_scalar(loss, bounds=(-4, 4), method='bounded', options={"xatol": 1e-12})
        b = math.exp(opt.x)*a*omega**2
        mismatch = (b/gv-1)**2/(4*b/gv)
        local.append({"sites_per_axis": n, "best_scalar_magnetic_alpha": math.exp(opt.x),
                      "log_fidelity_squared": -opt.fun, "loss_per_mode": opt.fun/n**3,
                      "log_Rayleigh": float(-0.5*np.log1p((-np.expm1(-2*time*ev))*mismatch).sum())})
    result["actual_integer_slab_preparation"] = slab
    result["optimized_scalar_local_magnetic_dressing"] = local

    # Independent Schwinger-parameter integrals versus nonlocal continuum kernels.
    kernel_errors = []
    for mass in [0.3, 1.0, 2.0]:
        for radius in [0.2, 0.7, 2.0]:
            integ_c = quad(lambda s: math.exp(-mass**2*s-radius**2/(4*s))/s**2,
                           0, np.inf, epsabs=1e-10)[0]/(16*math.pi**2)
            closed_c = mass*kv(1, mass*radius)/(4*math.pi**2*radius)
            integ_w = -quad(lambda s: math.exp(-mass**2*s-radius**2/(4*s))/s**3,
                            0, np.inf, epsabs=1e-10)[0]/(16*math.pi**2)
            closed_w = -mass**2*kv(2, mass*radius)/(2*math.pi**2*radius**2)
            kernel_errors.extend([abs(integ_c-closed_c), abs(integ_w-closed_w)])
    assert max(kernel_errors) < 1e-8
    result["nonlocal_kernel_integrals"] = {"cases": len(kernel_errors), "maximum_absolute_error": max(kernel_errors)}

    # Full compact Maxwell zero-mode sectors, with photon comparison.
    flux = []
    coupling = 1.0
    for length in [2., 4., 8., 16., 32.]:
        electric = coupling**2/(2*length)
        magnetic = 2*math.pi**2/(coupling**2*length)
        photon = 2*math.pi/length
        gap = min(electric, magnetic, photon)
        ell = 0.5
        ns = np.arange(-120, 121, dtype=float)
        zz = float(np.exp(-2*ell*electric*ns**2).sum()**3)
        zzt = float(np.exp(-(2*ell+1)*electric*ns**2).sum()**3)
        # Fourier modes of the normalized toron heat kernel from theta=0.
        flux.append({"length": length, "electric_gap": electric, "magnetic_gap": magnetic,
                     "photon_gap": photon, "complete_gap": gap,
                     "centered_physical_time_ratio": math.exp(-gap),
                     "toron_fidelity_squared_at_ell_0p5": 1/zz,
                     "toron_Rayleigh_at_t1": zzt/zz,
                     "finite_sum_scope": "-120..120 per rotor; floating diagnostic, analytic theta formula in proof"})
    result["compact_Maxwell_all_sector_comparator"] = flux
    result["status"] = "PASS"
    (OUT/'results.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({"status": result['status'], "checks": {k:v for k,v in result.items() if isinstance(v,dict)},
                      "spatial_rows":len(spatial), "slab_rows":len(slab), "local_rows":len(local), "flux_rows":len(flux)}, indent=2))


if __name__ == '__main__':
    main()
