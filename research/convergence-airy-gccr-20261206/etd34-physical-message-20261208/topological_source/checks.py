#!/usr/bin/env python3
"""ETD34 topological-source checks. Exact finite checks and stated float diagnostics.
No Wilson Gibbs samples, no formal proof, no continuum evidence.
"""
import itertools, json, math, time
from fractions import Fraction as Q
from pathlib import Path
import numpy as np
from scipy.linalg import eigh
import mpmath as mp

HERE = Path(__file__).resolve().parent
RNG = np.random.default_rng(340203)
counts, metrics = {}, {}

def check(name, ok, detail=""):
    if not bool(ok):
        raise AssertionError(f"{name}: {detail}")
    counts[name] = counts.get(name, 0) + 1

class Lattice:
    def __init__(self, shape):
        self.shape = tuple(shape)
        self.d = len(shape)
        self.points = list(itertools.product(*(range(n) for n in shape)))
        self.edges = [(x, mu) for x in self.points for mu in range(self.d)]
        self.eid = {e: i for i, e in enumerate(self.edges)}
        self.faces = [(x, mu, nu) for x in self.points
                      for mu in range(self.d) for nu in range(mu+1, self.d)]
        self.fid = {f: i for i, f in enumerate(self.faces)}
        self.inc = np.array([[self.eid[(x, mu)], self.eid[(self.step(x, mu), nu)],
                              self.eid[(self.step(x, nu), mu)], self.eid[(x, nu)]]
                             for x, mu, nu in self.faces], dtype=int)

    def step(self, x, mu):
        y = list(x); y[mu] = (y[mu]+1) % self.shape[mu]
        return tuple(y)

    def coboundary(self, z):
        return np.bitwise_xor.reduce(z[self.inc], axis=1)

    def boundary(self, f):
        z = np.zeros(len(self.edges), dtype=np.uint8)
        np.bitwise_xor.at(z, self.inc[np.flatnonzero(f)].ravel(), 1)
        return z

    def stack(self, r, s):
        return np.array([mu == 2 and nu == 3 and x[2] == r and x[3] == s
                         for x, mu, nu in self.faces], dtype=np.uint8)

    def zeta(self, r, s):
        nt, ns = self.shape[2], self.shape[3]
        return np.array([(mu == 3 and x[3] == ns-1 and r < x[2] < nt)
                         or (mu == 2 and x[2] == r and s < x[3] < ns)
                         for x, mu in self.edges], dtype=np.uint8)

    def twist(self, mu, nu):
        return np.array([a == mu and b == nu and x[mu] == self.shape[mu]-1
                         and x[nu] == self.shape[nu]-1
                         for x, a, b in self.faces], dtype=np.uint8)

def qmul(a, b):
    sc = a[..., 0]*b[..., 0] - np.sum(a[..., 1:]*b[..., 1:], axis=-1)
    ve = (a[..., 0, None]*b[..., 1:] + b[..., 0, None]*a[..., 1:]
          + np.cross(a[..., 1:], b[..., 1:]))
    return np.concatenate([sc[..., None], ve], axis=-1)

def qinv(a):
    return a * np.array([1., -1., -1., -1.])

def plaquettes(lat, u):
    a, b, c, d = (u[lat.inc[:, i]] for i in range(4))
    return qmul(qmul(qmul(a, b), qinv(c)), qinv(d))[:, 0]

def geometry():
    maxerr = 0.
    for shape in [(4, 4, 4, 4), (4, 6, 5, 7)]:
        lat = Lattice(shape)
        nt, ns = shape[2:]
        target = lat.stack(nt-1, ns-1)
        source = np.array([x[2] == 0 and mu != 2 for x, mu in lat.edges])
        stacks, zetas = [], []
        twists = [lat.twist(mu, nu) for mu in range(4) for nu in range(mu+1, 4)]
        all_labels = [np.bitwise_xor.reduce([t for b, t in zip(bits, twists) if b],
                      axis=0) if any(bits) else np.zeros(len(lat.faces), dtype=np.uint8)
                      for bits in itertools.product([0, 1], repeat=6)]
        for r, s in itertools.product(range(nt), range(ns)):
            z, st = lat.zeta(r, s), lat.stack(r, s)
            dz = lat.coboundary(z)
            check("relative_coboundary_whole_face_array", np.array_equal(dz, target ^ st))
            check("whole_slice_fixed", np.all(z[source] == 0))
            for old in all_labels:
                check("all_64_flux_corner_patterns", np.array_equal(old ^ target ^ dz, old ^ st))
            stacks.append(st); zetas.append(z)
        stacks = np.array(stacks)
        ori23 = np.array([mu == 2 and nu == 3 for x, mu, nu in lat.faces])
        check("disjoint_full_stack_partition", np.array_equal(stacks.sum(axis=0), ori23.astype(int)))
        for _ in range(8):
            u = RNG.normal(size=(len(lat.edges), 4))
            u /= np.linalg.norm(u, axis=1)[:, None]
            old = all_labels[int(RNG.integers(64))]
            p = plaquettes(lat, u)
            w = p * (1.-2.*old)
            beta = RNG.uniform(.05, 3., size=len(lat.faces))
            for r, s in [(0, 0), (nt//2, ns//2), (nt-1, ns-1)]:
                z, st = lat.zeta(r, s), lat.stack(r, s)
                unew = u * (1.-2.*z)[:, None]
                wnew = plaquettes(lat, unew) * (1.-2.*(old ^ target))
                err = float(np.max(np.abs(wnew-w*(1.-2.*st))))
                maxerr = max(maxerr, err)
                check("continuous_original_wilson_face_transformation", err < 3e-14, err)
                action_err = abs(float(beta @ wnew - (beta @ w - 2.*beta @ (w*st))))
                maxerr = max(maxerr, action_err)
                check("continuous_all_interaction_action", action_err < 3e-11, action_err)
                check("continuous_all_slice_links_unchanged", np.array_equal(unew[source], u[source]))
        # Relative cycles: fundamental 23 torus + cube boundaries + arbitrary slice faces.
        for _ in range(80):
            f = np.array([mu == 2 and nu == 3 and x[0] == 0 and x[1] == 0
                          for x, mu, nu in lat.faces], dtype=np.uint8)
            for __ in range(18):
                x = lat.points[int(RNG.integers(len(lat.points)))]
                axes = sorted(RNG.choice(4, size=3, replace=False).tolist())
                for mu, nu in itertools.combinations(axes, 2):
                    other = next(a for a in axes if a not in (mu, nu))
                    for y in [x, lat.step(x, other)]:
                        f[lat.fid[(y, mu, nu)]] ^= 1
            for j, (x, mu, nu) in enumerate(lat.faces):
                if x[2] == 0 and 2 not in (mu, nu) and RNG.random() < .15:
                    f[j] ^= 1
            check("relative_chain_boundary_on_slice", not np.any(lat.boundary(f)[~source]))
            check("relative_chain_every_stack_odd", np.all((stacks.astype(int) @ f) % 2 == 1))
            check("relative_chain_area", int(f[ori23].sum()) >= nt*ns)
    metrics["max_continuous_action_absolute_error"] = maxerr

def relative_2d_exhaustion():
    for nt, ns in [(4, 3), (4, 4)]:
        lat = Lattice((nt, ns))
        n = len(lat.faces)
        target = lat.fid[((nt-1, ns-1), 0, 1)]
        # Enumerate all surfaces once; vectorize boundary to avoid repeated incidence work.
        ids = np.arange(1 << n, dtype=np.uint32)
        fs = ((ids[:, None] >> np.arange(n, dtype=np.uint32)) & 1).astype(np.uint8)
        fs = fs[fs[:, target] == 1]
        boundary = np.zeros((len(fs), len(lat.edges)), dtype=np.uint8)
        for j, edge_ids in enumerate(lat.inc):
            for ei in edge_ids:
                boundary[:, ei] ^= fs[:, j]
        for w in [0, 1, 2]:
            allowed = np.array([(mu == 1 and x[0] <= w) or (mu == 0 and x[0] < w)
                                for x, mu in lat.edges])
            keep = ~np.any(boundary[:, ~allowed], axis=1)
            good = fs[keep]
            outside = np.array([x[0] >= w for x, mu, nu in lat.faces])
            areas = good[:, outside].sum(axis=1)
            check("exhaustive_relative_surface_bound", np.all(areas >= (nt-w)*ns))
            check("exhaustive_relative_surface_bound_sharp", int(areas.min()) == (nt-w)*ns)
            metrics[f"relative_exhaustive_{nt}x{ns}_slab_{w}"] = {
                "all_face_patterns": 1 << n, "admissible_odd": len(good), "minimum_outside_area": int(areas.min())}

def mm(a, b):
    return [[sum(a[i][k]*b[k][j] for k in range(len(b))) for j in range(len(b[0]))]
            for i in range(len(a))]

def mpow(a, n):
    r = [[Q(int(i == j)) for j in range(len(a))] for i in range(len(a))]
    while n:
        if n & 1: r = mm(r, a)
        a = mm(a, a); n >>= 1
    return r

def chi(e, h):
    return -1 if (e & h).bit_count() % 2 else 1

def exact_orbits_and_projectors():
    orbit_cases = 0
    for r in range(1, 9):
        for trial in range(8):
            aa = [Q(int(RNG.integers(1, 8)), int(RNG.integers(1, 8))) for _ in range(r)]
            den = num = Q(0)
            for bits in itertools.product([0, 1], repeat=r):
                weight = math.prod(a if bit == 0 else 1/a for a, bit in zip(aa, bits))
                den += weight
                num += (-1)**sum(bits) * weight
            cosh = math.prod((a+1/a)/2 for a in aa)
            sinh = math.prod((a-1/a)/2 for a in aa)
            check("exact_rational_full_orbit_normalizer", den/Q(2**r) == cosh)
            check("exact_rational_full_orbit_signed_numerator", num/Q(2**r) == sinh)
            check("exact_rational_signed_orbit_ratio", num/den == math.prod((a*a-1)/(a*a+1) for a in aa))
            orbit_cases += 1
    metrics["rational_orbit_cases"] = orbit_cases

    k = [[[Q(3), Q(1)], [Q(1), Q(2)]]]
    for e in range(1, 8):
        r = Q(e, 1000)
        k.append([[2*r, r], [r, 2*r]])
    for n in range(1, 6):
        powers = [mpow(x, n) for x in k]
        # The inverse Fourier kernels are entries of the full positive transfer power.
        for h, i, j in itertools.product(range(8), range(2), range(2)):
            value = sum(chi(e, h)*powers[e][i][j] for e in range(8))/8
            check("positive_finite_center_transfer_kernel", value > 0)
        for e, x in itertools.product(range(8), range(2)):
            twisted_diag = [sum(chi(q, h)*powers[q][x][x] for q in range(8))/8 for h in range(8)]
            d = sum(chi(e, h)*twisted_diag[h] for h in range(8))/8
            check("exact_electric_fourier_diagonal", d == powers[e][x][x]/8)
            check("exact_sector_posterior_between_zero_one", 0 <= d <= powers[0][x][x]/8)
        # Arbitrary core factors in source characters; off-sector Gram terms cancel.
        for qa, qb in itertools.product(range(8), repeat=2):
            if qa == qb: continue
            for e in [0, 1, 3, 7]:
                value = sum(chi(qa, h)*chi(qb, h)*(powers[e][0][0]+6*powers[e][1][1])
                            for h in range(8))
                check("exact_source_charge_cross_terms_zero", value == 0)
    # Positive label priors need not have nonnegative Fourier transform.
    pi = [Q(1, 10), Q(9, 10)]
    check("positive_prior_fourier_negative_control", pi[0]-pi[1] < 0)

def compact_controls():
    delta = Q(1, 4)
    table = []
    for n in [2, 4, 8, 16, 32]:
        eps = delta**n
        p = [[Q(1), eps], [eps, delta]]
        p_n = mpow(p, n)
        m1, m2 = eps**2, (1-eps)*delta
        odd_trace = m1**n + m2**n
        ratio = m2**n / p_n[1][1]
        tail = p_n[1][1] - delta**n
        combinatorial = (1+eps)**n - 1 - n*eps
        check("exact_compact_pd_even_block", delta-eps**2 > 0)
        check("exact_compact_pd_odd_block", m1 > 0 and m2 > 0)
        check("exact_compact_all_kernel_entries_positive",
              1-m1 > 0 and delta-m2 > 0 and eps > 0)
        check("exact_compact_path_return_bound", 0 <= tail <= combinatorial)
        check("exact_compact_thermal_ratio_bound", odd_trace/(p_n[0][0]+p_n[1][1]) <= 2*delta**n)
        check("exact_compact_rare_posterior", 0 < ratio < 1)
        table.append({"N":n, "epsilon":str(eps), "rare_posterior":float(ratio),
                      "rare_posterior_gap_exact_to_float":float(1-ratio),
                      "physical_centered_norm_upper":float(delta**n)})
    metrics["compact_massive_rare_state_sequence"] = table
    for eps in [.12, .04, .01, .003]:
        p = np.array([[1., eps], [eps, .25]])
        m = np.diag([eps**2, (1-eps)*.25])
        a = .5*np.block([[p+m, p-m], [p-m, p+m]])
        val, vec = eigh(a)
        lam = val[-1]; omega = vec[:, -1]
        if omega[0] < 0: omega = -omega
        check("compact_continuous_spectral_gap_control", val[-2]/lam <= .25 + 2e-14)
        check("compact_perron_strict_positive", np.min(omega) > 0)
        center = np.block([[np.zeros((2, 2)), np.eye(2)], [np.eye(2), np.zeros((2, 2))]])
        e0, e1 = (np.eye(4)+center)/2, (np.eye(4)-center)/2
        for n in [3, 4, 6, 8]:
            an = np.linalg.matrix_power(a, n)
            r = np.diag(e1@an)/np.diag(e0@an)
            for m_time in [1, 2]:
                if 2*m_time > n: continue
                a2m = np.linalg.matrix_power(a, 2*m_time)
                intrinsic = np.max(np.diag(a2m)/(lam**(2*m_time)*omega**2))
                q = (np.max(np.diag(m))/lam)**(n-2*m_time)
                check("intrinsic_diagonal_paid_adapter", float(np.max(r)) <= min(1., intrinsic*q)+2e-12)

def gaussian_controls():
    mp.mp.dps = 60
    err = mp.mpf(0)
    for t in [mp.mpf(".2"), mp.mpf(".5"), mp.mpf(1), mp.mpf(3)]:
        sh, ch = mp.sinh(2*t), mp.cosh(2*t)
        norm = 1/mp.sqrt(2*mp.pi*sh)
        for x in map(mp.mpf, [0, .25, 1, 3, 8]):
            kdiag = norm*mp.exp(-x*x*(ch-1)/sh)
            kcross = norm*mp.exp(-x*x*(ch+1)/sh)
            ratio = (kdiag-kcross)/(kdiag+kcross)
            target = mp.tanh(x*x/sh)
            delta = abs(ratio-target); err = max(err, delta)
            check("gaussian_mehler_diagonal_formula", delta < mp.mpf("1e-55"))
        # Integrate exact positive Gaussian kernels, without truncating Hermite spectra.
        trace_full = mp.quad(lambda x: norm*mp.exp(-x*x*(ch-1)/sh), [-mp.inf, mp.inf])
        trace_parity = mp.quad(lambda x: norm*mp.exp(-x*x*(ch+1)/sh), [-mp.inf, mp.inf])
        thermal = (trace_full-trace_parity)/(trace_full+trace_parity)
        check("gaussian_exact_trace_ratio_quadrature", abs(thermal-mp.exp(-2*t)) < mp.mpf("1e-50"))
    metrics["gaussian_mehler_max_error"] = str(err)

def buffer_controls():
    admitted, unpaid = 0, 0
    for eps in [.1, .03, .01]:
        p = np.array([[1., eps], [eps, .25]])
        m = np.diag([eps**2, (1-eps)*.25])
        a = .5*np.block([[p+m, p-m], [p-m, p+m]])
        val, vec = eigh(a)
        omega = vec[:, -1]
        if omega[0] < 0: omega = -omega
        ph = a/val[-1]
        center = np.block([[np.zeros((2, 2)), np.eye(2)], [np.eye(2), np.zeros((2, 2))]])
        e0 = (np.eye(4)+center)/2
        for ell in [1, 2, 4, 6]:
            rho = e0 @ np.linalg.matrix_power(ph, 2*ell)
            rho /= np.trace(rho)
            purity = float(np.trace(rho@rho))
            p0 = float(omega@rho@omega)
            check("buffer_perron_probability_above_purity", p0+1e-13 >= purity)
            for charge in [0, 1]:
                f = np.array([[1., 0.], [1., 1.], [1., 0.], [1., 1.]])
                if charge: f *= np.array([1., 1., -1., -1.])[:, None]
                g = f.T @ (np.diag(rho)[:, None]*f)
                g0 = f.T @ (omega[:, None]**2*f)
                envelope = float(np.max(np.sum((f@np.linalg.inv(g))*f, axis=1)))
                d = 1-envelope*(1-purity)
                if d <= 0:
                    unpaid += 1; continue
                admitted += 1
                for n in [1, 2, 5]:
                    pn = np.linalg.matrix_power(ph, n)
                    c = f.T @ (rho*pn) @ f
                    c0 = f.T @ ((omega[:, None]*omega[None, :])*pn) @ f
                    check("buffer_positive_numerator", np.linalg.eigvalsh(c-p0*c0).min() >= -3e-13)
                    check("buffer_gram_denominator_price", np.linalg.eigvalsh(p0*g0-d*g).min() >= -3e-13)
                    ev0, evt = eigh(c0, g0, eigvals_only=True), eigh(c, g, eigvals_only=True)
                    check("buffer_ordered_generalized_eigen_bound", np.all(ev0 <= evt/d+2e-10))
                    if charge == 0:
                        check("vacuum_neutral_first_eigen_one", abs(ev0[-1]-1) < 3e-12)
    metrics["buffer_admitted_contracts"] = admitted
    metrics["buffer_unpaid_nonpositive_D_contracts"] = unpaid

def scale_controls():
    rows = []
    for inva in [4, 8, 16, 32, 64]:
        beta = math.log(inva)
        c = beta*inva**2
        area = inva**2
        # Logarithm avoids pretending a floating-point rounded 1 is an exact bound.
        log_loss_upper = math.log(2*area)-2*c
        rows.append({"inverse_a":inva, "beta":beta, "log_upper_1_minus_Gamma":log_loss_upper})
    check("scale_certified_margin_collapses", all(rows[j+1]["log_upper_1_minus_Gamma"] <
          rows[j]["log_upper_1_minus_Gamma"] for j in range(len(rows)-1)))
    metrics["isotropic_refinement_supremum_bound_scale"] = rows

def main():
    start = time.perf_counter()
    geometry()
    relative_2d_exhaustion()
    exact_orbits_and_projectors()
    compact_controls()
    gaussian_controls()
    buffer_controls()
    scale_controls()
    result = {
        "status":"PASS",
        "seed":340203,
        "evidence_scope":{
            "exact":"F2 incidence, all 64 flux corner patterns, exhaustive 2D relative chains, rational orbit/Fourier/control matrices",
            "floating":"independent Haar-coordinate action diagnostics, finite transfer adapters, high-precision Gaussian quadrature",
            "not_performed":["Wilson Gibbs sampling", "Lean", "outside-model audit", "continuum gap verification"],
            "counts_are_checks_not_ETD_events":True},
        "checks":counts,
        "metrics":metrics,
        "elapsed_seconds":round(time.perf_counter()-start, 6)}
    (HERE/"checks.json").write_text(json.dumps(result, ensure_ascii=False, indent=2)+"\n")
    print(json.dumps(result, ensure_ascii=False, indent=2))

if __name__ == "__main__":
    main()



