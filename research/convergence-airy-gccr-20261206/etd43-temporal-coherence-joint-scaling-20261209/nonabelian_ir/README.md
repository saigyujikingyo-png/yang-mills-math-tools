# Non-Abelian original-torus and finite-vacuum packet

Start with [REPORT.md](REPORT.md). The full proofs, hypotheses and limitations
are in that file. `TRIGGERS.md` and `EVENTS.json` record the actual research
returns and count exclusions. `SOURCES.md` records complete relevant proof
reading and partial/discovery-only sources separately.

Run from this directory:

```sh
python checks.py > checks.log 2> checks.stderr
```

Dependencies in the executed environment: Python 3, NumPy 2.3.5, SciPy 1.17.0.
The reproducible seed is 430904. No network access, credentials, Monte Carlo
Gibbs sampling, or repository mutation is needed to run the checks.

Actual run: every assertion passed; `checks.stderr` was empty. Counts:

| Diagnostic | Cases |
| --- | ---: |
| Dense charged/neutral covariant-curl spectra, gauge and Bianchi matrices | 27 |
| Independent original quaternion plaquette finite differences | 8 |
| Continuous epsilon subordination integrals | 12 |
| Finite heat-trace/winding identities | 9 |
| Complete finite harmonic toron potential points | 15 |
| Positive winding coefficient quadratures | 15 |
| Actual constant-link metric and magnetic identities | 20 |
| Configurations inside the explicit compact Haar tube | 100 |
| Continuous Haar center-cap integrals | 40 |
| Actual normalized Wilson kinetic increment-ball integrals | 30 |
| Explicit compact tube followed by small original kinetic increments | 50 |

The maximum dense eigenvalue discrepancy was `2.67e-14`; the largest original
plaquette Richardson relative error was `2.37e-9`; the maximum subordination
integral absolute error was `6.03e-14`. These are floating-point diagnostics,
not universal interval certificates. The asymptotic proofs do not rest on
these finite samples. Exact rational checks separately confirm the `1/16`
quartic correction coefficient and the `7/30, 1/10` measure exponents.

No actual full four-dimensional Wilson spectrum was computed. NI4 inherits
the stated SK7 PROVED-DRAFT moment estimate; the packet does not claim an
independent audit of that complete transfer proof. Public three-lab method
refreshes are coordinated by the root, not counted as mathematical returns.

The late NI4 strengthening (§§4.4–4.5) pays a two-sided `Zmag` estimate and an
actual uniform magnetic-seed Rayleigh lower bound. Together with the temporal
agent's Jensen argument this proves failure of `N=o(log beta)` propagation
to prepare the vacuum from that seed, on the same stated finite graph.
It is a downstream consequence and receives zero additional event count.

## Freeze scope

This packet is frozen on 2026-12-09 against the baseline in `REPORT.md`; the
hash manifest covers every packet file except itself. The root review is
recorded by the parent rather than presented as an outside independent-model
audit. Before freezing, its two scope corrections were applied:

- At a generic toron, retain the residual U(1) Gauss projection. The harmonic
  Gaussian ground is invariant; arbitrary charged excitations are not asserted
  to be physical. At a center retain the enhanced residual SU(2) constraint.
- NI3's constant-link chart is around the identity center. Other centers are
  related by exact electric transformations; their enhanced zero directions
  have shifted Fourier indices. Soft-profile relative cubic/quartic estimates
  require nonzero fixed quadratic energy; otherwise only the displayed absolute
  coefficients are asserted.

NI4's temporal statement is a **necessary-depth lower obstruction**, not a
sufficient preparation depth. NI2 is a complete harmonic reference, not a
controlled nonlinear effective action. The original growing-lattice fixed
physical-time contraction gate remains OPEN.
