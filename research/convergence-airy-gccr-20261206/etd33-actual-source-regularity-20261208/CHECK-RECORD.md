# Executed verification and limits

The root re-executed the four final research programs on 2026-12-08,
22:25:15–22:25:22 UTC. All four exited zero, declared PASS, had empty
stderr, and retained the same script SHA256 before and after execution.
Exact commands, hashes and outputs are in [REPLAY.json](REPLAY.json).
The runner is [run_checks.py](run_checks.py); it can be run from any cwd.

The environment for this replay was Python 3.12.16, NumPy 2.3.5, SciPy
1.17.0; the seam checker also used SymPy 1.14.0. The high-mode Bessel
comparisons used mpmath at 65 decimal digits. This is high-precision
floating evaluation, not interval arithmetic.

## Root information/cycle checker

`root_regularities/checks.py`: **11,009 assertions**. Exact Fraction
algebra covers 80 information decompositions, 17 strictly positive
relative lifted-kernel comparisons, eight fixed-even-kernel comparisons,
the actual cycle root normalization and all four edge marginals,
sign-free versus sign-defined cycle observables, and every principal
minor of the finite reserve residual. The total includes repeated
per-entry assertions, not 11,009 different theorems or Wilson samples.

The continuous diagnostics use 1,024-node SU(2) Gauss–Chebyshev quadrature:
ten original-link Ward cases, forty source tilts, three hidden-component
laws including a rare label, thirty positive square-root projections, and
ten exact heat-flow examples. Largest reported absolute identity errors:
Ward `3.9791e-13`, source ground-state identity `2.2738e-13`, conditional
Fisher split `7.1055e-15`, projection Pythagoras `8.8818e-16`. No interval
enclosure is inferred from these values; the analytic proofs establish
the infinite-dimensional statements.

## Full-source completion checker

`fisher_completion/checks.py`: eight groups passed. Exact rational data
include 80 entry/stationarity/balance checks on the compatible strictly
positive sign-lifted chain, a PSD certificate for `||ST||<9/40`, 36 sharp
projection configurations, 320 Gaussian/Hermite comparisons, and the
one-sided continuous-kernel counterexample with norm `2/5`.

Continuous/numerical diagnostics include three nonuniform pair laws, six
rare U(1) modes, four SU(2) rare-budget cases, 72 nontrivial two-endpoint
completion bounds below one, and 1,440 projection-concentration cases.
The chain's float norm `0.11200318285805111` is a diagnostic; the separate
rational PSD certificate carries its stated finite bound.

## Wilson high-mode/separator checker

`wilson_high_modes/check_high_modes.py`: 1,200 Bessel ratio inequalities
at 65 digits, 42 finite-tail diagnostics against the proved infinite
majorant, and 12 conservative cutoff checks. The finite computed sum is
not itself an infinite-tail certificate; HM1.9/HM1.10 supplies that proof.

It also checks 160 nonuniform positive hidden-sign pair laws, 100 actual
message Gram norm identities, 195 exact rational character identities,
59 integer Chebyshev controls, 18 continuous SU(2) convolution separator
spectra, and 6,912 original four-dimensional plaquette partition incidences.
The two half-chain factors in the convolution controls are untruncated.
The Gram norm identity's maximum float discrepancy is `1.3323e-15`.
There are 63 SU(2) rotor, 48 independent-rotor tensor, and seven U(1)
mode-count controls. None is represented as a four-dimensional Gibbs law.

## Actual seam/source checker

`seam_response/checks.py`: seven groups passed. It evaluates 36 genuine
four-dimensional toron configurations using 406,656 original plaquettes;
the largest whole-action summation discrepancy is `5.8208e-11`.
It checks 2,000 continuous face configurations / 6,000 axis Hessians,
with algebraic jet error `3.5528e-15`. Its second finite-difference error
is separately `1.4934e-7`, not hidden under the jet accuracy.

Three rational Laplacian inverses verify the Schur-capacity identity.
There are 60 transported flows, 20 whole-action Ward checks and 30,720
associated original face incidences. The latter finite differences have
maximum discrepancy `7.2543e-7`. Thirty-six continuous one-link SU(2)
source quadratures have Ward discrepancy at most `2.8422e-13`.
The growing skeleton has 64 paths, 256 distinct links, 24,576 incidence
checks and forty source pullbacks. Its fine-link energy and transported
derivative finite-difference errors are about `1.42e-11` and `1.13e-11`.
Gaussian calculations concern the stated tangent model only.

## Meaning of the checks

These programs verify algebra, exact finite certificates, actual original
lattice geometry and deterministic continuous controls. They do not
evaluate the full interacting Wilson message matrix or its physical
mesoscopic occupation. There is no interacting Wilson Gibbs simulation,
outside-model/human audit, Lean kernel acceptance, interval integration,
or continuum certificate in this packet. Same-team reviews and replay
are recorded separately and add zero ETD events.

Agent-local logs are retained as the original executions. The authoritative
root replay output is in `replay_logs/`; the FC structured output has a
fresh run timestamp after replay. SHA manifests are refreshed after the
final root replay so that they describe the delivered bytes.
