# Correlated thermal boundary trials: two retained research returns

2026-12-09. **PROVED-DRAFT**, with separate floating diagnostics.

The positive result is an explicit logarithmic-range correlated trial on
an original strip of interacting SU(2) plaquettes. The negative result is
an exact extensive Rayleigh loss for every fixed range in that trial
family. The complete physical nonvacuum residual and actual Perron
denominator are included. All growing-strip conclusions take beta to
infinity at each fixed strip length before the length is increased.

## Results and scope

| ID | Result | Final new-event count |
|---|---|---:|
| DT1 | Smooth compact SU(2) correlated trial on the actual shared-edge seven-link graph; Gram Rayleigh fraction tends to one; full deflation tends to `(23-5sqrt(21))/2` | 0: concurrent duplicate of ETD40-BDR R3, retained independent reconstruction |
| DT2 | On the original b-square strip, positive range-L precision approximation has global infidelity at most `3 b C0^2 4^(-L-1)`; explicit `L=O(log b)` gives full cold-limit deflation below `0.215` | 1 |
| DT3 | At each fixed L, that Gram trial has exact cold-limit Rayleigh fraction `exp(-c_L b+o(b))`, with an explicit `c_L>0`, although the true cold physical ratio stays below `0.072` | 1 |

Initial subtask aim five; three actual primary-source-to-return chains
performed, two retained after late concurrent deduplication, shortfall
three. No count is added for reviews, reruns, the inherited Mehler limit,
or elementary acceptance algebra. The root maintains the whole-round
quota separately.

These strips share every neighboring face's original electric edge.
They are not the incoming ETD40-BDR R4 product of disjoint cells joined
only at a root. Nevertheless their width remains one lattice cell;
the new bounds do not cover a target three-dimensional spatial block.

## Reproduce

From the repository root:

```bash
python research/convergence-airy-gccr-20261206/boundary-coherence-20261209/dressed_trial/checks.py --full
```

The program writes `results_full.json` beside itself. It uses NumPy/SciPy
for floating work and exact integer/rational arithmetic for the stated
geometry and recoupling coefficients. The full run is roughly ten
seconds in the execution environment. Runtime is not a reproducibility
criterion; numerical values and assertions are.

## Actual continuous SU(2) graph diagnostics

At the larger of the two character cutoffs used for each beta:

| beta | cutoff R | physical states | true finite `lambda1/lambda0` | neutral Rayleigh fraction | correlated Gram trial fraction | full finite deflation / trial Rayleigh |
|---:|---:|---:|---:|---:|---:|---:|
| 4 | 10 | 506 | 0.0458967073 | 0.5355582783 | 0.9994145416 | 0.0465016728 |
| 16 | 17 | 2,109 | 0.0436042418 | 0.0221268116 | 0.9999777935 | 0.0436242494 |
| 64 | 29 | 9,455 | 0.0435589900 | 0.0004269163 | 0.9999987456 | 0.0435600757 |

These values come from continuous character-fusion multiplication
matrices with all fusion channels inside the stated cutoff. The program
exponentiates **compressed** magnetic/trial multipliers, so this is not
the exact compression of the infinite exponential and not an interval
certificate. At beta64, increasing R from25 to29 changes the true finite
second ratio by `2.87e-5`; the correlated trial's Rayleigh fraction changes
by `2.45e-9`. These cutoff errors are displayed rather than silently
identified with the analytic limit. The complete infinite-representation
claim in DT1 is proved by the inherited full HS comparison plus the
new compact trial convergence, not by these values.

The common independent-face width also gives a useful finite trial, but
its limiting covariance is slightly wrong. At beta64/R29 its Rayleigh
fraction is `0.9999033004` and its full deflation ratio is `0.0436335208`.
It can be a good local trial while producing an extensive global loss.

## Growing coupled Gaussian and compact-group checks

The program verifies the exact original integer face-edge geometry on
64 strip lengths, including an integer connectivity check of the chosen
tree. It checks the actual third-loop multiplication identity
`E[Re A Re B Re(AB^-1)]=1/16` and interior commutation of scalar
multipliers. A thousand Haar-quaternion samples check the compact
trial's global coercivity and common-conjugation invariance. These
samples are diagnostics of already proved inequalities, not Wilson
Gibbs configurations.

Precision, global fidelity, moment and complete deflation formulas are
checked up to 65,536 interacting Gaussian face modes. For the fixed-L
Gram-Rayleigh exponent, direct numerical quadrature gives:

| fixed range L | positive rate c_L in `R_G=exp(-c_L b+o(b))` |
|---:|---:|
| 0 | 0.0002098740193 |
| 1 | 0.00003051914257 |
| 2 | 0.000005145094311 |
| 3 | 0.0000009490272295 |

At b=65,536 the explicit rule selects L=8. The calculated Gaussian
infidelity is `0.0004121619`; the analytic conservative envelope is
`0.1004809472`. The universal full deflation bound is
`(2-sqrt(3))^2+1/7=0.2146539126`. Finite quadrature error estimates are
not outward interval bounds; the signs of c_L and the inequalities are
proved separately in RESULTS.md.

The U(1) analogue also passes the fixed-width contraction. A widening
square Gaussian control has a soft variance tending to zero and a
complete nonvacuum ratio tending to one even with SU(2) singlet
selection. These checks prevent a fixed-width ultraviolet repair from
being presented as non-Abelian infrared mass generation.

## Files and open inputs

- `RESULTS.md`: complete statements and proofs, including all constants,
  actual measures, full tails and ordered limits.
- `SOURCES.md`: primary papers, actual proof passages read, mechanism
  adaptations and non-imports.
- `EVENT-LEDGER.json`: final late-intake deduplication and honest count.
- `checks.py`, `results_full.json`, `checks_full.log`: reproducible
  program and recorded full run.
- `REVIEW.md`: same-team cold reads and exact root-certificate audit.
- `ROOT-CERTIFICATE-REPLAY.json`: frozen replay of the root's two
  full-tail rational one-square certificates. This is review, zero
  new-event credit, and does not certify the two-face diagnostics.
- `SHA256SUMS`: file integrity manifest.

The joint beta/volume comparison, full target three-dimensional spatial
geometry, required electric sectors, and fixed-positive-physical-time
nonvacuum contraction remain open. There was no external audit, Lean
verification, target-lattice interval spectrum, or full four-dimensional
Wilson Gibbs run in this subtask.
