# ETD28 execution and review record

This page records the results already present in `CHECKS.json` and the four
logs listed below. No script was rerun to prepare this page. Counts and errors
are from this round's recorded execution, not from ETD27 or earlier reports.

## 1. Recorded environment and commands

| Item | Recorded value |
|---|---|
| Research baseline | `09a6e00cb4e0a00bf80f17fb86662e703b468a88` |
| Execution timestamp | `2026-12-08T20:31:52.519136+00:00` (UTC) |
| Python | `3.12.16` |
| NumPy | `2.3.5` |
| SciPy | `1.17.0` |
| Combined recorded status | `PASS` |

The commands were recorded relative to
`research/convergence-airy-gccr-20261206/etd28-signed-quotient-20261208/`.

| Command | Exit code | Recorded status | Output |
|---|---:|---|---|
| `python erasure_topology_checks.py` | 0 | PASS | [erasure_topology_checks.log](erasure_topology_checks.log) |
| `python geometry_checks.py` | 0 | PASS | [geometry_checks.log](geometry_checks.log) |
| `python gram_bound_checks.py` | 0 | PASS | [gram_bound_checks.log](gram_bound_checks.log) |
| `python checks.py` | 0 | PASS | [checks.log](checks.log) |

[CHECKS.json](CHECKS.json) is the machine-readable execution record and already
contains the script and log hashes used by the coordinator. This page does not
create a second hash manifest. No additional operating-system, hardware, GPU,
or formal-verifier environment is inferred from these records.

## 2. Exact finite arithmetic

These results use integer/F2 or rational arithmetic. They have no floating
roundoff tolerance, but remain checks of the displayed finite instances and
their implementation. They are not a Lean kernel replay or a proof of the
continuum physical statement.

### 2.1 Retained-plaquette topology

`erasure_topology_checks.py` records exact F2 integer-bitset elimination for
four finite tori and two erasure patterns per torus. The sums of the logged
cube-cocycle checks total **6,528**.

| Torus periods | Removed longitudinal slices | Cube-cocycle checks | Full cross-section: removed edges / retained faces | Full cross-section: ambient homology image dimension | One-column control: ambient homology image dimension |
|---|---|---:|---|---:|---:|
| `(4,4,4,4)` | `[1]` | 1,024 | 16 / 1,472 | 5 | 6 |
| `(4,4,5,4)` | `[1,2]` | 1,280 | 32 / 1,808 | 5 | 6 |
| `(4,6,4,5)` | `[1,2,3]` | 1,920 | 72 / 2,640 | 5 | 6 |
| `(6,4,4,6)` | `[2,3]` | 2,304 | 48 / 3,288 | 5 | 6 |

In every logged full cross-section case, the coordinate class `23` is absent
from the retained-face homology image, while `01,02,03,12,13` remain. Its
recorded remaining omega-23 support is zero. In every one-column control all
six coordinate classes, including `23`, remain represented.

**Scope restriction:** these are detectors made from retained original
plaquette 2-cycles. Removing that detector does not establish absence of all
statistical, conditional, or spectral detectors after integration.

### 2.2 Rational orbit, cumulant and replica checks

The `exact` block of `checks.log` records the following rational/Fraction
calculations. The rows are separate counters; they must not be added as if all
were disjoint models or independent tests.

| Recorded check | Count or exact result |
|---|---:|
| Rational orbit cases | 84 |
| Enumerated orbit states | 9,144 |
| Rational cumulant cases | 32 |
| Rational Möbius cases | 3,078 |
| Sharp Möbius equalities | 38 |
| Enumerated replica states | 2,048 |
| Actual conditional-replica q2 | `72/125` |
| Wrong sewn-replica q2 | `648/1025` |

The unequal last two rational values are a negative normalization control:
the substituted sewn-replica expression does not reproduce the actual
conditional quantity. A successful negative control is part of the recorded
PASS; it is not evidence that the incorrect replacement is valid.

## 3. Floating geometry diagnostics

`geometry_checks.log` reports **40,704 original four-dimensional plaquette
checks** across **8 band configurations**. Its other counters are:

- 48 integer orbit-slice checks;
- 10 retained-loop checks and 4 curved-loop decoder counterexamples;
- 720 random antiperiodic-path checks and 720 great-circle equality checks;
- 2 toron hybrid stars and 64 root-conjugation checks;
- 6 recorded hybrid-star scores, at beta = 1, 4, 16, 64, 256, 1024.

The geometry script mixes integer parity checks with continuous floating
quaternion/angle calculations. The full 40,704 count is therefore not labeled
an exact rational or interval certificate.

| Recorded error metric | Maximum |
|---|---:|
| Plaquette-action error | `1.7763568394002505e-14` |
| Fourier-identity error | `4.547473508864641e-13` |
| Geodesic error | `6.372680161348399e-14` |

The double-seam controls record SU(2) total deficit `0.0` and U(1) total
deficit `8.684262606829204`, against analytic values `0.0` and
`8.684262606829186`, respectively. The U(1) maximum face deficit is
`0.06030737921409168`. These are finite geometry controls, not samples from an
interacting Wilson Gibbs distribution.

The hybrid score psi rises from `0.6707244428335786` at beta=1 to
`922.3599620672912` at beta=1024; the corresponding logged inactivity log-upper
bounds are `-1.3414488856671571` and `-1844.7199241345825`. These entries test the
stated frozen hybrid configuration, not its probability under the physical
law.

## 4. Sharp Gram-response diagnostics

`gram_bound_checks.log` records **39,424 deterministic frozen-star parameter
cases** at tolerance `1e-12` for the analytic bound

\[
0\le R\le\min\{8,4D/5\}.
\]

The minimum computed R is `-4.440892098500626e-16`, and the largest computed
`R-4D/5` is `4.440892098500626e-16`; both lie within the declared floating
tolerance. The maximum computed R is `7.9999940000007514`. These small signed
roundoff residuals are reported explicitly, rather than described as literal
exact inequalities in the stored floating values.

| Sharpness parameter x | beta | lambda | Recorded R/D |
|---:|---:|---:|---:|
| 0.1 | approximately 100 | 0 | 0.7106088429086925 |
| 0.01 | 10,000 | 0 | 0.7908258032941214 |
| 0.001 | 1,000,000 | 0 | 0.7990802580010474 |
| 0.0001 | approximately 100,000,000 | 0 | 0.7999080025800008 |

This sequence is a diagnostic of the proved frozen-star sharpness limit. It
does not establish how frequently these configurations occur under any Wilson
measure.

## 5. Continuous commutator diagnostics

The `continuous` block of `checks.log` records:

| Check | Count / scope | Recorded maximum error |
|---|---|---:|
| Single-commutator quadrature | 8 values of t, from 0 to 256 | `3.7230384519661847e-13` |
| Two-commutator quadrature | 6 values of t, from 0 to 64 | `1.5543122344752192e-15` |
| Character moments | 48 checks | `2.831068712794149e-15` |
| Correlated inverse pairs | 512 cases | `1.1102230246251565e-15` |
| p2 character-series comparison | 257 angles, 4,096 modes | `0.0002441108251023394` |

The last row is a truncated-series comparison and has a different error
budget: the recorded analytic uniform tail is
`0.000244140625 = 1/4096`. Its observed difference lies below that tail. It must
not be grouped with the approximately 1e-13 or 1e-15 quadrature errors, and
neither the series calculation nor the quadrature is interval-certified.

Representative logged scalar values are:

| t | One independent commutator bias | Two independent commutators bias | Correlated inverse-pair bias |
|---:|---:|---:|---:|
| 1 | 0.2357168785749187 | 0.060089185218418585 | 0.7615941559557649 |
| 4 | 0.5865283785311305 | 0.16731918467412266 | 0.999329299739067 |
| 16 | 0.7989117452775186 | 0.2498554804639269 | 0.9999999999999747 |
| 64 | 0.9000678932352852 | 0.2913837947515795 | 1.0 (floating rounding) |

At t=256 the logged one-commutator bias is `0.9501078117240587`, with class
ratio `0.02558432306972423`. No two-independent-commutator value at t=256 is
present in this execution record. All these continuous-group calculations are
reference/control integrations, not interacting four-dimensional Gibbs
sampling.

## 6. Cross-review and remaining checks

The session used parallel subagents of the same model family for cross-checks.
The algebra cross-review covered the ETD27 pooled and three-replica identities,
the conditional private-link reduction, center-orbit normalization, the sharp
Gram and Möbius estimates, the Haar commutator densities, the two-commutator
center contraction, and the correlated inverse-pair obstruction. This is
internal cross-review with separate derivations, not an independently run
external model or a formal proof kernel. The analytic scope and hypotheses
are recorded separately in [ALGEBRA-AUDIT.md](ALGEBRA-AUDIT.md); this execution
record does not promote untested physical hypotheses on the strength of
script agreement.

The following were **not performed or established** by these records:

- Lean or another formal-kernel replay;
- an independent external-model review;
- interval certification of continuous quadratures, special functions or
  truncated series;
- Gibbs sampling of the complete interacting isotropic four-dimensional
  Wilson model;
- an independent audit proving the inherited ETD11 joint tail estimate;
- proof that all statistical topology detectors disappear after band erasure;
- proof of independent Haar commutator blocks, or of a uniformly bounded
  residual class log ratio, inside the actual Wilson law;
- complete physical source coverage, spectral matching, the continuum limit,
  or the physical mass gap.

The recorded PASS means that the four commands completed successfully and
their stated finite checks passed. Exact finite arithmetic, floating
diagnostics, analytic proof drafts and the open physical claims remain
distinct evidence categories.
