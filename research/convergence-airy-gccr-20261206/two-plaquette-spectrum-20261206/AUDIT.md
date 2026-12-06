# Audit, execution provenance, and exact scope

2026-12-06. This is a research proof and executable certificate packet, not a
Lean formalization or a proof of the four-dimensional Yang--Mills mass gap.

## 1. Inputs and concurrent integration

The independent construction started from commit
`a50bf5fb4fc5092e1db46f5b4a0db68f5d34d63e`, which contains the independently
reviewed full no-magnetic clock and the first exact shared-plaquette channels.
During this work the shared research branch received three additive commits:

- `f2f9c4bb512344af00d459d02747dc3d2f6ce204`: exact theta fusion walk and diagnostic spectrum.
- `c6717158d5e2138732f363fb38c69b4edc81477b`: rational Poisson-walk spectral certificate.
- `f4574d4ff197a237cf419e829a4b35969ed0edb8`: complete THETA account and matrix-positive extension.

The root verified that these were descendants of the construction baseline and
fast-forwarded the local research checkout. Their three files were preserved;
the present trace/Rayleigh construction is an independent additional route.
The parent status pages are updated so that the isolated two-square spectral
gate is no longer listed as open. The earlier derivations remain available.

The target branch remains `research/convergence-airy-gccr-20261206`.
No merge into main, no new Fable invocation, no message to an external person
or model, and no four-dimensional production chain occurred in this work.

## 2. What the root actually executed

All commands below were run from the repository root with Python 3.12.16.
The numerical environment had NumPy 2.3.5, SciPy 1.17.0 and SymPy 1.14.0.

| Command | Recorded output | Acceptance / purpose |
|---|---|---|
| `python -I -B scalar/two_plaquette_certificate.py` | `CERTIFICATES.json` | Five exact rational full-space gates; both negative controls rejected |
| `python -I -B scalar/two_plaquette_strong_coupling_certificate.py` | `STRONG-COUPLING-CONTROLS.json` | Strength-independent and trial-improved exact controls |
| `python -I -B scalar/two_plaquette_basis_checks.py` | `BASIS-CHECKS.json` | Independent exact differential, representation and integral identities, plus free-spectrum numerical control |
| `python -I -B scalar/two_plaquette_multiplication_checks.py` | `MULTIPLICATION-CHECKS.json` | Exact normalized 9j-to-6j multiplication and low-block regression |
| `python -I -B scalar/two_plaquette_fusion_checks.py` | `FUSION-CHECKS.json` | Independent exact crosscheck of upstream probability moves and explicit numerical exchange sectors |
| `python -I -B scalar/two_plaquette_spectrum.py` | `SPECTRUM-NUMERICS.json` | Full magnetic diagnostic spectrum, N=20, Q=120, all five couplings |
| `python -I -B scalar/airy_theta_independent_replay.py --provenance ROOT-REPLAY --source-commit f4574d4ff197a237cf419e829a4b35969ed0edb8` | `UPSTREAM-POISSON-REPLAY.json` | Complete independent replay of all four upstream exact rho<1/10 gates, with explicit Fraction margins and integer-arithmetic checks |

The acceptance checker uses only the Python standard library. Its comparisons
use `Fraction` and explicit exceptions, not floating arithmetic or assertions
that disappear under optimization. Root execution followed the addition of
the independent factorial Racah checks to every retained coefficient.

The three `SPECTRUM-*-WORKER.json` files preserve the separate implementation
worker's convergence runs. They are labelled as worker provenance; they do not
claim additional root execution. Optional local Perron-vector arrays were not
used in any proof and are reproducible through the documented CLI.

The separately labelled `UPSTREAM-POISSON-AGENT-REPLAY.json` records the
independent reviewer's first full replay. The root then executed the same
integrated replay script and saved its own output. Source hashes and runtime
metadata are embedded in both records. All four gates passed: beta=lambda is
exactly 1, 2.299188, 4 or 8. Thus the two constructions jointly cover six points,
and the Poisson certificate gives a one-step COL97 buffer at beta=4 and 8.

The original upstream script uses assertions for its acceptance and series
hypotheses. Its documented ordinary Python invocation is valid. The new replay
refuses `-O`, independently checks the returned rational margin/slack with
explicit exceptions, and checks every relevant sparse product, weighted
Poisson product and Poisson accumulation against the signed-int64 limit.
Captured upstream `PASS` text is diagnostic only. See the
[independent spectral review](UPSTREAM-SPECTRAL-REVIEW.md).

## 3. Independent mathematics and meaningful controls

Three collaborative streams derived the exact rational certificate, implemented
the complete magnetic basis, and audited primary-source formulas respectively.
The root reviewed the derivations, added independent exact checks, integrated
the programs, and replayed the commands above. Agreement between scripts is
used to detect mistakes, not as a replacement for the analytic proof.

The recorded exact checks include:

- 27,600 retained recoupling coefficients compared against an independently
  implemented factorial Racah formula, with exact Jacobi recurrence termination
  and row/column normalization as additional checks.
- 532 low-label squared coefficients checked against SymPy's independent 6j
  implementation; 280 radial moments checked by independent beta integrals.
- 55 exact shared-Casimir differential polynomial identities.
- 165 squared 9j-to-6j reductions and the low-block identities
  `H²_00=1/2`, `H²_11=5/6`, `H²_01=1/(2 sqrt(3))`.
- A zero-magnetic-spectrum control, where the first electric excitations are
  known analytically. Floating differences were below 9e-16.

The certificate deliberately rejects beta=lambda=4 at requested threshold
1/8 because this particular trace bound is too coarse. It also rejects beta=16
with outer cutoff N=2 because the infinite-tail enclosure is unpaid. The first
rejection is not a physical counterexample: a different sharper certificate
can establish a smaller ratio.

The complete numerical operator uses a deterministic generic initial vector,
so its Krylov search is not restricted to the square-exchange symmetric sector.
The recorded residuals and finite-cutoff agreement are diagnostic. Fields
containing floating tail or enclosure formulas are expressly named as such;
they are not rigorous interval spectral bounds.

The independent fusion crosscheck tests 1,436 normalized matrix entries from
106 initial labels against Gegenbauer multiplication transformed by exact 6j
symbols: 680 nonzero moves and 756 exact zero selection rules. Targets beyond
the starting cutoff are included. The root replayed the integrated script.

The upstream exploratory spectrum uses `exp(beta Pi_N W Pi_N)`, while the
present magnetic integral implementation compresses `exp(beta W)` itself.
These are different finite approximations. Upstream T3 separately pays paths
which leave and return using a larger Poisson-walk region. Its spectral proof
must not be confused with the exploratory numerical truncation.

Likewise, the upstream `v0=ones` is exchange-even, so exact Krylov iteration
would not explore odd states. The beta=4 numerical crosscheck actually returned
an odd third state through floating leakage and agreed with explicit even/odd
calculations; there was no observed wrong leading ratio in that run. The
structural initial-vector limitation does not invalidate T3's complete
trace-square certificate or a symmetric Perron trial.

## 4. Why the rigorous result covers all sources on this graph

The complete gauge-invariant Hilbert space is retained. The finite trace sums
keep every admissible shared label q through n+m, including q>N when the outer
labels satisfy n,m<=N. The omitted outer-spin trace is bounded by a positive
factorial/geometric remainder. Magnetic moments and Bessel ratios have exact
positive-series enclosures, with all remainders included.

The accepted comparison is `rho<=S_upper/D_mix_lower-1`. Here the numerator
bounds the trace of the entire positive compact transfer, and the denominator
is a lower bound on its largest eigenvalue using the trial function Mbar.
Thus a simple trial does not restrict the allowed physical source. Perron
normalization transfers the spectral ratio to the entire centered L2 space
under the actual stationary measure. No bare magnetic weight is substituted
for the unknown ground amplitude.

The five trace/Rayleigh certificates establish the thresholds and sufficient
buffers in `README.md`. The associated window claim retains the COL97 source
normalization, nonnegativity and pairing condition c>=1/2. It is not a claim
about arbitrary unnormalized endpoint weights.

## 5. What remains open, and what is already standard

Strict positivity of a bounded finite-graph Wilson kernel already gives a
coarse finite-graph gap. The contribution here is an explicit quantitative,
full-source certificate paying shared channels and infinite representation
tails, with independently reproducible arithmetic. It is not the first proof
that a fixed compact finite graph can have a positive gap.

The full-trace method does not by itself remain useful as volume grows: even
independent gapped copies accumulate total excited trace. The next target must
control a local or block-relative quantity and its true boundary source weights.

The boundary handoff exhibits a concrete missing sector: three internal
spin-1/2 paths have no isolated trivalent invariant, while adding a spin-1/2
external leg at each end creates a two-dimensional invariant space at each end.
A globally invariant crossing Wilson loop also has a locally charged matrix
component. These facts prevent direct identification of isolated full-source
coverage with the local slices required by a larger gauge-invariant lattice.

The parallel two-terminal completely positive coefficient-map construction is
a useful algebraic input. Its cone is a Fourier/intertwiner matrix cone, not
pointwise function positivity. Boundary contraction, actual global Perron
weights, a uniform source-relative Schur margin, fixed physical buffer,
continuum/volume limits and the original field/vacuum matching are not paid.
The independent [CP review](UPSTREAM-CP-REVIEW.md) checks the unnormalized and
orthonormal coefficient conventions, the exact trace domain, and the
four-spin-half projection calculation. It explicitly resolves why signed
Racah coordinates are compatible with a completely positive matrix map.

## 6. Sources and integrity

SciSpace supplied directly relevant papers. Formula claims were checked in
primary full texts, not accepted from abstract-only extraction. See
`LITERATURE.md` and the machine-readable `SOURCES.json` for exact references,
normalization conventions and theorem status.

`SHA256SUMS` records the final packet, its executable scripts and the relevant
status/parallel files. The earlier packet's manifest is refreshed only for its
already listed files after status-pointer edits. No manifest hashes itself.
