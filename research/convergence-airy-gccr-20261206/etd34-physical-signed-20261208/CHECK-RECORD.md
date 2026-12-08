# Final execution and evidence scope

2026-12-08. Root executed `python run_checks.py` after all four scripts were
declared stable. **Four observed zero exits, four parseable JSON outputs,
four empty stderr files, and four unchanged script SHA256 values.** Raw
stdout/stderr, exact commands, software versions, elapsed times and result
hashes are in [REPLAY.json](REPLAY.json). No checks add research events.

## What each program actually checked

| Program | Exact finite checks | Floating/high-precision checks | Scope |
|---|---|---|---|
| `root/checks.py` | S3 rational monomial moments; exact source Gram and commutator edges 1/4,1/6,-1/12; rational generalized inertia/Rayleigh control; full-exponential rational sign margins | 36 finite center-equivariant positive-operator cases with central cut, cap and full polynomial completion; exact-sector/unitary and section-change diagnostics; five continuous SU2^2 exponential integrals | The finite operator controls are not computed four-dimensional Wilson spectra |
| `cycle_physics/checks.py` | 48 positive rational colored laws; 288 signed-power/source cases; 12,288 original 4D faces and private-boundary incidence | 36 full-action quaternion configurations; 567 Bessel-order checks; 12 independent S3 trace quadratures; 600 gauge/Gram checks; 2,160 noncollinear interacting fields and 180 radial controls | Geometry and actual conditional formulas are checked; exterior probability is proved analytically, not sampled |
| `physical_sources/checks.py` | 221,184 original 4D face incidences on nine geometries; nine exact reversible controls,135 PSD minors and45 filtered Gram identities; nine exact reflection-projection controls | 25 source-Gram cases; six Maxwell perimeter and eight long-time integrals; nine inherited60-digit reflection regressions;16 SU2 Hessian directions,576 Laplacian axes, flow equivariance/inverse and row24 influence tails | Bare-source physical theorem has an analytic fixed-spatial-lattice vacuum limit; Maxwell is a labeled control |
| `transport_dynamics/checks.py` | 272 nested rectangles/5,248 disjoint edges;40 exact coboundary changes and96 closed components;29 rational maximal subcouplings | 420 ordered non-Abelian path swaps;6,144 corrected flat original faces;150 character and30 handle quadratures;200 Bessel-order tests at70 digits; six full2D torus class sums with explicit analytic tails | Complete2D Wilson sewing is a controlled counterexample, not a4D surrogate dynamics |

The root program reports3,956 assertions; the cycle program reports22,636.
An assertion count is execution metadata, not a count of mathematical
theorems or independent validations.

## Selected observed errors and their meanings

* Root's independent continuous commutator moment quadrature differs from
  its exact rational moments by at most1.12e-15. The sign for the full
  exponential is proved by the analytic remainder, not by quadrature.
* Cycle's twelve independent trace quadratures have maximum absolute
  error8.89e-16. Their Bessel large-beta asymptotics are separately scoped.
* Transport's ordered quaternion path identity has maximum discrepancy
 5.08e-14; its Haar handle quadrature discrepancy is at most1.54e-14.
* The physical-source field checks are ordinary finite differences as
  well as ODE diagnostics. The Laplacian finite-difference residual is
  approximately2.53e-6, and the force finite-difference residual is about
 1.05e-7 under their stated step sizes/tolerances. These are not exact or
  interval proofs of the global Hessian/Jacobian statements; those are
  proved analytically in PS5. The inherited60-digit reflection quadrature
  agreement is a high-precision diagnostic, also not an interval proof.

Full numeric values and the finite control parameters are in each chain's
JSON rather than selected only for favorable examples. Changing the number
of decimal digits does not turn high-precision evaluation into an interval
certificate. Uniform infinite representation tails in CP2/TD6 are analytic
inequalities; the code evaluates their consequences in stated cases.

## Corrections and replay discipline

The final root run did not change tolerances or rewrite code to suppress
failures. Proof review corrected the ordinary-character factor1/2 in R1,
made highest-weight labels explicit, added CP4's constant-test-to-mean
argument, and required cellular rather than manifold-only surfaces in TD5.
PS1's coarse-mesh geometric contract was clarified. The duplicate old
temporal-flow reflection example was removed from the new event tally and
retained as a regression. Final manifests were regenerated after the final
replay because some raw logs/result files include measured execution times.

## Evidence not claimed

There is no outside independent model/human audit, Lean kernel execution,
interval spectrum calculation on a target Wilson box, full interacting
four-dimensional Wilson Gibbs sampler, or physical continuum mass-gap
certificate in this packet. Internal separate-task cold reads and root
replays are recorded as such. The inherited ETD11 tail was not independently
audited; CP4 uses the separate no-RP R1 mean, while TD4/TD5 explicitly use
the restricted original R2 source/tail law with its own assumptions.
