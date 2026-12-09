# Executed checks and exact scope

The root ran the five frozen Python inputs in isolated temporary directories on 2026-12-09 UTC. Every program exited0, produced a parseable PASS report and had empty stderr. Original input hashes, copied input hashes and post-run hashes agree. Author result/log files were not overwritten. [REPLAY.json](REPLAY.json) and [replay.log](replay.log) are the actual execution record, not a proposed test plan.

## 1. Continuous gauge-cycle interval certificate

[thermal_checks/README.md](thermal_checks/README.md) gives the complete mathematical contract and interval construction. The control is a four-link continuous SU(2) cycle with exact Gauss projection and no spatial magnetic plaquettes. Its physical trace has one character state per representation; an erroneous (n+1)^2 degeneracy is not inserted.

- 253 rigorous Bessel enclosures from13,393 positive terms;
- 7 complete physical block comparisons;
- 385 finite representation-order comparisons, plus analytic infinite tails;
- all acceptances use Fraction and outward90-decimal-grid arithmetic, never floating Bessel values;
- the Hilbert–Schmidt residual is enclosed both by the two-circumference identity and an independent nonnegative character matrix-entry sum with its own infinite tail.

At N=2, beta1,4,8,16 pass the two-node gate. Beta32 fails that gate despite a separately certified true norm below1. Beta16,N4 and beta32,N8 pass, with changed propagation time explicitly recorded. Exact interval endpoints are in [SU2-INTERVALS.json](thermal_checks/SU2-INTERVALS.json); short decimals in the main report are display values. This strict finite continuous-model verification adds zero ETD events and does not certify a growing4D lattice.

## 2. Positive magnetic residual and pin controls

[magnetic_residual/CHECK-RESULTS.json](magnetic_residual/CHECK-RESULTS.json) records798 exact rational assertions,2241 exact F2 geometry assertions,673 high-precision assertions and104 ordinary quadrature assertions. These are3816 different checks, not3816 Gibbs configurations.

The rational cases include sharp projection dilations, noncommuting retained blocks and residual-tail coefficient controls. Continuous cases include eight actual magnetic single-plaquette Schur controls and SU2 cycle integrals. Four-cycle beta8,32,128 controls compare original and center-complete pinned spectra. These magnetic-stream quadratures are not interval enclosures; the separate TC4 cycle interval code has its own scope.

An initial report serialized an extremely small positive omitted-character tail as floating zero. The report/logs are retained under magnetic_residual/diagnostics. The fix preserves the high-precision string and asserts positivity; the final complete run passed without relaxing tolerances.

## 3. Growing-source controls

[growing_sources/checks.json](growing_sources/checks.json) includes all1536 original plaquettes of a4^4 toron geometry, the exact11 affected faces/one shared face,12 continuous quaternion trials and3 gauge trials. Maximum action residual was3.56e-15 and gauge residual1.12e-15.

There are16 exact complex stereographic-clearing identities, four degree-bound checks,2040 exact rational weighted-Harris cases,12 actual continuous source-moment checks, continuous monomial/rational Haar integrations, six Gaussian Hermite-completion rows, and160 finite changed-law maximal-correlation regressions. The beta1e6,L64 monomial opposite-sign probability is about1.67e-19, a numerical diagnostic on the specified actual conditional law.

The development record preserves insufficient quadrature resolution, a premature small-L asymptotic comparison and a sign-axis quadrature split correction. These were implementation/check-design repairs; the analytic statements and final mathematical tolerances were not weakened. [DEVELOPMENT-FAILURES.md](growing_sources/DEVELOPMENT-FAILURES.md) gives exact detail. No flat-exterior typicality is inferred from these controls.

## 4. Signed support and cap controls

[signed_profile/CHECKS.json](signed_profile/CHECKS.json) records8 exact common-law finite models,514 support/phase assignments,514 capacity boundary/phase assignments,500 rational principal-minor certificates,2056 real and274 complex restricted-source inequalities. The local cap example passes12K=9948/20825<1 where the inherited worst-row product27225/26656 exceeds one.

Twenty ordinary continuous quadratures cover ten SU2/U1 parameter pairs. The smooth energy identity has error at most5.56e-16. The nonsmooth coarea quadrature changes by approximately1.98e-4 between orders48 and96 and is reported separately, not advertised as an interval bound. The exact coarea theorem is analytic; these quadratures are supporting controls.

## 5. Physical mean-energy and operator-budget controls

[thermal_compression/ENTROPY-BUDGET-CHECKS.json](thermal_compression/ENTROPY-BUDGET-CHECKS.json) contains84 high-precision assertions and two exact Fraction assertions. Five strictly positive two-state transfers verify the mean-energy entropy bound and explicitly violate the falsely extended pointwise envelope. Thirty-two scalar budget cases verify the stated Bernstein sample formula. The exact matrices V=diag(1/4,1/4)<=C=diag(3/4,1/4) have effective ranks2>4/3, preventing misuse of PSD-order monotonicity of effective rank. These are scoped controls, not an interacting Wilson simulation.

## Limits

Cold analytic review of TC1–TC7, GS1–GS5, MR1–MR5 and SP1–SP3 remains same-team/same-model review. No outside independent model/human audit, Lean proof, full interacting4D Gibbs computation, or refining-lattice interval spectrum is claimed. Optional additional16-state, matrix-log and Gaussian quadratures were not implemented and are not counted. No incoming ETD36-KINETIC or SMA20 checker archive was replayed.

Standard-library interval arithmetic has a narrow strict scope; high-precision floating arithmetic elsewhere is not relabeled interval verification. Development failures remain visible. All tests and replays count zero toward the20 research events.
