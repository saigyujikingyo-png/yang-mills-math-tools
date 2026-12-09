# Executed verification, frozen replay and limitations

Date: 2026-12-09. Python 3.12.16; NumPy 2.3.5; SciPy 1.17.0; SymPy 1.14.0;
threadpoolctl 3.6.0. This is the actual runtime for this packet, not the runtime
reported by incoming parallel work.

## Six final cold replays

`python validation/replay_all.py` copies each immutable program into its own
directory and executes it with BLAS/OpenMP threads set to one. The final REPLAY.json
records **six programs, all exit codes zero, all stderr empty, all source bytes
unchanged, and all result JSON byte-identical to the frozen originals**.

| Program | Evidence |
|---|---|
| window_audit/checks.py | 10,386 exact closing-tree private eliminations; 129,024 original spacetime-face reflection-half checks; 5,376 reflected-cube identities; 32,256 face-coupling checks; 1,206 rational scalar envelopes; scoped matrix/commutator diagnostics |
| growing_cold_bounds/check_gc.py | 26 exact symbolic identities; 7 actual SU(2) cells plus 3 refinements; 4 actual U(1) cells; 6 weighted kernel diagnostics; 21 cactus growth cases; 84 continuous magnetic matrix-element integrations |
| root/check_cg.py | 216 exact Fraction Wick/radial-law/PSD checks; 6 actual SU(2) global-Haar cells plus 2 refinements; four two-cell covariance choices per cell run |
| long_block_compression/check_long_block.py | 7 rational matrix controls, 52 exact moment identities and 14 exact norm inequalities; 24 actual continuous SU(2) cases with 5 propagation lengths each |
| long_block_compression/check_memory_control.py | 36 rational positive Jacobi controls, 9 long-time diagnostics and 3 two-sector normalization controls |
| validation/check_late_pcv_geometry.py | All 2,688 original edges on four even tori; exact two-cube/four-face coverage for the late R3 adapter |

The outer replay program and its log are included. Duplicated replay script/output
copies are evidence of the executed isolation and not additional research events.
Durations and file hashes are in REPLAY.json. No new tests were invented merely to
increase the ETD count; all checks address a displayed geometric, algebraic,
representation, covariance or long-time numerical risk.

## Precision and interpretation

The exact rational and symbolic checks verify finite algebraic identities and
inequalities. The continuous SU(2)/U(1) programs use the original group integration
formulas, but their eigensolutions and quadratures are floating diagnostics. They
are not interval certificates for the original target four-dimensional spectrum.

At N=10^6, LC1 diagnostics reach an approximately 1e-10 floating Perron-root error
floor. Numerical values below that floor cannot accept finer analytic bounds. The
code retains its SVD threshold, cutoff refinement, tail formulas and clipping
records; none is silently promoted to a rigorous interval enclosure.

GC1's all-covariance conclusion comes from its analytic witness, actual moment
remainder and small-ball proof. Testing selected two-cell covariances does not
establish that supremum. Its exact moment-mixture controls are not Wilson samples.

## Incoming evidence and count

The late PCVC proof's local checksum/run statements were read but its code was not
present in commit66aee058. The later PBSD packet does contain its own frozen program
and replay reports, but this round did not rerun them. Only the six programs listed
above count as our executed cold replay. Root and siblings performed scope-limited
proof readings, with exact input refs and no external-model claim.

Four source-return chains were executed. After late BP43-1 overlap, the retained
new count is three (WA1, CG1, LC1), requested20 remains short17. The frozen child
GC ledger's provisional1 is preserved and explicitly superseded by the root
EVENT-LEDGER.json. Tests, reviews, direct corollaries and publication receive zero.
