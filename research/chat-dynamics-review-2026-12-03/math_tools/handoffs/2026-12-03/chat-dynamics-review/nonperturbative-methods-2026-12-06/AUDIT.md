# Audit and reproduction scope

## Fixed inputs

- Other Chat branch: 2cf0bc228cd628e93e958390f31fe7f0933288a5, COL-96–98 and M142–151; earlier COL-84, F381-01, COL-90–95 context preserved.
- Fable branch: 48393aafdebbae4129d10977f346071c5cd41b6d, COL-87–98 audit and handoff. Its latest PR comment was 7454598969.
- Original high-field bound: our branch 128b02f6eb548897ac61da12434bedba21ef8d37.
- OpenAI public main: 231fff3d84657fd4e36282e32c099d048bbe6b68. Anthropic public main: 6bb031d7ecd6f25331359cd20e5d4333f389da9b.
- These heads and absence of a later handoff were rechecked at approximately 10:09 UTC on 2026-12-06. Branches were listed through the API because the connector rejected percent-encoded slash branch URLs. No access-control change was attempted.

All 32 input files were checked against their original Git blob IDs. Their exact final-newline status is preserved. The input ledger records bytes and source pins. Source manuscripts were read in the windows enumerated in source_review/SOURCES.json; that is not a full audit of each long paper.

## Mathematical review

The root read and rederived the main boundary-transfer and nonlinear formulas. Two gpt-6.2-sol agents at ultra reasoning independently handled the public-paper/method review and Fable second reading. The all-plane private-edge coloring, source smoothing, local-center distance and wall-cost arguments were independently cold-checked.

The all-plane result uses the analytic COL-84 local tube bound as a stated prior input. Its conditional-law proof and extension to uncentered sources are explained in root/NONLINEAR-CENTER.md. The current scripts do not certify that continuous integral proof. Alignment mismatch, center effective dynamics, full retained density comparison and the continuum/volume spectral gap remain unpaid.

The following are checked finite statements or scope clarifications, not advertised discoveries of a physical mass:

- positive-semidefinite Markov bridge identities and a rare-event obstruction to balanced-only tests;
- normalized row chi-square, TV and affinity constants;
- J2 critical and subcritical clock cases, plus a bounded Gaussian-channel interior peak;
- actual quaternion holonomy comparisons, twisted Cartan controls and original mixed-face algebra;
- compression iteration leakage and the special improvement for a positive self-adjoint operator;
- actual periodic spatial-plaquette geometry for a complete spatial slice.

## Executed suites

| Script | What actually ran |
|---|---|
| root/check.py | 54 rational unit quaternions, 8,748 transported edge cases, 606 smoothing cases, 1,089 TV budget cases |
| root/check_geometry.py | Five integer periodic geometries, including odd z cycles; 179,424 color/plaquette incidence cases and 1,304 private-loop ownership cases |
| audit/check_second_reading.py | 81 exact event-bridge cases, 303 exact likelihood distributions, 3 equality cases; separate one-dimensional floating quadrature for the interior-peak control |
| source_review/check.py | 9,374 exact finite assertions in the stored categories |
| source_review/check-f381-sweep-leakage.py | 625 rational contraction matrices; 25,785 exact check groups |
| inputs/latest/check.mjs | Fixed upstream COL-96–98 script: 2,546 exact assertions, including 24 soft-witness cases |
| inputs/clock/check.mjs | Fixed upstream COL-93–95 script: 22,277 finite algebra/geometry assertions |
| inputs/clock/check-soft.mjs | Fixed upstream soft-clock script: 410 exact finite assertions |

The anchor scripts archived in inputs/anchor are context and were not rerun this round. The complete six-script Fable production/calibration suite was not rerun; the second reading and finite controls above are independent and narrower. No new Wilson chain, posterior field sampling, Lean, Comparator or full-paper formal verification was run.

CHECK-RUNS.json saves stdout and its SHA-256 for each executed suite. The top-level runner checks those outputs and the original input Git blobs. The Gaussian quadrature is ordinary floating computation, not an interval certificate. Its analytic asymptotics are proved separately in the audit note.

## Publication boundary

This handoff is added only to our existing research branch and PR #1. No merge to main, change to another research branch, controller wake-up, or production dispatch is part of the handoff. The user's standing authorization covers posting the completed research and its concrete collaboration reply.
