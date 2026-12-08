# Root check record — five unchanged programs

Fresh root execution: 2026-12-08T23:35:54.188547+00:00 to 2026-12-08T23:35:58.165565+00:00.

All five exited 0, printed PASS JSON, had empty stderr and retained their exact script hashes. Author output/timing snapshots were restored byte-for-byte; fresh root outputs are separately preserved in replay/. This is execution evidence, not a proof substitute.

| Program | Frozen SHA256 | Result |
|---|---|---|
| joint_response/checks.py | `8b312343cbacc28e763b67cd586cc2a45c42fe10e0ee4c64c61f884db28a5761` | [PASS](replay/joint_response.checks.json) |
| message_capacity/checks.py | `b3592438c440d0f7cf1a851c988cbca7f408bdc7e02f50d096dc5c85e0c19d2b` | [PASS](replay/message_capacity.checks.json) |
| physical_transfer/checks.py | `0c116f611e7c508d87df42839ceb01df674cb43d8b9e7ff0ffecc3062e49b06a` | [PASS](replay/physical_transfer.checks.json) |
| physical_transfer/pin_checks.py | `e5668efcf190d0905e312ba89c6667a756d1ddf0bcc2aad8e45cc8aa3a14ab73` | [PASS](replay/physical_pins.checks.json) |
| topological_source/checks.py | `ba4bf3825dc72be98a5c00698ae17f9d8531e07d6532c3743155613abf70f2d7` | [PASS](replay/topological_source.checks.json) |

## Scope of the executed checks

| Chain | Executed checks | Scope |
|---|---|---|
| JR | 6000 coercivity cases; 12 axial spectra with angular modes 0–3 and two quadrature resolutions; 4 exact message-formula comparisons; 16 thermal Christoffel matrices; 12 degree-growth and 12 smooth-source controls | Floating continuous conditional-law diagnostics. Only analytic proofs cover all modes and full domains. |
| MC | 196 thermal matrices, 588 full-coefficient MGF matrices, 15 tensor and 180 complex-source cases, 7590 face/color incidences, 96 rational star identities, 18 entropy mixtures, 35 concentration spectra and 8 SU2/U1 controls | Exact incidence/rational identities plus floating scalar and matrix quadrature; no global independence or Gibbs sampling. |
| PT | 355 rational Haar moments, 269 exact vertex cases, 256 character orthogonalities, 270 generated-mode closures, 15620 Bessel balancing cases, 256 cross-ratio comparisons; exact 32-state physical Z2 Schur certificate; continuous SU2 loop and polynomial controls | The finite rational certificate is a Z2 algebra control. Continuous loop calculations do not certify the target 4D Wilson spectrum. |
| PT6 | 4 exact rational positive-kernel restrictions, 41 exact character aliases, 12 continuous pin loops, 36 fractional inequalities, 9 heat-price checks, 17 optimized formulas, 27 bound-price evaluations | 70-digit mpmath calculations with analytic remainder formulas, without outward-rounded intervals. |
| TS | 51 whole-slice cochains, 3264 flux-corner checks, 48 original continuous action transformations, 160 relative chains, exhaustive small 2D face patterns, 64 rational orbits, sector/rare-state/thermal-diagonal controls | Exact F2/rational controls and separate floating original-action/transfer diagnostics. |

## Numerical limitations and repairs

JR4 truncates the scaled endpoint integration at min(2L,100); JR5 truncates each thermal radius at min(2beta,10). These finite-cutoff diagnostics have no certified quadrature or tail intervals. Their analytic proofs use the full integration domains. JR1 numerical angular truncation is not advertised as a full norm proof.

The MC initial weighted-QR implementation produced a false numerical violation from amplified tiny tails. Its preserved failure log and repair re-evaluate unweighted polynomials through R inverse before using the changed weight; no theorem or tolerance was weakened. A mistaken source theorem number was corrected to Castillo Theorem2.1 with its full proof scope. PT records invocation/syntax and large-beta underflow-reporting fixes. TS retains the exact rational rare-posterior gap when ordinary floating output rounds to one. These are disclosed in each author verification record.

PT2 was removed from the event count after locating the exact earlier theorem. PT6 is a separately recorded later obstacle/proof/return. Source refresh, all numerical cases, audits, root replay and publication add zero ETD events.

## Integrity and what was not run

Verified frozen child SHA256 manifests: {"message_capacity": 18, "physical_transfer": 28, "topological_source": 13}.

No full interacting Wilson Gibbs simulation, Lean proof, independent external-model/human review or target-lattice interval spectral certificate was performed. The earlier ETD11 probability tail was not independently audited; the new MC3 occupation estimate does not use it. Incoming midpoint/open-bridge and late signed-physical scripts were not rerun here.
