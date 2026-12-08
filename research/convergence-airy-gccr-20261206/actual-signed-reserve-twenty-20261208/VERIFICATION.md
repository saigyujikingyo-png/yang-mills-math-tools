# Executed verification and its limits

2026-12-08. All five final authored programs were executed by the coordinating agent and exited zero. The final RT6 checker was rerun separately after its two added high-beta diagnostics; the other four unchanged programs were not unnecessarily rerun. Exact final input hashes, exit codes, elapsed times and raw captured logs are in [REPLAY.json](REPLAY.json). The replay adds zero research cycles.

## Reproduce

From the repository root:

~~~bash
python research/convergence-airy-gccr-20261206/actual-signed-reserve-twenty-20261208/run_checks.py
~~~

Dependencies: Python 3, NumPy and SciPy. The recorded root replay used Python 3.12.16. Rerunning updates REPLAY.json, replay logs and the commutator checker's CHECKS.json. SHA256SUMS records the publication bytes, not future regenerated files.

## Counts separated by type

| Stream | Exact finite checks | Floating diagnostics |
|---|---|---|
| RO | 19,831 Fraction assertions; 48 strictly positive joint laws; triangle and rare-trap controls | No full Wilson sampling |
| AT | 27,418 integer/Fraction assertions; three tori; 8,448 original faces; 192 orientation-subset dissemination cases; eight 256-state posterior controls | 5,583 diagnostics; 768 negative-path width cases; nine continuous Haar partition integrals, maximum absolute Bessel disagreement 2.22e-16 |
| CR | 23,040 plaquette incidences, 96 six-face private stars and 96 loop occurrences; 240 quaternion identities, 240 word reorderings, 300 positive-mixture inequalities and 40 scalar counterexamples | 14 single-link and ten commutator Haar integrals, maximum errors 3.33e-16 and 4.44e-16; 1,200 star witnesses, 2,400 Bessel ratio tests and 12 density grids |
| RT | 1,896 rational assertions across both scripts; all 1,536 plaquette incidences of the two-link control | 72 S3 conditional-map cases; 24 radial Jacobian finite differences; six Haar-quantile integrations; 1,800 Bessel pairs; 1,600 holonomy controls; 36 full two-link map cases and eight exact-law one-dimensional Haar integrations |

Assertion counts are not counts of independent configurations, research cycles or proved infinite-parameter theorems. Several checks deliberately test different identities on the same finite law.

The RO5 reviewer separately reconstructed and exactly enumerated 81 three-state cycle configurations. Review replays are not added again to author assertion totals. The RT6 reviewer reconstructed the action, full Jacobian, strict KL inequality and the analytic high-beta limit; its independently executed six-case revision and the root's final eight-case replay are distinguished in the review.

## What is and is not certified

Finite integer/Fraction calculations certify precisely their enumerated algebra or incidence statements. Continuous Haar quadrature, floating Bessel evaluation, density grids and finite differences are numerical diagnostics with no interval enclosure. The analytic proofs supply their all-parameter claims.

No program proves corrected-label reflection positivity, the inherited ETD11 joint-tail theorem, actual mesoscopic phase occupation, a physical spectral gap or a continuum limit. No full interacting Wilson Gibbs samples, Lean kernel, interval proof or outside independent model review were run.

The concurrent ETD31 and ETD32 manuscripts contain their authors' reported checks but not the repository bytes of their conversation archives. Those checks were not replayed by this packet. The late ETD30 word-fiber packet has repository check code; it was preserved and scoped, not re-certified by this replay.
