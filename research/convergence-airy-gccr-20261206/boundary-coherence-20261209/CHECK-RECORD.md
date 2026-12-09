# Executed checks and frozen replay

All five scientific programs were copied unchanged into new directories and
executed by run_replays.py. The final aggregate exited0, every scientific
subprocess exited0, and every stderr was empty. Source SHA256 hashes and exact
commands are in REPLAY.json. The initial wrapper-label failure, separate from
the scientific checks, is retained under replay_attempt1.

## Evidence by scope

| Program | Executed content | Interpretation |
|---|---|---|
| root/checks.py | 2 exact Fraction full-continuous-spectrum accepts; 246 Bessel intervals,8242 core matrix entries plus analytic infinite tail; 4 separate floating beta controls;576 fusion comparisons | Exact beta16/64 square acceptance uses integer/rational arithmetic only; eigenvalue diagnostics are not acceptance |
| root/check_schmidt.py |24 continuous-Haar reduced-kernel quadratures,14400 nodes each;5 SU2/U1 rank/entropy scales | Floating checks of independent Haar integration and exact analytic spectrum; no interval entropy/rank certificate |
| dressed_trial/checks.py --full |64 original strip graphs/320 integer geometry assertions;1000 quaternion controls;6 continuous-SU2 full finite-space spectral/deflation cases up to9455 states; global Gaussian range checks through65536 cells | Original geometry plus floating compressed-exponential diagnostics; complete analytic cold tails remain a separate proof |
| ir_obstruction/checks.py |17408 original torus incidences;4293 Fraction Fourier assertions;288 exact rank assertions;32 Gauss partial traces;96 continuous-square cross-window checks;64 exact Gaussian determinants;255 Gaussian controls | Labels distinguish exact algebra, synthetic PSD tests and continuous floating models; no Gibbs samples |
| source_variance/check_source_variance.py |40 exact source determinant identities;40 orientation controls;1364 angular-label enumerations;40 rational intertwiners;6 continuous bridge integrals;5 beta values with2 spectral refinements each;80 abstract matching controls | Exact finite algebra supports the all-label proof; actual rooted Wilson spectra are floating, not interval certificates |

Do not add these heterogeneous assertion counts and call them independent
proofs or samples. They validate the specifically stated mechanisms and
normalizations. Research event count remains10, not the number of assertions.

## Replay comparison details

- Complete BC1 rational/floating result and the IR result matched their
  frozen JSON files byte for byte. Every exact rational numerator,
  denominator and strict margin matched exactly.
- The SV result matched after excluding only its elapsed-time field.
- The Schmidt quadrature maximum error differed by7.77e-17; one DT finite
  deflation diagnostic differed by1.39e-17. Every other scientific field
  agreed. See FLOATING-REPLAY-DIFFERENCES.json. The declared comparison
  thresholds are relative1e-9 and absolute1e-10 for floating fields only.
- All exact nonfloating fields and all copied source bytes are identical.
  No tolerance is applied to rational certificate decisions.

Frozen source outputs remain in their stream folders; fresh outputs and
stdout/stderr are in replay_logs. Run times vary and are not a mathematical
claim. Environment versions are recorded by the scripts and provenance.

## Limits

No independent outside-model audit, Lean run, four-dimensional Gibbs
simulation, periodic all-electric-sector interval spectrum, or physical
continuum mass-gap certificate is supplied. The high-beta phase-flipped
Rayleigh floating values at the roundoff floor are not used to assert an
exponential rate or strict positivity. SV's tiny negative reconstructed tail
values are recorded as floating cancellation, not a failure of the actual
positive Perron theorem. No relevant original interaction was removed from
the graph models as defined in their proof cards.
