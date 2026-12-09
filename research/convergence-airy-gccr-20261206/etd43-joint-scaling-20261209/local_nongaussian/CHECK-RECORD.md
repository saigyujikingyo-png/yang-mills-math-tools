# NG execution record

Observed command, from the repository root:

```bash
python research/convergence-airy-gccr-20261206/etd43-joint-scaling-20261209/local_nongaussian/checks.py --quick
```

stdout was redirected to `checks.log`, stderr to `checks.stderr`; exit0,
stderr empty, final `ALL CHECKS PASS`. Output JSON is `checks.json`.
`python -m py_compile .../checks.py` also exited0; this syntax check adds no
mathematical event. The unchanged script is ready for root replay with the
same `--quick` switch and a distinct `--out` path.

## Executed scope

- Six exact rational chi-square moment coefficients, including the two U(1)
  controls and both SU(2) optimal fourth-order residuals.
- 8,448 original four-dimensional plaquette incidences on three tori;
  private-link counts128,288,288, each with six original faces and no face
  containing more than one private link.
- 5,950 floating Newman-envelope grid evaluations at seven degrees, including
  the origin and exponentially small endpoint scales.
- 15 continuous radial integration cases at h0,0.5,4,16,64 and n9,25,64,
  checking the actual normalization and affinity envelope.
- Six 60-decimal scalar affinity optimizations at h16,64,256, in both charts.
  The scaled geodesic losses at h256 are0.0260987654232888, approaching5/192;
  chord losses are0.00374947333922020, approaching15/4096. Finite-h differences
  are retained, not overwritten by asymptotic constants.

The exact moments and incidence checks are finite exact arithmetic.
All quadratures, optimizations and envelope grids are numerical diagnostics;
no validated interval, sample from interacting Wilson measure, external
model review, or Lean kernel execution is claimed. The uniform estimates are
analytical drafts, not extrapolations from these numerical cases.
