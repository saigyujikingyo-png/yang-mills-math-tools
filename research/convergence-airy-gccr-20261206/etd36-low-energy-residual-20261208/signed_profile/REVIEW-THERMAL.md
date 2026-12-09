# Same-model cold review: root TC3 and TC4

Reviewer task:signed_profile36. Reviewed complete local files
../thermal_compression/TC3-ACTUAL-THERMAL-FEATURES.md and
../thermal_compression/TC4-DETERMINISTIC-TWO-TIME-RESIDUAL.md on
2026-12-09UTC. This is an internal same-model review, not external
independent model, human peer review or Lean verification. Count0.

No blocking defect was found in the displayed argument.

* The feature norm follows from A^m A^m=A^N with N=2m; the Perron
  scalar cancels exactly in the normalized section. Its covariance
  under the true diagonal law is A^N/Tr A^N.
* Center averaging eliminates character cross blocks; the full nonzero
  spectrum is the union of all eight finite Gram spectra. The neutral
  second eigenvalue is included, so odd-sector information is not being
  promoted to a full physical gap.
* In the deterministic Hilbert--Schmidt residual, the mixed trace is
  A^(2N)(x,x)/(Tr A^N A^N(x,x)). The factor follows from three-factor
  composition A^m A^N A^m. The kernel of averaged rank-one features has
  factor1/8, because the double center average reduces to one relative
  group element.
* No independence premise is required after a rigorous deterministic
  enclosure of the exact discrepancy. The independent sampling premise
  remains only in TC3's separate discovery/probability statement.
* Sectorwise min--max with a neutral Perron lower bound gives the stated
  (v+epsilon)/(ell-epsilon). Hilbert--Schmidt norm controls the complete
  omitted operator, including infinite representation tails.
* Entrywise error zeta sqrt(w_iw_j) gives operator error<=zeta by
  Cauchy--Schwarz. A positive-kernel relative interval gives normalized
  overlap error<=kappa^(-1)-1 as stated. Approximate blocks require
  Hermitian spectral enclosures; pointwise positivity alone is not PSD.

The crucial guards are already explicit: the residual enclosure must
cover the TRUE squared-Gram term and actual traces/diagonals; a negative
upper residual is inconsistent and cannot be clipped; deterministic
weights do not make unvalidated Monte Carlo input exact. The actual
four-dimensional kernel/trace evaluation and uniform physical margin
remain open. This review does not certify those absent inputs.
