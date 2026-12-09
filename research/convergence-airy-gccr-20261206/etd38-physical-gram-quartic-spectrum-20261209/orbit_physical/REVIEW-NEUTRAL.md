# Scoped same-model review of OP1–OP5

2026-12-09. Reviewer: concurrent `neutral_replica` task. Read OP1–OP5 in
`REPORT.md` in full, including their hypothesis and control sections.
This is a same-model mathematical review, not an external model/human
audit, checker replay, interval computation or Lean verification. It
adds zero ETD events. OP6 was not in the reviewed scope.

## Findings

No substantive mathematical defect was found in this scope.

- **OP1:** The angular Gaussian proposal has the stated normalized Haar
  density on S3. The scalar envelope is maximized at y=1. In hemisphere
  coordinates the combined normalized measure is exactly
  `pi^-2 (1-|u|²)^-1/2 du`. The cube restriction yields the displayed
  `alpha0=2/(3 sqrt(3) pi²)` after multiplication by e/4. This includes
  repeated zero eigenvalues. The empirical acceptance/log error uses
  the correct lower bound on each actual acceptance; it estimates the
  actual class scalars, rather than changing their prior masses.
- **OP2:** Integrating the two-dimensional squared projection gives
  OP2.1, and the common/arcsine factors in D_t and N_t agree. The Hermite
  monic norm and arcsine monomial norm give exactly the displayed c_L.
  Last-diagonal versus trace controls the whole generalized eigenvalue;
  it is not merely a test on the monomial source. The fixed-parity
  restriction keeps the top-degree term and the same leading constant.
- **OP3:** The coefficient expansion and relative monomial norm bound
  give `sqrt(2L+1)(exp(L²/(8t))-1)`. The neighboring diagonal ratio is
  `j²/[2(2j-1)t]`, so the trace bound is in the stated direction.
  Mehler at parameter 1/3 gives exactly
  `3^(L+1) sqrt(t)/(2 sqrt(pi)) exp(t x²)` for the reproducing kernel.
  The full-line Gaussian tail is bounded by `C exp(-t)/t`; the outside
  arcsine contribution at the chosen r is
  `sqrt(pi)/(2t^(3/2))`. The lower bound pays the subtractive
  `exp(-2t) D_0` term through the displayed u_L. The two finite-t
  inequalities therefore have the correct numerator and denominator
  orientations. For `L=o(t^(2/5))`, d_L tends to zero because its leading
  scale is L^(5/2)/t; e_L, r², L/(2t) and both exponential-tail errors
  also vanish. In particular `log u_L=o(t)`, so its exponential
  subtraction is harmless in exactly this regime. No uniform statement
  beyond that paid regime follows from this proof.
- **OP4:** The original-face derivative bounds are valid for the whole
  product even when a face contains several perturbed links or shapes.
  At the coherent exterior, each first variation is a linear functional
  of fixed imaginary A_e. Simultaneous conjugation of P,Q preserves
  both class score and each whole-source quadratic form, so its average
  is zero. The Jensen lower bound and bounded-variance log-mgf upper
  bound then give OP4.2. Passing to the reserve pays the full
  `Delta=2 B2+B1²/2`. Every exterior face, the protected spatial source
  path, and the possibly extensive B1² term are explicitly retained.
  At a perturbed exterior the exact statement is about the largest
  signed eigenvalue, as written; it does not silently identify that
  eigenvalue with the signed norm if negative eigenvalues are present.
- **OP5:** The Bessel second-moment formulas have the correct signs:
  the endpoint Gaussian uses I0+I1, the central Gaussian uses I0-I1.
  Cauchy–Schwarz bounds the cross moment for every full coupling, and
  forces the limits 1/2 and 3/8 for x and x². A coupling of the scalar
  marginals lifts by their actual conditional laws. The calculation
  preserves separate class normalizations and claims no cost-free
  replacement of the common Wilson law.

## Limits that must survive integration

The coherent exterior is an exact conditional configuration, without a
typical-occupation estimate. OP1 is a conditional simulator bound, not
a physical spectral gap. OP2/OP3's polynomial source space is not by
itself a physical-energy cutoff. OP4 pays an extensive neighborhood
cost. OP5 concerns couplings of separately normalized conditional class
laws, not the full open-center propagation law. All these limitations
are present in the reviewed text and are essential.

## Addendum: exact centered neutral source space OP6

Subsequently read `OP6-CENTERED-NEUTRAL-GRAM.md` in full. No substantive
defect found; this is another zero-count same-model review.

The exact D_t centering constraint gives the displayed basis and
`I+vv*` Gaussian Gram. The constraint cannot be implemented by simply
deleting the constant row. I independently expanded the limiting
polynomial norm and checked
`F_L=(3L-4)/(4(L-1)^3)`; at L=2 and L=4 it yields, respectively, the
constants `2 sqrt(2/pi)` and `9/sqrt(2pi)` in the reserve.

The bilinear Loewner comparison gives OP6.6. For even j the elementary
bound `mu_j>=1/sqrt(2j+1)` follows exactly by the recurrence, whose squared
comparison leaves numerator difference one. Thus every displayed moving
constraint ratio is bounded as stated. OP6.7 uses `M_L<=M_J` and retains
the amplification `1/sqrt(F_L)`. The generalized largest eigenvalue is
bounded above by the D0 trace because the Gaussian Gram is at least I;
its lower bound uses the last vector with the complete `1+B²q` cost.
These directions give precisely the two finite-t reserve inequalities.

Finally `F_L` is of order L^-2 and B² of order L. Consequently the
amplified constraint error is
`O(L^4/t+L^(5/2)/sqrt(t))`, the earlier-diagonal trace price is
`O(L^5/t²)`, and the rank-one denominator cost is `O(L^3/t²)`.
All vanish for `L=o(t^(1/5))`, together with the inherited OP3 errors.
This proves the asserted whole moving-span asymptotic in its stated
range. Conditional exact centering is still not physical Perron
orthogonality; the proof keeps that distinction explicit.
