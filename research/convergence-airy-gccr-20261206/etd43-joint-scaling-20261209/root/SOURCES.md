# KT sources and exact reuse

Date: 2026-12-09. Each source below was actually retrieved in this task.
The imported mechanism and the new original-Wilson return are distinguished.

## KT1

Kurt Hornik and Bettina Grün, *Amos-type bounds for modified Bessel function
ratios*, Journal of Mathematical Analysis and Applications 408 (2013), 91–101.
[Primary open article](https://pmc.ncbi.nlm.nih.gov/articles/PMC4047631/).
Read the ratio definitions and section 3 on the Riccati/Amos comparison
barriers. KT1 gives its own complete comparison proof for the two barriers
it uses, including the lower barrier's differential forcing and behavior
at zero. No unproved monotonicity theorem or fixed-order expansion at
unbounded representation degree is substituted.

The new return is the complete product-energy split, keeping all degrees
and real powers `t>=1`; the article itself contains no Wilson physical
window or magnetic Perron comparison.

## KT2

- [NIST DLMF 10.40](https://dlmf.nist.gov/10.40) and
  [10.41](https://dlmf.nist.gov/10.41): read the distinction between
  fixed-order large-argument and large-order expansions. The required
  growing degree `n~sqrt(beta)` formula is derived directly from the
  integer Bessel Fourier integral in KT2 §2, with an integrable envelope
  from KT1 and an explicit `e_n>=n/16` tail when `n>beta>=2`.
- Benoît R. Kloeckner, *Effective perturbation theory for simple isolated
  eigenvalues of linear operators*,
  [arXiv:1703.09425v2](https://arxiv.org/pdf/1703.09425).
  Read the introductory implicit-function proof and Proposition 4.2 with
  its complete proof. The derivative is used only after complete
  Hilbert–Schmidt comparison has been established and only near the
  isolated simple eigenvalues of the explicit one-cell limit. This does
  not assume a uniform target-theory gap.

The continuous single-square character matrix, odd Mehler spectrum,
NR3-D exact connected-cactus tree integration, and ETD42-BW4 complete rooted
sector argument are inherited at zero event count. The new return is their
first-order *Wilson versus heat* relative comparison with the same magnetic
action, followed by the exact finite-beta joint-volume identity. Perron
calibration and the surviving `5/24` excitation coefficient are consequences
of that single event.

Late PBSD-BP43-1 at `8cc63fe8f74c416ea820a79a4489cdd03b5d3a5b` includes a
stronger weighted all-order Fourier lemma. Its first coefficient yields
exactly our `f(x)` after division by the heat multiplier; neither that
coefficient nor the shared spectral/cactus machinery is separately novel.
The two-operator relative comparison remains distinct from its one-operator
trial-preparation theorem. A separate agent read both complete reports and
recorded this distinction in [LATE-INTAKE-DEDUP.md](../local_nongaussian/LATE-INTAKE-DEDUP.md).

## Discovery and non-imports

SciSpace was used for a focused Bessel/Wilson/heat discovery question. Its
broad return included unrelated or unverified mass-gap manuscripts; none
was imported as a proof. Primary barriers, actual character integrals and
isolated-eigenvalue perturbation were read directly instead. The older
Hartman–Watson single-link mixture is already ETD17 and has zero credit
here. Any fractional-root extension belongs to the separately audited
closed-cell followup, not to KT1 or KT2.

The round [SOURCES.md](../SOURCES.md) records the current public laboratory
and community refresh. Those scope/methodology cards add zero mathematical
events and do not constitute new external-model or Lean executions.
