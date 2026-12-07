# Scoped cold review of HJ1–HJ3

Reviewer: internal sibling agent `heat_holonomy_round`.
This is **not Fable**, an external human/model review, or a Lean replay.
It adds **zero ETD cycles**. Source author and reviewer are separate agent
sessions in the current parent task.

Reviewed files in the sibling `heat-junction-round` packet:

- `HJ1-SIX-TERMINAL-PROJECTOR.md`
- `HJ2-SIX-FACE-SADDLE.md`
- `HJ3-SOURCE-PRICED-GRAM-MATCH.md`
- `heat_junction_checks.py` (code and bounds inspected; this reviewer did
  not independently rerun the four expensive rational cases).

## Findings and disposition

| Item | Review conclusion |
|---|---|
| HJ1 exact six-leg invariant projector | Pass. Center marks and every retained endpoint stay in the representation trace; the source matrix is correctly not assumed to be a projector or self-adjoint. |
| HJ1 endpoint moments/cumulants | Pass with wording guard now added. The auxiliary endpoint law integrates to one. Catalan moments are 1,2,5; distinct fourth/sixth cumulants are −1 and 5 times the corresponding heat product. These are not coarse-action `log K` Fourier coefficients. |
| HJ2 Laplace exponent | Pass. `c*=π²ab/[2(a+b)]`, minimum at `θ*=bπ/(a+b)`, with both marked and unmarked clock reciprocals present. |
| HJ2 scalar prefactor | Pass. Normalized S3 heat coefficient is `A=sqrt(π/2)`; unmarked minimum contributes a 3-dimensional Gaussian while the mixed saddle has a 2-sphere of directions, giving `2(a+b)F(θ*)/t`. Checked the three n=6 constants and n=2 convolution normalization. |
| HJ2 continuous internal source | **Correction requested and observed applied.** A fixed continuous positive W preserves the leading saddle factor but in general only `1+o(1)`. Keeping `1+O(t)` requires sufficient local regularity, such as C². Sources with zeros or exponential t-dependence need separate analysis. |
| HJ3 Procrustes formula | Pass. All six labels occur in symmetric `N_w`; maximizing over O(4) gives its nuclear norm. Determinant −1 is legal for a conditional S3 integration change, not asserted to be a global gauge symmetry. |
| HJ3 exact matching criterion | Pass. Mixed-sign spans must be orthogonal; a Gram criterion for each leg separately would be insufficient. |
| HJ3 heat gradient constant | Pass under the explicitly stated round-sphere hypotheses. Hamilton's Δ heat estimate becomes `Hess log H_t ≥ −g/t` for Δ/2, yielding `π/t`; the time-shift argument gives the second constant. For the heat kernel's singular initial datum, use positive ε time shift then ε↓0. |
| HJ3 source-price and outer-law composition | Pass. `Xi_O=K0[W1∘O]/K0[W0]` is retained, zeros are handled without pointwise division, and the common exterior law is tilted by `K0+Kσ`. Exact Gram matching alone does not imply equal class scalars. |
| Exact checker tail design | Pass by inspection. Character polynomial quadrature is rational; the ratio bound for the omitted heat series and six-factor telescoping error enclose the infinite tail. All numerator lower bounds are checked before dividing. Floating Procrustes/asymptotic diagnostics remain separate. |

## Primary-source spot check

Hamilton's original publisher PDF URL returned an open error to this
reviewer, but the search tool retrieved the publisher's page 125 text,
including the full Corollary 4.4 statement and the preceding maximum
principle conclusion. It states the nonnegative sectional curvature and
parallel-Ricci assumptions and the matrix inequality with `1/(2t)` for
generator Δ. This independently supports the time normalization used in
HJ3. The author recorded a wider direct primary reading; this review does
not claim to reproduce that whole read.

Primary URL:
<https://intlpress.com/site/pub/files/_fulltext/journals/cag/1993/0001/0001/CAG-1993-0001-0001-a006.pdf#page=13>.
Retrieval reference: `turn305778368search12`.

## Remaining limits, not review failures

The aligned saddle background is admissible but has no certified
occupation probability in the actual Wilson common law. Conversely,
the favorable O(4) Gram event has no certified probability there either.
Its U(1) dimension control is honest but does not exclude the Coulomb
phase by itself. A local mark is not promoted to a global cocycle.

The HJ packet and HH packet are complementary, not already composable
without a new theorem: HJ retains a full local shared-link source scalar;
HH requires an actual conditional handle law or a paid comparison. Local
HJ matchability does not imply the HH private handle factorization or
its all-spin collision/channel budget. All physical P1/P2/P3 gates remain
OPEN.

**Disposition:** scoped internal **REVIEWED-DRAFT** after the HJ2 source
regularity repair and HJ1 normalization wording guard; no stronger
evidence label is claimed.
