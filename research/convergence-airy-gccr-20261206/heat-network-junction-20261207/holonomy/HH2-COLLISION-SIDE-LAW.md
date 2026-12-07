# HH2 — Conditional collision moments preserve a handle-class scalar

Status: **PROVED-DRAFT**; rational numerical instance is
**EXACT-FINITE-CERTIFICATE**. Wilson conditional factorization and its
collision budget: **OPEN**.

## 1. Trigger, actual reading, and change from HH1

`HH2-trigger.json` was written before the new source reading. HH1's main
obstacle is that real four-dimensional shared plaquettes destroy the
independent Haar handle prior. A tiny global sup-density error is not a
useful substitute for the missing dynamics.

Read Lévy, arXiv:math/0101239v1, §5.4, theorem 5.4.1 and proposition 5.4.2
with their conditional normalizers and proof; §5.3, propositions 5.3.3 and
5.3.6 identify the extra relative conjugation variable. In particular,
gluing the two boundaries of one surface does not assert conditional
independence. Read Kumar §2 equation (2.2), and Chang–Kim–Kwak–Lee–Youn,
arXiv:2105.00709v1 §2.1, for the SU(2) tensor-product decomposition.

The return is a normalized collision criterion on a precisely stated
conditional law. It is not an assertion that a topological handle has a
free Haar variable in the actual four-dimensional system.

## 2. The one-sided Haar calculation

Keep HH1's heat normalization. Let A be Haar, and let B have any normalized
central probability law `μ` on SU(2), independent of A. Define

\[
 q_{\mu,d}:=\frac1{d^2}E_\mu|\chi_d(B)|^2\in[0,1].\tag{HH2.1}
\]

**Theorem HH2.1.** The commutator law is central and

\[
 E D_d([A,B])=q_{\mu,d}I_d.\tag{HH2.2}
\]

**Proof.** Simultaneous conjugation leaves the joint law invariant, so the
expectation is scalar. Schur averaging over A first gives
`E_A χ_d([A,B])=|χ_d(B)|²/d`. Divide its B expectation by d. The bound
`|χ_d|≤d` proves the range. □

The centrality assumption concerns B's actual **conditional** law in any
application; a fixed noncentral endpoint is not averaged away. Positive
sources that break that condition cannot be covered by this scalar proof.

Suppose a retained variable R has nonnegative unnormalized base weight
`c(R)`. Conditional on R, suppose the `g` handle pairs have exactly the
prior law

\[
 \bigotimes_{i=1}^g[dA_i\,\mu_{i,R}(dB_i)].\tag{HH2.3}
\]

This assumption is prior to inserting the heat core. The resulting
posterior handle variables are not independent. If an unnormalized side
density `w_i` is used, its integral `a_i(R)` belongs to c(R), while μ_i is
`w_i/a_i`; these scalars must not be discarded if they depend on R or on a
class. A source may be part of c(R) or of the stated private side factors;
arbitrary sources spanning several pairs break (HH2.3) unless a paid
comparison is supplied.

**Theorem HH2.2.** At each fixed R and heat time T>0,

\[
 Z_m(R)=\sum_{d\ge1}(-1)^{m(d-1)}d^2 e^{-\lambda_dT}
 \prod_{i=1}^g q_{i,R,d}.\tag{HH2.4}
\]

Set `a_d=d² exp(−λ_dT)∏q_i,d`, `O=Σodd a_d`, `E=Σeven a_d`.
Then `b_R=E/O≥0`, and `O≥a_1=1`. These are normalized class scalars,
not an absolute partition-function upper bound.

The proof multiplies the scalar matrices in (HH2.2) under (HH2.3), then
uses the heat expansion. Positivity of every a_d is a conclusion of the
collision formula, not a property of an arbitrary positive W.

## 3. A source-sensitive all-spin criterion

Assume known constants `K_i(R)≥1` satisfy, simultaneously for all d≥2,

\[
 E_{\mu_{i,R}}|\chi_d(B)|^2\le K_i(R).\tag{HH2.5}
\]

For g≥2, `s=2g−2`, theorem HH2.2 gives

\[
 b_R(T)\le e^{-3T/2}\,2^{-s}\zeta(s)
 \prod_{i=1}^g K_i(R).\tag{HH2.6}
\]

Indeed the even numerator is bounded by
`∏K_i Σeven d^(−s) exp(−λ_dT)`, while the odd denominator retains its exact
trivial term one. This is weaker than HH1 when all μ_i are Haar, but it
can use laws far from Haar in sup norm. A normalized density bound
`dμ_i/dHaar≤K_i` is sufficient, by character orthogonality, but is not
necessary: the actual character collision moments are the data.

The exterior average is exactly

\[
 b_{\mathrm{total}}=E_{\mathbb Q}b_R,
 \quad d\mathbb Q(R)=
 \frac{c(R)[Z_0(R)+Z_1(R)]\,dR}
 {\int c(R)[Z_0(R)+Z_1(R)]\,dR}.\tag{HH2.7}
\]

Thus it is enough to bound the right side of (HH2.6) in this **common
class-weighted law**, not in an untitled skeleton distribution. Correlations
through R are allowed. Conditional factorization of private handles is
still required; representing an arbitrary joint distribution as a mixture
does not force its conditional collision moments to be small.

If the actual global twist changes c or the side laws, both class-dependent
densities must be retained as in HH1.5–HH1.6. Equation (HH2.7) only applies
directly to a genuinely common c and common private side priors.

## 4. Positive finite-heat side law with an exact all-spin budget

Take `μ(dB)=H_t(B)dB`, t>0. The Clebsch–Gordan product has an elementary
character form

\[
 |\chi_d(B)|^2=\sum_{\ell=0}^{d-1}\chi_{2\ell+1}(B).
\]

Consequently

\[
 q_d(t)=\frac1{d^2}\sum_{\ell=0}^{d-1}
 (2\ell+1)e^{-2\ell(\ell+1)t}
 \le \frac{K(t)}{d^2},\quad
 K(t)=\sum_{\ell\ge0}(2\ell+1)e^{-2\ell(\ell+1)t}.\tag{HH2.8}
\]

This also holds exactly for the center-even side law
`[H_t(B)+H_t(−B)]dB/2`, because χ_d² is center-even. These side factors are
explicit positive weights, not invented independent marginal laws.

For t=1, the attached rational checker proves

\[
 e^{-4}<q_*=23/1250,\qquad
 K(1)\le K_*:=1+\frac{3q_*}{1-(5/3)q_*^2}
 =1.0552311651\ldots .\tag{HH2.9}
\]

To check the tail, the ratio between consecutive terms beginning with
ℓ=1 is at most `(5/3)q_*²`; all later ratios decrease. A positive Taylor
lower bound for e⁴ certifies the rational q_* without floating-point trust.
At g=9 this gives the all-spin, all-core-time estimate

\[
 b_R(T)\le K_*^9\,2^{-16}\zeta(16)
 <2.475456\cdot10^{-5}<1/40000.\tag{HH2.10}
\]

The ζ tail is bounded by the elementary integral test with rational
endpoints. The statement uses 18 actual handle variables and nine side
heat weights; no large-spin cutoff is being mistaken for the whole theory.

## 5. Adversarial boundary: center-even does not mean collision-small

The above criterion pinpoints why unrestricted center-even side interactions
do not suffice. As t↓0 in the center-even heat side law, `μ_t` tends to the
equal measure on `±I`; hence for each d,

\[
 q_d(t)\longrightarrow1.
\]

For fixed g and fixed T>0, bounded convergence in the original positive
integral yields

\[
 Z_{g,m}(T;t)\longrightarrow H_T((-1)^m).
\]

The independent handle count survives, but the dimension suppression
disappears because the side law has frozen all B holonomies in the center.
This is a scoped test of the new collision hypothesis. It is not a rerun
of ETD17's statement that a six-face shared link is not a two-factor
convolution. In U(1) even the unconstrained model has q=1 because every
irrep has dimension one and every commutator is trivial.

## 6. Original-law return and next obstacle

To use HH2 in the real Wilson heat augmentation one must either exhibit
(HH2.3) from an exact private integration of all surface and shared
plaquette factors, or prove an explicitly priced comparison. In
particular, integrating an extra face through a common handle typically
couples the pairs and invalidates the formula. Lévy's surface sewing
theorem does not remove this problem in four dimensions.

The progress is that the necessary side budget is now a **positive
all-representation conditional collision bound**, with its true outer
normalizer explicit. The remaining weakness is an entire Haar A arm per
handle. HH3 replaces that arm with finite positive heat and quantifies its
incomplete conjugation average. None of the conditional laws is claimed
typical at physical Wilson scales.

## Sources

- T. Lévy, *Yang-Mills Measure on Compact Surfaces*,
  arXiv:math/0101239v1, §5.3–5.4, especially propositions 5.3.3, 5.3.6,
  theorem 5.4.1 and proof of proposition 5.4.2:
  <https://arxiv.org/pdf/math/0101239v1>.
- D. Kumar, arXiv:1407.6379v1, §2, equation (2.2):
  <https://arxiv.org/pdf/1407.6379v1>.
- E. Chang et al., *Irreducibly SU(2)-Covariant Quantum Channels of Low
  Rank*, arXiv:2105.00709v1, §2.1 tensor-product decomposition:
  <https://arxiv.org/pdf/2105.00709v1>.
  Only its finite-dimensional representation decomposition is used; no
  quantum-channel capacity theorem is imported into gauge dynamics.
