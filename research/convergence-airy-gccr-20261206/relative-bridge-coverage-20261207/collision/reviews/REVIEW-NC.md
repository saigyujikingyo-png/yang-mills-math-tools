# Scoped cold review of NC1–NC3

Reviewer task: `/root/relative_collision_round`; author task: `/root/noncentral_handle_round`.
Date: 2026-12-07. This is a **separate same-team task review**, not Fable, Neon, an external mathematical referee, or a Lean replay. It adds **zero ETD cycles**.

## Verdict

**PASS within the displayed finite/conditional scope.** No mathematical repair was required. All actual four-dimensional fresh-arm, source-support, heat-time and ambient-cocycle realization inputs remain **OPEN**. The public-source reading claims were checked as the author's stated scope, not independently re-proved in this review.

The exact reviewed files and SHA256 hashes are in `NC-INDEPENDENT.json`. The author's checker was replayed with identical JSON output and 415 exact assertions. An independently written closed-path dynamic program, which charges the first-edge probability and then the closing vertex explicitly, reproduces the cyclic 100-handle covering sum and its rational target. This is separate from simply rerunning the matrix-power implementation.

## NC1 — PASS

- Haar averaging one commutator arm yields `conj(chi_d(A))D_d(A)/d` or `chi_d(B)D_d(B)^*/d`. The two linear residuals have operator norm at most epsilon/d by character orthogonality, and the bilinear residual has norm at most epsilon_A epsilon_B by unitarity and L1<=L2. This proves the **entire matrix** bound; it does not infer scalarity from a trace estimate.
- Center symmetrization of each arm is legal because a commutator is invariant under either independent central sign. For translated heat arms, the even-part squared L2 residual is exactly the integer-spin sum in NC1.3; translations preserve its norm without a centrality hypothesis.
- The infinite-tail certificates are valid. In the integer-spin sum, after l=2 the successive ratio is bounded by `(49/25)q^3`, q=1/2980; it is below one. In H_(1/16)(I), after d=25 the successive ratio is bounded by `(26/25)^2 exp(-51/32)<1`. The reciprocal positive Taylor polynomials are upper bounds on the negative exponentials. No finite spin truncation is silently used.
- For nonscalar independent handle matrices, `a_d=tr(prod M_i)` may have either sign. The denominator `2(1-O_T)` is therefore necessary and correctly retained. Replacing it by2 would be false in this generality. The conservative thirteen-handle bound uses `83 rho^13/(1-83 rho^13)` consistently.
- The fundamental cubature is exact for its displayed polynomial densities. A commutator entry has degree2 per arm; multiplication by a quadratic density raises this to degree4. The 24-cell has the required even moments, with odd moments vanishing by sign symmetry. The arm residual squared L2 norm for c=1/2 is1/24<1/16, so the conservative epsilon=1/4 in that numerical/algebraic control is legitimate. The displayed nonscalar coefficient does not rely on floating quadrature.

## NC2 — PASS

- In the reset construction `P_i=P_(i-1) C_i=Z_i` exactly. Conditional means are heat scalars times the past inverse representation, so their small norms cannot be multiplied through the tower rule. Their direction compensates the preceding product. This is a genuine smooth positive joint SU(2) counterexample to the proposed composition rule.
- The measurable commutator lift is correct: a perpendicular pi rotation conjugates the chosen B to B^{-1}, hence `[A,B]=B^{-2}=C`. The note explicitly says this lift does not have the independent heat-arm hypotheses of NC1.
- The repaired convolution condition requires **joint**, not marginal, product-coordinate smoothing. After conditioning on every latent center, all fresh arm noises are independent, while every inter-handle transporter is fixed. Full matrix multiplication and unitary operator bounds then apply. An internal source depending on those noises cannot be moved into the latent measure for free.
- The positive common latent mass and original exterior class masses remain in the displayed conditional and outer laws. The exceptional-event average is with weights K0+K1; an independently normalized exterior law would not be equivalent.

## NC3 — PASS

- The expansion `w_e=a_e+(w_e-a_e)` exactly preserves the original side-weighted prior and its normalizer z_W. It is not a replacement by independent activated interactions.
- Conditional on R, the activation vector N, and **all covered handle variables**, each active factor depends only on those fixed variables and every inactive factor is constant. Consequently only the untouched fresh priors factorize. The changed posterior of the covered variables is retained. Conditioning on N alone would not suffice for that factorization.
- The Bernoulli envelope is valid because, given the original variables, independent uniforms realize each activation with threshold `1-a_e/w_e<=1-a_e/M_e`. The bounding activations are independent with fixed thresholds at the specified R. The function `prod_(uncovered) rho_i` increases under coverage, since rho_i<=1. This is the correct monotonicity direction.
- The class core is inserted after this exact side-prior estimate. Its signed representation coefficients require the same `1-O_T` denominator, and both c(R) and z_W(R) survive into the global common law. Class-dependent side factors or transporters involving untouched fresh noises are outside the free adapter.
- The binary cyclic transfer matrix correctly charges each edge probability once and assigns rho precisely at vertices whose two incident edges are inactive. The independent cyclic dynamic program verifies its value at g=100. The asymptotic `1-lambda_+=(1-rho)q^2+O(q^3)` as q=1-p tends to zero is correct and exposes, rather than hides, the bare `exp(4 beta)` cost.

## Wording clarifications requested

Two non-substantive clarifications were sent to the author and **applied before the final hash record**: display all inter-handle G_i in the NC3.4/core word rather than leave them inside an ambiguous ellipsis; and make the final reference to conditional matrix estimates explicitly mean conditioning on R,N and all covered variables, not the chronological condition refuted by NC2. The final hash record identifies this clarified version.

## What remains unreviewed or open

No actual four-dimensional Wilson block has been shown to possess these order-one fresh arm times, this joint latent smoothing, a 13- or100-handle word with the desired global twist, or a sparse affordable side-factor support graph. The finite conditional estimates do not prove a continuum gap, infinite-volume class balance, or coverage of arbitrary original sources. No production Monte Carlo, unavailable author archive, upstream formal kernel, or outside model session was used in this review.
