# Scoped same-team review of L2, L4 and L5

Date: 2026-12-09. Reviewer: `interface_compression` delegated stream, same team/model family. **Zero ETD events.** This is not an external peer review, different-model invocation, Lean run, or audit of all inherited probability inputs.

Read in full: `source_occupation/CONTRACT.md`, L1, L2, L4 and L5. For L2's inherited positive forms, also read APO20 `source_price/SP2-ALL-FINITE-DEGREES.md` and `SP3-INTERACTING-SOURCE-PRICE.md` in full. The source_occupation stream's external primary retrievals were not independently repeated here. Exact file hashes and the supplementary Cauchy checks are recorded in [REVIEW-SOURCE-OCCUPATION.json](REVIEW-SOURCE-OCCUPATION.json).

## L2 — coupled block barrier and growing degree

No blocking defect found in the stated original spatial Wilson contract.

- Every spatial link belongs to four faces, and a face containing several moved links is counted once in `F_S` while its Lipschitz variation is bounded by the sum of its moved-link distances. The total exponent loss on radius `1/(4 beta b)` product balls is at most one. Probability Haar on the unit S3 ball is at least `8 rho^3/(3 pi^3)` in the stated radius range. This reproduces the conditional barrier constant.
- The Cauchy inverse diagonal is correct. For `n=J-ell`, `alpha=ell+1/2`, every numerator is at most `3(J+1)`, so `tr(C^-1)<=3(J+1)^2[3(J+1)]^(2J)`. Combining `U_n<=(8/3)4^J` with the shrinking-cap prefactor gives exactly the displayed `B_J`. The cap derivation itself works for J=0,1 as well, so its deliberately loose bound does not require treating their old special constants as degree-independent.
- The original conditional positive-form iteration remains valid after each Haar integration of a squared polynomial: it is an integral of squares and the conditional expectation is always taken in the original interacting block law. No integrated marginal is mistaken for a one-link heatbath.
- The spectral approximation `A_keep A^-1 f=M g_keep` retains per-link degree at most J before the magnetic factor. Its exterior coefficients may interfere arbitrarily; fixing the whole exterior and then integrating the positive inequality pays the required source law.
- With fixed b and `J~c beta/(b log beta)`, the leading exponent in `b log R` is `4c beta+o(beta)`, and the kinetic amplitude exponent is `(log 2)c^2 beta/(4b^2 log^2 beta)`. The finite formula must be retained for growing b, as the document says.

The typographical `R_{J,beta}^{,b}` was reported and corrected by root to the ordinary b-th power. No mathematical tolerance was changed.

## L4 — derivative through the full Gauss kernel

No blocking defect found.

For `x=beta(1-t)`, the normalized broader-kernel comparison gives
`|grad p_beta|/p_(beta/2)<=4 sqrt(beta) sqrt(x) exp(-x/2)`.
Its maximum is `4 sqrt(beta/e)`. Gauge changes act on the selected link by isometries, so differentiating that link before the gauge average rotates its three tangent components without introducing a derivative of the gauge variables. The triangle inequality therefore gives the stated vector-kernel domination.

The broader selected-link convolution has smaller nontrivial Peter–Weyl coefficients. Consequently the magnetic sandwich is smaller in **quadratic-form** order, and its norm is at most the actual Perron root. This is not inferred from pointwise kernel order. Applying positive kernel domination to the absolute source controls the vector norm; then `A^-1` is used only on the stated positive spectral window.

Integration by parts with `D_e=grad_e+(beta/2)grad_e V` gives the cross term `-(beta/2)Delta_e V`. Since each incident trace is linear in the quaternion and `Delta_e V<=12`, the torque constant is exactly `[64/(e theta^2)+24]/beta`. The strong-field split in L4.4 follows from `(a-b)(a+b)=a^2-b^2` with `a=|W_e|`, `b=u_e dot W_e`, and from `r_e<=8 beta` on the negative-alignment part. The remaining weak-field occupation is correctly left open.

## L5 — adaptive finite motion and absence of a Jacobian

No blocking defect found.

The comparison is between kernel rows at `U` and `Phi(U)`. No change of integration variables is made; the original norm variable remains U. Therefore an adaptive measurable map need not be Haar preserving, injective, or differentiable in U. Low spectral vectors have their canonical smooth representatives, so arbitrary L2 version ambiguities are absent. Gauge equivariance is required only for interpreting the output as a physical source.

The multiplier `M(U)/M(Phi(U))` exactly cancels the moved output magnetic half factor. The kernel ratio uses the maximum of a quaternion linear functional, and `z(alpha beta)/z(beta)<=alpha^(-3/2)` follows with the stated normalization. Full Gauss averaging preserves each shift angle.

For the modulus, the differentiated edge costs `4 sqrt(beta/e) 2^(3/2) exp(beta rho_e^2/4)` and each remaining moved edge costs `8 exp(beta rho_j^2/6)`. Multiplying and summing velocities gives exactly `8^b sqrt(2/e) sqrt(beta) sum rho_e exp[(beta/4)sum rho_e^2]`. The interpolation differentiates in its scalar time parameter, not in the adaptive frame. Restoring the bare pullback requires the displayed magnetic action price; the text does not suppress it.

## Supplementary execution

The exact Cauchy diagonal identities, trace bound and `U_n` bound were checked for every `0<=ell<=J<=12`: 637 rational assertions passed. This bounded calculation supports the constant algebra; the all-degree argument above is the proof. The main source_occupation program was not counted as rerun by this reviewer. Later edits to hashed files require their own scoped comparison.
