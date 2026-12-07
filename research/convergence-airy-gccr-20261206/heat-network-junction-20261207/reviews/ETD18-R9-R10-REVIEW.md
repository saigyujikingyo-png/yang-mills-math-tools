# Scoped independent internal cold review: ETD18 R9–R10

2026-12-07. Reviewer `/root/heat_source_round`. Incoming repository head `346b0158220f15e48ed8246cf59df50ad5aeee96`; manuscript baseline `7de8affd7c2d737a21c5365babd26f9e0e21b5d0`. Artifact: `research/convergence-airy-gccr-20261206/ETD18-CORRELATED-HEAT-TOPOLOGY.md`, R9–R10 and the displayed common conventions. The exact read hash is in `REVIEW-ETD18-R9-R10-CHECKS.json`.

**Verdict: PASS in the displayed conditional finite-law scope. I found no mandatory algebraic correction to R9 or R10.** Three implementation/wording guards below should be explicit in integration. This review adds **zero ETD cycles**, makes no fresh literature search, and is not an external Fable review. The author's `/mnt/data` ZIP was unavailable to this review and was neither accessed nor replayed. Our small independent checker is separately identified. Root's separate R8 density-prefactor correction is outside this verdict.

## 1. R9 actual positive carrier and source law

The carrier construction is correct. At fixed U, residual target y_p=R_p U_p^-1 gives

    H_t(z_p y_p^-1)=H_t(z_p U_p R_p^-1),

and integrating R_p yields f_beta^G(z_p U_p). Original plaquette holonomies have not been declared independent. Their complete correlation sits in the pushforward of the same Haar-link/source integral. The scalar Z4(beta)^P and any common deficit-action constant must use one convention; the manuscript states this correctly.

For a center link change sigma, all affected face holonomies acquire the coboundary delta_1 sigma, and the target translates by the same central sign. Thus full D invariance of nu really does follow if the originally specified W is invariant under those link changes. This is much stronger than ordinary gauge invariance, global center neutrality, or neutral total electric charge. It holds for W=1 and suitable adjoint/center-blind sources; it does not cover an arbitrary fundamental Wilson-loop or endpoint source.

With W independent of temporal labels, P_B performs the actual normalized temporal sum after the D symmetry, and Q±=P_B(I±C_t)/2 are commuting orthogonal projections. The plus projection is positive on measures; the minus projection is signed. The ratio of their point values is exactly the neutral two-sector mass imbalance. The separate positive carrier sum for label-dependent sources is a legitimate repair, provided each source and its original class weight is included. One cannot apply the simple temporal projector to a fixed label-independent surrogate source. The paper explicitly prohibits this substitution.

Our HS1 corrected local source family is not automatically an R9 source: a corrected source can depend on the target background, whereas R9 presently takes a mark-independent W. It can be used only through an actual source-compatible seam relocation or an explicitly matched translated-source construction. There is no contradiction with HS1 or the inherited raw-source obstruction.

## 2. R9 sharp auxiliary area spectrum

On a product irrep, center parity is epsilon_p=(d_p-1) mod 2. D invariance is exactly the closed-chain condition partial_2 epsilon=0. The temporal average imposes its three stated zero pairings. A target-odd closed epsilon pairs oddly with every homologous 23 stack. The N2 N3 stacks are disjoint, so at least that many coordinates have even d and Casimir at least 3.

The lower witness is valid: place d=2 on the entire 23 plane at fixed x0,x1, and d=1 elsewhere. Its mod-2 boundary is zero, all temporal pairings vanish, and it meets each stack once. Therefore the norm is exactly exp[-3 N2 N3 s/2], rather than merely bounded above by it. No gauge-invariant or dynamically occupied representation is inferred from this target-space witness.

The original four-dimensional geometry and auxiliary target space remain distinct. The same topological spectral mechanism has an Abelian version. Its existence cannot be used as evidence of non-Abelian confinement.

Independent checks verify both elementary stack coboundaries and the witness on three nonidentical four-tori. These checks reconstruct the displayed finite algebra; they do not replay the author's reported 88/44 checks.

## 3. R10 collision numerator and denominator

The signed measure inequalities |xi_-|<=xi_+ and |nu_-|<=nu_+ are correct, because the signed projections are differences of positive central averages. Positive heat smoothing preserves their domination. Semigroup self-adjointness, projection idempotence and commutation give the exact pairings at u+s+v=t0. Applying the R9 gap only to the Q_- factor yields

    |b^G| <= exp(-3Ks/2)
       ||H_u xi_+||_2 ||H_v nu_+||_2 / (H_t0 nu_+)(1).

The displayed denominator is the actual same-source even-sector mass, not an auxiliary normalized reference. B>=1 follows by Cauchy–Schwarz and the L2 contraction of H_s. The collision norm formula follows from the central symmetric semigroup and has the correct time 2v. Scaling the entire nu by a constant cancels in B, but a retained-background-dependent reweighting generally does not.

The prefix comparison has the correct **one-half**, with no missing factor two: if both sector masses are retained between c and 1, their log-ratio changes by at most -log c; b=tanh(log(Z0/Z1)/2) is one-half-Lipschitz in that log ratio.

**Budget clarification:** to certify a specified original-Wilson target |b|<=b_target, the displayed condition for b^G must leave room for the prefix error. A sufficient explicit acceptance test is

    exp(log B-3Ks/2) + [-P' log(1-delta_beta)]/2 <= b_target.

Merely checking the first term <=b_target certifies the truncated value at that threshold, with the displayed additive error for the original value. The manuscript provides the error immediately beforehand; integration should carry this slack rather than suppress it.

## 4. Selective stacks: valid, with the support convention made explicit

The correct relocation requirement is

    delta_1 sigma = t_i+t_j,
    supp(delta_1 sigma) subset S,
    W(U^sigma)=W(U),

with every untouched factor retained. The **links carrying sigma need not themselves lie on the selected faces S**: they normally run through the intervening region. Therefore a local source outside S can still be changed by the relocation. “Supported within S” should mean the induced face coboundary, not link support, unless a stronger link-support construction is supplied.

Under that requirement, the unselected Wilson factors are unchanged, and the positive reduced target carrier is invariant under every pair of stack flips. All even allocations then have the same value, and all odd allocations have the target value. This proves the claimed Q± ratio. Ordinary full-link-center invariance of W is sufficient; a weaker source must be checked against the actual relocation links, not just against its geometric intersection with S.

The total-parity projector indeed means that the character of **each** individual stack flip is -1. One even-d coordinate per stack gives the exact spectral minimum. The evaluation-side norm is

    product_j ([H_(2u)(I)^(M_j)+H_(2u)(-I)^(M_j)]/2),

with one division by 2 for each stack. The text explicitly says this; no normalization error is present. For nonuniform times, the exact minimum is (3/2) sum_j min_(p in stack j) s_p, provided all facewise u_p+v_p+s_p=t0 and smoothing assumptions are retained.

An independent finite positive-carrier check shows why the symmetry guard cannot be relaxed: for two central coordinates with weights (4,1,1,1) and positive test kernel values H(I)=7,H(-I)=2, the raw two-sector imbalance is 35/117, whereas the total-parity projected ratio is 25/189. They differ because pair-flip invariance fails. This is an algebraic source-guard control, not a purported Wilson or HW sample.

## 5. Adverse carrier and its collision asymptotics

For nu uniform over even central allocations, Q+nu=xi+ and Q-nu=xi-. Summing allocations gives exactly

    b_t=[(H_t(I)-H_t(-I))/(H_t(I)+H_t(-I))]^K.

Both Poisson derivative signs are correct:

    H_t(-I)=exp(t/2) S''(pi)/2,
    H_t(I)=-exp(t/2) S''(0)/2.

The Gaussian-image bound t^(-5/2) exp[-pi^2/(2t)] is valid for t<=1, and H_t(I)>=1 follows directly from its positive diagonal character series. At t=1/(16 beta), the antipodal exponent is 8 pi^2 beta, giving (88/3) log(1/a) under the stated tuning. It dominates the K~a^-2 multiplicity, so b_t tends to 1.

The diagonal asymptotic H_t(I)~sqrt(pi/2)t^(-3/2) has the correct unit-S3/probability-Haar normalization. With u=v=s=t/3, the exact B is [h_e(2t/3)/h_e(t)]^K. Its log per K tends to (3/2)log(3/2), while the spectral gain per K is t/2. This is a sound counterexample to a blanket positive-carrier/auxiliary-gap inference. It is not a carrier proved to arise from the original Wilson residual law, and the text states that boundary.

## 6. Safe adapters to our source/positive-reference work

These are direct integrations of the reviewed inequality, not new ETD events.

**Positive reference sandwich.** If the *same-source* actual carrier satisfies c nu_ref<=nu<=C nu_ref as positive measures, for fixed c,C>0 and the same target maps/projectors, then positivity gives

    B(nu) <= (C/c) B(nu_ref).

A pointwise original-weight sandwich can be pushed forward to produce this premise, provided source, labels and target map are identical. A normalization-only, sign-indefinite, or independent-Haar reference does not supply it. This is the legal entrance for an HH-style positive reference.

**Retained-variable mixture.** If nu=int nu_R m(dR) with the original positive mixture and fixed target space/projectors, Minkowski gives

    B(nu) <= int B(nu_R) D_R m(dR) / int D_R m(dR),
    D_R=(H_t0 Q+nu_R)(1).

This preserves the actual even mass exactly, matching HS2's source-weighted interface. It does not make that weight independent. A conditional B(nu_R) is only a collision budget unless the conditional source/relocation symmetries separately justify interpreting its Q± ratio as the original conditional class bias. If the choice of stacks or target map depends on R, the decomposition needs a fresh explicit accounting; the displayed fixed-projector mixture cannot simply be reused.

## Remaining gate

R9–R10 deliver a genuine finite positive target representation, exact auxiliary spectral information and a correctly normalized sufficient budget. What remains is an actual Wilson/source bound on the relative collision quantity, or an alternative relative estimate that retains the same class scalar. HS1 source covariance, HS2 even-potential buffer control and HS3 odd-field/Perron obstruction specify usable and unusable source entrances. No physical P1/P2/P3 gate is closed by this review.
