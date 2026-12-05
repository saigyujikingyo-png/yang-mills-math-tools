# COL-48–50 — Exact variational cap, physical-time amplification, single-path score certificate

Date 2026-12-05 UTC. Fixed parent 1e6da70a373f3137089b632782c9a8cab2a059c8. Same actual ordinary finite-space Perron Wilson temporal-gauge representative and invariant physical Hilbert space as COL-21; no changed action, no assumed global Gibbs mixing or spectral gap. Use the actual unprojected stationary ground-state Markov path for local raw links and restrict its positive self-adjoint transfer to the invariant physical space, denoted P=e^(-a H). Phase/continuum/existence/full-spectrum matching and the original COL-23 integral remain separate open problems. This round attacks implementation and proof bottlenecks, not a claimed uniform mass-gap lower or worldwide novelty.

## 1. COL-48 — exact variational price replaces the previous triangle cap

Fix beta>0, actual adjacent X,Y, S=X+Y, independent standard G, U=sqrt(beta) S+G. For centered w, define h_w(U)=E[w(X)|U], F_w(s)=E_G h_w(sqrt(beta)s+G), N_w=E_S Var_G(h_w(sqrt(beta)S+G)). By COL-21/PRE-02/29/42,
    d_w=<w,(I-P)w>=||Jw-F_w||²+N_w,  N_w<=d_w/2,
    N_w=sum_(k>=1) beta^(-k)/k! E||D^k F_w(S)||².
Jw=w(X) is an isometry into the original extended pair/path Hilbert space, including any legitimate frozen outside or independent frame labels.

Let A be any fixed positive self-adjoint operator on that Hilbert space, defined by a closed nonnegative form if unbounded. Suppose F_w is in its form domain and <F_w,A F_w><=N_w for every physical w. This is an actual source form comparison, not an assumption of uniform response. Write C(A)=A(I+A)^(-1). Spectral calculus or completion of squares gives
    <g,C(A)g>=inf_(u in Dom A^(1/2)) [||g-u||²+||A^(1/2)u||²],
with minimizer u=(I+A)^(-1)g. Substituting the already available special trial u=F_w proves exactly
    0<=J* C(A) J<=I-P.                                      (48.1)
No triangle inequality loss, no division by the number of overlapping directions, no upper second-moment assumption is needed to define this comparison. To lower bound an unknown cap response by its uncapped first moment one would still need second moment information or a different valid lower witness.

Examples on the same law:
1. COL-47's actual reversible rotation generator A_rot satisfies <F_w,A_rot F_w><=c_r N_w, c_r=(e^r-1)(1+3r/(8 beta))/4. Take A=A_rot/c_r. New physical lower form J*A_rot(c_r I+A_rot)^(-1)J dominates the previous (1+c_r)^(-1) J*A_rot(I+A_rot)^(-1)J for c_r<=1. This reuses the same proxy error and the same original rotations. No change of their actual proposal law.
2. Freeze all original variables except X (in particular both actual nearest temporal neighbors). On each product of S³ central links the true local log density is beta S_sp(X)+beta X·(X_-1+X_1)+constant. Define the positive conditional diffusion by the closed form <g,A_X g>=beta^(-1) E||grad_X g||² (direct integral over the true exterior). The first Hermite term and the orthogonal tangent projection of ambient D F_w give beta^(-1)E||grad_X F_w(X+Y)||²<=N_w. This proves (48.1) for A_X. Conditional density positive smooth on each compact finite product makes this an ordinary closed weighted Sobolev form. There is no need to choose a coarse frame or assume a conditional gap.
3. Similarly on the actual adjacent pair given exterior, A_XY=(2 beta)^(-1)(grad_X,Y)^*grad_X,Y is admissible since the sum of squared two-sheet gradients is <=2||D F_w||². Freeze only the specified outside; do not change the measure or replace a marginal by a conditional.
4. On the X-only extended space let Q_e be the true single-central-link expectation fixing all remaining variables, and H_c=sum_e(I-Q_e). Each true single-link tilted S³ conditional satisfies Poincare constant <=1 (COL-42, axis/radial Brascamp--Lieb and angular S² proof). Thus <g,H_c g><=E||grad_X g||². In particular A=H_c/beta is admissible. All links can be summed in the gradient inequality without a color-count factor. H_c is a sum of projections, not a normalized scan. For one conflict color its summands commute by the true product law, but no global commutation or fast convergence is asserted. The resulting aggregate resolvent is not the complete central heatbath and does not replace stronger old single-colour certificates. One may use fixed convex combinations of admissible A in the same extended space; overlapping proxy energy cannot be paid twice.
5. For the exchange-even embedding J_+w=(w(X)+w(Y))/2, ||J_+w-F_w||²=d_w/2-N_w. This follows from exchange orthogonality and exact seam identity. Thus 2 J_+* C(A) J_+<=I-P also holds for admissible A. J_+ is not an isometry; the time-amplification proof below is stated only for the isometric J and must not be applied unchanged to sqrt(2)J_+.

## 2. COL-49 — amplify a physical lower operator before compression

For b a positive integer define f_b(t)=bt/(1+(b-1)t) on [0,1]. The scalar inequality
    1-x^b >= f_b(1-x),   0<=x<=1
follows by Bernoulli applied to (1/(1-(1-x)))^(b-1), or directly x^(b-1)(b-(b-1)x)<=1. Endpoints by continuity. For b>=2, f_b is operator monotone and concave since it is a positive multiple of I-(I+(b-1)t)^(-1). For an isometry J, inverse compression satisfies J*B^(-1)J >= (J*BJ)^(-1) for strictly positive bounded B (Schur complement or variational inverse). Thus f_b(J*C J)>=J*f_b(C)J. Combining this with (48.1), using 0<=P<=I and no commutation of P and J*C J, gives
    I-P^b >= f_b(I-P) >= f_b(J*C(A)J)
           >= J*f_b(C(A))J
            = J* bA(I+bA)^(-1) J.                          (49.1)
Inversion/Jensen is applied only to bounded positive contractions; C(A) itself is defined by functional calculus even for unbounded A. This directly amplifies the auxiliary scale at physical time b; it does not claim a Markov auxiliary scan equals the physical transfer. For any prior physical lower L<=I-P one also has I-P^b>=f_b(L); retain strongest prior valid forms. Existing Codex score-field two-frequency amplifications are related but not identical; do not claim novelty for operator monotonicity. The new input is the common exact proxy variational cap and its *extended-space* compression before time amplification.

In particular
    I-P^b >= J* A_rot(A_rot+c_r/b I)^(-1) J,
    I-P^b >= J* H_c(H_c+beta/b I)^(-1) J,
with their actual respective domains. For the rotation or heatbath sum A0=M(I-Kbar) with Kbar a genuine stationary conditional average, the resolvent (I+s A0)^(-1)=(1/(1+sM))sum_(k>=0)(sM/(1+sM))^k Kbar^k has exact geometric update representation. Here s=b/c_r or b/beta respectively. Mean auxiliary update count sM can be large, so use the dual witnesses below or separately price actual truncation. No claimed free computational acceleration.

### Fixed physical time and spectral mass calibration

For W_N=P^N W (vacuum-orthogonal true mother table), G_N=W_N*W_N, fix physical h>0, b(a) such that b a->h. The desired lower
    W_N* J* C(b A) J W_N >= rho G_N, rho>0
now has constant scale, not a-small difference. A sufficient test is a common positive fraction eta of embedded source norm in spectral band A>=tau/b:
    W_N*J*1_[tau/b,infty)(A)J W_N >= eta G_N
implies rho>=eta tau/(1+tau). Conversely a true soft sequence d_w=o(a) has <w,(I-P^b)w><=b d_w=o(1); (49.1) forces this spectral mass to vanish for every fixed tau>0. This is a diagnostic of the remaining collective slow modes, not an exclusion of them.

If the constant coarse relative Gram certificate holds, for each coefficient vector the scalar moments m_k=<Wc,P^k Wc> are log convex. The ratio m_(2N+b)/m_(2N)<=1-rho bounds all earlier b-step ratios by monotonicity of consecutive moment ratios. For k=floor(2N/b)+1, m_(kb)<=m_0(1-rho)^k (zero-norm cases are trivial). Consequently the normalized source spectral measure has mass <=exp(a E k b)(1-rho)^k on energies <=E. If aN->infty, ab->h>0 and the same-source energy spectra converge to the specified physical limit, this excludes E< -log(1-rho)/h in that cyclic spectrum. A common full-sector lower/coverage and continuum theory still required. Neither a finite positive coarse ratio nor a finite raw window implies those limits.

### Dual Galerkin witness, avoiding both inversion of the full generator and second moment

For A=D*D a closed densely defined derivative/operator, exact duality gives
    <g,C(b A)g>
     = sup_(v in Dom D*) [2 Re<g,D*v>-||D*v||²-b^(-1)||v||²].
Proof: use the completed square primal, Cauchy/Young, and take v=b D (I+b A)^(-1)g. The latter belongs to Dom D*. On the actual X-only diffusion D=beta^(-1/2)grad_X, write a smooth tangent test field V in unscaled units and take v=sqrt(beta)V. Put S_V=-div_(actual central conditional law) V. Then
    <w,(I-P^b)w> >= 2 Re E[(Jw)*S_V] - E|S_V|² -(beta/b)E|V|². (49.2)
This holds for arbitrary legitimate exterior-dependent smooth V, with the genuine conditional divergence and its integrability, without requiring a global frame choice. The full variational equality for the cap uses the full Dom D*, not a finite chosen dictionary. For a finite family, stack fields and frozen coefficients and use the corresponding Hermitian cost Gram. For central-only V, the older original two-frequency price used next is often stronger (no extra beta||V||²/b and a subtraction of original arm noise). Do not advertise (49.2) as replacing it. Rather (49.2) gives a paid broad field class and a fallback lower witness for the new cap, while the single-path identity below removes nested measurement for the central class.

## 3. COL-50 — exact one-path evaluation of the existing full-score coarse certificate

This is the main computational handoff. The earlier Codex two-frequency theorem/conditional response report at pinned 075bad7ecf1adbb38c9a92b0b8db938b8d0e5406 has the price M_b=G+(C-G)/b, b>=2, for a legitimate complete three-slice score. Its prior two-world loss requires independent conditional worlds given the full central X. In the ordinary Wilson action, *for central-only tangent fields*, the complete score has a special additive-in-two-neighbors structure. It lets the two existing sides of one true stationary physical path serve as the independent worlds, without additional conditional simulation.

### Exact local complete score and synthetic one-arm scores

Write X=X_0, A_-=X_-1, A_+=X_1. Choose a frozen smooth central tangent field V(X) (one or many columns), equivariant under spatial gauge transformations for a physical invariant scalar score. Define
    D_V(X)=-div_Haar V(X)-beta <grad S_sp(X),V(X)>,
    E_V(X,y)=beta sum_e V_e(X)·y_e,
    S_V=D_V-E_V(X,A_-)-E_V(X,A_+),
    J_V=E_V(X,A_+)-E_V(X,A_-).
Here J_V is a current, not the isometry J in sections 1–2. Every row convention below uses score/current rows. S_V is the actual weighted central divergence with both original nearest neighbors fixed, hence E[S_V | all other path variables]=0. In particular multiplying it by a distant future insertion at positive time has expectation zero; that naive estimator is unusable.

The two one-arm synthetic scores
    S^- = S_V+J_V=D_V-2E_V(X,A_-),
    S^+ = S_V-J_V=D_V-2E_V(X,A_+)
depend only on their respective side plus X. Conditional on the full X in the true two-sided stationary Markov path, its past and future are independent and identically distributed after reversal (reversibility). Hence S^-,S^+ are conditionally IID with the common mean Y_V=E[S_V|X]=-div_pi V. They are **not** complete original-path scores; do not replace physical C by either one-arm variance or by an average of auxiliary replicas in the physical theorem.

For a finite central field table let
    C=E[S_V* S_V],   G_score=E[Y_V*Y_V],   Icur=E[J_V*J_V].
Exact arm independence gives
    G_score=E[(S^-)* S^+]=Herm E[(S^-)*S^+]=C-Icur,
    C-G_score=Icur>=0.
Pointwise sample difference S* S-J*J=Herm((S^-)* S^+) may be indefinite; its expectation is PSD. This is a direct realization of the earlier Fisher identity C=G+2 E Gamma, with Icur=2 E Gamma, and does not require reconstructing single-arm conditional means. All quantities are on the same stationary original path.

For any bare centered physical row W(X) and integer N>=1, W_N=P^N W, let W_-=W(X_-N), W_+=W(X_N), G_N=E[W_N*W_N], H_N=E[Y_V*W_N]. Then
    G_N=Herm E[W_-*W_+],
    H_N=E[(S^-)*W_+]=E[J_V* W_+]
       =(1/2)E[J_V*(W_+-W_-)].                              (50.1)
The first equality for H uses the past arm and future arm conditional independence given X. The second subtracts the exact zero expectation of S_V with W_+ (N>=1); time reversal gives the last. Equivalently derivative of the original one-step kernel gives <V,grad P^N W> as the same centered current expectation. The score argument avoids differentiating the propagated source. At N=0 use the actual central W and complete S; the odd current product would give zero and is not valid then.

If using a known old-information field V=f(B(X)) V0 and V0 annihilates all read labels pointwise, the complete score is multiplied by the old weight with no extra derivative. Otherwise include the full divergence product rule, e.g. S_(V0 f)=S_(V0) f-V0 f, in all synthetic scores. Learned fields must be functions of X alone for this readout, with frozen parameters and verified smoothness/equivariance and derivative. Do not apply (50.1) to a frame that reads X_-1 or X_1 (COL-46's original frozen-outer frame) unless a separate independent conditioning argument is supplied.

### Reuse and shorten the original two-frequency proof

The earlier two-frequency price is already established in the project under its true-vacuum assumptions. It also follows directly here from the two-wall projection inequality in prior sol_fisher. On the centered physical space the additive prediction
    z(X_-1)+z(X_1), z=P(I+P²)^(-1)w,
has squared norm and its pairing with w(X) both equal 2<w,P²(I+P²)^(-1)w>. Consequently
    E Var(w(X)|X_-1,X_1) <= <w,(I-P²)(I+P²)^(-1)w>.
Complete scores are centered given these actual walls. Joint Gram positivity/Schur duality gives Y_V*[(I+P²)/(I-P²)]Y_V<=C, with the inverse interpreted as a form on the positive spectral support (truncate and pass monotonically; no prior gap needed). For integer b>=2, x^b/(1-x^b)<=(2/b)x²/(1-x²) for x in [0,1); this follows since t/(exp(t)-1) decreases for t>=0, with t proportional to -log x. Thus
    Y_V*(I-P^b)^(-1)Y_V <= M_b,
    M_b=G_score+(C-G_score)/b
       =E[S_V* S_V -(1-1/b)J_V*J_V].                        (50.2)
This is a reuse of the existing stronger central-score theorem, not a new mass theorem. No assumptions of true gap, approximate arm independence, positive individual sample costs, or lower spectral cutoff of C.

For fixed coefficient matrix R,
    W_N*(I-P^b)W_N >= B_R
    B_R=H_N*R+R*H_N-R*M_b R.
It can be optimized as H_N*M_b^dagger H_N on the valid range, but use frozen R and direct lower verification on a joint event, not plug in a noisy pseudoinverse as a proof. A common Loewner bound B_R>=rho G_N is the constant physical coarse certificate of section 2.

### Single original path implements the earlier two-world training loss

At fixed X, the paired past data (W_-,S^-) and future data (W_+,S^+) are independent and have the matching conditional means W_N and Y_V. Consequently for any frozen coefficients R (or legitimate central old label weights with the derivative rule above),
    Loss_b(R)=Herm E[(W_- - S^- R)* (W_+ - S^+ R)]
                  +(1/b) E[(J_V R)*(J_V R)]
             = E[(W_N-Y_V R)*(W_N-Y_V R)] +(1/b)R*Icur R,
    G_N-Loss_b(R)=B_R.
This is the exact single-path implementation of prior equation (15) in conditional_response/REVIEW.md, specialized to the actual additive two-arm Wilson score. The coefficient 1/b is physical, not a free training regularization. A scalar/matrix training loss sample may be negative; do not truncate it without a bias budget. For weights varying with X, use final legal weighted fields and all derivative terms, or the old-preserving case. For a fixed table, select candidates on training paths, freeze and validate the *whole* signed B_R on held-out original paths or rigorous joint intervals. If normalized Gram is ill-conditioned, choose a frozen basis and check Loewner directly; no estimated inverse needed for verification. No independence of time samples along one long path is assumed for error bars.

### Finite circle restriction and a bounded window error interface

The two-arm independence is an exact ordinary time vacuum identity, not an identity on a finite periodic heat circle. Exact finite two-state examples in check.mjs show failure of all three naive circular identities G_score=C-Icur, H_N=odd current contact, and G_N=opposite endpoint Gram, even for periods with nonoverlapping endpoints. Do not claim these raw estimates unbiased in the actual circular production measure without a vacuum error bound.

For a bounded scalar insertion F reading a contiguous window of l transitions, in the stationary ground-state representation write O_F g(x)=E_x[F g(X_l)], so |O_F g|<=||F||_infty P_full^l |g|, giving ||O_F||<=||F||_infty. If F is gauge-invariant under common spatial gauge and the temporal gauge closing projector lies outside the window, O_F commutes with the projector; its physical restriction has the same upper norm. Under the genuine normalized physical periodic trace convention,
    E_T F=Tr_phys(P^(T-l) O_F)/Tr_phys(P^T),
    E_vac F=<1,O_F 1>.
These equalities require the matching physical trace insertion (with temporal links transported over the window); do not substitute a raw unprojected trace. If the physical excited traces R_L=Tr_phys(P^L)-1 are independently bounded at L=T-l and T, then
    |E_T F-E_vac F| <= ||F||_infty (R_(T-l)+R_T)/(1+R_T).
Proof: split the vacuum and orthogonal blocks in the trace, and bound each excited diagonal pairing by ||O_F||. Same argument for matrix quadratic tests with the actual uniform directional insertion envelope. This elementary trace comparison is a safe bounded-window interface, not a guarantee that R_L is small or that the envelope is cheap relative to a tiny late Gram. Unbounded fields require their own integrability/truncation budget. Use the project's earlier physical trace matching, not an assumed mass gap to justify the new estimates. No new thermal error or late norm lower was measured this round.

## 4. Validation and unresolved gates

Final executed check.mjs: 3699 exact rational/integer controls of noncommuting positive matrices and isometric compressions, primal/dual variational values, coarse scalar and operator inequalities, positive product two-state chains with genuine additive conditionally centered complete scores and other-coordinate weights, exact two-wall variance comparison, all single-path cost/response/training identities, frozen matrix lower certificates and finite-periodic countercontrols. Finite chains are not SU(2) Wilson production. For the binary period T=5,6,8,10, lambda=1/2 and N=2 the exact vacuum H is 1/4 and G_N=1/16; raw circular values differ (see CHECKS.json). These are deliberately negative controls. The 3699 count is provenance, not a proof of the continuous analytic statements. No new production chain or actual late-state measurement, Lean, independent cold review, or private model access.

Main advance: replace the old triangle cap by an exact variational price, amplify the actual compressed form to fixed physical time, and specialize the old full-score theorem to a direct original-path signed current/readout with a single two-sided window. The remaining decisive input is a positive common lower on actual normalized late Wilson modes, after source/dictionary coverage and relative error; neither the new price nor single-path formula supplies it. In particular long-lag cross-product noise may overwhelm a small G_N even without nested simulation. Codex handoff specifies this as an independent statistical gate. Original COL-23 and continuum/coverage remain open.
