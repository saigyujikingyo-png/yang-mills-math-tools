# COL-63–65 — Observed-frame inverse moments, loss-paid finite Gaussian chaos, and uniform-in-time finite label semigroup defect

2026-12-05 UTC. Parent e89fc67af0db28268a638fd0974ae68c06d0cbf4; new parallel PR #1 53b26a35da57f8c63ce85313de5b66934588c851, label-dynamics-2026-12-05. Read actual previous F381-01 and PR orbit, signed and root proofs, new blocks opening and README. The earlier Family 381 public distillation M90–95 is retained. The user's announcement that Claude Fable 5.2 will join motivates a separate independent-audit handoff, not a claim that it has been invoked or that its private results are known. No new Wilson production, uniform weak-coupling lower, independent continuous proof audit, Lean, continuum existence or mass gap. No worldwide priority claim.

## COL-63 — Direct observed three-loop inverse moments, without treating hidden and observed frames as close

Use the actual ordinary finite-volume SU(2) Wilson Perron pair X,Y, S=X+Y and observation Z_t=tS+B_t, t>0 (for physical terminal comparison t<=beta). Write z=Z_t, q=z/sqrt(t). Given S, the q_e are independent 4-dimensional standard-covariance shifted Gaussians with means sqrt(t)S_e of norm <=2sqrt(t). This statement does not assume conditional independence of the true signal links. For any quaternion field q use D_q xi=(xi_v q_e-q_e xi_u) on edges e:v->u and F_q=D_q*D_q. F_z=t F_q.

Use F381-01's three oriented, mutually edge-disjoint spatial plaquettes based at each vertex, with steps (+1,+2,-1,-2), (-2,+3,+2,-3), (-3,-1,+3,+1) on tori of side at least four. Private edges are the third, second, second steps. For arbitrary nonzero q (not assumed bounded) put r_e=|q_e|, normalized unit quaternions U_e=q_e/r_e, and H_i their loop products. Set g_i=(sum_(e in loop i) r_e^-2)^-1, L_v=sum_i g_i (I-Ad H_i)*(I-Ad H_i), lambda_v=lambda_min L_v. The deterministic telescoping and multiplicity-four proof F381.1 does not need r_e<=2:
    F_q >= (1/4) diag_v L_v >= (1/4) diag_v lambda_v I_3.
Here lambda_v is for observed q, not hidden S. Null radii have conditional probability zero.

For a 4-dimensional unit covariance Gaussian with any mean mu the probability of a ball of radius r centered at zero is <=r^4/8: use the maximum density (2pi)^-2 times its volume pi² r^4/2. Consequently E r_e^-2 <=1/sqrt(2), by splitting the integral of the inverse-square tail at 1/sqrt(8). Also E r_e²=4+|mu|²<=4(1+t). All such statements hold conditionally on S.

Given S and all radii, the directions of q_e are independent tilted Haar on S³ with linear fields of size <=2sqrt(t)r_e. As in F381.3, use the unit-sphere log density Hessian lower bound minus that field size and the Haar cap about a maximum of radius (1+field size)^-1/2. Its density relative to Haar is <=M_e=M0(1+2sqrt(t)r_e)^(3/2), M0=24 exp(1/2). For simple algebraic upper prices use (1+x)^(3/2)<=2(1+x²) for x>=0. Thus
    E[M_e|S] <= M(t)=M0[2+32t(1+t)],
    E[M_e/r_e²|S] <= J(t)=M0[sqrt(2)+8t].
For a loop i with private edge e_i, its four radii are independent given S. It follows that E[M_(e_i)/g_i|S] <= B(t)=J(t)+3 M(t)/sqrt(2). These are uniform over S and polynomial in t.

Condition on S, all twelve radii, and the other nine angles. The three private angles remain independent. For any unit imaginary xi, a Haar holonomy sends xi by adjoint action to uniform S², so Pr(|(I-Ad H)xi|²<=u)=min(1,u/4). Multiplication of private unit quaternions on the left/right by the other fixed normalized quaternions, or inversion, preserves Haar. For one fixed xi, the probability xi*L_v xi<=4u is thus <=u³ prod_i(M_i/g_i). The angular net can be chosen given the radii since K=4 sum_i g_i bounds ||L_v||. For 0<u<=1 choose epsilon=min(1,sqrt(u/K)); an epsilon-net of S² has <=16/epsilon² points by disjoint chord caps. If lambda_v<=u, a net direction has xi*L_v xi<=4u. Hence the conditional probability is <=16(u+K)u² prod_i(M_i/g_i). Integrating the independent radii across the disjoint loops yields
    Pr(lambda_v<=u|S) <= min(1,A(t) u²),
    A(t)=max(1,16[B(t)^3+12 M(t) B(t)^2]).
For u>1 the bound is trivial. The factor 12 arises from K=4 sum g_i, cancelling g_i^-1 in one loop factor. The varying net handles unbounded observed radii without an extra bad-radius event. For 0<p<2, integrate the tail:
    E[lambda_v^-p|S] <= (2/(2-p)) A(t)^(p/2).
At fixed finite volume all lambda_v>0 a.s.; this is not a uniform lower on the minimum over the volume. A(t)=O((1+t)^6). In particular
    ||lambda_v^-1||_(L^(3/2)(G|S)) <= C_obs(t)=4^(2/3) sqrt(A(t)).
This is a direct observed-frame estimate, independent of the hidden-frame inverse moments, and conditional on S rather than z. It is not lawful to multiply it by an arbitrary z-dependent source weight as if independent.

## COL-64 — Pay an actual low Gaussian-chaos part of the full Ward cost by the physical loss

For any real square-integrable gauge-invariant full-path variable U define h^U_t(z)=E[U|Z_t=z], c^U=grad_z h^U_t, T^U=Hess_z h^U_t. For the actual physical source use U=W_+=(w(X)+w(Y))/2 (swap symmetry gives the same h,c,T as w(X)). Gauge invariance of U and the actual law gives Ward identity T^U D_z=D_(c^U). At fixed cutoff h and its derivatives have Gaussian integrability by the bounded signal likelihood formula, even for U only L². Since F_z>0 a.s.,
    ||T^U V_z||_HS² = ||D_(c^U) F_z^-1/2||_HS².
Here V_z is the observed vertical orthogonal projection. We use the *linear* frame map L_z(b)=D_b F_z^-1/2 for any ambient coefficient b. For arbitrary b depending on S,z, the deterministic form in COL-63 implies
    ||L_z(b)||² <= (12/t) sum_v lambda_v(q)^-1 sum_(e incident v)|b_e|².
The factor 3 comes from the trace of the v diagonal block of D_b*D_b. All equalities are in real coordinates; complex sources follow by summing real and imaginary parts.

At fixed S=s put u_s(G)=h^U_t(ts+sqrt(t)G) and expand its genuine conditional Gaussian Hermite decomposition u_s=sum_(k>=0) u_(s,k). Define N_t(U)=E_S Var_G(u_s). By conditional independence of U and G given S,
    E Var(U|Z_t)=E|U-E_G u_S|²+N_t(U).
Thus N_t(U)<=E Var(U|Z_t)<=||U||². At the actual terminal precision beta and U=W_+, the prior exact seam identity V_+(beta)=d(w)/2 gives N_beta(W_+)<=d(w)/2. No assertion N_t(W_+)<=d/2 for earlier t.

For K>=1, define c_low^(U,K)(S,G)=t^-1/2 grad_G sum_(k=1)^K u_(S,k); c_high=c^U(Z_t)-c_low. These are a conditional noise-chaos decomposition of the actual gradient, NOT separate observation-only gradients and not claimed separately Ward invariant. The same observed map L_z is used for all parts. The Gaussian derivative energy identity gives E_G||c_low||²=(1/t)sum_(k=1)^K k||u_(S,k)||² <= K Var_G(u_S)/t. Each link component is a polynomial of total degree <=K-1 in the same independent G at fixed S. Nelson hypercontractivity yields ||c_low,e||_(L^6(G|S))²<=5^(K-1) E_G||c_low,e||². To see the polynomial version, apply the OU L²->L^6 inequality with factor 1/sqrt(5) to the inverse OU rescaling of its finitely many chaos components; orthogonality prices the inverse by 5^((K-1)/2). The vector version follows by Minkowski in L³ of the sum of component squares.

Hölder with 3/2 and 3 on the genuine conditional law therefore pays the product lambda_v^-1 |c_low,e|² without independence:
    E[||L_z(c_low)||²] <= C_K(t) N_t(U),
    C_K(t)=24 C_obs(t) K 5^(K-1)/t².                          (64.1)
Each link has two vertices. There is no volume multiplier. In particular
    E||L_z(c_low^(W_+,K))||² at t=beta <= (C_K(beta)/2)d(w).
For fixed K and beta>=1 this is O_K(beta)d, a polynomially priced part of the actual full observed vertical Ward energy. No need to approximate F_y by F_S, where y=z/t.

The exact remaining high-chaos norm is not paid. Write A=L_z(c_low), B=L_z(c_high). The true energy is E||A+B||² with its cross term. One legal upper is (1+eps)E||B||²+(1+eps^-1)E||A||². In any signed orbital cancellation comparison the factor (1+eps) on the unpaid positive term must be retained; alternatively keep the full joint Gram. Never subtract orbital drift independently on both pieces or use Gaussian chaos orthogonality after the random multiplication F_z^-1/2. The generic Gaussian countercontrol u=H_k/sqrt(k k!) has variance 1/k and gradient energy 1; small unweighted variance alone cannot uniformly bound all derivative orders. This is not claimed to be a Wilson physical source.

### Join the new finite-label loss budget on the entire positive observation interval

The parallel signed/PROOF.md at 53b26a35da57f8c63ce85313de5b66934588c851 establishes E Var(W_+|B)<=C_* d(w), C_*=3789/2, for its actual raw finite slab labels B with its exact mesh and buffer conditions. Reuse that scoped result; not a new independent proof audit. Let u_B=E[W_+|B] and let G_path be Haar averaging of the simultaneous spatial gauge action on the entire stationary path. It is an orthogonal projection on L² of that path and fixes W_+. Put U_L=G_path u_B and U_E=W_+-U_L. Then
    ||U_E||²<=||W_+-u_B||²<=C_*d(w).
Both components are now invariant, even though raw labels are not. U_L lies in the finite span of gauge-averaged label indicator functions; it need not itself be a finite-valued function of the raw labels. No false assertion that conditioning on those labels preserves gauge covariance. Both predictors use exactly the original Gaussian observation, and c=c^L+c^E. For every t>0, N_t(U_E)<=||U_E||². Thus
    E||L_z(c_low^(U_E,K))||²<= C_* C_K(t)d(w).               (64.2)
The exact decomposition of the full observed Ward vector is L_z(c^L)+L_z(c_high^E)+L_z(c_low^E). This establishes an actual physical-loss factor for a specific part of the leftover geometry. On a fixed interval t0<=t<=beta with t0>0, fixed K, its integrated coefficient is O_(K,t0)(1+beta²). This may be used as a d/V_+ forcing in the prior logarithmic remainder comparison ONLY once its required initial and damping inequalities and the full signed decomposition are established. The singular t=0 endpoint is not covered by this integral estimate. The finite label part and high-chaos residual remain unpaid; the polynomial constants here are conservative. The other thread's prior signed lemma controls different conditional feature residuals; do not double count its budget as a new independent physical energy or claim full equivalence.

## COL-65 — Exact finite label semigroup defect with a uniform number of repetitions

Re-use the actual finite observation theorem of PR 53b26a35da57f8c63ce85313de5b66934588c851, root/PROOF.md and signed/PROOF.md. On the centered gauge-invariant physical Hilbert space let 0<=P<=I, Q contraction to the finite label L² space, M=I-Q*Q, 0<=M<=C(I-P), C=C_*. Define K_j=QP^j Q* for integers j>=0, including K_0=QQ*<=I. The finite matrices are those of the genuine independent conditional label-window replicas with gauge projection in the PR, NOT overlapping raw windows or arbitrary fitted transition matrices.

For s,u>=1 the exact composition defect is
    K_(s+u)-K_s K_u = QP^s M P^u Q*.
The defect is not generally self-adjoint when s!=u. At equal lag ell it is positive and has the stronger relative price
    0<=K_(2ell)-K_ell²<= (C/ell)(K_0-K_ell)<= (C/ell)(I-K_ell).    (65.1)
Indeed x^(2ell)(1-x)<=(1-x^ell)/ell for 0<=x<=1, by summing geometric powers. More generally norm <=C sqrt(phi_s phi_u) with phi_s=max_(0<=x<=1) x^(2s)(1-x). These are checks for true joint moment tables, no independence assumption of actual times or new Markov property of labels.

### Uniform-in-m improvement, by two energy telescopes

Set B=K_ell (0<=B<=I). For m>=1,
    K_(m ell)-B^m
       = sum_(j=1)^(m-1) QP^(j ell) M P^ell Q* B^(m-1-j).
This identity is finite algebra for noncommuting matrices. Pair with f,g and use M<=C(I-P) and Cauchy-Schwarz over j. The absolute pairing is at most C times the product of square roots of
    sum_(j=1)^(m-1) <Q*f,P^(2j ell)(I-P)Q*f>,
    sum_(k=0)^(m-2) <Q* B^k g,P^(2ell)(I-P) Q* B^k g>.
The first is <=||f||²/(2ell) because sum_(j>=1) x^(2j ell)(1-x)<=1/(2ell) for x<1, and the value at x=1 is zero. The second is <=(1/ell)sum_k <B^k g,(I-B)B^k g><=||g||²/ell: use (65.1)'s scalar inequality before compression, K_0<=I, and the geometric series in the positive contraction B. Hence
    ||K_(m ell)-K_ell^m|| <= min(1,C/(sqrt(2)ell)), all m>=1.      (65.2)
The cap 1 holds since both are positive contractions. This is a uniform bound, not the error of independent repeated statistical estimation. It is independent of volume, finite label cardinality and m. No new physical mass-gap premise beyond the existing loss-paid observation. This is the new analytic improvement over summing local product defects. K_(m ell)>=B^m in Loewner order is FALSE in general for m>=3; see exact finite noncommuting countercontrol in CHECKS.json.

### Spectral compression and fixed physical time

Let E be the exact spectral projection of B on (theta,1], 0<theta<1. Then E commutes with B and
    ||K_(m ell)-E B^m E|| <= C/(sqrt(2)ell)+theta^m.
The number of retained directions is not bounded by this theorem. The projection must genuinely cover that spectral band; a few optimized test directions or a noisy diagonal threshold is not a certificate. For a finite approximate positive contraction B_hat, ||B^m-B_hat^m||<=m||B-B_hat||; pay this separate sampling/discretization amplification. Without an independent omitted-block upper, no truncated basis may be declared sufficient. A full estimated B operator norm, or exact validated spectral projection/enclosure, is required. The direct spectral-top criterion of the PR can already use shorter lags, and may be preferable; this theorem supplies an additional multi-lag consistency/controlled model reduction tool, not a general speedup.

If ell(a)->infinity and a ell(a)->0, choose m(a) so that a m(a)ell(a)->h>0. Then the exact approximation (65.2) is o(1), without requiring any lower bound on the rate of growth of ell beyond divergence. If an actual bound on B^m or a retained full norm with all errors yields K_(m ell)<=r_* I for fixed r_*<1, the prior spectral-top theorem yields the physical gap lower as stated there. Neither the finite label contraction nor the resulting collective low spectrum is established. The actual labels, window size, independent conditional replicas, thermal/Perron matching and whole-chain error are still those in PR; no new short path table measured here.

## Controls

Final executed exact rational checker: 3,034 assertions, including loss-paid noncommuting compression, uniform-in-m bound, relative defect, two scalar energy sums, two-dimensional Hermite polynomial moments, vector L^6 control in finite examples, gauge-averaging and scalar tail arithmetic. A concrete P=diag(1/10,9/10), Q=I-(1/100)11^T has det(K_3-K_1^3)=-1906108281/976562500000000<0; M<=2(I-P), so a positive-power Loewner extrapolation is not justified even under loss pricing. These are finite algebra controls, not continuous proof verification. No new Wilson production, actual r_* enclosure, weak-coupling lambda_col estimate, independent audit, Lean or mass gap. Full signed high-chaos and retained-label collective terms, window input, and continuum phase/existence/full-spectrum matching remain open.
