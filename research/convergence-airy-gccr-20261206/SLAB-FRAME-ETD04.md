# ETD-04 / SLAB-FRAME: collective signed SO(4) transport, symmetric exchange, and rank-safe rounding

2026-12-06. Research proof draft, following integrated checkpoint d4aadd54d167b807e640f33cc89cb8f9bacc9f52, CB4-AFFINE-BLOCK-PAIR.md, PAIRED-WEYL-SEAMS.md, HARMONIC-RG-DISTILLATION.md and event-rg-20261206. Target: control actual relative magnetic twist weights without requiring each frozen microscopic block to have a small absolute oscillation. No continuum RG entry, physical mass gap, new independent external model session or Lean proof.

## 0. ETD ticket: collective frame compatibility

Failure: one-link STAR and finite disk barriers prohibit uniform high-beta smallness of all raw local center activities. Pair reflections preserve strong fields but cannot be multiplied without accounting for all shared holonomies. This ticket uses exact Haar conditional integration, LS/ROT cancellation before absolute bounds, signed covariant Laplacian and polar rounding. Public-source navigation updated in repository-root RESEARCH-SOURCES.md, including Google DeepMind's Aletheia released prompts/outputs, AlphaEvolve search/verification methodology, OpenAI mathematical source collections, Anthropic formal-math and community indexes. Additional classical method references: Bandeira–Singer–Spielman, A Cheeger Inequality for the Graph Connection Laplacian, arXiv:1204.3873 / DOI 10.1137/120875338; polar factor perturbation literature, e.g. Li–Sun DOI 10.1137/S0895479801394623. These are sources of mechanisms, not claims about the original Wilson law. The relevant finite inequalities are proved directly below.

## 1. SF1: exact reoriented Wilson slab

Take a 4D periodic rectangular lattice with periods N_i>=2, independent positive links (also at length 2). Private links are ALL direction-2 positive links based at x2=N2-1. Freeze every other actual SU2 link and all original temporal twist bits k. Each affected plaquette has exactly two private direction-2 links, and each private link is incident on the six affected faces. There are 3 V_s affected plaquettes, V_s=N0 N1 N3. Every m23 twist plaquette belongs to this slab; no other face depends on m23. Static k2 signs on 02 faces may occur inside the slab; absorb them into the actual bond transport. Other k and face terms belong to the frozen exterior weight. No gauge fixing is required.

For an oriented transverse positive edge e=(x,y=x+j), j=0,1,3, let u_x=U2(x), u_y=U2(y); B_e=U_j(x), A_e=U_j(x+2). Write R_e(v)=eta_e B_e v A_e^-1, eta_e the fixed temporal twist sign. By cyclic invariance and taking inverse where the plaquette orientation requires it, the corrected half-trace is u_x dot R_e u_y. R_e is an orthogonal 4x4 matrix, actually SO(4). Let tau_e=-1 on direction-3 wrap bonds and +1 otherwise. The conditional integral is exactly
  Z_m(X)=int exp[beta sum_e tau_e^m u_x^T R_e u_y] prod_x du_x,
with normalized Haar on S3. X denotes the frozen exterior including all k. This is a graph pair model, not a replacement of general Wilson blocks by pair interactions. Common action constants and exterior weights are identical for both m.

The exact original common law on X has weight proportional to exterior Wilson weight times Z_0(X)+Z_1(X), summing k with its original uniform prior. Define b_X=(Z_0(X)-Z_1(X))/(Z_0(X)+Z_1(X)). Then b=E_common b_X, p2^n=b/(1+b), with the earlier Wilson positivity proof supplying b>=0 globally (not assumed pointwise). This makes every estimate below an actual conditional comparison for P1. No independent-background assumption.

## 2. SF2: symmetric Jensen exchange, cancellation of first-order costs

In any finite pair graph, allow nonnegative strengths J_e and optional external fields h_x.u_x. Use arbitrary orthogonal Q_x preserving the fields (Q_x h_x=h_x, automatic in SF1 where h=0). All rotations chosen from the frozen complement, not from private spins. Two Haar changes u_x -> Q_x u_x and u_x -> Q_x^T u_x give a pair of exact expressions for Z_1/Z_0 as expectations of exponentials under the original normalized Z_0 law. Jensen gives two lower bounds for log Z_1/Z_0. Average them. The field terms cancel exactly. Write
  M_e=(Q_x^T R_e Q_y+Q_x R_e Q_y^T)/2.
Thus log Z_1/Z_0 >= sum_e J_e E_0[u_x^T (tau_e M_e-R_e) u_y]
 >= -sum_e J_e ||M_e-tau_e R_e||_op.
Repeat with the Z_1 law and the same two transformations to obtain the opposite inequality. Consequently
  |log Z_1/Z_0| <= C_sym := sum_e J_e ||M_e-tau_e R_e||_op.   (SF2)
This is stronger than taking the average of the two individual absolute error bounds because the matrix average occurs FIRST. Any finite family of Haar maps preserving strong fields works by the same Jensen argument. There is no involution assumption, no independent source law and no Gaussian approximation. For the physical slab J_e=beta.

### 2a. Quaternion phase and projective-axis budget
Use left multiplication Q_x=L_{exp(theta_x n_x)} with pure unit imaginary quaternion n_x. Put c_x=cos theta_x, s_x=sin theta_x, n_y^B=Ad_(B_e)n_y. The average in SF2 is exactly
  M_e=L_(C_e) R_e,
  C_e=c_x c_y-s_x s_y n_x n_y^B.
Hence ||M_e-tau_e R_e||_op=|C_e-tau_e| (Euclidean quaternion norm).
For any eta'_e=+/-1, set d_e=|n_y^B-eta'_e n_x|. Since n_x²=-1,
  |C_e-tau_e| <= 1-tau_e cos(eta'_e theta_y-theta_x)
                    + |s_x s_y| d_e.                         (SF2a)
The first term is exactly a quadratic angle cost near a phase satisfying the target sign (1-cos phi<=phi²/2). The second is the actual covariant axis mismatch, not assumed small. This is a concrete phase+frame optimization ledger, allowing rotations where the frame is aligned and small s_x s_y where it is not. It corrects the overly strong demand of a uniform oriented projective frame in CB2. A pure sign-parallel solution with theta_x=pi/2 and eta'_e=tau_e has exactly zero cost.

### 2b. Cooperative two-sided exchange
Use both boundary connections. Q_x(u)=L_x u U_x^-1 with L_x=exp(theta_x n_x), U_x=exp(omega_x m_x). Independently choose the sign of each phase for all vertices (four maps). Averaging their matrices factors:
  Mbar_e = L_(C^L_e) Right_(conjugate C^R_e) R_e,
with C^L as in SF2a for B, and C^R for A, omega,m. Each |C|<=1 by the triangle inequality (average of two unit quaternions). For any split tau_e=tau_e^L tau_e^R,
  ||Mbar_e-tau_e R_e|| <= |C^L_e-tau_e^L|+|C^R_e-tau_e^R|.
The same Jensen proof yields the sum of two independent phase/frame budgets with the TOTAL prescribed tau exactly retained. The two sign fields need not individually represent the target twist; their product must be precisely tau. No additional magnetic twist or configuration-dependent center correction is discarded.

Exact non-Abelian example, any transverse periods: freeze both boundary slices flat using cut holonomies in directions 1,3, with B's P1=i sigma3, P3=I and A's P1=P3=i sigma3 (all other cut holonomies I, all nonwrap links I). Let n=i sigma1. B supports sign-parallel n with odd 1 sign and even 3; A supports n with odd 1 and odd 3. Constant Q_x(u)=n u n^-1 gives exactly the required odd 3 bond sign, because the odd 1 signs from the two sides cancel. Hence Z_0(X)=Z_1(X) for every beta>=0. Neither a left-only imaginary sign-parallel frame nor a right-only one can absorb the pure 3 sign in this example: B's P3 is identity; A's two holonomies are identical and cannot give opposite eigensigns to a common n. This is a genuine two-boundary cooperative finite conditional example, not a claim that such configurations have nonnegligible measure. More generally a single side with P3 trace zero and other commuting-compatible directions permits a zero-cost left frame independent of the other side's arbitrary links. The non-Abelian sign under conjugation has no U(1) adjoint counterpart; the general Jensen method itself is not group-exclusive.

## 3. SF3: signed connection relaxation, rank-safe polar rounding

For each vertex choose a real 4x4 matrix X_x, invertible, such that X_x h_x=X_x^T h_x=h_x (if fields present). Define s_x=sigma_min(X_x)>0, Q_x=polar(X_x), and
  E_tau(X)=sum_(e=x,y) ||X_x R_e-tau_e R_e X_y||_F².
The operator defining E_tau is a positive signed covariant matrix-field Laplacian (16 real components per vertex). In the actual slab no field constraints. Polar factors fix h_x: X_x^T X_x h_x=h_x and thus Q_x h_x=h_x.

Polar lemma: for nonsingular M=US and N=VT (S,T positive), put Y=I-U^T V. Direct algebra
  S Y+Y T=U^T(M-N)-(M-N)^T V.
The Frobenius inner product with Y is >=(sigma_min M+sigma_min N)||Y||_F². The RHS Frobenius norm <=2||M-N||_F. Thus ||U-V||_F<=2||M-N||_F/(sigma_min M+sigma_min N). Apply to M=X_x R_e, N=tau_e R_e X_y. The polars are Q_x R_e and tau_e R_e Q_y. Hence the single-map exchange bound is
  C_pol = sum_e 2 J_e ||X_x R_e-tau_e R_e X_y||_F/(s_x+s_y).
This gives |log Z1/Z0|<=C_pol, using inverse change of variables in the reverse direction. Take min with SF2 and the two-sided SF2b bound. This turns a quadratic linear algebra problem + explicit singular-value margin into a valid collective comparison, rather than trusting an eigenvalue of a relaxation.

Rank safeguard by tree paths: on a spanning tree of depth h from root r, s_x>=s_r-sum_path residual>=s_r-sqrt(h E_tau). If sigma=s_r-sqrt(h E_tau)>0, then
  C_pol <= sqrt(sum_e J_e²) sqrt(E_tau)/sigma.
This can be checked without individually optimizing every orthogonal matrix. Constants are volume dependent unless further locality and rank estimates are paid. A small eigenvalue ALONE is insufficient.

## 4. SF4: exact holonomy and rank obstructions

For a closed path gamma, H_gamma=product R_e (inverse on reversed edges), t_gamma=product tau_e. Orthogonal exchanges with per-edge defects delta_e=||Q_x^T R_e Q_y-tau_e R_e|| have
  ||Q_r^T H_gamma Q_r-t_gamma H_gamma|| <= sum_path delta_e
by telescoping products of norm-one matrices. On an odd cycle,
  sum_path delta_e >= 2 |tr H_gamma|/4.
For actual slab transports, tr H_gamma=+/-4 Re(P_B) Re(P_A), by the quaternion left-right trace identity. Therefore every disjoint family of length N3 winding cycles gives
  sum_e delta_e² >= (4/N3) sum_(x0,x1) (Re(P_B) Re(P_A))².
This is a lower bound on exchange DEFECT, not on actual log partition ratio or on physical mass. It shows that dense nearly-central holonomy backgrounds may block the uniform exchange ansatz.

Zero linear signed-connection energy need not imply zero orthogonal cost. Let H=diag(I2,R(pi/2)) in SO(4), trace 2. On a winding cycle put all transports I except one H and tau odd on that edge. The constant matrix X=diag(0,0,1,-1) satisfies XH=-HX and hence E_tau(X)=0; rank 2. Any invertible intertwiner would force tr H=tr(-H), impossible. This holonomy is realized by SU2 left/right unit quaternions of equal angle pi/4. Thus even an exactly zero eigenvalue of the relaxation does not pay rank. This is a new ETD regression control.

For fully trivial boundary connection (R_e=I up to central signs), the minimum squared operator defect is exactly
  min_Q sum_e delta_e² = 4 V_s sin²(pi/(2 N3)).
Proof: sum over each disjoint 3-direction winding cycle; for every column of Q_x the antiperiodic scalar/vector discrete Laplacian has bottom 4 sin²(pi/(2 N3)). Sum four columns, divide by 4 because ||D||_op²>=||D||_F²/4, and sum over cycles. Equality attained by Q_x=L_exp(pi x3 n/N3). The other directions cost zero. In this configuration SF2 reduces the corresponding bound to
  |log Z1/Z0|<=beta V_s [1-cos(pi/N3)].
At comparable physical refinement the latter estimate scales as O(beta N0 N1/N3), not small. The optimal defect lower bound does not prove the actual ratio is large; it only rejects the hope of uniformly small frame-defect bounds on all frozen microscopic backgrounds.

## 5. SF5: actual common-law acceptance, next open gate

All three conditional certificates apply to SF1. For a measurable choice of admissible frame or X fields from frozen links, put C(X) equal to any of the valid upper costs (or their minimum, with trivial bound 2 beta times number of twisted faces available). Then
  |b| <= E_common tanh(C(X)/2).
If Pr_common(C>c)<=delta, b <= delta+(1-delta)tanh(c/2).
The law is weighted by Z_0+Z_1 for each actual X,k, not a law with independently normalized backgrounds. This is a genuinely new full-slab conditional approach. To reach bcrit=pcrit/(1-pcrit), it remains necessary to prove useful actual common-law frame budgets at a fixed physical scale, or use good-tube amplification via CB1 with all cross-tube terms/conditional weights paid. One must not assume that rank margins or twisted-parallel frames hold with high probability, nor conclude from a zero-cost special configuration. Retain CB4 relation mixtures, strong-pivot residuals, actual local-bad-patch joint weights, RG-DW relative winding accounting and neutral/charged spectral criteria. A single magnetic twist ratio is not the full gap. No spatial ascent or continuum matching is established here.

## 6. Actual checks (not interval or independent proof certification)

Executed final script locally with OPENBLAS_NUM_THREADS=1, without Python optimization. Three geometries (2,2,2,2),(4,2,2,4),(2,4,4,4): 216 actual slab plaquette/matrix/trace comparisons, 20 twist stack faces, max action error 3.33e-16. 2048 symmetrized quaternion and polar tests (max matrix identity discrepancy 9.16e-16); 1024 two-sided four-map tests (max discrepancy 1.17e-15); 8 cycle size checks (L=2..64); exact basis quaternion identities for one- and two-sided cooperative examples; exact rank-two null-mode obstruction; 32 full finite grid Jensen sum controls (a finite reference law invariant under chosen signed permutation maps, NOT Haar quadrature). Floating tests do not prove the analytic identities, whose derivations are above. No physical Monte Carlo or actual optimized frame statistics.

Source and stdout files are local slab_frame_checks.py and slab_frame_checks.log. SHA256 respectively 8779cc18ba54c1c9af668c578e56e1e64e5610baf9bd0ccf8a31dd69e47a5d95 and 8da18b873569f96d40a39d566160416f25c9615a2dfcf41d8e933e6a6547e02a. Independent review and Lean status remain open.

Next precise gate (ETD-05): establish a source-weighted distribution of C(X) and rank/phase margins after actual physical-scale coarse integration; exploit two-sided frame cooperation, local bad-patch prices and RG-WALSH/relative normalizations. If rank-relaxation or conditional joint control fails, trigger a new public proof-method sweep across all three labs and community sources using the root protocol. Do not optimize only the fully aligned case or claim arbitrary-background zero cost. No external model dispatched in this round.
