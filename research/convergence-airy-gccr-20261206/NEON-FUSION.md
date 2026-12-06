# NEON-FUSION: adversarial audit of H1–H4, twisted thermal bridge, and charged-boundary Schur gate

2026-12-06. Additive research draft on fbeed8abdbeffeca1d283eb0dbfeedc198a72821. Input: user's pasted Gemini Neon H1–H4 report (several math fields were replaced by object placeholders; formulas below are independently specified). Pinned prior results: two-plaquette-spectrum-20261206/README.md, CORE-GAP-HANDOFF.md, UPSTREAM-CP-REVIEW.md, THETA-CERTIFICATE.md, main methods/thermal-limit.md and limit-counterexample.md. No independent model session was launched in this round; no new Lean proof or 4D production. Gemini's tetrahedral, cubic, and interacting-torus numerical tables were not independently reproduced (no raw code/data supplied).

## Follow-up audit and corrected ultraviolet scope

The subsequent [independent audit packet](neon-audit-20261206/README.md)
reconstructs the tetrahedral cycle and spectral data described as unreproduced
in this earlier snapshot. It also identifies a discrete two-vacuum omission:
the free oscillator values in V2/V4 are single-well values, whereas the full
two-well perturbative trace has an additional log(2) purity defect. Finite
interacting Wilson tunnelling may lift this pair, but its required splitting
is not paid by eliminating continuous zero modes. Treat V2's benchmark as
conditional only. The follow-up preserves and independently reviews the
two-direction parity bridge, charged Schur gate and midpoint formulation;
see [integration review](neon-audit-20261206/UPSTREAM-FUSION-REVIEW.md).

## 0. Decision and core gap

Keep H3 as a priority infrared research route, H1 as a possible microscopic *relative* charged-sector mechanism; H2 and H4 supply geometric and source-relative estimates. Retain the original all-source Wilson COL97/retained-Schur line as a separate route, not dependent on the one-box preprint. The six isolated theta coupling certificates (1,2,2.299188,4,8,16) and paired two-terminal CP structure have already been independently reviewed. They do not prove an embedded block gap, weak-coupling uniformity, or the physical continuum gap.

Sufficient target: for same matched ordinary SU(2) Wilson law, same physical sector and Perron normalization, fixed positive physical time tau, m(a)a -> tau, obtain ||P_(a,L)^m(a)|| on required centered sector <= q<1 uniformly in the specified refinement then volume extraction. This supplies a finite-volume energy lower bound -log(q)/tau, with subsequent dense-field/vacuum/semigroup (or thermal-four-word) matching. The Clay problem quantifies over every compact simple group; our principal attack is SU(2). Infinite-volume uniqueness and area law are distinct from mass gap.

## V1. Exact twisted-purity bridge and its better curvature target (H3)

On a finite periodic Wilson torus (nondegenerate lengths, beta>=0), let m encode a spatial Z2 magnetic twist, represented by coclosed stacks of plaquette signs. Use the same additive action constants for all twists. Define
  psi_m(T)=2 log Z_m(T)-log Z_m(2T),   F_m(T)=-log[Z_m(T)/Z_0(T)].
Then exactly
  psi_0(T)=psi_m(T)+2F_m(T)-F_m(2T).
Here T is the physical-time period in fixed lattice units or matched physical units, not an auxiliary sampling time. All other geometry and couplings are kept fixed.

For m=(1,1,1) (components 12,13,23), quantize first along spatial axis 1. Move stacks 12,13 to the time seam in this quantization. The static 23 twist remains in the slice magnetic multiplier M. The gauge-invariant transfer A_23=M K M is positive self-adjoint; K is positive by SU(2) character coefficients and gauge averaging. Center flips C_2,C_3 of links crossing the appropriate transverse spatial cuts commute with K, M and gauge projection (each spatial plaquette has zero or two crossings). The temporal center seams insert C=C_2 C_3, a self-adjoint unitary. Thus
  Z_111=Tr(C A_23^N1)<=Tr(A_23^N1)=Z_001.
Both partition functions are positive integrals. Quantizing along axis 2 removes the residual 23 twist the same way, yielding Z_001<=Z_000. This proves F_m>=0 in the stated geometry, and psi_0<=psi_m+2F_m(T). Other spatial twists follow by deleting the corresponding components in successive spatial quantizations. Do not identify a magnetic twist in the original time quantization with a temporal electric-flux insertion in that same quantization.

More precise target:
  V_m(T)=2F_m(T)-F_m(2T).
Any term linear in T, including the vacuum energy difference T(E0_m-E0_0), cancels exactly. Hence small F_m itself is sufficient but not necessary. Bound V_m(T) from above rather than paying the whole vacuum-energy cost. No bound on V_m is proved here.

### V2. Genuine H1-to-H3 bridge via alternate spatial electric-parity traces

At either step above write A for its static-background spatial transfer, C for its center insertion, P_±=(I±C)/2. Let Z_±=Tr(P_± A^N) and p=Z_-/(Z_++Z_-). The corresponding ratio is 1-2p>0. In particular F_111= -log(1-2p_1)-log(1-2p_2), where the p_i are taken in the two distinct background/slice geometries; their definitions cannot be interchanged. Equivalently F_i=2 artanh(Z_-/Z_+).

If ell_+ is the top eigenvalue of A restricted to +, ||A_-||<=q ell_+ with q<1, then for 1<=k<=N,
  Z_-(N)/Z_+(N) <= q^(N-k) Tr[(A_-/ell_+)^k].
Proof: spectral power inequality and Z_+(N)>=ell_+^N. This is a sufficient, actual-vacuum-relative trace interface for H1, not a claim that H1 has obtained either factor. It requires both odd sector spectral suppression and density of states control. In the spatial quantizations the time periods and transverse lengths are those of the actual twisted partition functions.

Benchmark only: epsilon=1/4097, psi_free(3)=0.0000781147294333. If the interacting twisted psi were bounded by this benchmark, sufficient F_m(T)<(epsilon-psi_free)/2=0.000082983152735; sufficient equal p_i budgets p_i < [1-exp(-(epsilon-psi_free)/4)]/2=0.000020745357802. These are illustrative budgets, not certified interacting estimates. The supplied preprint uses other pressure thresholds and geometries; do not transplant this numerical threshold without matching hypotheses.

### V3. Sharp whole-spectrum purity bound

Let P be positive compact physical transfer normalized by its simple Perron eigenvalue (trace powers finite). Put x=lambda_1(P)^T in [0,1], y=sum of all OTHER excited weights, with each <=x. Purity u=Tr(P^(2T))/(Tr P^T)^2 <= (1+x^2+xy)/(1+x+y)^2 <= (1+x^2)/(1+x)^2; the last ratio is decreasing in y>=0. Hence for psi=-log u<log 2,
  x <= (1-sqrt(2 exp(-psi)-1))/(1+sqrt(2 exp(-psi)-1)).
The simpler x<=exp(psi)-1 follows from u<=p0. This covers the whole finite physical trace, including all included center-electric sectors and rare eigenstates. It does not justify a restricted trace as the full trace, or transfer to the prescribed reconstructed phase by itself.

## V4. Twist removes quadratic zero modes, not the infrared limit

Three holonomies Omega_i=i sigma_i anticommute and have group commutator -I. Put them on the corresponding cut links and use the three matching coclosed plaquette signs; every twisted plaquette evaluates to I, hence classical action zero. Ad(Omega_i) is a pi rotation about color axis i. A quadratic color-c mode is periodic in c and antiperiodic in the other two directions, with lowest continuum spatial frequency sqrt(2) pi/L. This is a background linearized statement, not a nonperturbative mass estimate.

A rigorous classical U(1) comparison: for a twisted ij plane at each transverse location, the product of its twisted plaquette phases is -1. Principal angles theta_p therefore have sum with absolute value at least pi. On [-pi,pi], 1-cos(theta)>=2 theta^2/pi^2. Cauchy gives plane action >=2 beta/(Ni Nj), hence total action >=2 beta Nk Nl/(Ni Nj). On equal tori this is >=2 beta. Distributed flux gives an upper configuration cost tending to pi^2 beta/2 for a single twist as Ni,Nj grow. The classical separation alone does not prove a free-energy lower bound, since entropy and normalization remain.

Free transverse oscillator diagnostic: for aspect rho=T/L, count three color shifts (0,1/2,1/2) and permutations, two polarizations each. Sum
  psi_free(rho)=2 sum_(color,k in Z^3) log[(1+exp(-2 pi rho |k+shift_c|))/(1-exp(-2 pi rho |k+shift_c|))].
Actual sums with cutoffs 10 and 12 reproduced Gemini's .5 and 3 benchmarks:
  rho=.5: psi=8.91999895972
  rho=1: .614752519382
  rho=2: .00666062972334
  rho=3: .0000781147294333
  rho=4: .000000918681576292
For fixed T and L->2L, rho=3->1.5 and psi grows to .0621982634472, a factor 796.24, not a factor <=8. These are floating-point sums of the free quadratic oscillator model, not rigorous interacting partition-function certificates. A truncation tail may be bounded by shell count (24n²+2) and exp[-2 pi rho(n-.5)]; no interval computation claimed. Most importantly, at fixed rho this model has constant thermal purity while physical gap tends to 0 like 1/L. Thus small chimney purity, reflection positivity alone and increasing physical volume with fixed aspect cannot imply mass gap. This is a general free-model obstruction, not a counterexample to a Wilson-specific gluing theorem.

## V5. Conditional, error-budgeted ascent; explicitly NOT proved for Wilson

For spatial side L and period T, use normalized excitation trace d(L,T)=Tr exp[-T(H-E0)]-1. At fixed L, d(L,2T)<=d(L,T)^2. For eight independent copies this gives d_product(2L,2T)<=(1+d(L,T)^2)^8-1<=9 d(L,T)^2 when d<=1/16 (by binomial or derivative bound). In the actual connected Wilson box, the required new input is a *relative vacuum-normalized* gluing inequality, e.g.
  d(2L,2T)<=9 d(L,T)^2+eta(L,T)
with full original boundary representations and couplings. A sufficient error-stable budget for A>0 is
  A d_0<=q/2,   A eta_k<=q^(2^(k+1))/4,   d_(k+1)<=A d_k^2+eta_k, 0<q<1.
Induction yields A d_k<=q^(2^k)/2 and hence finite volume gaps bounded below at physical times T_k=2^k T0. Adjust A if starting in a specified validity window. The key unmet input is actual gluing including the seam and normalization; the free fixed-aspect obstruction shows it is not a general positivity theorem. The subsequent continuum/phase transfer remains separate.

Literature verification: Preprints 202611.1282 v3 (posted 2026-11-26) abstract explicitly conditional on uniform one-box pressure. The supplied full PDF URL was inaccessible; do not assert its entire physical proof has been audited. The accompanying https://github.com/anaxia-research/4Y-M README and YangMills/GapFree.lean, ErrorStableAscent.lean, OneScale.lean, OneCube.lean were read. In GapFree.ascent_decay the doubling recurrence is a hypothesis; ErrorStableAscent explicitly says it proves arithmetic, not Yang-Mills recurrences. The latest repo also distinguishes (P), (R), (A), finite strong-coupling certificates and not-formalized analytic steps. This does not disprove the paper's analytic argument; it means that the full Wilson gluing/continuum hypotheses, especially chimney geometry, must be checked independently. Do not import a claim of complete Lean proof.

Bałaban UV stability is not a small quantitative normalized thermal-trace bound at an arbitrary physical L; the twisted RG remainder, large fields, free determinants/zero-mode treatment, common vacuum cancellation and interacting trace comparison all require payment. H3 therefore has at least three remaining analytic gates: twisted small-purity estimate, ordinary-vs-twisted thermal curvature (or F), and actual spatial ascent (plus continuum matching).

## S1. Quantitative signed-cycle mechanism (H1), correct relative normalization

For finite real symmetric signed A with irreducible W=|A| and Perron lambda>0, v_i>0, define R_ij=W_ij v_j/(lambda v_i), and S_ij=sigma_ij R_ij, sigma_ij=sign A_ij. R is stochastic reversible in weights pi_i proportional v_i^2; S is self-adjoint in L2(pi), similar to A/lambda. Ground transform identity:
  lambda ||f||²-<f,A f>=(1/2) sum_ij W_ij v_i v_j |g_i-sigma_ij g_j|², f_i=v_i g_i.
A negative cycle C gives 4|g_start|² <= (sum_C 1/w_e)(sum_C w_e |g_i-sigma_ij g_j|²), w_e=W_ij v_i v_j, by signed telescoping and Cauchy. Sum only with controlled congestion and actual Perron mass. Raw negative-cycle counts alone do not give a uniform gap. Related known theory: Lange–Liu–Peyerimhoff–Post, Frustration index and Cheeger inequalities, https://arxiv.org/abs/1502.06299.

Another sufficient finite gate: if for every state i, positive and negative return paths of a COMMON length k each carry R probability >=p>0, then row absolute sum of S^k <=1-2p (both signs cancel at the return endpoint), hence ||S||_(L2(pi)) <= (1-2p)^(1/k) by the reversible Schur test and spectral mapping. A negative even loop and positive backtracking supply candidate paths. Actual weights, coverage, spin cutoff, exponentiation and size-independent p must be established. This is an absolute signed-shadow comparison; for a physical charged sector one must compare to the true ground sector, e.g. ||A_true,odd||/ell_true,even <= (||W_odd||/ell_true,even)*signed suppression, and pay the density of states in V2. Sign properties in one intertwiner basis need not be invariant under arbitrary unitary multiplicity changes.

Explicit counterexample to deriving relative gap from absolute suppression: take a signed square C with adjacency entries 1/2 on each edge, one edge negative. Its eigenvalues are +/-1/sqrt(2), both twice. B_epsilon=I+C/2+epsilon diag(1,0,0,0) is positive definite, simple top for epsilon>0, with irreducible entrywise absolute shadow. As epsilon->0,
  lambda0(B_epsilon)/lambda0(|B_epsilon|) -> (1+1/(2sqrt(2)))/(3/2)=.902368927... <1,
  lambda1(B_epsilon)/lambda0(B_epsilon) ->1.
Proof: continuity and rank-one splitting of the top eigenspace. Thus sizable frustration suppression of the entire top can coexist with arbitrarily small relative gap. This is an algebraic obstruction, not a Wilson counterexample. Computed at eps .1,.01,.001,.0001. The Gemini four-tetrahedron cycle counts are not independently verified. Their basis sign claims and spin-cutoff provenance need raw exact CG/Racah data; triangle tetrahedral graph is not identical to the cubic spatial lattice.

## C1. Charged cut — concrete interface completing the prior theta stage

Cut the spatial graph edges into blocks, duplicating gauge actions at shared boundary vertices for the cut electric operator K and internal magnetic M0, leaving the physical global invariance as a diagonal constraint. Let a boundary vertex v have internal valence d_v>=1 and boundary SU(2) representation spin s_v. Its representation can occur only if sum of incident internal spins >=s_v, hence some doubled internal spin n>=ceil(2s_v/d_v). For the normalized electric K the norm in that boundary sector is <=sup_(n>=ceil(2s_v/d_v)) I_(n+1)(beta)/I_1(beta). For n in the decreasing factorial tail, I_(n+2)/I_(n+1)<=beta/[2(n+2)] from the positive series; thus explicit high-charge truncation is possible. These are bounds for K, or for T0=M0 K M0 multiplied by ||M0||² when internal magnetic factors commute with the separate boundary gauge actions. They are not an arbitrary-boundary normalized physical gap. Multiple boundary spins cannot freely be counted as independent if they share edges.

Let T=W T0 W, where W>0 is the actual cross-boundary magnetic multiplier (normalized <=1), and T0 includes the cut-invariant internal multipliers and K. This is an exact factorization for the finite full graph if every face is assigned exactly once. On globally invariant space, T0 commutes with the separate charge projections before restriction, and the spectral projectors of the cut Casimirs restrict to global invariants. G=W^-2>=I. Under u=Wf the full spectral equation is T0 u=lambda G u. With Pi retaining required charged channels and Q=I-Pi, suppose Q T0 Q<=t_Q Q, Pi T0 Q=0. At a threshold lambda>t_Q, Q(lambda G-T0)Q>=(lambda-t_Q)Q and the exact retained Schur is
  S_lambda=lambda Pi G Pi - Pi T0 Pi
     -lambda² Pi G Q [Q(lambda G-T0)Q]^-1 Q G Pi.
Congruence W(lambda G-T0)W=lambda I-T; Schur factorization gives equality of negative indices (and nullities). Showing at most one negative direction on S_lambda gives lambda1(T)<=lambda. To obtain relative gap choose lambda below the true lambda0 with a certified margin, e.g. use q times a certified lower bound on lambda0. The actual cross-cut normalization and relative Schur cost remain OPEN. Uniform bounds from sup G cost exp(O(beta * number of crossing faces)) and do not solve the scale/volume problem.

Why not omit ALL nonzero charges? Even multiplication by e^(s cos theta) on one SU(2) loop sends the vacuum to a broad character distribution. With normalized Haar Z4(s)=2I1(s)/s, its coefficient in chi_d is 2d I_d(s)/s; its trivial fraction of squared Haar norm is Z4(s)^2/Z4(2s) ~ const*s^(-3/2), not near one. At s=8 the diagnostic fraction is .09242054, at 16 .03399731, at 64 .00436881. This is a local test, not the actual global Perron charge distribution. It rules out blanket smallness of cross-magnetic excitation of every nonzero representation based on high-spin electric decay. Keep low charged/intertwiner spaces and seek actual relative estimates.

## G1. H2 exact regular-stratum curvature and holonomy frame

Checked Lott, Some Geometric Properties of the Bakry-Emery-Ricci Tensor, Eq. (3.11), https://arxiv.org/pdf/math/0211065 (PDF page index 8). On the free regular stratum modulo the finite center, for a gauge-invariant weight and horizontal lift X of a base field, the fiber-score variance vanishes by isometric gauge invariance. With Lott's tensor conventions the quotient weighted Ricci is the fiber mean of Ric_BE^M(X,X)+2||A_X||²+||T_X||²; invariance makes it pointwise constant on the fiber. Orbit volume proportional sqrt(det D_U^* D_U) holds in the matching Lie algebra metric where the action is locally free. Normalizations of SU(2) curvature depend on metric. This is local on the regular stratum; singular-set integration and uniform weighted Hessian of the Wilson action remain. Do not assert the entire Witten 1-form spectrum equals the nonzero scalar spectrum: exact one-forms correspond, coexact 1-forms need not. Diffusion relaxation is not automatically physical Wilson transfer.

For orthogonal path transports R_i=Ad(H_i) sharing endpoints, M=(sum_i R_i)/k:
  I-M^*M=k^-2 sum_(i<j)(R_i-R_j)^*(R_i-R_j).
If two relative holonomies Q_1=R_0^-1 R_1 and Q_2=R_0^-1 R_2 come from unit quaternions with imaginary vectors u,v, let s=|u|²+|v|²>0. Then
  lambda_min[(I-Q_1)^*(I-Q_1)+(I-Q_2)^*(I-Q_2)]
    =2(s-sqrt(s²-4|u cross v|²)) >=4|u cross v|²/s.
This follows from |(I-Ad H)xi|²=4|Im(H) cross xi|² and the 2-vector Gram eigenvalues. Hence ||M||²<=1-4|u cross v|²/(k² s). The numerator equals squared quaternion commutator defect. This is an explicit deterministic non-Abelian local dephasing bound; it vanishes for commuting axes. It does not exclude rare almost-commuting configurations, center modes (adjoint blind to center), or extensive soft modes. Existing F381/COL84 source-weighted anchors may be combined only at the same law and scales.

A basic covariant Laplacian bound on a connected graph: select root, spanning-tree depth D, and two simple loops based at root with lengths l_i and the above alpha=lambda_min Gram>0. For covariant energy E=sum_edges |xi_u-Ad(U_e)xi_v|², telescoping around the loops gives alpha|xi_root|²<=(l1+l2)E. Along each tree path, ||xi_v||<=||xi_root||+sqrt(D E). Thus for n vertices,
  lambda_min(Delta_ad) >= 1/[n(sqrt((l1+l2)/alpha)+sqrt(D))²].
Repeated edges in loops require multiplicity costs. This is deliberately finite-volume, not a uniform lower bound. Stronger local anchor estimates already exist.

## H4'. Midpoint observation clock instead of endpoint-sum approximation

For the true stationary reversible P, use even coarse lag b=2m with ba->tau>0, centered unit source w, d=1-<w,P^b w>. Let X0,Xb be endpoints and Y=X_m the actual midpoint. Conditional on Y, the endpoints are iid with kernel P^m. Set U=(w(X0)+w(Xb))/2 and g=P^m w. Observe Z_t=t F(Y)+sqrt(t) G with independent Gaussian noise and actual gauge-invariant coarse dictionary F. Then
  V_w(t)=E Var(U|Z_t)=d/2+E Var(g(Y)|Z_t).
Proof: E[U|Y]=g(Y); E Var(U|Y)=(1-||g||²)/2=d/2. Conditional expectation over the independent mark gives the displayed decomposition. This avoids the unjustified assumption that an endpoint sum of coarse fields produces conditional iid endpoints. The residual is nonnegative and is exactly the noisy-label prediction error of the propagated source.

Gaussian innovation gives -V'=E||Cov(g,F|Z_t)||². If for all relevant unit w, integral_0^tstar (-V'/V)<=I and E Var(g|Z_tstar)<=eta, then V(tstar)>=exp(-I)(1-d/2) and V(tstar)<=d/2+eta imply
  d>=2(exp(-I)-eta)/(1+exp(-I)).
A useful positive uniform margin requires eta<exp(-I) by a uniform amount. No need for an independent all-z covariance cap; a bound on actual source-relative integral suffices. For exact midpoint measurement residual zero, but that is not a finite uniform observation-rate claim.

GCCR connection: for deterministic coarse labels, let Pi conditional expectation onto labels in stationary L2; Q=I-Pi. If marks depend only on labels, E Var(g|Z)=||Q g||²+E Var(Pi g|Z). For all-source label-channel residual <=epsilon ||Pi g||² and ||Q P^m||<=theta, get residual <=theta²+epsilon (or <=epsilon+(1-epsilon)theta² for epsilon in [0,1]). Low-frequency/missing-label dynamics and exact same stationary weights must pay these inputs.

Rare-label gate: binary label probability p, normalized centered indicator w, two observation densities f1,f0. Prediction variance = p(1-p) integral (f1-f0)^2/[(1-p)f0+p f1] <= p chi²(f1||f0). For Gaussian mark of two fixed means at precision t, chi²=exp(t||Delta||²)-1. Hence residual >=1-p(exp(t||Delta||²)-1)->1 for rare p. A fixed finite precision and bounded feature separation do not guarantee uniform relative label recovery for arbitrary rare sources.

Gapless U(1) shadow correction: gauge invariant magnetic field strength covariance need not diverge at zero momentum; for a free photon transverse magnetic mode its equal-time variance v_k=|k|/2 in standard units. With normalized mode w, coarse lag tau=1 gives correlation r=e^{-|k|}, d=1-r->0; observing endpoint sum of the unnormalized mode at finite precision t gives V=V0/(1+4t v_k V0), V0=1-d/2. Integral log(V0/V) stays bounded (indeed tends 0), but eta=V-d/2 approaches 1 and the relative margin eta/exp(-I)->1. Thus H4's distinguishing input is the *joint* residual-decoupling and cost condition, not a blanket claim that every gauge-invariant U(1) susceptibility diverges. This free Gaussian example is not a lattice compact U(1) proof.

## Actual checks and limits

Local Python/SciPy/SymPy-free control script executed: 1250 exact rational purity comparisons; negative square and simple-ground signed PSD counterexample; 240 random quaternion dephasing identities (max residual 8.15e-16); 240 weighted Schur congruence/inertia comparisons (max residual 1.44e-15); 80 scaled Haar/Bessel coefficient quadratures (max discrepancy 3.34e-16); free shifted oscillator sums; rational conditional-ascent arithmetic; Gaussian rare-label quadrature. Numerical checks are not independent proof or interval validation. No reproduction of Gemini's original interacting Monte Carlo, no four-dimensional Wilson mass proof.

## Next shared attack

P0 Fable: independently audit V1's two spatial quantizations, V2 sector normalization, V3 sharp purity; get the full one-box paper and check exact physical ascent assumptions/geometry (not merely Lean recurrence arithmetic). Audit S1 simple-ground counterexample and H4' midpoint law. 
P1 GPT/Gemini: attack V2 in actual static magnetic backgrounds; a signed non-Abelian mechanism must suppress odd sector relative to the true even vacuum AND control normalized thermal state counts. Seek bounds for V_m(T) rather than requiring vacuum energies coincide. Work on relative excitation-only gluing and actual charged Schur, not generic factorization. 
P2 Codex when available: exact tetrahedral/cubic recoupling signs with pinned raw data; compare relative true/absolute spectra, not only top eigenvalues. Matched twisted ordinary torus runs should measure F(T), F(2T) and common normalization, with errors; evaluate midpoint residual and cost for the same physical source.
Keep H3 high priority but conditional; H1 absolute-shadow mechanism is not a stand-alone mass proof. H2/H4' retain alternative path to original COL97. No other session was dispatched or claimed to accept these tasks.
