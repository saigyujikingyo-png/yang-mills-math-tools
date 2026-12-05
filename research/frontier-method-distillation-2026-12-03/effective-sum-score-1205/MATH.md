# COL-36–38: actual sum-coordinate integration, hidden-score budget, radial elimination

Date 2026-12-05 UTC. Parent 906b849860ca3eced12457a2e21297ae70127b3c, COL-21, 29, 30–35. The exact uniform COL-23 K integral and full-horizontal collective production remain open. This cycle pays one part of the actual hidden-integration score with physical loss, uniformly in box and arbitrary frozen background. No claim of worldwide novelty. All finite-space statements use the ordinary Perron representative of the original temporal-gauge Wilson transfer, restricted to invariant sources. No arbitrary raw periodic trace substitution.

## COL-36 — Fixed-domain Haar coarea and exact differentiation

At each paired link of independent product Haar reference, except null endpoints, write
    X=u(c+r n), Y=u(c-r n), u in SU(2), n in unit imaginary S²,
    c=cos theta=sqrt(1-b), r=sin theta=sqrt(b), 0<theta<pi/2.
Then m=S/2=cu, d=(X-Y)/2=ru n, X dot Y=1-2b. Here d on a link is not the physical loss d_w. Product Haar disintegrates as normalized Haar du, uniform dn on S², and (8/pi)sqrt(b(1-b)) db. Proof: X dot Y on S³ has density (2/pi)sqrt(1-x²); substitute x=1-2b. Conditional on b, (u,un) is the uniform orthonormal two-frame by O(4) symmetry of the product sphere; for each u, multiplication u*n identifies its unit perpendicular sphere with S². This supplies a fixed reference domain even when u changes. Null endpoints can be handled by ancillary directions, not by assuming a global smooth gauge section.

Freeze the two adjacent outer slices of the actual Perron path, denoted A,B, before integrating the central pair. The Markov law conditional on A,B is proportional to exp[beta sum spatial plaquettes F(X)+F(Y)+beta X dot Y+beta A dot X+beta B dot Y] relative to product Haar. A,B are unit-link configurations; their own action and Perron endpoint messages are constant in this conditioning. Coarea and electric action give the radial reference and exp(-2 beta b). The remaining magnetic terms have the exact even expansion of COL-34 with pure visible term (all m) and hidden terms of degree two or four; exterior fields add one-hidden terms. In a general folded open path with symmetric arms and no frozen exterior odd field, temporal interaction has a pure visible term and 2 beta d_i dot d_j, with the usual end half spatial weights. No approximation to the original action.

For a set G of integrated n, freeze all other n. Split logarithmic weight into V(visible, frozen) + W(visible,n_G), where W retains exactly monomials with at least one n_G. Every such monomial is multilinear in its distinct hidden unit vectors. Let Z=integral exp(W) product dn_G and g=log Z. For derivatives in fixed local visible coordinates, exact identities
    partial_i g = E s_i,
    partial_j partial_i g = E partial_j partial_i W + Cov(s_i,s_j),
    partial_i E[h|visible,frozen] = E[partial_i h]+Cov(h,s_i).
The expectations are under the same tilted fibre law. Use a fixed unit left-invariant angular generator per visible site for angular Hessian comparisons; different sites commute, a same-site repeated generator is a second derivative along its one-parameter curve. These are not a global gauge quotient Hessian or a complete marginal convexity claim. For a radial derivative use theta, or z_i=sqrt(beta)*theta, at fixed selected set; no differentiation of a changing selection label. The formulas hold pointwise on each open selection stratum for smooth h. L² h suffices for the covariance estimates below (no derivative of h then asserted).

## COL-37 — Adaptive weak-fibre score control paid by actual physical loss

### Conditional Dobrushin envelope
Fix beta>=1 and set r*=1/sqrt(96 beta), G={i:r_i<=r*}. This set is measurable in all sums. Freeze all n outside G, as well as the outer slices and all sums; call the resulting labels B1. The reference n_G product is still uniform on S² before the Wilson weight. For any lambda in [0,1], use conditional density proportional to exp(lambda W). By COL-34's exact mixed plaquette oscillation <=8 beta r_i r_j per shared plaquette, and the absence of exterior mixed interactions,
    C_ij=tanh(2 beta n_ij r_i r_j), i!=j in G; C_ii=0
dominates its Dobrushin TV influences. On a simple cubic periodic spatial lattice of side>=4 each edge lies in four plaquettes, sum_j n_ij=12. Hence row sum C<=24 beta r*²=1/4. This holds for every choice of the frozen large n and exterior fields, even with no global good-amplitude event. If G is empty the correction is zero. C is symmetric nonnegative; write R=(I-C)^-1=sum C^k. Its row/column sums are <=1/(1-kappa), kappa<=1/4.

For bounded real local f,g, use the classical Follmer covariance estimate
    |Cov_lambda(f,g)| <= (1/4) delta(f)^T R delta(g),
where delta_k is oscillation in n_k. It follows directly from Dobrushin comparison with an additional tilt exp(t g): at site k the conditional TV perturbation is <=tanh(|t| delta_k(g)/4), divide the comparison bound by |t| and differentiate at zero. Thus no all-Wilson weak-coupling theorem or unconditioned covariance comparison imported. This is a finite-product conditional result with strictly positive continuous densities.

### Factor amplitude and angular propagation
Keep distinct labelled monomials F, with visible supports I_F (at most 4 sites) and active hidden supports J_F subset G (at least 1, at most 4). Any frozen factors that are independent of G go into V. Let h_F be their amplitude bound including beta, product of c's and r's (the exterior hidden factor has bound 2 beta r_i). On angular differentiation of a unit generator, replace the corresponding quaternion by its left multiplication by a unit imaginary generator, preserving its norm. Conjugation of reversed links preserves the norm as well. First and two directional derivatives of a single monomial are bounded by h_F on its visible support; with different generators at the same site use the ordered derivatives, still bounded by h_F. Define
    H_k=sum_(F:k in J_F) h_F, A_i=sum_(F:i in I_F) h_F,
    L_ik=sum_(F:i in I_F,k in J_F) h_F,
    L_ij,k=sum_(F:i,j in I_F,k in J_F) h_F.
For i outside a visible support the derivative is zero. Then delta_k(s_i)<=2 L_ik, delta_k(W)<=2H_k, delta_k(partial_j s_i)<=2 L_ij,k. Consequently
    |Cov(s_i,s_j)| <= (L R L^T)_ij.
In particular score variance for any coefficients alpha_i <= |alpha|^T L R L^T |alpha|. By the row/column bounds on L (<=4 max A_i and <=4 max H_k, respectively), its l2 norm squared <=16 A_* H_*, using Schur's test. Thus for one fixed generator at each visible site the covariance operator has norm <=16 A_* H_* /(1-kappa). The actual covariance matrix is positive even though entries can have signs; no assertion of Loewner domination by LRL^T for arbitrary signed coefficients is needed.

Each spatial plaquette contributes six pair terms and a quartic term, each <=2 beta r* if it has at least one selected hidden coordinate. Per visible link A_i<=58 beta r*: four times seven monomials plus one exterior linear term. Each selected hidden k participates in at most three pair terms and a quartic per plaquette, and one exterior term, so H_k<=34 beta r*. Bounds are conservative and do not require adjacent frozen radii to be small. For the three orthonormal imaginary generators (apply the above to one axis family at a time) Bessel/Cauchy-Schwarz in conditional L² gives for arbitrary real or complex h,
    sum_(i,a=1..3)|Cov(h,s_ia|B1)|²
      <= [48*58*34 beta² r*²/(1-kappa)] Var(h|B1)
      <=1315 beta Var(h|B1).
Proof for each axis: the score family Gram has operator norm bounded above; the adjoint map from a centered h into its score inner products has the same squared norm. For complex h apply to real and imaginary parts. This does not require bounded h or locality of h.

**Physical reserve, crucial.** Set h=W_+=(w(X)+w(Y))/2, not just w(X). On the true reversible pair W_-=(w(X)-w(Y))/2 is odd, E[W_-|S]=0, and its squared norm is d_w/2, d_w=<w,(I-P)w>. COL-29 gives ell=E Var(w|S)<=d_w and by conditional orthogonality E Var(W_+|S)=ell-d_w/2<=d_w/2. Since B1 includes full S and other actual labels, E Var(W_+|B1)<=ell-d_w/2. Averaging the score inequality yields
    E sum_(i,a)|Cov(W_+,s_ia|B1)|² <=1315 beta (ell-d_w/2) <=657.5 beta d_w.
No volume factor, no source degree, no ordinary-good-occupancy assumption, no arbitrary frozen-field bound depending on size. In particular for a normalized actual low-band H<=E, this <=657.5 beta a E. It is a control on the *within-selected-fibre* correction, not a lower bound on d_w. If no fibres selected the controlled term is zero, and this says nothing about the other term.

### Scaled radial score without the b=0 coordinate singularity
At fixed theta and fixed G, use z_i=sqrt(beta) theta_i. Every derivative of m_i or d_i in theta has norm <=1 (m'=-r u, d'=c u n). Use the same factor-support matrix with derivative bound 2 beta for theta, or 2 sqrt(beta) for z. Even if the derivative removes the one small factor, the conservative bounds are A_*^theta<=58 beta and H_*^theta<=34 beta, where H^theta counts factors and bounds for the derivative envelope rather than the original W. Dobrushin R unchanged. Hence
    E sum_i |Cov(W_+,partial_(z_i) W|B1)|²
      <=42070 beta (ell-d_w/2).
Combine angular and scaled radial families:
    E ||within-fibre score vector||² <=43385 beta (ell-d_w/2) <=21692.5 beta d_w.
This is an a.e. stratumwise derivative budget, not a global Sobolev estimate of the selected conditional mean across thresholds. A hard selection can introduce jumps; any later integration-by-parts/coarse derivative must separately pay boundary terms or use a differentiably controlled selection. No claim the b-derivative itself is uniformly bounded. The covariance term is meaningful even for L² sources; to use the differentiation identity with w require smoothness or an approved approximation.

### Exact separation of remaining strong and exterior costs
Let B0=(all sums, both outer slices), B1=(B0,n_(G^c)). Let T be the full angular or scaled radial log-action score of the two-slice conditional density (without the base Jacobian, which is constant on hidden directions). At fixed B0, the full hidden correction obeys the exact law of total covariance
    Cov(W_+,T|B0)
    = E[Cov(W_+,T|B1)|B0]
      + Cov(E[W_+|B1], E[T|B1]|B0).
The first term equals the conditional average of the score contribution just bounded (T-W derivative depends only on frozen labels). Jensen preserves its integrated bound. The second term has the exact Bessel bound in terms of the score Gram of E[T|B1] over the frozen bad fibres and the variance of E[W_+|B1] given B0. The latter has integrated budget <=ell-d_w/2, but the former has no proven uniform spectral cap. Do not discard it. Marginalizing the outer slices as well (to reach f(S)=E[W_+|S]) generates another exact conditional-covariance term, now involving the real outer path/Perron message; no uniform bound proved. All label sets fixed on each stratum. This isolates rather than solves full sum integration.

### Quadratic free-energy correction and connected hidden support
Because each retained monomial has a distinct active hidden slot appearing linearly, under product uniform n_G E0 W=0 and E0 all visible derivatives of W=0 (G fixed). For g_lambda=log E0 exp(lambda W), g_0=g'_0=0 and g''_lambda=Var_lambda W. The covariance envelope gives
    0 <= log Z <= H^T R H/2 <= ||H||²/(2(1-kappa)).
By interpolation E1 s_i=int_0^1 Cov_lambda(s_i,W) d lambda, so |partial_i g|<=(L R H)_i. Likewise the direct term E1 partial_j partial_i W is bounded by sum_k L_ij,k (R H)_k. Together with the covariance term, for any fixed unit angular axis at each visible site,
    sum_j |partial_j partial_i log Z|
      <= 32 A_i H_* /(1-kappa).
Proof: sum_j L_ij,k<=4 L_ik, sum_k L_ik<=4 A_i, and R row sum bound; covariance row bounded by 16 A_i H_* /(1-kappa). This estimates correction not the large bare visible action. In the symmetric folded finite-open path, with *all* hidden radii <=r*, no external odd fields, A_*<=52 beta r*²+8 beta r*^4 and H_*<=28 beta r*²+8 beta r*^4. The Dobrushin row is <=28 beta r*²+24 beta r*^4 (four spatial plaquettes plus two temporal factors). Thus if r*²<=1/(128 beta), beta>=1, row<1/4; the angular correction is O((beta r*²)^2) uniformly in volume and arm length. This all-small folded assertion is deterministic on geometry and not a claim that these configurations are typical.

Second-order coefficient at lambda=0 can be made explicit: group monomials by identical active hidden support J before squaring. Distinct supports have zero mixed expectation under product uniform n_G (one coordinate appears only once). If T_J is the full real multilinear tensor of grouped coefficients in the 3-dimensional imaginary coordinates, E0 W²=sum_J 3^(-|J|)||T_J||_HS². Thus g''_0/2 has a signed-support-preserving exact tensor expression; do not square separate terms of the same support and lose interference. This is a Taylor coefficient and a nonperturbative quadratic upper, not a claimed uniform bound on higher cumulants or convergence of a polymer expansion.

## COL-38 — Exact one-link radial elimination (any coupling, arbitrary other directions)

Fix all other central sums and directions, outer slices, and u_i. Because the original spatial staples are real-linear in a single link, write
    beta[A_staple dot X_i+B_staple dot Y_i] = c_i A_i + r_i h_i dot n_i,
with real A_i=beta u_i dot (A_staple+B_staple), h_i the projection of beta*(A_staple-B_staple) onto the tangent imaginary coordinates under left multiplication by u_i. Each staple sum has four spatial unit terms plus one outer temporal unit term, so |A_i|,|h_i|<=10 beta. Do not confuse A_i here with the factor-amplitude row above. The electric seam contributes -2 beta b_i. After exact integration of n_i alone the conditional b_i density on (0,1) is proportional to
    sqrt(b_i(1-b_i)) exp[-2 beta b_i + sqrt(1-b_i) A_i] Z3(sqrt(b_i)|h_i|),
    Z3(x)=sinh(x)/x, Z3(0)=1.
The formula is valid at all couplings and for arbitrary other radii, not just weak geometry. It is a local integral with all other directions frozen, NOT the full S_i marginal after integrating them.

Let g(b)=log Z3(sqrt(b) h), h>=0. From Z3(sqrt(b)h)=sum_(k>=0)(b h²)^k/(2k+1)!,
    0 <= g'(b) <= h²/6, g'(0)=h²/6, g''(b)<=0.
Proof: for x=b h², Z'(x)/Z(x) is the weighted average of the coefficient ratios 1/[2(2k+3)] with weights proportional to x^k/(2k+1)!. The ratios decrease in k and are <=1/6; increasing x stochastically increases k, so the ratio decreases. At zero use the convergent series. Derivative wrt b has no b=0 singularity after the one-site integration. In particular the conditional radial log density relative to sqrt(b(1-b)) is nonincreasing if A_i>=0 and |h_i|²<=12 beta; if |h_i|²<=6 beta the density is stochastically dominated by the normalized reference sqrt(b(1-b)) exp(-beta b) db (monotone likelihood ratio). These are deterministic conditional statements, not a true-state typicality estimate.

The difference-staple field enjoys the actual telescoping bound
    |h_i| <= 2 beta (r_outer,i + sum_(p contains i) sum_(j in p minus i) r_j),
where r_outer,i=|A_outer,i-B_outer,i|/2 and r_j=|X_j-Y_j|/2. This follows by replacing the three quaternion factors of each staple one at a time, all individual X,Y factors having unit norm; projections contract. It separates the outer arm difference from local magnetic differences. The radial derivative cap depends on this actual squared field, not on a fictitious independent Gaussian. Any inference that h_i²<=6 beta with enough source-relative weight still needs proof. Average O(1/beta) electric defects do not imply the small numerical cutoff.

## Negative controls, validation and next gate

(i) Exact flat commuting toron: in the symmetric free-boundary folded pure visible limit r=0, all spatial links of a given direction equal a constant commuting SU(2) quaternion. Every plaquette is identity, yet an uncontractible Wilson loop changes continuously with the angle. Hidden correction vanishes. Thus pointwise small hidden correction plus bare plaquette curvature does not supply uniform coercivity on the physical quotient. This is a deterministic boundary configuration, NOT a claim of measure-positive gaplessness. Nonzero transverse Fourier modes of the quadratic curl form also have shrinking lattice eigenvalues with growing box; no uniform pointwise Hessian theorem imported.
(ii) Conditional residual cannot be inferred from its within-good part: independent good spin, bad spin H=+-1, visible tilt exp(v M H), source h=H/M at v=0. Within-good covariance zero, total covariance with score M H equals 1, while Var(h)=M^-2. This is an abstract finite control, not a Wilson pair. It isolates the need to pay residual score energy even when source variance is small.
(iii) New exact finite checks verify coordinate identities, actual rational quaternion derivatives and amplitude bounds, grouped tensor moment contractions, small finite signed Gibbs covariance envelopes and source Bessel estimates, exact conditional covariance and swap reserve, radial series and constants, commuting toron plaquettes and nontrivial loops. They do not prove the analytic Dobrushin theorem, continuous Haar formula, or an actual weak/strong partition estimate in Wilson vacuum. No new production chain or late-state measurement, independent cold review or Lean run.

Next attack must target the *remaining* collective covariance of E[T|B1] after strong fibres and actual exterior messages are integrated, or obtain a direct same-source signed sum-prediction B,C estimate from COL-33. The within-fibre score bound costs O(beta d_w), not O(beta)||w||², but by itself gives neither an upper bound on C/B nor the original COL-23 integral, nor a positive uniform physical gap. Correct phase, continuum and full-spectrum coverage still required. For derivatives on the entire growing mother table use polarization/frozen coefficients and full Gram; do not treat separate diagonals as a uniform certificate.
