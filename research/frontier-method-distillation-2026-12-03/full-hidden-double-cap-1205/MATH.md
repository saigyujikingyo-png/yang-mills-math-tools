# COL-39–41: all-amplitude hidden-score Dirichlet budget, weak full-score estimate and double spectral cap

2026-12-05 UTC. Parent 716d19ea2dbb4a2b89351c9210887d63f6e07543. Continue COL-21, COL-29, COL-30–38. Original physical Wilson law, fixed ordinary finite spatial periodic box of side at least four, actual positive Perron representative restricted to gauge-invariant sources. Neither the original COL-23 uniform integral nor the true continuum mass gap is proved. No claim of worldwide priority. All auxiliary spectra and visible Sobolev spectra below are distinct from the physical Hamiltonian.

## 0. Actual law and exchange reserve

Take the actual two-sided stationary ground-state transformed temporal-gauge path, with central adjacent slices X_0,Y_0 and outer arms X_1,X_2,... and Y_1,Y_2,... . The common physical transfer is P from COL-21. This is not an arbitrary raw periodic temporal trace. For a centered real or complex physical source w on one slice, define
    d_w=<w,(I-P)w>, W_+=(w(X_0)+w(Y_0))/2,
    S=X_0+Y_0, f(S)=E[W_+|S], h=W_+-f(S),
    sigma_w²=E|h|²=ell_S-d_w/2<=d_w/2,
    ell_S=E Var(w(X_0)|S).
The equality uses exchange symmetry and the odd reserve of COL-29; ell_S<=d_w follows from COL-21's exact terminal Gaussian seam, conditionally independent given S of the original pair. No normalized ordinary-good-event probability is needed.

Use COL-36 coordinates S_i=2 cos(theta_i)u_i, X_i=u_i(cos(theta_i)+n_i sin(theta_i)), Y_i=u_i(cos(theta_i)-n_i sin(theta_i)), with unit imaginary n_i in S², u_i in SU(2), 0<theta_i<pi/2. Null radial endpoints have zero probability. Let z_i=sqrt(beta) theta_i. For the physical statement use beta>=1, though many estimates below hold for beta>0. The visible label consists of (u,z), equivalent a.e. to S. All central n and all outer path links are the hidden label H. Conditional on a finite slab's exterior, the actual Markov path has the local original Wilson action, with fixed exterior fields and product Haar reference. After the central coarea the reference for central n is fixed product S². Visible reference relative to product unit S³ Riemannian volume and dz is proportional to product sin²(theta_i) cos²(theta_i).

The two-sided stationary path exists at fixed box by the positive transfer/Perron representation already used in COL-21/35. Its finite-set conditional laws follow by taking a slab containing those variables and conditioning on its two boundary slices and the other interior variables. The central coarea adds only single-site factors of the visible variables. Equivalently one can first use symmetric finite free-arm paths and then take the fixed-box, fixed-beta Perron limit; no simultaneous continuum/arm limit is taken. For derivatives in S at fixed H, the nearest outer slices and central n suffice: everything outside the immediate slab contributes factors independent of S. All relevant visible marginal/conditional densities are smooth positive in the radial interior at finite cutoff. Conditional identities need not differentiate an infinite path density.

Let T_u be the 3 per-link directional derivatives of the central log action with respect to a unit right-invariant orthonormal frame E_a(u)=i_a u on S³; T_z its derivative with respect to z. Let T=(T_u,T_z). We can omit terms depending only on S (seam and reference Jacobian) from T without changing any covariance or hidden score Dirichlet form. Set
    c_w(S)=Cov(W_+,T|S)=E[h (T-E[T|S])|S].
For complex w use real and imaginary parts or the sesquilinear pairing. At each fixed finite box the scores have bounded components, so c_w is L² even when w is only L². We do not differentiate w to prove the estimates.

## COL-39 — Exact local conditional score Dirichlet budget, all amplitudes, all exterior arms

### Construct a legal hidden operator in the actual law
At fixed S, form a hidden conflict graph: central n_i has the central spatial-link incidence from both central sheets (same link neighbours, not doubled) and the two nearest outer temporal links. Each exterior link has its own 12 spatial conflict neighbours and at most two temporal neighbours. Thus the degree is at most 14. Every spatial plaquette factor and temporal link-pair factor is supported on a clique of this graph. Greedily colour a finite or countable enumeration with q=15 colours, retaining empty colours if necessary. Fix this deterministic colouring independent of source or visible values.

Let Q_c be conditional expectation over all hidden variables of colour c given S and all other hidden colours. At each S these are orthogonal projections on L²(mu_S), the true conditional hidden law. Given the complement of a colour, its hidden variables are conditionally independent with their actual local tilted Haar/sphere laws. For the infinite path, this follows first for every finite subset of the colour by the finite-set conditional laws and absence of any factors containing two same-colour hidden sites; the conditional finite-dimensional marginals of the entire colour are therefore the product marginals. The countable product update is well-defined. No mixing, uniqueness bound for a family of conditional measures, log-concavity, or small radii assumption is made.
    R_S=(1/q)sum_c Q_c, G_S=I-R_S.
They are bounded self-adjoint operators, 0<=R_S<=I, 0<=G_S<=I. The operator R_S is only an auxiliary hidden conditional update, not P. Conditional laws and operators depend measurably on S (regular conditional probabilities); spectral projections can be understood via the corresponding decomposable operator on the direct-integral Hilbert space.

### Actual incidence and derivative amplitudes
Let F_S map visible coefficient vectors alpha to the centered scalar score sum alpha·(T-E[T|S]) in L²(mu_S). Each spatial or temporal labelled factor touching visible link i has directional derivative amplitude at most beta for any one unit angular axis, at most sqrt(beta) for one z derivative. This is the norm bound on the derivative of the corresponding unit quaternion, since dz/dtheta=sqrt(beta). For a whole visible coefficient vector, one can use a_i=beta sum_{k=1}^3 |alpha_{i,k}|+sqrt(beta)|alpha_{i,z}|, so ||a||²<= (3 beta²+beta)||alpha||². Use the factor incidence matrix M_{ij}=number of labelled score factors containing visible link i and hidden link j, with the central hidden n shared between sheets. A visible link i has eight central spatial factors with four hidden links each and two exterior temporal factors with two hidden links each. Thus row sum M<=36. A central hidden link j has at most eight spatial factors each involving four visible links, plus two temporal factors each involving one visible link, so column sum <=34; for each exterior hidden link that affects a score the column sum is at most one. A half-weight endpoint or missing arm cannot increase the bounds. Keeping duplicate factors as labelled factors is allowed. Schur's test gives ||M||²_{2->2}<=36*34=1224.

For a fixed colour, the score combination conditional on the other colours is a constant plus a sum of functions of the individual hidden sites of that colour. For each hidden site j the latter function is bounded in absolute value by (M^T a)_j (using only terms that touch j); constant terms do not affect its variance. Product conditional law gives a sum of individual variances, each <=(M^T a)_j². Sum over the colours; each hidden site occurs in exactly one colour. Therefore, for every S in its a.e. interior domain, every alpha,
    <F_S alpha,G_S F_S alpha>
     =(1/q)sum_c E[Var(F_S alpha|other colours,S)|S]
     <=(1/q)||M^T a||²
     <=K_beta ||alpha||²,
    K_beta=1224(3 beta²+beta)/15.
The same bound works for arbitrary alpha, including S-dependent ones after conditioning. Thus F_S^* G_S F_S<=K_beta I in Loewner order. We paid *energy of scores*, not their total covariance; no inverse of G_S is taken.

### Spectral and finite-step response
For tau in (0,1], let Pi_fast=1_[tau,1](G_S), Pi_slow=1_[0,tau)(G_S). Since Pi_fast<=G_S/tau,
    ||F_S^* Pi_fast h||² <= K_beta/tau ||Pi_fast h||²
    <= K_beta/tau Var(W_+|S).
Averaging gives
    E||c_fast||² <= K_beta/tau (ell_S-d_w/2) <= K_beta d_w/(2 tau),
    c_fast(S)=F_S^* Pi_fast h, c_slow(S)=F_S^* Pi_slow h,
    c_w=c_fast+c_slow.
No upper bound on ||F_S^* Pi_slow F_S|| is asserted. In particular the slow sector includes any zero modes; no spectral gap assumption on R_S.

For integer m>=1, 0<=1-r^m<=m(1-r) for r in [0,1], and (1-r^m)^2<=1-r^m. Consequently
    E||F_S^*(I-R_S^m)h||² <= m K_beta (ell_S-d_w/2).
This is a polynomial/actual-update substitute for the sharp spectral projection, with residual F_S^* R_S^m h. No limit m->infinity or speed of equilibration is invoked. For H sampled from the actual conditional law given S, H' sampled by m stationary-preserving random-colour transitions from H, reversibility gives
    F_S^*(I-R_S^m)h
      = (1/2)E[(W_+(H)-W_+(H'))(T(H)-T(H'))|S].
Conjugate the first component as appropriate for complex Gram conventions. Sampling requires the true conditional n and exterior laws and matched vacuum; if w is a propagated source, independent future replicas for products of estimated means and relative errors are still needed. A finite-step auxiliary chain started elsewhere is not automatically stationary. m is not a physical time interval.

The bounds hold on complete finite source tables by polarization/frozen coefficients, with the source quadratic form ell-(I-P)/2; no diagonal-only inference. Actual hidden scores in COL-37's selected small fibres can be further controlled as there, but do not add overlapping contributions as independent costs.

## COL-40 — Full hidden integration in a weighted negative Sobolev norm

### Original complete-data curvature
Fix all hidden variables H, so the conditional visible log density L=log p(S|H) relative to product Riemannian volume in (u,z) is the local central original action plus the coarea log Jacobian and constants independent of S. Conditional on H, p is a finite-dimensional density. Use the product of the unit S³ metrics in u and flat metric in z.

For a tangent vector (v_u,v_z) at a fixed S, evaluate second derivatives along the product geodesic u_i(t)=exp(t v_{u,i})u_i, theta_i(t)=theta_i+t v_{z,i}/sqrt(beta). Here v_{u,i} is expressed in the orthonormal frame. For each unit X_i or Y_i the norm of the first derivative is bounded by q_i=|v_{u,i}|+|v_{z,i}|/sqrt(beta) and of the second derivative by q_i². This follows from the product of unit quaternions and the elementary sine/cosine derivatives; it also holds for reversed links. Hence a spatial plaquette's real product second derivative has magnitude <=(sum_{i in p} q_i)^2<=4 sum_{i in p} q_i². Each visible link is in eight central plaquettes (two sheets), plus two nearest exterior temporal factors, each of which contributes at most q_i². Thus the two-sheet spatial and exterior part of the original log action has quadratic Hessian lower bound -34 beta sum_i q_i². The central seam beta cos(2theta_i) adds a z-Hessian bounded below by -4. The log reference in z has second derivative
    -kappa_i(z)=-(2/beta)(csc² theta_i+sec² theta_i).
No hidden-field size or hidden spectral gap enters any coefficient. In particular for angular-only fields
    -Hess_u L <=34 beta I.
For mixed fields using q_i²<=2|v_{u,i}|²+2|v_{z,i}|²/beta,
    -Hess L[v,v] <=68 beta |v_u|²+72 |v_z|²+sum_i kappa_i(z)|v_{z,i}|².
These are complete-data *upper bounds on negative curvature*, not convexity of the visible marginal or the actual physical potential.

### Weighted divergence and an exact negative remainder
For a smooth visible vector field v(S) compactly supported in the radial interior (all angles unrestricted), apply the weighted vector divergence identity on the visible manifold with H frozen:
    delta_p v=div v+<grad L,v>,
    E[|delta_p v|²|H]
      = E[Tr((nabla v)^2)+(Ric-Hess L)[v,v]|H].
One proof is to integrate -<v,grad(delta_p v)> by parts, commuting covariant derivatives once; the curvature commutator gives Ric and the differentiated log density gives -Hess L. For real fields the trace term is sum_{ij}(nabla_i v_j)(nabla_j v_i), bounded above by ||nabla v||_HS² but not generally nonnegative. Equivalently use the weighted Hodge/Bochner identity. Apply componentwise to complex fields. Compact support removes all radial boundary terms. On the angular factors Ric=2I, on z it is zero.

Average over H and use the actual visible marginal nu, not an independent Haar approximation. For angular fields define
    q_u(v)=E_nu[||nabla_u v||_HS²+(34 beta+2)|v|²].
Only angular derivatives are needed when v_z=0; v_u may depend arbitrarily (smoothly for the initial test) on the radial coordinates. Apply the angular identity with radial coordinates additionally fixed. For mixed fields define
    q_mix(v)=E_nu[||nabla v||_HS²+(68 beta+2)|v_u|²
                  +72|v_z|²+sum_i kappa_i(z)|v_{z,i}|²].
The original weighted divergence energy E|delta_p v|²<=q(v) in the respective cases.

The marginal weighted divergence is delta_nu v=div v+<grad log nu,v> relative to the same volume. At each S the identity E[delta_p v|S]=delta_nu v follows by differentiating the visible density, using the finite nearest-slab representation. Equivalently test against any smooth scalar of S and use conditional integration by parts. Thus
    M(v)=E_nu Var(<T,v>|S)
        =E|delta_p v|²-||delta_nu v||²
        <=q(v)-||delta_nu v||².
Visible-only action or coarea terms do not enter the conditional variance. The subtracted term is the actual marginal divergence norm and is not an assumed Hessian sign. In particular q(v)-||delta_nu v||²>=0 on the test core. This is the signed missing-information remainder: do not discard it in a finite test comparison if it can be measured accurately.

Since E[h|S]=0, the score pairing is exactly
    <c_w,v>_nu=E[h (delta_p v-delta_nu v)].
Cauchy-Schwarz gives the strong test-space inequality
    |<c_w,v>_nu|²
        <=(ell_S-d_w/2) M(v)
        <=(d_w/2) [q(v)-||delta_nu v||²].
Dropping the negative remainder gives a volume-independent bound in the dual of the weighted first-derivative test norm, for the complete hidden correction (strong fibres and Perron exterior included), with no derivative of w. It is not an L² bound on the correction.

For fixed coefficient vector alpha in the angular right-invariant frame, integration by parts in u at each fixed theta and H also gives E[(alpha·T_u)²|theta,H]<=34 beta||alpha||², when using the full angular score (constant visible angular terms must not be arbitrarily dropped for this Fisher statement). This uses div of a constant right-invariant field zero and the geodesic Hessian estimate; after averaging, E[Cov(T_u|S)|theta]<=34 beta I for such fixed coefficient directions. It does not imply a pointwise conditional covariance cap for S-dependent directions, and a gauge-invariant source may have zero mean angular vector by symmetry.

### Visible low derivative spectral cap
Let B be the positive self-adjoint operator obtained by closing q_u or q_mix on the actual visible vector-field space L²(nu), via the Friedrichs quadratic-form construction. In the angular case q_u is the direct-integral angular connection-gradient form plus the stated mass; in the mixed case the singular positive radial potential is retained, using smooth fields compactly supported in the radial interior as a form core by definition. These forms are closable: on compact interior charts the positive smooth density is locally equivalent to smooth volume, derivative closability follows by distributional integration by parts, and multiplication by the nonnegative potential is a closed form. The stated positive mass terms give coercivity. No spectral identification with physical H or exact marginal curvature is claimed.

By duality the bound after dropping the negative remainder is
    ||B^(-1/2)c_w||² <= ell_S-d_w/2 <= d_w/2.
For Pi_vis=1_(0,L](B),
    ||Pi_vis c_w||² <= L (ell_S-d_w/2).
In particular for angular frequencies of the connection form <=Lambda, use L=Lambda+34 beta+2. This is a controlled projection of the *full* score. Hard radial selection has not been differentiated; the previous COL-37 boundary issue does not arise here because every hidden variable is kept and the coarea potential is explicit. No boundary estimate allowing arbitrary endpoint-nonvanishing radial tests is asserted. The q minus divergence form is only needed as a test-space positive quadratic form; no closed-operator assertion about that difference is required.

For any frozen finite test fields v_j and mother sources w_i, one has a genuine joint Gram of h_i and delta_p v_j-delta_nu v_j. The test block is M_{jk}=E Cov(<T,v_j>,<T,v_k>|S), the cross block is <c_{w_i},v_j> (with consistent conjugation), the source block is ell-(I-P)/2 compressed to that table. One may majorize the test block by the polarizations of q minus marginal-divergence Gram and source block by (I-P)/2. Both give positive block Grams; do not replace the signed cross block by separate diagonal statistics. This suggests a practical weak-score test using original conditional replicas or local divergence fields, with actual vacuum and all relative sampling errors still to be paid.

## COL-41 — Double spectral localization of the remaining obstruction

For a common visible spectral projector Pi_vis and the conditional hidden split of COL-39, exactly
    c_w = Pi_vis c_w + (I-Pi_vis)c_fast + (I-Pi_vis)c_slow.
The first term uses the full hidden correction and the visible estimate; the second uses the hidden score Dirichlet budget and the contraction of the visible projection; the third remains unpaid. This is not a claim that two projectors commute. In particular
    ||c_w-(I-Pi_vis)c_slow||
       <= sqrt(L sigma_w²)+sqrt(K_beta sigma_w²/tau),
and the first two terms are orthogonal in the visible L² space, giving the stronger squared bound
    ||c_w-(I-Pi_vis)c_slow||² <= (L+K_beta/tau) sigma_w²
                            <= (L+K_beta/tau)d_w/2.
The same statement holds for a fixed common table in quadratic form, testing all frozen coefficient directions. The signed negative remainder in COL-40 may further improve a finite test dictionary comparison.

On a matched sequence with beta=O(log(1/a)), normalized actual H<=E sources have d_w<=a E. Choose, for sufficiently small a, tau=beta sqrt(a) in (0,1] and L=a^(-1/2). The visible-paid term has squared norm O(E sqrt(a)), the hidden-paid term has squared norm O(E beta sqrt(a)), and both vanish uniformly in volume in this comparison. The only possible nonvanishing part of the correction lies in the high visible derivative / low auxiliary hidden spectrum:
    (I-Pi_vis) F_S^* 1_[0,tau)(G_S) h.
If the full score norm is bounded below by a positive amount along such a source sequence, that part must asymptotically carry the norm up to the explicitly vanishing error. No premise that a true low-energy source must have a nonvanishing score correction is used. Nor is vanishing of this correction alone sufficient for the physical gap; direct visible interactions and source coercivity still need estimates.

The finite-step filter from COL-39 offers a measurement surrogate with the remaining R_S^m term in place of Pi_slow. A finite physical-source dictionary can be tested against visible vector fields without constructing all eigenfunctions of B; the Gram form above gives the exact test cost. Neither this suggestion nor the spectral cap gives a sample complexity or auxiliary mixing bound.

## Necessary countercontrols and audit scope

- Hidden slow response: on a fair abstract binary variable H0=±1 take R=(1-delta)I+delta E, m=k² repeated scores T_i=H0, h=H0/k, delta=1/m. Then ||F^*(I-R)F||=1 and Var(h)=1/m ->0, yet ||F^*h||²=1. This finite positive reversible example is not a Wilson hidden law or necessarily an actual derivative score. It rules out a purely operator-theoretic L² conclusion from the local score energy bound.
- Visible high frequency: on the uniform circle a normalized sin(k x) has fixed L² norm and squared (I-Laplacian)^(-1/2) norm 1/(1+k²). Thus the negative Sobolev estimate alone cannot supply full L² smallness. The abstract controls do not falsify the actual Wilson residual target.
- Full-data curvature and missing-information difference do not imply convexity or a spectral gap of the physical marginal. In particular the flat toron and massless Gaussian controls from earlier rounds remain relevant.
- Finite rational/integer suite: actual periodic incidence at L=4,6,8 and arms 0,1,3; exact finite signed Gibbs projection and Dirichlet/filter controls; exact bilinear stationary-update arithmetic; polynomial integration on S³ of weighted vector divergence with a positive linear density, including a two-hidden-label mixture and the signed divergence subtraction; radial algebra and scalar countercontrols. The checker is the actual executed function, with final result 194706 checks, all pass. The earlier same-suite run before adding 72 mixture checks passed 194634; overlapping tests are not counted twice. These are finite identities/controls, not independent cold review or verification of all analytic steps. No new Wilson production chains, true late-state measurements, Lean, or private-model access.

Next genuine mathematical gate: bound the double residual by exploiting actual central source regularity, conditional hidden spectral support and the original Wilson path, or return to the exact signed sum prediction frame of COL-33. Need a quantitative common bound in the relevant physical phase, source Gram and scales. The original COL-23 integral, uniform physical innovation/gap and continuum/full-spectrum matching remain open. Do not treat B or G_S as the physical transfer or extrapolate the finite checks into a mass-gap claim.
