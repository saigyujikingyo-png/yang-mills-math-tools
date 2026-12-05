# COL-45–47 — actual collective finite displacements, gauge-coherent multiscale rotations, physical capped form

2026-12-05 UTC. Fixed parent cd63a92e85023814cbc82c547c771cba01bb14eb; retain COL-21, COL-29, PRE-02, COL-42–44, and PR #1's same-source physical certificate. All Wilson comparisons are for the actual ordinary finite spatial periodic SU(2) Perron representative (side >=4), restricted to invariant physical sources. The main gap, original COL-23 integral, continuum construction and full-spectrum matching are open. No worldwide priority claim.

## 0. The single physical source and variance account

At beta>0 let X,Y be adjacent slices of the true stationary physical path, S=X+Y, U=sqrt(beta) S+G with independent standard Gaussian G. For centered w in L²(pi), set
    d=<w,(I-P)w>, h(U)=E[w(X)|U], f(S)=E[w(X)|S],
    F(s)=E_G h(sqrt(beta)s+G), V(s)=Var_G h(sqrt(beta)s+G),
    N=E V(S), ell=E Var(w(X)|S), E0=||f-F||².
COL-21/29/42 give exact d=ell+E0+N, ell>=d/2, N<=d/2, ||w(X)-F(S)||²=d-N, ||F||²>=||w||²-3d/2. F is linear in w, gauge invariant on ambient sum coordinates. For fixed finite box, h has at most exponential-linear growth in U by the compact prior and Cauchy--Schwarz posterior formula; the shifted Gaussian averages and likelihood inner products below exist, including for proposed s outside actual support. No smoothness or boundedness of w is required. Complex sources use Hermitian Grams.

## COL-45 — finite displacement likelihood Gram (all orders, no volume cost)

### Exact identity and frame envelope
For any finite family of ambient displacements delta_i at a fixed s, let
    L_i(G)=exp(sqrt(beta) delta_i·G-beta|delta_i|²/2),
    Delta_i=F(s+delta_i)-F(s).
Change Gaussian variable in the definition of F. Then
    Delta_i=E_G[(h(sqrt(beta)s+G)-F(s))(L_i-1)],
    K_ij=E[(L_i-1)(L_j-1)]=exp(beta delta_i·delta_j)-1.
Cauchy--Schwarz in the common Gaussian L² space, for every vector of coefficients, gives Delta Delta*<=V(s) K. This includes singular K; equivalently Delta is in its range and Delta*K^dagger Delta<=V(s). It is the finite test-point likelihood-ratio (Barankin/Hammersley--Chapman--Robbins) geometry, used here on the true physical seam estimator, not an external independent Wilson reference field.

Let B=(beta delta_i·delta_j) be its Euclidean Gram and let max B_ii<=r, r>0. Then
    K=sum_(k>=1) B^{Hadamard k}/k!,
    ||K||<=((exp(r)-1)/r)||B||.
Indeed each power is PSD; for a PSD matrix B the Schur multiplier M->B Hadamard M maps 0<=M<=||M|| I to a matrix <=||M|| diag(B). Apply this successively to the powers, obtaining ||B^{Hadamard k}||<=r^{k-1}||B||. The analogous norm bound for the degree>=2 sum is ((exp(r)-1-r)/r)||B||. Thus the *whole family* of finite displacement responses is controlled by a single V(s) times its Gram norm. No factor counting directions or coordinates is needed if that Gram norm is bounded. The family may be chosen measurably as a function of the original pair or exterior; condition on it and s before integrating the independent reference G. A family depending on w may be useful for a scalar estimate but does not define one frozen common mother-table operator.

For disjoint-support nonzero deltas, the centered likelihood ratios are orthogonal, even if the deltas were selected jointly from the actual field. Thus
    sum_i |Delta_i|²/(exp(beta|delta_i|²)-1)<=V(s).
For disjoint deltas and nonempty subsets J, the mixed difference
    Delta_J F(s)=sum_(A subset J)(-1)^{|J|-|A|} F(s+sum_(i in A)delta_i)
is the inner product with product_(i in J)(L_i-1). Distinct nonempty supports J are orthogonal and their squared norms are product_(i in J)(exp(beta|delta_i|²)-1). Bessel therefore pays all these mixed stencils simultaneously from V(s). Zero shifts give identically zero differences and are omitted. These are ambient finite differences, not a claim every shifted configuration is distributed as the actual pair.

**Gauge improvement.** F is gauge invariant because the true posterior and Gaussian are equivariant. Each proposed s' can be replaced in a finite test by any gauge transform of s'; one may minimize the ambient norm of s'-s over the compact group. If choosing different aligning gauges for different proposals, recompute their actual Gram; disjoint support or frame estimates are not automatically preserved. No global smooth gauge choice is required.

### Reuse precisely the cross-colour budget, not all Hermite energy twice
For the fixed independent-link colouring of COL-43, decompose delta_i into its disjoint colour restrictions delta_(i,c). Define
    X_i=F(s+delta_i)-F(s)-sum_c [F(s+delta_(i,c))-F(s)].
The corresponding likelihood test is L_i-1-sum_c(L_(i,c)-1). Since L_i is a product of its independent Gaussian colour likelihoods, this test belongs exactly to the sum of Gaussian ANOVA sectors meeting at least two colours. Its Gram is
    Kx_ij=exp(beta delta_i·delta_j)-1
             -sum_c [exp(beta delta_(i,c)·delta_(j,c))-1].
It is PSD, and as a projection of the likelihood family onto a subset of Hermite orders/supports, it is <=sum_(k>=2) B^{Hadamard k}/k! in Loewner order. Consequently
    sum_i |X_i|² <= ||Kx|| V_cross(s)
                <= ((exp(r)-1-r)/r)||B|| V_cross(s),
where V_cross(s) is the cross-colour Gaussian noise variance at the SAME s of the SAME h. After averaging this is paid only by N_cross from COL-43. This allows Q(F) and a priced mixed finite-difference form to be added on disjoint Gaussian budgets. It does not authorize adding the full finite displacement budget to Q(F). Mixed increments can vanish for additive collective modes; keep the first-order displacement channel as well.

## COL-46 — original-law gauge-coherent multiscale pair rotations

### Common physical frame, including both relative and common rotation
Freeze the actual two nearest outer slices A,B. Given them, the central pair probability is proportional to exp(W) in product Haar on its 2n links, with
    W=beta[S_sp(X)+S_sp(Y)+X·Y+A·X+B·Y].
This is the finite conditional law of the original stationary Perron path, not a new effective action. We can fix also an independent random root frame (Haar) and any deterministic measurable geometric construction from the outer slices. Directions must remain fixed during every update in the family.

Use an orthonormal real family v_i in R^(3*2n) = imaginary quaternions on both sheets, with the property that within each vector the magnitude of every nonzero link-sheet entry equals a common m_i. For example, normalized discrete dyadic Haar contrasts on spatial cubes (on dyadic boxes), independently on spatial link orientations, combined with the three imaginary axes and the two-sheet common/difference contrasts. An orthonormal subfamily suffices, and other boxes can use a partition supporting such constant-magnitude contrasts. On a support of size M the nonzero magnitude is 1/sqrt(M). For physically thick blocks choose their sizes along the matched lattice sequence, but this is not a claim of response at that scale.

To avoid a purely arbitrary raw gauge orientation, transport the three root axes to origins of the central links using specified paths in ONE frozen outer spatial slice, with orientation chosen so that the transporter to v transforms as g_v U g_root^-1. The adjoint transformations are pointwise orthogonal, preserve norms and the full frame Gram. A Haar root frame makes the construction equivariant in distribution under simultaneous spatial gauge transformation. All directions use a common transported frame; do not independently choose path-dependent frames per direction and assume orthogonality survives. A fixed raw frame is also valid for the quadratic comparison on invariant w, but need not have good physical collective coverage. Gauge-coherent transport through an outer tree is a legal family, not a theorem that its coherence is good at physical lengths.

### Exact Cayley rotations with a uniform Gaussian frame cap
Write q for the vector of both central unit quaternion links. For imaginary v and real step t, the Cayley rotation
    g(t v)=(1+(t/2)v)(1-(t/2)v)^(-1)
          =(1-t²|v|²/4+t v)/(1+t²|v|²/4)
is unit, with g(-t v)=g(t v)^(-1). Its angle is 2 arctan(t |v|/2), at most |t v|. Rotate q_j -> g(t_i v_(i,j)) q_j for each link-sheet index j, where 0<=t_i<=t (and optionally choose either sign). These are exact transformations of actual SU(2) links and preserve product Haar. The sum s' is formed from the changed X,Y. Separate pair displacement into radial and tangent columns
    a_(i,j)=(Re g-1)q_j,
    b_(i,j)=(Im g)q_j,
    delta_pair,i=a_i+b_i.
All radial columns are orthogonal to all tangent columns in pair ambient space (at each j, Re v=0). The tangent column is t_i/(1+t_i² m_i²/4) times the original orthonormal v_i multiplied pointwise by q_j, an isometry from imaginary generators to tangent vectors. Hence the tangent column map norm <=t. For radial columns, |a_(i,j)|<=t² |v_(i,j)|²/2. The nonnegative matrix M_(j,i)=|v_(i,j)|² has column sums 1 and row sums <=3 by orthonormality in the 3 coordinates at each j. Schur's test gives radial column map norm squared <=3t^4/4. Therefore
    ||Delta_pair||_op² <=t²+3t^4/4,
and each pair displacement has squared norm <=t². The sum map from the pair ambient space to S has squared norm 2. Choose r in (0,1], t²=r/(2 beta), so for the sum displacements, independently of support sizes, number of scales, the actual q and any t_i<=t,
    beta|delta_i|²<=r,
    ||(beta delta_i·delta_j)||<=r(1+3r/(8 beta)).
Consequently with
    C_r=(exp(r)-1)(1+3r/(8 beta)),
    Cx_r=(exp(r)-1-r)(1+3r/(8 beta)),
the finite response forms satisfy pointwise
    sum_i |F(s+delta_i)-F(s)|² <= C_r V(s),
    sum_i |X_i|² <= Cx_r V_cross(s).
Both signs can be handled as two separate lists, or any independently chosen signs per list (same orthonormality and magnitudes). No assumption that actual rotations preserve S length is made. Common rotations alone would preserve per-link relative quaternions and miss radial variation; the full pair frame includes relative or separate sheet rotations to avoid this structural omission. All angular derivatives and probability comparisons below refer to the original pair, not to a Gaussian approximation of its action.

### Actual conditional reversible block moves and a uniform mean acceptance estimate
At fixed outer/frame labels choose for each direction i symmetric sign and a source-independent radius law on [0,t] (e.g. uniform on [t/2,t] to include an interval). Use Metropolis acceptance alpha=min(1,exp(W(q')-W(q))) with the full changed original action. This is reversible because the inverse proposal has opposite sign, same radius and Haar-preserving transformation. Make it lazy: K_i=(I+M_i)/2. It is a self-adjoint positive Markov contraction on the actual conditional pair law. No mixing speed asserted.

For any product geodesic with angular generators a_j, |q'_j|=|a_j|, |q''_j|=|a_j|². A spatial plaquette real quaternion product has second derivative magnitude <=(sum_(j in p)|a_j|)^2<=4 sum_(j in p)|a_j|². Each spatial link on each sheet belongs to four plaquettes. Each nearest outside temporal field contributes <=|a_j|². For central electric coupling X_e dot Y_e the second derivative magnitude <=(|a_X|+|a_Y|)^2<=2(|a_X|²+|a_Y|²). Therefore along any such geodesic
    |W''|<=19 beta sum_j |a_j|².
This is a complete original-action bound, not a marginal Hessian or typical-field estimate. In particular for a single Cayley frame direction, its geodesic rotation has sum |a_j|²<=t². Haar invariance implies E_mu W'=0 at the start (differentiate the integral of exp W under the fixed rotation). Taylor's formula gives KL(mu || (rotation_inverse)_*mu)<=19 beta t²/2. With total variation defined as half the L1 difference, Pinsker gives, for each fixed signed radius and conditional outer/frame background,
    E_mu alpha>=1-sqrt(19 beta t²/4)>=1-sqrt(19 r/8).
The mean acceptance is 1-TV of the two densities related by the transformation, via integrating min(exp W,exp W_shift) over Haar. This is uniform over volume and block size. For r=1/16 the lower is ~0.6147 before laziness; it may be vacuous for large r. Also pointwise at least one of the plus/minus signs at the same radius has alpha>=exp(-19 beta t²/2)=exp(-19r/4), since the two first-order terms cancel in their sum and each second-order error is bounded. This does not assert a source-weighted lower or equality of plus/minus responses. Do not multiply an unweighted mean acceptance by a source variance.

The full frame, with a radius density positive on an interval, has only constants as common fixed functions on the central pair at fixed exterior (if it spans the full pair generator space). Indeed a zero Dirichlet sum means invariance a.e. under almost every radius in each direction, acceptance is positive, and the smooth positive conditional density is equivalent to product Haar. In L² Haar the group representation is strongly continuous. Radii in a full-measure subset of an interval generate the one-parameter group for that direction (differences approach zero); invariance extends by continuity. A spanning set of directions generates the connected product group, since their infinitesimal generators span its Lie algebra. Thus the common fixed functions depend only on the frozen exterior labels. This is a qualitative kernel assertion at fixed volume and beta. A truncated coarse family may have extra invariant subspaces. No quantitative mixing or gap on those fibres follows.

## COL-47 — fuse overlapping scales without repeated proxy error

### Proxy lower form and actual central-source capped form
For M directions, define the positive bounded auxiliary generator on the enlarged actual law (including frozen outer and frame labels)
    A_rot=sum_(i=1)^M (I-K_i).
No commutation needed. Its quadratic form on any F is the sum of half squared accepted changes. In the above lazy symmetric proposal,
    <F,A_rot F>=(1/8) E sum_i [alpha_i+ |Delta_i+ F|²+alpha_i- |Delta_i- F|²],
with the indicated radius integration. All expectations are over the true stationary central pair and original outer labels, with actual rotations; accepting/rejecting cannot increase this nonnegative upper bound. By COL-45/46, for the special F_w,
    <F_w,A_rot F_w><= c_r N,   c_r=C_r/4.
This pays every overlapping scale together. The operator-valued form 2/c_r times this energy, as a quadratic form in w via the linear map F, is therefore <=d. It is finite/positive even for a growing family because the bound holds on all L² sources at fixed cutoff. It is not the old full-block refresh operator.

To use the actual central w(X) rather than conditional posterior reconstruction for every proposal, cap the whole generator, not each overlapping move's approximation error. Let
    C_rot=A_rot(I+A_rot)^(-1)=I-(I+A_rot)^(-1).
Then 0<=C_rot<=I and C_rot<=A_rot. Write Jw=w(X) embedded in the actual extended pair probability. Its norm is ||w||. Triangle inequality for C_rot^(1/2), the exact proxy error d-N and the bound above give
    sqrt(<Jw,C_rot Jw>) <= sqrt(c_r N)+sqrt(d-N)
    <Jw,C_rot Jw> <= (1+c_r)d.
Hence the actual physical positive form
    L_rot=(1+c_r)^(-1) J* C_rot J
satisfies
    0<=L_rot<=I-P.
The projection onto the physical invariant Hilbert space is understood in the compression J*. The form may use a frozen random frame average, still positive and common. For beta>=1 and r=1/16, the numerical constant c_r is <.017, so the physical price (1+c_r)^(-1) exceeds .983; this is a price for the explicitly small rotations, not for arbitrary block refresh, nor a response lower.

An actual stationary-update representation:
    A_rot=M(I-Kbar), Kbar=(1/M)sum_i K_i,
    (I+A_rot)^(-1)=(1/(1+M))sum_(k>=0) (M/(1+M))^k Kbar^k.
Sample a geometric number of auxiliary updates with mean M, using one fixed outer/frame label for the whole sequence. This is an exactly defined reversible Markov kernel in ideal arithmetic, giving a half squared central-source difference for C_rot. The update time is not physical time. Finite scan length, truncation or imperfect initialization require error accounting; no simulation of this kernel is claimed here. Alternatively test a chosen single family member or proxy form directly.

The cap obeys C_rot>= (I-K_i)/2 for every i, by operator monotonicity of A(I+A)^(-1), which follows from inversion order. More generally on a source f define E=<f,A_rot f> and M2=||A_rot f||²; spectral Cauchy--Schwarz gives
    <f,C_rot f> >= E²/(E+M2)
when E>0 (zero energy gives zero). It exposes the remaining issue of response concentrated on large auxiliary generator eigenvalues; no uniform M2/E bound is assumed. It can be tested for the same frozen physical source or bypassed by measuring the resolvent directly.

### Reuse old cross-colour price on collective stencils
Let Zx=E of sum of squared cross-colour increments X_i for the chosen frame rotations (e.g. the average over the two sign lists, with the same fixed radius distribution; no MH acceptance required for this stencil). Individual partial-colour shifts are actual quaternion rotations of those selected link components, and F is evaluated at their sums; these partial proposals need not be stationary since the finite difference identity is pointwise at the actual parent S. We have Zx<=Cx_r N_cross. COL-43 gives
    d>=2[E0+Q(F_w)+Zx/Cx_r].
This is a genuine non-overlapping fusion of the earlier fine conditional ANOVA with a multiscale mixed-response diagnostic. It must not be added freely to 2<c_rot>/c_r which spends all N. If desired use a fixed convex combination of the valid full physical lower forms, including PR #1's L_X/2, the COL-44 L_F and L_rot. Or test them separately on the same frozen source Gram. No use of a universal per-block Poincare constant is required for these comparisons.

### Correct physical target and one quantitative failure diagnosis
Retain W_N=P^N W with actual vacuum-orthogonal W, same phase and normalization G_N=W_N*W_N. A uniform relative lower W_N*L_rot W_N>=kappa a G_N (or another common dominated form) at suitable late depths gives the already-established backward spectral-moment and matched continuum source-spectrum implication. This remains unproved. Constant rotation price avoids the exponential penalty for refreshing a macroscopic block; the rotation amplitude per link of a normalized support of size M is of order (beta M)^(-1/2). This tradeoff is essential; no actual response of order a follows from price, high acceptance, orthonormality, full kernel or the ability to sample the auxiliary resolvent.

Concrete measurement gate: use a common mother table and physical scale ell, chosen and frozen before the measurement. Take coarse frame directions with support side comparable to ell/a (and their companion fine-scale orthogonal subfamily), same actual outer conditions. Measure complete G_N, E_coh(W_N)=W_N*J* A_coh J W_N and M2_coh, or the direct C_coh Gram, and retain L_X/2 and actual physical coarse-time ratio as independent controls. The upper physical certificate applies to the C_coh form at the stated price; an E_coh lower alone requires the second-moment bound to avoid cap dilution. Estimate the same quantities on the normalized worst generalized direction of the common Gram, not merely diagonals. The raw proxy form needs true Gaussian posterior and independent conditional replicas; w=P^N W needs matched future arms and independent products for conditional-mean estimators. All finite-box/thermal/relative statistical errors remain. A finite lower does not establish uniformity, and a zero coarse-family lower can just be dictionary blindness.

## Gaussian scale calibration and countercontrols
For an unconstrained real one-mode Gaussian stationary pair with density proportional to exp[-A(x²+y²)/2+beta xy], A>beta, let lambda=beta/A, sigma²=lambda/[beta(1-lambda²)], w=x/sigma. Its reversible physical transition is Gaussian with first eigenvalue lambda. The Gaussian seam is exact if its separated conditional base also includes the factor exp(-beta x²/2) from the Gaussian identity. Given U=sqrt(beta)(x+y)+G the conditional x has mean sqrt(beta)U/(A+beta). Thus
    d=1-lambda, ell=d/2,
    F(s)=lambda s/[(1+lambda)sigma],
    N=lambda(1-lambda)/(1+lambda),
    E0=(1-lambda)²/[2(1+lambda)],
    ||F||²=2lambda²/(1+lambda).
For a Euclidean displacement delta aligned with this mode and beta delta²=r, its exact finite-difference price |F(s+delta)-F(s)|²/(exp(r)-1) equals [r/(exp(r)-1)] N. In multiple orthogonal Gaussian modes take a fixed eigenvector and disjoint block shifts aligned with its restrictions; the sum of these normalized prices has the same value because the squared restrictions sum to one. A direction orthogonal to that mode is exactly blind, even when the physical spectrum is massive. The finite likelihood tool is well calibrated for this class; it detects actual physical loss, not a universal gap. The explicit rational controls lambda=1-a and lambda=1-a² have N/a->1/2 and N/a->0 respectively. No inference that an actual Wilson physical soft mode is Gaussian. In particular additive modes have zero cross-colour mixed stencil. Keep earlier shared-flux, massive-scan and toron countercontrols.

## Validation and remaining obligations
The exact rational suite uses finite-degree Gaussian Hermite features (not the full exponential kernel numerically), projected cross-colour Grams and finite-difference identities, rational orthonormal multiscale and two-sheet direction families, actual quaternion Cayley and single plaquette/electric factor curvature, finite reversible overlapping Metropolis/resolvent comparisons, and Gaussian physical variance calibration. 72952 assertions passed in the actual tool execution. The exact rational test families use four-child scalar contrasts on 4 and 16 sites and separate-sheet or four-component signed two-sheet frames; the general dyadic cube/transported-frame results are analytic, not a new Wilson production run. No independent continuous proof audit or Lean. The full exponential likelihood and Pinsker arguments above are mathematical derivations. No new actual late-state measurements or evidence of a uniform mass-gap lower. See ROUND-REVIEW.md for the critical-path decision.
