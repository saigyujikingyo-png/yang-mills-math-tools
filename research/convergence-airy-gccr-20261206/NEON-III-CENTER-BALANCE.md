# NEON-III: single twist, true odd-sector obstruction, and positive topological balance

2026-12-06. Input: user's third Neon joint handoff (195 lines), pinned project review d363d825e7c77876e06b05859c178fe823218c2e. Research derivations below are new drafts in this packet, not independently audited, Lean-formalized, or claimed novel. No model session was dispatched. No four-dimensional production or continuum mass-gap proof.

## 1. Accept single twist, with corrected target

Use m23=1 only, and full coordinate-even projection Pi_n in original time 0. The proof in NEON-DC01-DC02 and neon-audit-20261206/UPSTREAM-DC01-INTEGRATION.md takes just one reorientation (time direction 2). At fixed k1,k3 retain static twists n01=k1, n03=k3, n13=0. Original k2 inserts C0 in the new time seam. Let A=A_(k1,k3), P0=(I+C0)/2, P3,-=(I-C3)/2, period N2. Then
  D_b=Tr(A^N2 P0), O_b=Tr(A^N2 P0 P3,-),
  p = sum_b O_b / sum_b D_b, b=(k1,k3),
  Z_(n,m)/Z_(n,0)=1-2p>0,
  V_m(T)= -2 log(1-2p(T)) + log(1-2p(2T)).
In the standard Wilson construction, A=M K M with positive-type electric convolution K and positive magnetic M, so A itself is PSD even when magnetic signs are twisted. Even N2 remains sufficient if only self-adjointness has been established. Do not confuse PSD with entrywise positivity in the spin basis.

Exact per-background expression:
  O_b = (1/4) sum_(k2=0,1) [Z(k1,k2,k3;0)-Z(k1,k2,k3;m)].
  D_b = (1/2) sum_(k2=0,1) Z(k1,k2,k3;0).
This is a Fourier difference of positive partition functions, NOT a partition function restricted to half-integer topological charge. In smooth continuum twisted bundles Q mod1=-k1*m23/2 for this pair of backgrounds, but that observation does not identify the difference O_b with a topological-charge-restricted integral, or assign a classical Q to arbitrary rough Wilson links. Nor does small p force each conditional O_b/D_b small if its actual D_b weight is small. Retain all four weights in the common normalization. References: de Forcrand/von Smekal arXiv:hep-lat/0107018; Morikawa et al., PTEP 2025 063B04, https://academic.oup.com/ptep/article/2025/6/063B04/8131510.

Single-twist flat holonomy classification: P2 and P3 anticommute; choose i sigma2, i sigma3, P1=+/- I. Common adjoint fixed space zero. Center C1 exchanges classical wells; C2,C3 act on adjoint colors via rotations pi about color 3,2. Full neutral free oscillator projection keeps equal number parities in all three colors. Shifts s=(0,1/2,1/2),(0,0,1/2),(0,1/2,0), 2 transverse polarizations each, all integer momenta. Set Z_c=prod (1-e^-omega T)^-2, Z_c^sign=prod (1+e^-omega T)^-2, E_c=(Z_c+Z_c^sign)/2, O_c=(Z_c-Z_c^sign)/2. Neutral free trace is E1 E2 E3+O1 O2 O3; classical two-well projection contributes one copy, not two. These are quadratic free diagnostics, not the interacting sector trace. Recomputed at cutoffs 10 and 12:
 rho=.5: psi=7.281734656326704
 rho=1:  .10471401426302092
 rho=1.5:.003438938854728142
 rho=2:  .00014138505512101585
 rho=2.5:.00000604722492636394
 rho=3:  .00000026070443037177925
At illustrative epsilon=1/4097 and seed psi_free(2), sufficient p <= (1-exp(-(epsilon-psi_seed)/2))/2=2.56733358029e-5. No proof of epsilon_n(2) for spatial ascent: homogeneous free oscillator has this same small psi for every L at fixed rho and gap ~1/L, including after fixed finite symmetry projection. Any Wilson ascent must pay actual spatial gluing and vacuum-relative errors. If a legitimate recurrence d_(k+1)<=A d_k^2+eta_k is obtained, then psi_seed<=log(1+q/(2A)), A eta_k<=q^(2^(k+1))/4, 0<q<1, suffice for d_k<=q^(2^k)/(2A), since d=Tr exp[-T(H-E0)]-1<=exp(psi)-1. This is conditional arithmetic, not a new ascent theorem.

## 2. Audit the zero-action-node argument

A-II: a gauge-invariant C3-odd continuous function vanishes on center-fixed gauge orbits. The supplied example of P3 pure imaginary, P1=P0=+/-I is correct after accounting for a gauge change that moves the cut. The sphere of axes becomes one point per center-label choice in the gauge quotient, not an S2 of distinct gauge orbits.

The U(1) quotient-distance lower bound is valid in the unit circle metric: each winding cycle has holonomy shift pi mod 2pi and Cauchy-Schwarz along its L3 links costs at least pi²/L3; sum over L1*T disjoint cycles. But U(1) has a zero-MAGNETIC-action path for a center flip: multiply every direction-3 link by exp(i pi s/L3), s in [0,1]. All plaquettes unchanged even for nonflat U(1) configurations, and endpoint is gauge-equivalent to the center cut. The energy cost of a magnetic twist is not the cost of changing an electric holonomy. Absence of fixed nodes does not imply an O(beta) magnetic barrier. SU(2) commuting flat configurations also admit flat toron interpolation, but noncommuting transverse fluctuations matter.

## 3. New analytic no-go for polynomial odd gap in Neon's untruncated one-site model

Claim (draft theorem): for the exact ordinary untwisted one-vertex three-loop Wilson transfer of the report, with normalized electric K and magnetic M, let lambda+ be its top eigenvalue and lambda- the top on C3 odd and C0 even. There exist constants c,C>0, beta0 finite such that for beta>=beta0,
  0 < 1-lambda-/lambda+ <= C exp(-c sqrt(beta)).
In particular a lower bound c0 beta^-1 or c0 beta^-1/3 on this odd gap is impossible in THIS model. This is an upper bound on the gap, not its exact asymptotic and not an assertion about growing lattice or fixed physical volume refinement. Analogous Hamiltonian small-volume vacuum-valley and electric flux splitting are known, see Koller/van Baal Nucl.Phys.B 273 (1986) 387, DOI 10.1016/0550-3213(86)90252-X and Ann.Phys.174 (1987) 299. No inference from their effective Hamiltonian is used here.

### 3a. Original transfer and Perron
On X=(S3)^3, U_a=(a_a,u_a), use raw product K_beta(x,y)=prod_e exp(beta x_e.y_e)/Z4(beta) with normalized Haar. K is a positive self-adjoint Markov contraction. Gauge invariance under simultaneous conjugation commutes with K and M; raw strictly positive transfer has a unique positive normalized ground psi, invariant by uniqueness. Thus the raw top equals the physical top; all the trial sources below are gauge invariant. Use normalized magnetic factor
 M(x)=exp[-beta sum_(i<j)|u_i cross u_j|²] <=1,
 A=M K M.
This differs from Neon's A only by common factor exp(-3 beta), which cancels spectral ratios. C0,C1,C3 are commuting independent link center flips. Psi is even under all. Positive gap at each finite beta follows from compact positivity improvement.

### 3b. A quartic-well trial: lambda+ >= 1-C0 beta^-1/3
For beta>=1 let r=beta^-1/3. Use normalized product f of radial Lipschitz tents (1-theta/r)_+ about the identity on each S3. For theta<=r<=1, sin theta between theta/2 and theta; the one-edge derivative norm squared divided by L2 norm squared is <=40/r² (integral t²(1-t)²=1/30). Thus sum of the three derivative norms <=120/r². For one-edge convolution, by Haar translation and integrating along a geodesic,
  <f,(I-K_e)f> <= (E theta²/2) ||grad_e f||².
E theta² <= (pi²/2)(1-I2(beta)/I1(beta)) <=2 pi²/beta, using the prior AIRY Bessel ratio bound I2/I1>=beta/(beta+4). The commuting positive contractions obey I-prod K_e <=sum(I-K_e). On f's support, 1-M <=3 beta r^4. Therefore
 lambda+ >= <Mf,K Mf> >= 1-120 pi²/(beta r²)-6 beta r^4
            =1-(120 pi²+6) beta^-1/3.
The trial is gauge invariant. It need not itself be center-even: the global positive Perron is in the even sector and bounds every trial. Constants deliberately not optimized.

### 3c. The equatorial collar has a uniform spectral loss
Let B={|a3|<=3/4}. For y in B, |u3|>=1/2. Given y3, take the 2D imaginary plane E perpendicular to u3. Under K_beta, y1 is tilted Haar S3 with field norm beta and is independent of y3 given x. Uniformly in the field direction and plane E, for t<=1/4:
  Pr(|Pi_E y1|<=t)<=200(1+beta)t².
For completeness, Haar projection to a 2D plane has uniform disk density; tilt projected density is exp(a.z) I0(|b| sqrt(1-|z|²))/(pi Z4(beta)). Split |b|>=beta/2 (argument >=beta/4) and |b|<beta/2 (exponent <=3 beta/4), use I0(s)<=2 exp(s)/sqrt(1+s), Z4>=exp(beta-1/2)/(24(1+beta)^(3/2)), and sqrt(1+beta) exp(-beta/4)<=2. These give density <=200(1+beta)/pi in |z|<=1/4. The lower Z4 bound follows from the radius (1+beta)^-1/2 spherical cap, sin theta>=theta/2. I0 bound follows by integrating cos theta<=1-2theta²/pi² on [-pi,pi].
Choose t=1/(20 sqrt(1+beta)); probability outside tube >=1/2. On that event beta |u1 cross u3|²>=1/3200 for beta>=1. Therefore, integrating over y1 at fixed y3 in B, the factor M(y) has conditional mean <=1-delta, delta=(1-exp(-1/3200))/2>0. A(x,y)<=K(x,y) M(y) and A is symmetric, so Schur row/column bound gives
  ||1_B A 1_B|| <= 1-delta.
This is the transverse fluctuation penalty even near flat configurations; no classical positive barrier was assumed.

### 3d. Exponential localization from the actual integral kernel
Let phi(x)=max(0,3/4-|a3|), s=alpha sqrt(beta), and A_s=e^(s phi) A e^(-s phi). Since |phi(x)-phi(y)|<=|x3-y3|<=theta_3, use
  |A_s-A|(x,y) <= K(x,y) (exp(alpha sqrt(beta) theta_3)-1).
For 0<=alpha<=1, normalized Haar tilted angular density sin²theta exp[-beta(1-cos theta)] gives
  E(exp(alpha sqrt(beta) theta)-1) <= C_m alpha,
  C_m=12 exp(1/2) integral_0^infty z³ exp(z-2z²/pi²) dz < infinity.
Proof: denominator >=exp(-1/2)/(12 beta^(3/2)) by integrating theta<=1/sqrt(beta); numerator <=alpha beta^(-3/2) times the displayed integral by sin theta<=theta, 1-cos theta>=2theta²/pi², exp(alpha z)-1<=alpha z exp(z). Schur gives ||A_s-A||<=C_m alpha. Choose alpha=min(1,delta/(4 C_m)). Then ||1_B A_s 1_B||<=1-3delta/4. From 3b, for large beta lambda+>=1-delta/4. Ground equation multiplied by e^(s phi), split B/Bc, with phi=0 outside B, gives
  ||e^(s phi) psi_B|| <= (2/delta)(1+delta/4)||psi_Bc|| <= C_delta.
The inverse exists by Neumann series because lambda+>||1_B A_s 1_B||, even though the conjugated operator is not self-adjoint. On D={|a3|<=1/2}, phi>=1/4, hence
  pi(D)=||1_D psi||² <= C_delta² exp(-alpha sqrt(beta)/2),
  pi=psi² dHaar.
All weights bounded at each finite beta. This proves actual ground measure avoids a fixed collar, not just localization of a chosen trial state.

### 3e. Odd sign trial and physical Rayleigh quotient
Ground transform P=psi^-1 A psi/lambda+. Take w=sign(a3), unit in L2(pi), gauge invariant, C0,C1 even and C3 odd. Boundary a3=0 is Haar-null. Dirichlet exact:
  1-lambda-/lambda+ <= <w,(I-P)w> = 2 Pr_(stationary pair)(different signs).
If signs differ, either one endpoint is in D or |a3(x)-a3(y)|>=1. Both endpoints have pi marginal; latter event probability <=lambda+^-1 ||A_largejump|| <=lambda+^-1 sup_x int K(x,y) 1_{|x3-y3|>=1}dy. Kernel symmetry and Schur justify this bound, using ||psi||=1. The cap normalization gives tail <=24 exp(1/2)(1+beta)^(3/2) exp(-beta/2). Consequently
  1-lambda-/lambda+ <= 4 C_delta² exp(-alpha sqrt(beta)/2)
             +48 exp(1/2)(1+beta)^(3/2) exp(-beta/2)/lambda+.
Absorb constants into C exp(-c sqrt(beta)). This proves the stated asymptotic upper bound without an eigenvalue cutoff. Constants extremely conservative, not a useful quantitative estimate at beta=1..16. No matching lower tunneling rate or exact asymptotic coefficient.

A basic lower gap for this one-loop center cut follows independently from raw kernel parity pairing: |A(x,y)-A(x,C3 y)| <= tanh(beta) [A(x,y)+A(x,C3 y)]. For odd f, its Rayleigh quotient <=tanh(beta) times that of |f| (even); hence 1-lambda-/lambda+>=1-tanh(beta). This bracket is wide; the stronger new statement is the exponential UPPER bound.

### 3f. Static backgrounds 10 and 11 have additional classical barriers
Signs eps13=1, eps10=(-1)^k1, eps30=(-1)^k3. Normalize M=e^-beta H, H=sum_{positive}(cross²)+sum_{negative}(1-cross²). All four have a flat minimum, so each lambda+>=c_b>0 uniformly for beta>=1: choose normalized indicator of product angular caps radius beta^-1/2 about one minimum. H<=C r² there by smoothness and critical minimum; M>=e^-C. K lower on pairs of points in caps >=c beta^(9/2), their product Haar volume >=c' beta^-9/2, giving Rayleigh lower. Raw top is physical neutral by symmetry.

10: put s10=|u1 cross u0|². H=1-s10+|u1 cross u3|²+|u0 cross u3|² >= |u3|²/2. Indeed min eigenvalue of the sum cross quadratic forms >=s10/2 by the two-vector Gram eigenvalue bound. Thus on D={|a3|<=1/2}, H>=3/8 and ||psi_D||<=e^(-3 beta/8)/lambda+ by eigenfunction equation and ||K M||<=1. Sign(a3) test as 3e gives odd gap <=C exp(-c beta). 01 interchanges the role of 1 and 3: its flat doublet is C1 odd, not C3 odd; no C3 gap claim here.

11: flat minima have u1 and u3 parallel or antiparallel and both orthogonal to u0. Set h=u1.u3, C3-odd, C0-even. Writing A1=|u1|²,A3=|u3|², H>= (1-A1)+(1-A3)+A1 A3-h²>=1-h². Collar |h|<=1/2 thus has H>=3/4; sign(h) flips outside it only if at least one of link 1,3 has chord jump>=1/2. Same argument yields odd gap <=C exp(-c beta). These are finite reduced-model upper bounds; relative background weights and full odd thermal trace still require control.

Implication: the proposed node-based odd polynomial enhancement fails already in 00 at large beta, and 10/11 can have even stronger barriers. This does NOT refute a genuine non-Abelian confinement mechanism on growing four-dimensional lattices. It locates a concrete ultraviolet obstruction that a physical coarse-scale estimate must overcome.

## 4. Exact positive center-sign active-plaquette representation for P1

This is the positive-measure alternative to absolute-value recoupling. The underlying SO(3) x Z2 rewrite is standard (Tomboulis; Alexandru/Haymaker arXiv:hep-lat/0009013 and 0111020). Here use an exact auxiliary active-constraint expansion and the single-twist neutral comparison.

On finite ordinary four-dimensional torus choose measurable lifts q_e of each SO3 edge to SU2; write U_e=(-1)^sigma_e q_e with independent uniform sigma_e in F2 under Haar. Let h_p=Tr q_p/2, z_p in F2 with (-1)^z_p=sign h_p (arbitrary at zero). Static twist m23 bit m, temporal twist k in F2^3. Let t be the m23 cocycle and t0i temporal cocycles. Absorb temporal twist averaging into extended linear map D: (sigma,k)->delta sigma+sum_i k_i t0i. Common Wilson action factor omitted. On each plaquette,
 exp[beta |h_p| (-1)^(z_p+D_p x+m t_p)]
 = exp(-beta|h_p|) [1+(exp(2 beta |h_p|)-1) 1_{D_p x=z_p+m t_p}].
Expand in B subset of active plaquettes. W_B(q)=exp(-beta sum |h_p|) prod_(p in B)(exp(2 beta |h_p|)-1)>=0. Averaging x uniformly gives
 Z_(n,m)=int dq sum_B W_B(q) 2^(-rank D_B) 1_{z_B+m t_B in im D_B}.
No independence or positivity of signs h assumed; q lift choice changes z by a coboundary in im D. The homological constraints are exactly retained.

Define reference law for both m averaged: normalization (Z_(n,0)+Z_(n,1))/2; density of (q,B) proportional to
 W_B(q) 2^(-rank [D_B,t_B]) 1_{z_B in im [D_B,t_B]}.
Conditional on q,B, m is uniform if t_B in im D_B, and forced otherwise. In forced case define chi=+1 if z_B in im D_B, -1 otherwise. Exact:
  b = (Z_(n,0)-Z_(n,1))/(Z_(n,0)+Z_(n,1))
    = E_ref[chi 1_{t_B notin im D_B}],
  p_2^n = b/(1+b).
The Wilson comparison already proved b>=0. Thus this is a real positive-measure expression for the required relative thermal imbalance, without dividing independently normalized backgrounds. For any witness y on active plaquettes satisfying D_B^T y=0 and <y,t_B>=1, chi=(-1)^<y,z_B>; consistency ensures independence of chosen witness. D_B^T y=0 means a closed mod2 surface with zero pairing against all temporal twists. The condition t_B notin im D_B is exactly existence of such a witness.

Do NOT try to prove small b simply by showing few detected topological cycles at weak coupling. Fixed finite torus, beta->infty: reference ensemble includes the flat untwisted and single spatial twist backgrounds (both have zero minimum action), so total corrected plaquette deficit converges in probability to zero by compactness and Laplace principle. Given actual (q,x,m), active B independently selects matched plaquettes with probability 1-exp(-2 beta |h_p|); unmatched ones never active. Therefore B becomes full with probability tending to 1 at fixed finite geometry. On full B the spatial 23 fundamental plane detects t, so t_B notin im D_B. It is the BALANCE of the two forced signs, not absence of detection, that must be controlled. This fixed-geometry argument does not exchange limits with N~1/a.

The concrete non-Abelian P1 input now is small signed imbalance of active-constraint homological labels in the exact common law, or its temporal curvature combination. A map swapping forced labels with small log density distortion and small unmatched mass could suffice, but no such map with uniform costs is proved. In particular a flat twist eater is only a classical special configuration, not a measure-preserving exchange on arbitrary fluctuating q fields.

Actual exact finite tests: 256 randomly generated small GF(2) constraint systems with 5 plaquettes and 3 binary source variables, all 32 active subsets (8192 Fraction cases); direct spin sums agree with rank expansions and signed bias, 4753 compatible free and 1994 compatible forced cases. On actual 2^4 periodic cell complex (64 links, 96 plaquettes, 3 temporal columns), rank D=48, rank[D,t]=49; excluding 23 plaquettes gives 45,45. These check algebra/incidence, not interacting probability bounds.

## 5. One-vertex representation validation and truncated diagnostic

Used Neon's supplied T^(j)_{k,q} and 3j basis. Exact CG multiplication directly from Peter-Weyl gives 42 tested nonzero/allowed single-link rank-2 reduced matrix elements through j=2 agreeing with proposed 9j formula; 32 sampled nonzero invariant two-link Y matrix elements agree with direct magnetic-index CG/3j sums. Matrix W=(I/4)+(X_a+X_b)/4-X_a X_b/12+Y_ab/6; |u|²=(3-chi1)/4. Vacuum W moments 1/4,1/3, Hermiticity, spectrum in [-1,1], and projected commutation on interior labels passed at jmax=1 and 2. These finite exact or floating checks are not a proof of all high-spin formula elements.

C0-even basis dimension counts for jmax 1,2,3,4,6:64,803,4798,19059,150745; max block dims 15,99,421,1359,8470. 32 possible parity blocks (16 each for h3 parity). Large jmax needs matrix-free tools. Actual diagnostic run at jmax 1,2, beta=1,2.3,4,8,16, all four backgrounds and Metzler shadow at jmax2. At jmax2:
 beta | ratios true 00,01,10,11 | ratios Metzler 00,01,10,11 | aggregate p at N2=2,4
 1 | .339098,.216838,.368325,.213997 | .304061,.209991,.351942,.213291 | .09560394,.01264090
 2.3 | .719469,.262718,.806649,.529961 | .318982,.212460,.491873,.482052 | .34019785,.21111252
 4 | .887415,.160853,.687452,.606699 | .166652,.104221,.239435,.458435 | .42980015,.38680858
 8 | .873433,.038273,.342615,.246395 | .028834,.014363,.039725,.139130 | .41478887,.35988652
 16 | .670342,.001724,.092113,.040055 | .000794,.000227,.001223,.012730 | .29815932,.16157800
Common magnetic normalization exp[-3 beta] retained for aggregation; each sector eigenvalues from sqrt(K) exp[beta(Pi W Pi-3I)] sqrt(K). This cuts magnetic paths leaving and returning to cutoff, not compression of full exponential; no error certificate. Large beta results vary drastically with jmax (e.g. 00 beta8 ratio .371120 at jmax1 vs .873433 at jmax2). The artificial shadow creates very different free energies. Do not trigger a full Wilson no-go based on these numbers; analytic theorem §3 is independent of truncation and establishes a genuine limitation of the reduced model.

## 6. Revised task focus

- Independently audit §3's exact-transfer upper bound (collar tube estimate, weighted Schur, actual normalized sign-source). It is the opposite inequality to the desired odd-sector lower gap. If sound, reject both proposed positive-power odd gap asymptotics in the minimal 00 model; do not try to tune the cutoff to recover them.
- Keep H3 single neutral twist and actual four-background weights. Pursue common-law homological balance in §4, especially how non-Abelian fluctuations across physical blocks change forced-label weights. Need new uniform physical-scale estimate, not an assertion of flat-background equivalence.
- Keep H1 6j signs as possible dynamical/Schur tool; numerical Metzler shadow differences and sparse winding loop obstruction make sign count alone insufficient.
- P2 requires actual Wilson excitation-only gluing with all boundary charges and vacuum normalization. No epsilon_n(2) from reflection positivity alone. Local continuum field matching still required.
- The complete physical SU(2) mass gap is open in this project. No new external collaborator session or Lean proof, no claim to solve Clay.

## 7. Fourth-round integration: active topology, containers and a certified finite gate

See [the fourth-round packet](neon4-center-balance-20261206/README.md) for
complete proofs, counterexamples and exact checks. This section records the
new integration without changing the scope of sections 1--6.

**CB-0.** The witness/forced-label identities in section 4 are retained.
On the active cell complex `K_B`, compatibility gives
`[z_B]=m[t_B]+sum_i k_i[t_0i,B]`. A sign-monopole cube cannot have its entire
boundary active. This does not remove monopoles from arbitrary rough `q`
or automatically define a global `w_2` representative. An explicit rough
SU(2) configuration with a compatible detecting plane is supplied in
[CB01-AUDIT.md](neon4-center-balance-20261206/CB01-AUDIT.md).

**CB-1.** With a true interaction-separating skeleton and full shared
`k=(k1,k2,k3)`, positive local tube partitions give exactly
`b=E_Q product_r b_r`, where
`b_r=(Z_r(0)-Z_r(1))/(Z_r(0)+Z_r(1))` and
`Q proportional to exp(-S_Gamma) product_r[Z_r(0)+Z_r(1)]`, averaged over
the same `k`. Magnetic stack relocation preserves temporal twist cochains,
but can change fixed boundary links. Separate local means cannot be
multiplied: the packet includes an exact finite Z2 gauge model with
`E b1=E b2=0` and `E b1*b2=20736/390625>0`.

**CB-2 and PW.** Triangular Haar preservation is valid, but independent
RP2 transport signs give crossing formula
`P'=-epsilon2*epsilon3 (RT) P (RT)^-1`. The target flip requires paired
signs. A flat full-lattice SU(2) counterexample leaves all plaquettes equal
to I. The concurrent [PAIRED-WEYL-SEAMS.md](PAIRED-WEYL-SEAMS.md) correctly
retains a common sign in its defect and explicitly toggles the joint
magnetic bit. Its actual overlap/action estimate remains a dynamical target.

**CB-3A.** For an exact mixed center action with arbitrary common
binary-blind background, activities `p_alpha`, specified filling areas
`a_alpha` and shared-edge adjacency, the condition
`sup_alpha sum_(gamma~alpha) p_gamma Q^a_gamma <=1/3`, `Q>1`, gives
`|b|<=P(E_det)<=2 Q^(-N2*N3) sum_alpha p_alpha Q^a_alpha`.
All temporal and magnetic bit dependence, including twist-only terms,
must be retained. Long terms can be included in an explicit tail budget.
The plaquette specialization improves PW5's 80 count to
`b<=2 Np p (60p)^(N2*N3-1)`, for `p<1/60`. The proof and independent
review are in the packet. These are group-blind strong-coupling sufficient
conditions, not a proof of a non-Abelian RG trajectory entering the gate.

The later concurrent [weighted-topology contribution](CB3A-WEIGHTED-TOPOLOGY.md)
was also integrated and independently reviewed. Its sharper plaquette
bound is `|b|<=N0*N1*v_* (p/z_*)^(N2*N3)`,
`z_*=18^18/19^19`, `v_*=19/18^2`, `p<z_*`, obtained by nonbacktracking
tree counting with roots on the twist stack. It passes the illustrative
`b<=1/40000` finite 4^3 x 8 gate at beta=0.0049. The earlier 60-count
formula remains a valid looser certificate. The same contribution's
extra-spatial-twist seam counterexample requires global residual
cohomology control in addition to the corner's paired sign.

The packet also answers Neon's antipodal question: section 3c's full-S3
projection bound is uniform in the tilt direction and already includes
both scalar poles. It adds a relative RG error budget
`|b|<=tanh(artanh|bar b|+omega/2)` when the compared free-energy error is
bounded by `omega`. Unweighted smoothing and independently fitted coarse
actions do not supply that budget. Neutral purity and physical spatial
ascent remain separate open inputs.
