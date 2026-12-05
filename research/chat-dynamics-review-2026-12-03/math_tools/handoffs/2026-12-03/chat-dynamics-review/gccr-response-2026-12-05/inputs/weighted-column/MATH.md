# COL-69–71 — Weighted detectability, loss-paid deletion of a whole spatial colour, and actual induced column action

2026-12-05 UTC. Parent 59fbc6175f796068b8698b4bf366f91171bc10e8; parallel PR #1 53b26a35da57f8c63ce85313de5b66934588c851. Read back COL-60–62 (881827de8cf287444a96a939a7b5a2d8010aa954), COL-66–68, and the prior finite slab label proof. The user authorized coordination with the other GPT-6 Pro and Fable threads; actual PR conversation request https://github.com/saigyujikingyo-png/yang-mills-math-tools/pull/1#issuecomment-7438975213 has been posted and read back. No other session invoked or response assumed. New mathematical derivations here attack a particular actual spatial elimination and its effective action; they do NOT prove a collective weak-coupling gap, terminal non-Abelian mass, continuum construction, or external acceptance. No worldwide priority claim.

## 0. Actual law

Use the ordinary finite-space stationary raw temporal representative of the original Wilson SU(2) transfer, invariant restriction P>=0 on the physical slice Hilbert space, normalized by the genuine Perron eigenvalue. A fixed finite open time slab conditioned on its nearest raw exterior slices has density proportional to exp(beta sum spatial plaquette half traces + beta sum adjacent-time quaternion dot products), relative to product normalized SU(2) Haar. This is the true DLR conditional; no unknown Perron factor remains inside the two fixed endpoints. All physical-source loss comparisons are on this stationary path, not on a finite thermal circle. The periodic raw temporal representative used separately in section COL-71 is an auxiliary original-action integral; it is NOT identified with the finite gauge-projected physical thermal trace. Spatial sides >=4 (or compatible nondegenerate geometry), beta>=0.

## COL-69 — weighted interaction-angle detectability in one actual conditional probability

Let Q_i be orthogonal conditional expectation projections in the same L² probability, h_i=I-Q_i. For disjoint variable blocks i,j, fix their common complement. A strictly positive density relative to the conditional product support gives intersection of ran Q_i and ran Q_j equal to the range of C, the expectation fixing this complement (Fubini). If their conditional joint has log cross-ratio oscillation <=Delta_ij uniformly in the complement, the two conditional channels have TV diameters <=tanh(Delta_ij/4) and maximal correlation <=that number by the conditional channel proof in COL-66. In the extended Hilbert space,
    ||Q_i Q_j-C||<=rho_ij=tanh(Delta_ij/4).
We use rho_ij<=1/2 in the weakly interacting case. Both directions are covered by the same bound. This statement is NOT a claim of small unconditional correlation between distant coordinates.

### Relative defect update lemma

For general orthogonal projections Q_i,Q_j, let C project onto their common range and K onto their common kernel. Put U=ran Q_i intersect (ran C)^perp and V=ran Q_j intersect (ran C)^perp. If ||Q_i Q_j-C||<=rho<1, U+V is closed (||u+v||²>=(1-rho)(||u||²+||v||²)), and its orthogonal complement together with C is K. On this mixed sum write f=u+v. Then h_j f=h_j u, h_i h_j f=-h_i Q_j u, so
    ||h_i h_j f||<=rho||u||<=rho/(1-rho²)^(1/2)||h_j f||.
The C part vanishes; the K part is removed by Q_j. More generally
    h_i Q_j f=(I-K)h_i f-(h_i h_j-K)f,
where h_i h_j-K annihilates C,K, and is bounded relative to h_j as above. Thus for rho<=1/2
    ||h_i Q_j f|| <= ||h_i f||+2rho||h_j f||.              (69.1)
For overlapping blocks the unconditional triangle bound uses coefficient 1. For commuting blocks the coefficient is zero. No new independence assumption in the conditional projections.

Define a symmetric nonnegative W with zero diagonal and valid respective coefficients 2rho, 1, 0. Suppose H_aux=sum h_i>=gamma on centered L². One full product scan Qcal of all Q_i, any ordering, has orthogonal norm loss sum_j v_j², where v_j=||h_j f_(j-1)|| is the norm removed at its update. Immediately after its own update each block defect is zero. Applying (69.1) to all later updates, its final norm is at most sum_(j>i) W_ij v_j. The truncated nonnegative matrix has l² norm <=||W|| (entrywise domination on absolute vectors). Hence
    gamma ||Qcal f||² <= ||W||² (||f||²-||Qcal f||²).      (69.2)
No extra maximum-degree factor. This extends the project's unweighted detectability proof by pricing actual angles, rather than every geometric contact equally. If W=0 the centered sweep is exact; otherwise Qcal*Qcal on centered space has spectrum <=(1+gamma/||W||²)^-1. The result is elementary projection algebra; not a claim that the original Wilson law automatically has gamma>0. It is used below on a particular label-constrained actual law.

## COL-70 — Delete an entire independent spatial colour without reading its interior cells

### Finite observation and mixed conditional blocks

Let I be any spatial plaquette-conflict-independent set of spatial links, active at ALL times in the interior of a finite slab. The complement links are called retained. Example on an even spatial torus: positive direction-1 links with both transverse coordinates even; independent, one twelfth of spatial links. A largest ordinary conflict colour also works. With arbitrary actual exterior frozen, the active time columns are mutually conditionally independent and each has nearest-neighbor electric kernel exp(beta x·y) and arbitrary linear spatial fields with norm <=4beta.

Choose R>=2 so that d_R=4beta(tanh beta)^(R-1)<=1; at beta=0 this is automatic. Use b=420 interval starts j=0,...,b-1 and interior times 1,...,T, T=(b+1)R-1=421R-1, endpoints at 0,T+1. The actual observation B consists of:
1. positive-Haar-mass cell labels of every retained raw link at every interior time, chord diameter <=eta=min(1,1/[56beta sqrt(T+1)]) (at beta=0 use eta<=1);
2. fine raw cell labels of ALL spatial links on the two endpoint slices, diameter <=eta_boundary=min(1,1/[16beta N]), N total spatial links.
There are NO labels of the active columns at interior times. All raw labels finite; no restriction on their probability beyond true stationary law, and the gauge projection must be included in Q* below. This is a different observation from the all-link slab of the parallel PR and the deterministic orbit cells of COL-66. No claim that its total label count or sampling cost is smaller.

First fix B and the actual raw exterior E (including the endpoints). On this genuine conditional law the domain is product of full S³ for active variables and restricted Haar cells for retained variables. Treat whole active columns and retained singleton sites as disjoint block variables. A mixed oscillation of a single plaquette or electric dot term is at most the product of the two chord changes (unit quaternions elsewhere), times beta; if one variable is in a retained cell and the other an active column the bound is 2beta eta. A single interaction cannot contain two different active columns. Let n_ij count shared terms, with individual link incidence <=14, including multiplicities.

For the block conditional TV influences use symmetric upper matrix A with entries <=beta eta n_ij/2 for column-singleton edges, <=beta eta² n_ij/4 for retained-retained edges, zero for distinct columns. Within-cell conditional density, arbitrary unary fields, endpoints and other variables do not affect these cross ratios. The rectangular column-singleton matrix has maximum row sum <=7beta eta T and maximum column sum <=7beta eta. Schur's norm test (or Cauchy with both sums) gives
    ||A|| <= 7 beta eta sqrt(T)+(7/2) beta eta² <=3/16<1/4.
It is important not to bound this norm by the large column row sum alone. The mesh required is O(1/(beta sqrt(T))), independent of the spatial volume in the interior.

For completeness, rate-one heatbath of the disjoint blocks admits a common-clock maximal coupling. Expected block mismatch probabilities p_i obey p'<=-p+A p componentwise by telescoping changes of all other blocks. Since p>=0, d||p||/dt<=(||A||-1)||p||. Thus for bounded functions the semigroup difference from stationarity is bounded by a finite dimension-dependent prefactor times exp(-(1-||A||)t). Positivity/self-adjointness and the spectral root argument, then density, give the centered L² gap >=1-||A||>=3/4. This is a fixed-label and fixed-exterior gap of the DISJOINT block sum, not the original unrestricted 4D gap. No global weak-coupling Dobrushin assumption.

Replace each whole column by its b overlapping intervals I_j={jR+1,...,(j+2)R-1}, using exact COL-60. With kappa_R=2tanh(d_R/4)<=1/2, their sum of Dirichlet forms dominates (1-kappa_R) times the full-column form, conditionally on all other actual variables. Retained singleton projections unchanged. Integrate the conditional comparisons: the new interval/singleton auxiliary sum has gamma>=3/8, use conservative gamma=1/4.

### Weighted scan, actual support, and separation

The active intervals of each time-start parity constitute a commuting layer across all I (fixed endpoints between intervals and no cross-column plaquette). The retained singletons have a proper colouring by <=15 original conflict colours. Hence at most K=17 layers. In the weighted graph:
- same-column overlapping intervals have at most two neighbors, weight 1; nonadjacent intervals are separated by at least one frozen site and commute;
- an interval and a retained singleton are disjoint with rho<=beta eta n/2, weight <=beta eta n;
- retained-retained weights <=beta eta² n/2.
All weak angles <=1/2 under the mesh above. The interval-to-singleton rectangular matrix has maximum row <=28 beta eta R and maximum column <=28 beta eta (each individual active link-time belongs to at most two intervals). Thus its norm <=28 beta eta sqrt(R). The retained-retained norm <=7beta eta². Consequently
    ||W|| <=2+28 beta eta sqrt(R)+7beta eta² <=4.
We have used a symmetric upper matrix rather than a count of all interval contacts. Conditional product support and actual local action make nonconflicting projections commute. Formula (69.2) gives the centered spectrum of Qcal*Qcal in [0,64/65].

Each layer enlarges time support of a function by at most 2R microscopic steps (a block reads all its active interval plus its true adjacent-time boundary and same-time spatial staples). This holds because within a commuting layer all blocks not intersecting the previous support may be applied first and act trivially. It is a support statement in this conditional probability, not auxiliary time equal to physical time. For f,g centered, time supports separated by more than 4 K R k, we have <f,(Qcal*Qcal)^j g>=<f,g> for j<=k, by moving the self-adjoint updates disjoint from f onto f; all other updates act trivially on the current g. The Chebyshev polynomial T_k(2x/r-1)/T_k(2/r-1), r=64/65, equals one at x=1. On [0,r] its sup norm <=1/T_k(1+1/32). At k=6 this denominator >=1+36/32>2 (T_k(1+x)>=1+k² x for x>=0, from its binomial identity). Thus the conditional maximal correlation between the complete slices at t=R and t=410R is <=1/2: their separation s=409R exceeds 408R. Both slices fit in the actual window. The theorem is for every fixed label cylinder and exterior and for arbitrary L² full-slice functions, not just local polynomials. Square-integrable functions follow from bounded approximation. Gauge invariance not needed in this conditional intermediate step.

### Remove the fixed exterior and return to physical loss

Given B, two exterior assignments consistent with endpoint cells change only the boundary electric terms of the conditional interior. Their difference has log-weight oscillation <=4beta N eta_boundary<=1/4. Hence any two normalized conditional interior densities have ratio in [exp(-1/4),exp(1/4)]. The mixture over true exterior given B has the same ratio bound relative to each. The variance-minimum characterization implies Var(w(X_R)|B)<=exp(1/4) Var(w(X_R)|B,E) for every such E (no use of a small exceptional probability times a source weight).

The conditional maximal correlation <=1/2 and 2sqrt(uv)<=u+v imply
    E[|w(X_R)-w(X_410R)|²|B,E]
       >= (1/2)[Var(w(X_R)|B,E)+Var(w(X_410R)|B,E)].
Differences of means only add a nonnegative term. Average over the real stationary Perron path; for centered physical w the left unconditional side is 2<w,(I-P^s)w>. For Qw=E[w(X_R)|B] the new all-source estimate is
    I-Q*Q <= C (I-P^s),   C=16/3, s=409R.                (70.1)
Here 4 exp(1/4)<=16/3. Q* includes the actual invariant centered projection of the conditional-label predictor, exactly as in the prior PR's root/PROOF.md. Q is not an isometry's adjoint in the deterministic-slice sense of COL-66; Q*Q need not be a projection. All labels are raw, so do not silently omit the gauge projection.

Let E0 project onto the finite-dimensional range of Q*, O0=I-E0. Since 0<=Q*Q<=E0,
    O0<=C(I-P^s),  ||P^s O0||<=sqrt(13)/4=:theta0.       (70.2)
Indeed on ker Q, <u,(I-P^s)u>>=||u||²/C, and I-P^(2s)>=I-P^s. Thus we have a genuine constant omitted pivot for a MESOSCOPIC original physical transfer after discarding every cell observation on one whole independent spatial colour inside this slab.

For epsilon target Delta>0 use zeta_s=exp(-as Delta). Apply the COL-67 exact Schur and return-tail theorem to P^s and E0, whose omitted block norm <=theta0. Use an isometry J onto ran Q*, e.g. Q*(QQ*)^(-1/2) on support, not the raw Q* without normalization. The complete K_j=J*P^(sj)J is measured by independent conditional label-window replicas with gauge projection and true label Gram; not overlapping ordinary raw windows. The same positive return-tail formula applies, with theta0, zeta_s, max original lag s(N_tail+1). Orthogonalization, near-null label Gram and all statistical errors must be paid. E0 is not a tensor factor/physical-space local algebra and its dimension is not bounded here.

Assume matched beta(a)<=c log(1/a)+O(1), c<1/2. Pick 2c<alpha<1, R=ceil(a^-alpha). Then d_R is superpolynomially small; as=409aR->0. The pivot zeta_s-theta0 eventually >=constant>0, and O(log(1/(as))) return terms give tail O(as) times any requested fixed error fraction. This proves a non-circular first spatial deletion with a controlled mesoscopic energy price, NOT that retained labels have a positive collective margin. At beta=2.299188, conservative R_min=112 gives s=45808, T=47151. At beta=8, R_min=15398458, s=6297969322. These forecasts are not efficient accessible simulations. They explicitly prevent the false claim that this is cheaper than prior finite-label observation; it pays a different deletion. Further whole-colour eliminations cannot be applied as if the retained original action were unchanged or if every observation complement had a small intersection. Need the actual induced interaction.

## COL-71 — Effective action after first exact spatial deletion, controlled time tail and non-Abelian limitation

### Actual induced column log partition, not a postulated Wilson action

In an open slab with fixed genuine exterior, integrate the same independent I columns exactly, without conditioning on interior retained cells for this action identity. Conditional on retained variables and endpoints, h_(e,t)=beta sum_(i=1)^4 A_(e,t,i) are the four original spatial staples oriented to transform like the removed link. Each is unit quaternion; |h|<=4beta. The retained density is exactly proportional to
    exp(W_retained) prod_(e in I) Z_e(h_1,...,h_T),
where Z_e is the positive one-dimensional SU(2) chain partition with true electric coupling and fixed endpoints. W_retained consists of all original terms reading no active variable. Endpoint-dependent constants remain. This is an identity of actual conditional path marginal densities. It may be restricted to the retained cells of COL-70 afterward; the true endpoint marginal is not replaced. The induced action contains multi-staple interactions and time dependence. Do not pretend it is a new nearest-neighbor Wilson action.

For any prescribed sequence of arbitrary fields, fixed endpoints, the open chain has adjacent conditional maximal correlation <=theta=tanh beta: each consecutive joint marginal has two positive one-endpoint message factors and exp(beta x·y). Conditional channel contraction and Markov composition give correlation <=theta^|t-u| between q_t,q_u. Thus
    grad_(h_t) log Z=E q_t,
    ||Hess_(h_t,h_u) log Z|| <= theta^|t-u|.              (71.1)
For the mixed operator norm use variances of unit-direction projections <=1. The Hessian is the true covariance; all nonlinearity is retained. This is conditional on actual endpoint data, not a claim that the whole induced spatial law mixes.

Write F(h)=log Z(h), and telescope from zero fields by turning on h_t in order. For each t let Phi_(t,R) be its log partition increment with only h_max(1,t-R),...,h_(t-1) already turned on (all earlier and later fields zero). The difference from the true sequential increment is bounded, by integrating the mixed second derivative over both field variations, by
    |h_t| sum_(u<t-R) |h_u| theta^(t-u)
        <=16 beta² theta^(R+1)/(1-theta).
Hence
    |F(h)-F(0)-sum_t Phi_(t,R)| <=16 T beta² theta^(R+1)/(1-theta).  (71.2)
This is a local-in-time potential approximation on the SAME retained geometry, with possibly endpoint-dependent coefficients; no unproved localization of those endpoints. Each term reads at most R+1 time slices of the four local spatial staples. Summing over |I| columns yields explicit log-density error D<=16 |I| T beta² theta^(R+1)/(1-theta). Normalization gives relative marginal density ratio [exp(-2D),exp(2D)] for each fixed exterior. It also holds for mixtures over the SAME true exterior distribution. Does not approximate the exterior distribution or posterior of an arbitrary source for free. For polynomially growing space-time windows and the matching trajectory in COL-70, D is superpolynomially small in a and summable along geometric refinement. No volume-uniform bound for arbitrarily rapidly expanding boxes is asserted. This eliminates the long-time part of the actual induced action for the FIRST deletion; still need spatial collective coercivity and control of new interactions. The nonlocal part is not discarded from the spectral Schur complement.

### A positive action-defect comparison for periodic columns

A separate exact calculation probes the non-Abelian effective action. On the raw ordinary finite periodic temporal representative, let an active column have periodic time length T_p>=4. The same integration holds with its periodic partition Z_p(h). Let K have kernel exp(beta x·y), a positive trace-class operator (positive Taylor/Gram series), D(h) multiplication by exp(h·x), A(h)=K^(1/2)D(h)K^(1/2). Trace cyclicity gives Z_p(h)=Tr prod_t A(h_t). Schatten Holder, and the rotational invariance of K, imply
    log Z_p(h) <= (1/T_p) sum_t log Z_p^const(|h_t|),
where Z_p^const(r)=Tr A(r n)^T_p for any unit n. No noncommuting trace products replaced by powers. Uniform field r yields translation-invariant chain; derivative of log partition is T_p E(q_t·n), nonnegative for r>=0 by evenness and convexity.

For beta>=1 and 3beta<=r<=4beta, the true one-site tilted S³ field is r n+beta(q_(t-1)+q_(t+1)); its norm >=beta and directional cosine with n >=(r-2beta)/(r+2beta)>=1/5. The tilted mean u(s) is nondecreasing (derivative variance), with u(1)>=1/(4 cosh 1)>1/8: normalized Haar has E x_0²=1/4, and x_0 sinh x_0>=x_0². So E(q_t·n)>=1/40 uniformly in T_p. Integrate:
    log Z_p^const(4beta)-log Z_p^const(r)
       >=(T_p/40) min(4beta-r,beta)
       >=(T_p/160)(4beta-r), 0<=r<=4beta.
Writing D_t=sum_(i<j)|A_i-A_j|²=16-|sum_i A_i|²,
    log Z_p^const(4beta)-log Z_p(h)
         >= (beta/1280) sum_t D_t.                       (71.3)
The last step uses 4-|sum A|>=D_t/8. This is an actual, albeit conservative, positive induced staple-frustration penalty, at all retained fields, not a Gaussian small-field approximation. All columns can be summed without double counting their original plaquettes since I is conflict independent. The normalization uses a fixed reference constant, not the vacuum energy of the full physical transfer.

For local based relative holonomies L_i=A_i A_1^-1, the exact non-Abelian quaternion identity gives
    1-Re(L_i L_j L_i^-1 L_j^-1)
       =2 |Im L_i cross Im L_j|² <= |L_i-1|²+|L_j-1|²<=D_t.
Thus (71.3) also prices any fixed such commutator defect per column-time. One may take their maximum, not add them free. This is a genuine induced commutator control but it also penalizes ordinary Abelian staple disagreement. It does NOT give a horizontal kinetic inequality or a nonzero mass for commuting configurations.

### Important actual-action negative control: flat torons survive this first integration exactly

Take static spatially uniform commuting unit quaternions U_1,U_2,U_3 in a common subgroup, with temporal representative identity. All spatial plaquettes and retained electric terms are flat. Use the explicit independent set of direction-1 columns with even transverse coordinates so complete winding loops in directions 2 and 3 remain. Freeze retained links at these flat values; leave every active column arbitrary. In every spatial plaquette touching active e, the three other flat links give staple U_(dir e) independent of which of its four plaquettes is used. Thus h_(e,t)=4beta U_(dir e) and all times have same field. Rotate the integration variable in each independent active column by right multiplication by U_(dir e)^-1. Haar and adjacent dot products are invariant. The entire integrated action is independent of the chosen commuting toron angles, even though retained winding holonomy traces can differ (choose U_2 with different Re U_2^L). Equivalently equality in the constant-field upper reference is attained at every such background. The same raw open-column statement holds with compatible flat endpoints, not arbitrary fixed different endpoints.

This is an exact obstruction to proving a strictly lifting CLASSICAL potential for commuting holonomies from a single independent-colour integration. It is a statement about values of the actual retained raw marginal density relative to Haar, on special backgrounds (a measure-zero submanifold); it is not a soft spectral state, not a proof of absence of quantum lifting, and not a Yang-Mills counterexample. The physical gauge projection, entropic measure on orbits, fluctuations of other colours, Perron ground subtraction and full transfer dynamics remain crucial. The effective log action second derivative includes conditional covariance, so one cannot just transplant the positive commutator-square term of the reduced oscillator into a ground-subtracted physical form.

## Validation and actual next gate

15,046 exact rational/integer finite assertions actually executed: two-projection angle and relative defects, finite weak binary conditional gap and scan, actual cubic interval/retained incidence, scale arithmetic, positive matrix trace Holder, binary open-chain field-insertion cross ratios and telescopes, actual periodic SU(2) flat-toron action comparison and staple commutator arithmetic. Finite matrices and binary chains are controls, not production Wilson ensembles. The exact toron arithmetic uses two distinct common-axis flat configurations and the same arbitrary rotated active links, not a numerical equilibrium calculation. No new Wilson chain, independently verified continuous proof, Lean or collective spectral lower.

The concrete advance is an original-action all-source first spatial deletion with a constant MESOSCOPIC omitted pivot, plus explicit finite-time-range control of the actual induced action and positive staple-frustration estimate. The next decisive question is how to integrate multiple interacting colours/blocks without losing that energy price, and how their actual collective fluctuations lift the remaining commuting valley in the FULL ground-subtracted physical dynamics. Do not keep repeating independent-colour calculations as a claim that the central layer is solved. Original invariant BP, signed clock and reference-box routes remain alternatives; continuum construction and uniformity across cutoffs/volume remain open.
