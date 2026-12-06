# COL-90–92 — Source-weighted action density, transported strip anchors, and genuine finite observation compression

2026-12-06 UTC. Fixed parent eb9b81725c39757643b3af0014ae2e69334e0010; actual Fable second report 189a7a0fd10281102aae72adf588affe071018b5, PR #1 128b02f6eb548897ac61da12434bedba21ef8d37. Read the latest PR discussion (36 entries at entry), Fable commit metadata, actual COL-84–86 and COL-87–89 mathematical packages/reviews, and the parallel root/PROOF.md at 128b02f6eb548897ac61da12434bedba21ef8d37. The last parent already incorporates Fable's second audit and an exact random-precision Ward clock. We do NOT duplicate that clock. In response to (89.5–6), we replace the fixed-exterior tiny-cap guard by actual sampled anchor labels and prove a nontrivial deletion-density and finite-label-count bound. Use Fable's prior LC and the original Wilson exponential-chart comparison (COL-85), both with their actual conditions. No Fable invocation, independent cold audit of this packet, new Wilson production, Lean, physical collective lower, or continuum construction. No claim of worldwide priority.

## COL-90 — Real magnetic/electric density bounds with arbitrary source-square weights

### 90a. Normalization and actual electric bad-event operator

Use the ordinary SU(2) stationary raw temporal representative and its invariant physical restriction. Spatial periods >=4, V=L1 L2 L3, N=3V positive links, also N elementary spatial plaquettes. Let
    V_sp(x)=sum_p (1-Re U_p(x)),
    D(x,y)=sum_e(1-x_e dot y_e),
    M_beta=exp(-beta V_sp/2),
    a_beta=int exp(beta(q0-1)) dq,
    K_beta(x,y)=a_beta^-N exp(-beta D(x,y)).
Probability Haar is normalized. From the pinned other-thread root proof, raw transfer T=M_beta K_beta M_beta has true Perron eigenvalue lambda_beta>=exp(-A0 N), A0=10+log48<14 for beta>=1. Its normalized invariant Perron function psi>0 is common to raw and physical transfer, pi=psi² Haar, P=psi^-1 T psi/lambda_beta. Raw P is positive self-adjoint Markov; its restriction to invariant functions is the original physical P. Allow full invariant space including constants in the following density estimates; centered w is needed only for the final spectral target. Set d(w)=<w,(I-P)w>. No physical gap assumption.

Re-use the actual magnetic estimate ||1_(V_sp>=u N) P||<=exp[-N(beta u/2-A0)]. For the electric event E_u={D(x,y)>=uN}, define T_E by multiplying the true symmetric T kernel by its indicator. It need not be positive semidefinite; do not apply positive spectral calculus to T_E. For beta>=2,
    a_beta >= e^-1/2 beta^-3/2/48,
    a_(beta/2) <= (beta/2)^-3/2.
The lower follows by the same normalized chord cap of radius beta^-1/2 used in the partner proof, with exponent beta(q0-1)>=-1/2; the upper is its sphere marginal estimate. Thus a_(beta/2)/a_beta<=48 exp(1/2) 2^(3/2)<256. Pointwise nonnegative kernel domination gives
    0<=T_E(x,y)<= e^(-beta u N/2) [a_(beta/2)/a_beta]^N K_(beta/2)(x,y).
This uses M_beta<=1, no comparison of Perron states at beta and beta/2. Taking absolute values of test functions and ||K_(beta/2)||=1 bounds the operator norm of T_E even if it has negative spectrum. The true ground-normalized bad-event operator P_E therefore has
    ||P_E|| <= exp[-N(beta u/2-A0-log256)].
All norms on the raw space before restriction to invariant sources; simultaneous gauge invariance preserves the events and kernels. Choose u=64/beta (if u>2 the event is empty). Both ||1_(V_sp>=uN)P|| and ||P_E|| are <=k=e^-N, since A0+log256<20 and beta u/2=32.

### 90b. Uniform weighted action density

For any complex or real invariant w, using P>=0 and ||P||<=1, ||(I-P)w||²<=d(w). Thus the magnetic bad source mass is bounded by
    E[|w(X)|² 1_(V_sp>=uN)] <=2 k²||w||²+2d(w).
For electric bad event, stationary pair reversal gives the exact identity
    E[|w(X)|² 1_Eu]
       = Re E[conj(w(X))w(Y)1_Eu]
             + (1/2)E[|w(X)-w(Y)|² 1_Eu]
       <= k ||w||² + d(w).
The last follows by the actual ground-normalized restricted pair norm and total actual stationary squared difference 2d(w). It does not require E_u independent of the source. As 0<=V_sp,D<=2N, put u_beta=64/beta+4e^-N. Then
    E[|w(X)|² V_sp(X)/N] <= u_beta ||w||²+4d(w),
    E[|w(X)|² D(X,Y)/N] <= u_beta ||w||²+2d(w).           (90.1)
The electric defect is the actual raw temporal seam of the original transfer; no independent pair or different thermal law substituted. This controls averaged density on an entire spatial slice/seam, not a chosen small subcube uniformly in its exterior.

For a path source Jw=w(X_1) and integer t, positivity implies E|w(X_t)-w(X_1)|²<=2|t-1|d(w) by 1-x^n<=n(1-x). For either normalized action density f_t in [0,2] with magnetic at t or electric seam t,t+1, use |Jw|²<=2|w(X_t)|²+2|Jw-w(X_t)|². From (90.1),
    E[|Jw|² f_t] <=2u_beta||w||²+8(1+|t-1|)d(w).        (90.2)
We will average over ALL direction-three layers to use this global density rather than claim such a bound on a prescribed one plane.

## COL-91 — Actual transported strip anchors and finite conditional observation

### 91a. Original geometry and a legal finite observation

Release direction-three links on all spatial layers at interior times t=1,...,T of an open slab with endpoints t=0,T+1. Actual exterior is fixed before disintegration. Horizontal direction-one and direction-two links remain observed at each interior time. Every spatial plaquette reading direction-three links contains exactly two of them in the SAME n3 layer; other plaquettes read only horizontal links. Thus with horizontal links fixed, the real active action is pairwise on each horizontal plane and time, with exact unit-quaternion left/right transport
    R_uv q=U^-_uv q (U^+_uv)^-1
and raw temporal transport identity. Here U^- and U^+ are horizontal links at the lower and upper endpoints of the active direction-three links. We release all layers of such links simultaneously, not all spatial directions. This has V active link-time slots per interior slice, max spatial degree 4, temporal degree 2, and no interaction between different active n3 layers once horizontal links are fixed.

Choose integer B>=2, L1>=B, and divide each periodic direction-one row into consecutive intervals of lengths <=B (e.g. starting at 0,B,2B,...); the first site of each interval is an anchor. No periodic path passes across an interval boundary in the definition of a frame. The fraction of anchor sites is ceil(L1/B)/L1<=2/B. Each t and row uses its actual sampled direction-three anchor. Choose any finite measurable partition of S³ into cells of positive Haar measure and chord diameter <=eta; choose a representative in each cell. Such partitions exist by compactness; no smooth section or uniform count needed. Let M be the number of cells. At EVERY time use the same partition. Label all horizontal interior links, every direction-three interior anchor, and every link at the two temporal endpoints by their cell. Denote by a bar the representative of such a label. Use the resulting rounded horizontal transports Rbar_uv. At each anchor n is its direction-three cell representative; along its interval recursively set
    n_(j+1)=Rbar_(j,j+1)^-1 n_j.
At both exterior time endpoints set n to their vertical-link cell representatives. These centers are functions of the finite observed horizontal/anchor/endpoint labels BEFORE reading any other active spin. They are not fixed independently of the released layer's actual samples. The transported frames are local row paths on this one cutoff, not the nested bare coarse holonomies across refining cutoffs rejected in COL-59. The ideal unrounded construction is gauge-covariant; raw finite cell rounding need not be. Q acts on true gauge-invariant physical sources, and its adjoint includes the actual physical gauge/vacuum projection.

Let r=1/(32B) be an exponential-chart radius and compute reference edge mismatch delta_e=|n_u-Rbar_uv n_v| (temporal Rbar=I), including the temporal boundary bonds. For each interior direction-three site record a bit saying whether its actual q lies in n exp({|x|<=r}). Retain its cell value if:
- it is an anchor;
- it or a spatial/temporal neighbor fails its cap bit;
- it is an endpoint of an edge with delta_e>r.
Temporal endpoint vertical values already have cells recorded, and eta<=r/2 ensures their own cap membership. All other interior vertical variables are free; read their cap bit but no cell value. Fix the schedule and rules symmetrically under time reflection. The retained-position mask depends only on the previously read horizontal, anchor and endpoint labels and ALL cap bits, not on a within-cap coordinate of a free variable. Retained interior cell labels do not change the frame or mask. Record these labels without renormalizing or discarding any outcomes. The actual finite observation is B_obs; it is not asserted to be a small number of states for finite beta. The full Hilbert-space observation Qw=E[w(X_1)|B_obs] is a contraction, not a deterministic slice isometry.

### 91b. Deterministic count: true action controls the number of retained active variables

For every actual configuration, with e_v=|q_v-n_v|, let b_uv=|q_u-R_uv q_v| for a spatial active bond. The actual Wilson plaquette identity is b_uv²=2(1-Re U_p). Similarly temporal b=|q_t-q_(t+1)|. Rounding each horizontal link by eta changes a spatial transport by operator norm <=2eta. Along an interval, e_i<=eta+sum_(j<i)(b_j+2eta); its square is <=2B sum_interval b_j²+8B² eta². Summing over interval sites and all t (also including fixed endpoint errors <=eta) yields, with
    D_slab=sum_(t=1)^T V_sp(X_t)+sum_(t=0)^T D(X_t,X_(t+1)),
    E0=sum_(all active slots incl endpoints) e_v²,
    E0<=4B² D_slab +8B² V(T+2)eta².                    (91.1)
All horizontal and electric defects on unused links are nonnegative and can only enlarge D_slab. This bound holds for arbitrary actual gauge orientations.

For every spatial/temporal bond touching an interior active slot, delta_e<=e_u+e_v+b_e+2eta (last term absent on temporal bonds). There are 2VT spatial active bonds; each site has at most six bond incidences; sum b_e²<=2 D_slab. Thus
    sum_e delta_e² <=24 E0+8 D_slab+32 VT eta².          (91.2)
Chord distance for a cap failure is >2sin(r/2)>=r/2 (r<=1). The number of cap-failing sites and their guard neighbors is <=7 times the number of failures, hence <=28 E0/r². Incompatible edges retain at most two endpoints each, count <=2 sum delta_e²/r². With f_keep=K_keep/(VT), the fraction of vertical interior slots whose actual cell values are read, count the anchor slots separately:
    f_keep<=2/B+[76 E0+16 D_slab+64 VT eta²]/(VT r²).
For T>=9 and r=1/(32B), substitute (91.1); a conservative constant is C0=2^21:
    f_keep<=2/B+C0 B^4(D_slab/(VT)+eta²).               (91.3)
This counts READ CELL VALUES, not the binary cap flags, computing the labels, or gauge degrees of freedom. No claim of true effective dimension from raw read count alone.

By (90.2), N/V=3 and 2T+1<=3T,
    E[|Jw|² D_slab/(VT)] <=18 u_beta||w||²+72(T+2)d(w).
Consequently for every physical source, including w=1,
    E[|Jw|² f_keep] <= A_beta||w||² + D_beta d(w),       (91.4)
    A_beta=2/B+C0 B^4(18u_beta+eta²),
    D_beta=72 C0 B^4(T+2).
Unlike (89.5–6), this is an upper on the RETAINED fraction for a new observation with actual sampled anchor cells. It is not the complement of the previous fixed-exterior guard estimate; the conditional cap probability argument there cannot apply to centers depending on the actual anchor labels.

### 91c. All-label exact relative law and Fable LC conditional energy

Fix any positive-probability B_obs and an actual exterior compatible with its endpoint labels. The true interior support is a product of the indicated horizontal cells, anchor cells, retained interior vertical cells intersected with their required cap or cap-complement, and the specified cap domains for free variables. This holds because the mask and frames are already determined by the other labels and cap bits; no restriction on within-cell values or hidden additional mask condition remains. For a retained vertical cap-positive variable choose a representative in its cell intersected with the cap (possible for positive-probability labels), and for a cap-negative variable use a representative in its required intersection. Anchors use their original representatives; their cells lie in their own caps since eta<=r/2. Endpoints likewise. All these representatives are fixed given the label. Form a normalized reference law on the SAME product support by substituting the representatives for all retained and horizontal variables in the ACTION, not in the random observable or its domain. Every substituted value changes by at most eta in chord distance. Each link reads at most 6 action terms (four spatial plus two temporal), with coefficient beta; telescoping the individual replacements bounds the absolute log-weight difference by
    D0=6 beta N(T+2) eta.
Hence the normalized conditional RN density lies between exp(-2D0) and exp(2D0) relative to the SAME reference for each actual exterior compatible with the label. Mixing over the true exterior given B_obs preserves these bounds. No unknown Perron ratio in the interior DLR law; sources evaluated on actual random values, not replaced by representatives. The retained cell variables are independent restricted Haar in the reference law and independent of the free variables. They are independent across distinct times.

For free vertical variables, all actual REFERENCE neighbors are in the required exponential caps and every touching reference edge has delta<=r by the guard. Fix n, write q=n exp x, use true Haar exponential Jacobian and original pairwise terms, as in COL-85. We re-use its exact derivative estimates (also checked their constants): for a spatial edge, Hess/ beta >= (1/2)|xi_u-Ad(Ubar^+_uv)xi_v|²-5(r+delta_e)²(|xi_u|²+|xi_v|²). Here the mismatch in frames equals |n_u-Rbar n_v| because left/right multiplication are isometries. For a fixed neighbor set its tangent vector to zero. The temporal diagonal Hessian is >=beta(1-2(r+delta)^2)I and mixed block norm <=beta. Haar exponential potential is convex; do not claim a physical gap from the chart alone. Edges with both endpoints retained contribute no variable Hessian.

For any tangent field xi extended by zero on all retained sites, |xi| vanishes at all anchors. On each row interval of length <=B, scalar telescoping from its anchor and Cauchy imply
    sum_row |xi|² <= B² sum_(row internal edges) (|xi_u|-|xi_v|)²
                 <= B² sum_(row internal edges)|xi_u-Ad(Ubar^+)xi_v|².
No random anchor gap, mean pin, or small plaquette assumption in this deterministic Dirichlet estimate. The finite masks only introduce more zero sites. Using degree<=4, r=1/(32B), sum of (85.1) plus nonnegative Haar Hessian gives slice Hessian >=beta m I on the whole fixed convex free support,
    m=1/(4B²), c=1-1/(128B²), kappa=1.
The last two are time diagonal and mixed prices, including fixed compatible neighbors and endpoints. Indeed 1/(2B²)-80r²>=1/(4B²). For l*=1/(4B), (c-l*)(m+c+l*)=c²-l*²+m(c-l*)>=1, since c-l*>=1/2. Also m+c>=1. Use the actual Fable LC / COL-81 time-message comparison (convex product support, exact Hessian after integrating one time slice), allowing different free-coordinate masks per slice. Both left and right boundary messages start with the required diagonal c from fixed endpoints. The conditional maximal correlation of adjacent full FREE slices is <=rho_B=(1+1/(4B))^-1. Independent retained random cells across times do not increase it for functions of the full original slices under the reference law. Empty free slices are deterministic and pose no difficulty. All interactions between distinct rows within a layer remain in the slice potential; no extra factorization of interacting variables used.

Choose integer k>=1, s=4Bk and T=s+1, so rho_B^s<=2^-k by Bernoulli. Reflection exchanges source slices t=1,T and preserves the actual label schedule. Under the true conditional law the comparison of nonnegative squared differences and variances costs e^-4D0:
    E_act[|w(X_1)-w(X_T)|² | B_obs]
       >= e^-4D0 (1-2^-k) [Var_act(w(X_1)|B_obs)+Var_act(w(X_T)|B_obs)].
Stationary true path reversal makes the expected variances equal. Averaging and using 2<w,(I-P^s)w> for the left yields
    I-Q*Q <= C_beta(I-P^s),
    C_beta=e^(4D0)/(1-2^-k).                            (91.5)
This holds on the full physical source space, with no unpaid global good-set term, finite labels throughout, and NO assumption that the induced action is bare Wilson. Choose eta<=min(r/2,1/[48 beta² N(T+2)]). Then 4D0<=1/(2beta). With k=ceil(log2 beta) (beta>=2), C_beta tends to 1. These are conservative analytic mesh/time choices, not proposed immediate simulation settings.

## COL-92 — Genuine sparse finite label counts and relative Schur payment

### 92a. Low-retention label subspace at a polynomial-in-beta physical lag

Since f_keep is determined by the finite labels, restrict the OUTPUTS to labels for which f_keep<=vartheta, 0<vartheta<1, retaining their true (unrenormalized) label masses. Q_g=1_(f_keep<=vartheta) Q. Conditional Jensen, (91.4), and Markov with source-square weight give
    I-Q_g*Q_g <= C_beta(I-P^s) + (A_beta/vartheta) I
                               + (D_beta/vartheta)(I-P). (92.1)
These discarded outcomes are not projected out of the original path law. Propagate the source by an integer ell>=1, using Qtilde=Q_g P^ell and original P^S at S=s+2ell. For x in [0,1], C_beta>=1,
    1-x^(2ell)+C_beta x^(2ell)(1-x^s) <= C_beta(1-x^S),
    x^(2ell)(1-x) <= (1-x^S)/(2ell).
Hence on the original physical space,
    I-Qtilde*Qtilde <= Ctilde (I-P^S)+epsilon I,
    Ctilde=C_beta+D_beta/(2vartheta ell), epsilon=A_beta/vartheta. (92.2)
The longer Schur lag S is allowed to differ from the observation window; it is the true original physical power, not a replacement of repeated projections by P^S. Let Etilde be the true finite adjoint range projection and Otilde=I-Etilde. Since Qtilde*Qtilde<=Etilde,
    ||P^S Otilde||² <= delta_tilde=1-(1-epsilon)/Ctilde,
    0<=Otilde P^S Otilde<=delta_tilde I                    (92.3)
whenever epsilon<1. First bound uses (P^S)^2<=P^S, second directly from (92.2) on its complement. No assertion that Etilde is nested with the old projection or that the final retained spectral norm is small.

Take beta->infty, beta(a)=O(log(1/a)), N growing as at least a^-3 on the required fixed-positive physical spatial sizes. B=max(2,floor beta^(1/5)), k=ceil(log2 beta), T=4Bk+1 and above mesh; L1>=B eventually. Then A_beta=O(beta^-1/5)+O(B^4 exp(-N)), D_beta=O(beta log beta). For normalized sources d(w)=O(a), (91.4) tends to zero. In particular unweighted w=1 has the same deletion-density conclusion. Set vartheta=beta^-1/10, ell=max(1,ceil(B D_beta/vartheta)). Thus epsilon=O(beta^-1/10)+o(1), Ctilde=1+o(1), S polynomial in beta (O(beta^(13/10) log beta) with conservative constants) and aS->0. The actual physical omitted norm in (92.3) tends to zero. This is a genuine true-law omitted bound on a finite observation with bounded count of read active cell values per retained output, not just arbitrary full-precision rounding.

Label count: for each retained outcome, horizontal interior read count=2VT, endpoint labels=2N, vertical interior read count<=floor(vartheta VT). The cap flags contribute at most 2^(VT), and even if explicitly recording the retained-position subset contributes another 2^(VT), the number of retained outputs is at most
    #good_labels <=4^(VT) M^(2N+2VT+floor(vartheta VT)). (92.4)
The full raw same-mesh same-window observation has exactly M^(2N+3VT) possible positive-mass outcomes, by the strictly positive finite stationary path density and positive measure cells. Because eta->0, M->infty, and T->infty, the ratio of log of the upper count in (92.4) to log of the full count is <=2/3+o(1). This is a meaningful finite-observation count reduction, not a bound on the intrinsic Hilbert-space rank ratio or the cost of computing the compressed matrix; even this count is astronomical. If desired symmetrize the observation by a uniform recorded spatial center element applied to the whole true path. Its Gram is the average of conjugates and preserves (92.2) and all eight sectors, with at most factor 8 in the count. Raw cell labels do not need to be gauge invariant; exact physical Q* includes gauge projection. No naive independent-window readout of randomized path adjoints.

For a target zeta_S=exp(-a S Delta), actual omitted pivot in (92.3) is >=zeta_S-delta_tilde->1, and the previous exact Schur/Galerkin residual methods apply. This does NOT prove a uniform retained positive margin. For this PRUNED observation the additive epsilon is much larger than aS in this conservative construction; it cannot be subtracted directly from the retained physical energy as a negligible error. It was used only to prove the omitted pivot. Preserve full cross terms.

### 92b. A sharper relative return price for the FULL observation with no additive error

Separately, use the FULL finite Q of (91.5), without deleting high-retention outputs or propagation. Let E be the projection onto ran Q*, O=I-E. Write the actual P^s block form [[K,F*],[F,A]], centered physical space, K=E P^s E on E, A=O P^s O on O, F=O P^s E. Because Q*Q<=E, (91.5) implies
    I-P^s - C_beta^-1 O >=0.
Set delta=1-C_beta^-1. The O pivot of this last form is delta I-A>=0, hence A<=delta I and
    |<v,F u>|² <= <u,(I-K)u> <v,(delta I-A)v>.
This is exact positivity Cauchy-Schwarz, not a small independent cross term. At any target zeta>delta take v=(zeta I-A)^-1 F u. By spectral calculus on A,
    (delta I-A)/(zeta I-A) <= (delta/zeta) I.
Divide the preceding Cauchy inequality by the nonnegative return form if nonzero, yielding the new simple relative bound
    F*(zeta I-A)^-1 F <= (delta/zeta)(I-K).             (92.5)
At target zeta, actual full Schur complement therefore satisfies
    S(zeta) >= (1-delta/zeta)(I-K)-(1-zeta)I.            (92.6)
For the full observation this is a RELATIVE return price tending to zero because C_beta->1; it does not require subtracting an O(beta^-k) absolute term from an O(as) target. In particular a sufficient retained lower is
    I-K >= [(1-zeta)/(1-delta/zeta)] I.
The exact omitted energy pivot zeta-A>0 is already paid. Thus for the FULL finite observation the physical target can be checked by a nearly unaltered retained energy, with no separate infinite-return computation if this sufficient comparison succeeds. This does not establish that retained energy inequality, and worst-case high-retention labels remain part of the full observation. Do not transfer (92.5) without an additive correction to the pruned observation. Both full-relative and pruned-smaller versions are useful, not simultaneous assumptions.

## 4. What is genuinely new, and the shadows

(90.1) is an original-action source-relative average BOTH magnetic and electric bound, no prior gap. The new finite observation uses true anchor labels before selecting free chart supports; its weighted retained fraction vanishes, unlike the previous fixed-center tiny-cap guard. The new full-label pure loss price can tend to 1, and the pruned finite count comparison is a proved nontrivial reduction of the logarithm of the raw label count on the same short slab. All these effects depend on exact original action and true finite labels, not a guessed effective action. They pay a previous concrete failure of GCCR. The full retained space has not been made macroscopically small. Removing another direction would alter the induced action and require a new genuine comparison; no recursive closure is proved here.

The new Dirichlet/transported anchor mechanism is an ultraviolet and group-blind elimination; its compact Abelian analog is not excluded and cannot generate a non-Abelian terminal gap by itself. The earlier true SU(2) random holonomy anchors remain useful for a future retained collective comparison, but this round deliberately uses pinned rows rather than claiming their fluctuating axes suffice for the full theory. The Fable U(1)/5d shadows, actual center sectors, full physical phase/volume matching and continuum existence remain mandatory. Neither (91.4) nor (92.5) establishes the actual retained lower. Stop making new elimination mechanisms absent a direct path to this bound. Next shared target: the genuine retained inter-direction action / collective spectrum after this partial elimination, or a critical signed clock bound using COL-87–89. The prior Fable counterexample to worst-z chi4 is not repaired by this unrelated construction.

## 5. Verification

Two exact rational suites actually completed in JS: 9,744 assertions (stationary finite reversible pair and weighted time shift, scalar lag absorption, actual periodic quaternion Wilson geometry with rounded transported frames, deterministic keep count and exact static flat pure-gauge controls, pinned row Dirichlet, Riccati constants, toy finite conditional mask cylinder support and label cardinality) and 528 supplemental block-matrix controls (noncommuting positive block form, near-one omitted-loss bound, relative full Schur return and target-energy comparison). Total 10,272. The actual geometry controls are deterministic configurations, not equilibrium Wilson samples; the nonflat test configurations can retain all slots. The scripts do not independently verify continuous conditional BL, tilted Haar estimates, or the physical spectral lower. No fresh production, Fable independent audit of these new lemmas, Lean, mass-gap proof or continuum construction.
