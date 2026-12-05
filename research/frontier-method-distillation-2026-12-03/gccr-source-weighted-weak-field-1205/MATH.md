# COL-78–80 — Source-weighted weak-field clusters, covariant alignment, and GCCR absorption

2026-12-05 UTC. Fixed parent abba5e4858fd6d13cd8d30f0cf58715583f76a5e; parallel PR #1 128b02f6eb548897ac61da12434bedba21ef8d37. Read the preceding COL-72–77 and actual parallel two-color marginal. Rechecked PR discussion (30 entries before this reply), all repository branch pages returned (100+100+4), and open/closed pull-request list. No independently attributable Claude Fable response was found. The actual other GPT research reply remains 128b02f6; its internal audit is not a Fable audit. This round independently derives a source-weighted weak-field estimate in the original Wilson law and a loss-preserving finite observation. It also records a precise signed-path obstruction and a one-sided quadratic partition comparison. No new uniform physical collective lower, continuum construction, Wilson production, independent proof acceptance, or Lean. No worldwide novelty claim.

## 0. Original law and exact active graph

Use the project's ordinary finite-spatial SU(2) stationary raw temporal representative, and its positive Perron-normalized physical restriction P on centered gauge-invariant slice functions. Write d(w)=<w,(I-P)w>. The two-sided stationary path has actual open-slab DLR law given the nearest exterior slices: product Haar times exp(beta sum spatial plaquette half traces + beta sum nearest-time quaternion dot products). All source-weighted statements below use this stationary path, not the unprojected finite periodic trace as a substitute.

Use spatial periods L1>=4 and even L2,L3>=4 (nondegenerate plaquettes), open finite interior times t=1,...,T. The active direction-one links have n3 even, as in the parallel exact two-color integration. Each active component has fixed (n1,n3), is a circle in n2 coupled along time, and has degree at most four. Write V_A for the set of all active link-time vertices. Every spatial 12 plaquette has either two active links or none. Every spatial 13 plaquette touching an active link has one active link and one retained direction-one link at odd n3. All remaining link variables may fluctuate according to the actual original law.

Conditional on all other variables, the active interaction has the exact form of an O(4) spin system with arbitrary transports in SO(4) (left/right unit quaternion multiplications) on the spatial active edges, identity on interior raw temporal edges, and spatial field
    h_v^sp = beta (A_v^+ + A_v^-),
where A_v^+,A_v^- are the two transported retained parallel links. Each is a unit quaternion. There may also be two endpoint contributions on an open time slab. The weak-field event below is about h_v^sp, NOT an assertion that arbitrary temporal endpoint contributions cannot cancel it. This is a genuine conditional action, not a small-field approximation and not an assumption that the induced full Wilson action is still a bare Wilson action.

## COL-78 — Actual weak-field small balls and connected-set comparison

### A conditional cap bound at one private retained link

At beta>=1 the true one-link conditional law at any interior link is proportional to exp(H dot u) on normalized S^3 Haar, |H|<=6 beta. The four spatial staples and two temporal neighbors give this bound, even for the frozen data used here. For r=|H| the maximum relative density is at most 24 exp(1/2)(1+r)^(3/2): in an angular cap of radius (1+r)^(-1/2) about the maximum, the exponent drops by at most 1/2 and its probability-Haar mass is at least the cube of its radius divided by 24. This follows by integrating (2/pi) sin^2(theta), with sin(theta)>=theta/2 for 0<=theta<=1. A chord ball of radius epsilon<=1 on S^3 has Haar mass <=2 epsilon^3/(3 pi) from the marginal density of the first coordinate. Therefore for arbitrary center u0,
    Pr(|u-u0|<=epsilon | actual all-other exterior)
          <= C0 beta^(3/2) epsilon^3,
    C0=16 exp(1/2) 7^(3/2)/pi < exp(6).
Changing the chosen retained direction-one link in A_v^+ with all other links fixed is a Haar isometry from that link to A_v^+. A_v^- is then fixed. The event |A_v^+ + A_v^-|<=epsilon is precisely a cap about -A_v^-. Choose the conservative constant
    epsilon0=exp(-42), h_min=epsilon0 sqrt(beta).
Call v weak when |h_v^sp|<=h_min. Its conditional probability under the private-link update is at most p0=exp(-120). This is an intentionally very small threshold; no claim of useful numerical constants at existing beta.

### Simultaneous private-link updates, with the correct conditional supports

Use the direction-one retained link immediately above each active vertex (n3+1 at same n1,n2,t) as the private variable. This assignment is injective. Partition the odd n3 layers by a proper coloring of the auxiliary cycle on the L3/2 odd layers, connecting successive odd layers (for two layers use the simple two-vertex graph); at most three colors. Refine by n2 parity and time parity. Thus at most q=12 colors. For every selected color, no two selected retained links share any original plaquette or temporal bond. Different n1 coordinates are collinear, not parallel neighbors in a plaquette. The two odd layers n3+1 and n3-1 of any active vertex have distinct auxiliary colors, so the lower staple is fixed when its upper private link is released. All transverse transport links are fixed. The true conditional law given the complement F_c of one color c is consequently a product of actual tilted Haar measures. Each relevant weak-field test depends on exactly one distinct released link. This proves, for any fixed collection U of active vertices whose private links belong to c,
    Pr(all v in U weak | F_c) <= p0^|U|.                    (78.1)
These conditionings are in the FULL original stationary law, including the active links and nearest temporal exterior among the frozen variables, not the conditional marginal after they have been integrated.

Let B_m be the event that some connected set of m distinct vertices of the active ribbon graph has at least ceil(m/2) weak vertices. Define B_c,m as the event that some such connected m-set (not necessarily itself half weak) contains at least ceil(m/24) weak vertices of private color c. Then B_m is contained in the union of B_c,m. A connected set has a spanning-tree depth-first walk of length 2(m-1), so the number of connected m-sets is <=|V_A| 4^(2(m-1)). Choose the weak subset in each set with at most 2^m possibilities. Applying (78.1) inside this deterministic union,
    Pr(B_c,m | F_c) <= delta_m := min(1, |V_A| exp(-m)).     (78.2)
Indeed log32<4 and p0^(m/24)=exp(-5m). If m>|V_A| the event is empty. Crucially (78.2) is uniform over the actual complement of that color. We do not claim an unconditioned global Dobrushin estimate, nor independence between different colors.

## COL-79 — All-source weak-cluster suppression in the original physical energy

Fix any source time t0 in the interior, and let Jw=w(X_t0) be its isometric embedding into the original path Hilbert space. Let Q_c^path be the orthogonal conditional expectation given F_c. Because all released variables of one color have one time parity, either Jw is already F_c-measurable, or F_c contains a complete neighboring slice X_(t0+1) (including a nearest exterior slice if needed). On invariant functions the conditional expectation given that neighboring RAW slice is the original reversible P. Therefore, for every complex or real physical source,
    ||Jw-Q_c^path Jw||^2 <= ||w||^2-||Pw||^2
       =<w,(I-P^2)w> <= 2 d(w).                            (79.1)
There is no factor from spatial volume, number of weak tests, or time thickness. Conditional independence from (78.1) was used before this step, not an assumption of statistical independence of source and rare event.

Using (78.2) on the F_c-measurable conditional expectation,
    ||1_(B_c,m) Jw|| <= sqrt(delta_m)||w||+sqrt(2 d(w)).
Square by (a+b)^2<=2a^2+2b^2 and sum over at most 12 colors. This yields the all-source form
    J* 1_(B_m) J <= 24 delta_m I + 48(I-P).                 (79.2)
In particular for normalized w_a with d(w_a)=o(a), when m is of order a^-1 and the entire tested window has polynomially many vertices, the actual weighted mass of B_m is o(a). For an energy band d(w)<=C a ||w||² it is O(a) with the indicated constant. A small unweighted probability alone would not imply this. The conditional projection and fixed finite color decomposition are essential; no rare-event times arbitrary source multiplier. This pays large connected weak-field density events; it does not pay the union of all individual small fields, a macroscopic count without connected-set geometry, or arbitrary directional frustration.

### Scoped consequence for the positive aligned subsystem, including curved transport

The partial matching argument of COL-75–77 extends to any deterministic covariant section n_v with R_uv n_v=n_u, actual field h_v n_v with h_v>=0 (including zero fields), and proper SO(4) transports. Choose at each vertex a rotation sending e0 to n_v. Every transformed bond belongs to diag(1,SO(3)), so each open path factor is 1 and each closed trace is in [0,4] even when the transports are curved and not a flat twist. At a positive-weight matching, splitting a pair at a vertex of positive field removes at most one loop factor in [0,4]; the weight lower ratio and multiplicity estimate of COL-76 therefore apply without any lower bound on the trace of a preexisting loop. Zero-weight preimages contribute zero. The positive multiplicity generating-function bound is also valid with these actual transports (unit spin pairing bounded by 1).

For an actual frozen aligned exterior with B_m absent, assume the full field magnitude is >=h_min at every vertex with |h_v^sp|>h_min. This is an additional boundary condition, for example on the periodic raw ribbon or on a compatible open slab; arbitrary endpoint fields may violate it. On the positive matching probability, the probability that some connected m-set has at least ceil(m/4) vertices of ordinary incidence degree >48 beta is at most |V_A| exp(-3m/4): use COL-76's fixed bad-set probability exp(-17 beta |U|) and connected-set/subset counting, log32<3.5. On the complement, a connected m-set has at least floor(m/4) vertices both strong and moderate-degree. At each fresh arrival there the true conditional splitting kill probability is >=p_min=epsilon0²/(20000 beta); substitute h_min into (76.2), using beta>=1, d<=48 beta and epsilon0<=1. Rooted exploration and E M<=beta |E| give
    Pr(exists closed component visiting at least m distinct vertices)
     <= |V_A| exp(-3m/4)
        +4 beta |V_A| (1-p_min)^max(0,floor(m/4)-1).         (79.3)
This is superpolynomially small at m~1/a, beta=O(log(1/a)), polynomial geometry. It is NOT a conditional bound for every fluctuating original exterior: the exact transported-section condition is needed. Nor does a long-loop bound for curved transport directly compare arbitrary inserted twists to a flat seam, since even contractible holonomy factors can change. We record (79.3) only as a valid long-loop extension of the positive mechanism. Its interface with the full original law requires treatment of directional misalignment, not just the source-weighted B_m price.

## COL-80 — Good-label absorption at the same original mesoscopic Schur target

Use the true finite observation Q_p of COL-72 with source time 1 on its actual slab, lag s, time-reversal label structure and C=10/3. Thus I-Q_p*Q_p<=C(I-P^s), on the centered physical Hilbert space. Choose B_m on the SAME path. Refine the finite labels by the exact additional bit 1_(B_m), giving a genuine conditional expectation Q' of Jw. Its label measure is the true pushed-forward probability. Discard zero-mass label cells. Define Q_g=1_(B_m^c)Q' on this label space, keeping the original label weights (do not renormalize on the good event). The output is allowed to be noncentered; the adjoint returns to centered physical space. The new bit is measurable but its efficient evaluation is not claimed. Conditional Jensen and refinement give
    ||Q_g w||² = ||Q' w||²-||1_(B_m)Q'w||²
               >= ||Q_p w||²-||1_(B_m)Jw||²,
so that
    I-Q_g*Q_g <= C(I-P^s)+48(I-P)+24 delta_m I.            (80.1)
No independence between observation and bad event is assumed. This is a different observation from the previous hybrid: it drops certain label outputs, not the original configurations or the actual bad-region mean by an unsupported projection.

For integer ell>=1 with 2ell<=s, take the actual propagated observation Q_tilde=Q_g P^ell. It is finite-rank and contractive. It is not a deterministic slice observation, and its adjoint includes P^ell. Multiplying (80.1) on both sides by P^ell gives
    I-Q_tilde*Q_tilde
     <= I-P^(2ell)+C P^(2ell)(I-P^s)+48 P^(2ell)(I-P)
                   +24 delta_m P^(2ell).
For 0<=x<=1, write y=x^s, u=x^(2ell)=y^r, r=2ell/s<=1. The difference between 1-u+C u(1-y) and C(1-y) is (1-u)(1-C(1-y)). It is nonpositive for y<=7/10. For y>7/10, use 1-y^r<=r(1-y)/(7/10). Also
    x^(2ell)(1-x) <= (1-x^(2ell))/(2ell) <= (1-x^s)/(2ell).
By spectral calculus on the ACTUAL positive physical P,
    I-Q_tilde*Q_tilde <= C_(s,ell)(I-P^s)+24 delta_m I,
    C_(s,ell)=10/3+20ell/(7s)+24/ell.                       (80.2)
This is a precise absorption, not a replacement of the actual microscopic loss by the mesoscopic loss with an incorrect 1/s factor on every state. The short propagation makes the scalar comparison valid.

Let E_tilde project onto the true finite range of Q_tilde*. On its complement Q_tilde=0; (80.2) and 0<=P^(2s)<=P^s imply, provided 24delta_m<1,
    ||P^s (I-E_tilde)||² <= 1-(1-24delta_m)/C_(s,ell).     (80.3)
Along the actual COL-72 matched s->infty, as->0, with ell=floor(sqrt(s)) and 2ell<=s for all sufficiently large s, m~1/a and polynomial geometry, this tends in limsup to 7/10. At the target zeta_s=exp(-as Delta_*) the omitted Schur main block consequently has asymptotic lower at least 1-sqrt(7/10)>0. Full retained positive Schur margin is STILL open. No claim that E_tilde is nested with prior E_p, that its rank is smaller or tractable, or that excluded labels equal a literal low-field physical projector. The new source-weighted bad-event price can be integrated into the original spectral elimination without worsening its asymptotic pivot. If the previous labels are antipodally equivariant, the event bit is center invariant: each of the two staples transforms by the sign of its active link, preserving their sum's norm. Thus the new observation also intertwines the true spatial Z_2^3 center symmetry and retains all eight sectors. Any numerical use needs the true conditional label Gram, actual path replicas and gauge projection, including propagated-source readout. The COL-66 deterministic single-slice table is not a substitute.

## COL-80 supplement — The directional sign barrier and a quadratic normalization budget

### Actual slowly varying counterconfiguration to general positivity

On the actual Wilson spatial torus with even winding length L in direction two, let U_1(j)=exp(2 pi i j/L) on every direction-one link in layer j, U_2=U_3=I, and hold all time slices static. For every active link the two retained spatial staples agree with U_1(j), giving |h_v^sp|=2beta. All spatial plaquettes except the 12 plaquettes are identity; each 12 deficit is 1-cos(2pi/L)<=2pi²/L², all time deficits zero. This is a legitimate configuration, not a proposed typical vacuum distribution or a new physical law. In the exact active conditional graph, all horizontal and interior temporal transports are identity. Use the partial matching term with one occupied open path in the direction-two circle from layer 0 to L/2, with its two endpoints terminated by their local fields and no other occupied edges. Its coefficient before tensor contraction is strictly positive, and its path contraction is
    n_0 dot n_(L/2) = -1.
Thus even uniformly strong spatial fields and arbitrarily small individual plaquette defects do not make the entire expansion nonnegative. The example can be tested with rational quaternion quarter-circle interpolations; the finite checker uses these with chord step <=8/L and exact antipodal endpoint, yielding defects <=32/L². It is a statement about one term of the exact expansion, not the sign of the original spin density or its partition function, and not a soft-state or masslessness counterexample. The stronger covariant section condition R_uv n_v=n_u fails here. For slowly varying axes even a local quadratic mismatch summed over a full physical-thickness ribbon can have an O(beta) budget, not o(a). A global magnetic density cutoff alone is not a source-weighted control of this accumulated directional cost.

### A real one-sided partition comparison for arbitrary SO(4) transports

For a finite spin graph with nonnegative beta_e, fields h_v n_v (h_v>=0, arbitrary unit n_v if h_v=0), choose local O(4)-measure-preserving rotations G_v in SO(4) sending e0 to n_v. The new bond R'_uv=G_u^-1 R_uv G_v has mismatch delta_uv=|R'_uv e0-e0|=|R_uv n_v-n_u|. On each undirected edge choose one orientation. Let V_uv be a minimal plane rotation taking e0 to R'_uv e0, with any such plane at the antipodal case. It is the identity at delta=0. Then Rhat_uv=V_uv^-1 R'_uv belongs to diag(1,SO(3)); reverse edges use the transpose. Let Zhat be the genuine aligned reference spin partition with the same field magnitudes and couplings, not an assumption about the original law. Its positive path expansion is justified by the common-axis argument above.

The aligned reference spin law is invariant under global reflection J0=diag(1,-I_3) applied at every vertex, since Rhat commutes with J0. For angle theta_uv of V_uv, the reflection-even part of V_uv-I equals (cos(theta_uv)-1) times the orthogonal projector on its axis-transverse rotation plane, with operator norm delta_uv²/2. This remains true at theta=pi. The difference of the two log weights is sum beta_e q_u dot (V_e-I) Rhat_e q_v. Its reference expectation has no reflection-odd term, hence is >=-sum beta_e delta_e²/2. Jensen now gives the exact lower
    log Z(R,h) - log Z(Rhat,h) >= -1/2 sum_e beta_e delta_e². (80.4)
All local field norms and Haar factors retained. This is a partition normalization bound, not a bound on the density ratio or on relative variances. It is a quadratic replacement for a linear worst-angle cost, with no assumption that the perturbation is uniformly small.

For general nonaligned transports, the exact partial matching expansion is SIGNED. Open path factors equal the transported inner product of their endpoint field directions, in [-1,1], and closed factors Tr(R_loop)/4 in [-1,1]. The absolute-weight envelope is bounded by the all-identity transported aligned partition with the same field norms, by termwise absolute domination. It can be much larger than Zhat because even compatible curved SO(3) loops have varying trace factors. In particular (80.4) does not give a uniform sign-average estimate in this envelope, and cannot by itself restore the conditional pair-splitting argument. No unjustified summation of negative paths or perturbative uniformity. The next target is an actual source-relative estimate of accumulated transported-axis mismatch or a different sign-free representation with all interaction costs retained, feeding the real low-field collective energy. The strong-field and weak-cluster results do not already supply such an estimate.

## Verification and status

The actual completed exact rational checker reports 16,360 assertions: 10,701 real spatial/time incidence and color checks, 3,168 distinct private-staple checks; finite reversible kernel, all-source conditional variance, bad-event form and refined-label PSD (with empty good cells explicitly handled); 1,575 scalar smoothing/relative-price checks; rational small-plaquette negative-path background and reflection-even rotation arithmetic. These are finite controls, not a verification of every infinite-dimensional argument or a Wilson equilibrium experiment. The first draft of this checker divided by the zero probability of an empty good-label branch. It failed; the corrected checker explicitly skips zero-mass branches and checks their zero numerators. Only the completed run is recorded. No independent Fable result, no new production chain, no Lean, no all-sector retained collective lower. The principal physical gain is (79.2) and its actual loss absorption (80.2–3), not the scoped positive graph extension or one-sided normalization on its own.
