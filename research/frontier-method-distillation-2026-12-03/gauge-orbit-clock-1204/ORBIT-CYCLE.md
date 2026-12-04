# COL-24 — Gauge-orbit localization: exact radial/loop separation and a small-precision cycle bound

2026-12-04. First formal attack after [PRE-01–04](../localization-prep-1204/README.md), keeping the original COL-23 K_w target. The following is an actual finite ordinary SU(2) Wilson result using the original simultaneous gauge invariance, not a global covariance bound or gap. Classical maximal-tree gauge fixing is prior art (e.g. [Hamiltonian lattice gauge theory, Ann. Phys. 284 (2000)](https://research.manchester.ac.uk/files/30278302/POST-PEER-REVIEW-PUBLISHERS.PDF), §3.2); the noisy observation comparison, cycle contrast, and their original physical use are rederived here. No worldwide priority assertion. No independent audit, Lean or new production sample.

## 1. The original experiment and exact orbit reduction

Use the ordinary finite-space temporal-gauge Perron vacuum of COL-21, with pair X,Y and S_e=X_e+Y_e. On an ordinary cubic periodic spatial graph with side L>=4, write S_e=r_e U_e, r_e=|S_e| in [0,2], U_e a unit quaternion when r_e>0. On zero-radius edges choose arbitrary orientation, which is unobservable. Simultaneous gauge group acts by S_e -> g_source S_e g_target^-1; r_e²=2+2 X_e·Y_e. The actual pair law is invariant and any physical w(X) is invariant. Conditioning on a simultaneous full-pair orbit O makes w deterministic. Given O, its invariant probability is the pushforward of independent Haar g_v at vertices (compact group uniqueness of invariant orbit probability). The same is true for the initial law tilted by |w|². This is not a new independent-edge assumption on the physical orbit law.

For a set of observed edges I and standardized Z_t/sqrt(t)=sqrt(t) S+G at t>0 (possibly distinct deterministic precision per edge), if I is a forest, the orientations on its nonzero-radius edges are iid Haar given O: recursively integrate a leaf gauge, or use a root gauge and independent tree edge products as Haar coordinates. The joint noisy observation law on I depends ONLY on r_I, not on any magnetic orbit variable. This holds at every precision, even t=beta. Exact observations of S_I likewise reveal about w only r_I. For general I, w's conditional mean given S_I depends only on the gauge orbit of S_I. Choose a spanning forest of its nonzero-radius graph. Remaining information consists of r_I and the fundamental cycle holonomies based at a root, modulo one simultaneous conjugation per connected component. Individual loop traces alone need not generate the entire non-Abelian invariant algebra. The r=0 convention can also be handled by deleting zero edges. No quotient gauge fixing or artificial modification of Wilson action is required.

## 2. A dimension-free subgaussian bound before conditioning on noisy directions

For arbitrary deterministic ambient v=(v_e), conditional on O each S_e is uniformly distributed on the sphere of radius r_e. On a matching (edges with disjoint endpoints) these variables are independent. For Haar on S³, Z4(s)=sum_(k>=0)(s²/4)^k/[k!(k+1)!]<=exp(s²/8) because (k+1)!>=2^k. Hence E exp(v_e·S_e|O)<=exp(r_e²|v_e|²/8)<=exp(|v_e|²/2). On a graph of maximum degree6, greedy edge coloring uses chi<=11 matchings (line graph degree<=10; even cubic torus has six). Hölder across colors gives
    E exp(v·S | O) <= exp(chi ||v||²/2).
Also Cov(S)=diag_e(E r_e²/4) I4<=I, since center gauge signs kill distinct-edge blocks and endpoint rotations make each same-edge block scalar. Both conclusions hold under EVERY gauge-invariant reweighting, including |w|² for any normalized physical state, with no dimension prefactor. They also hold under conditioning on invariant orbit data. They do NOT hold automatically after conditioning on an actual noisy oriented observation. In particular Cov(m|Z0)=Cov(m)<=Cov(S)<=I for the equivariant fixed terminal augmentation of PRE-01; original K_w(0)<=1. This is an actual initialization at t=0, not a uniform bound on a fixed positive time interval.

For standardized Gaussian observations of all M edges, let R be pure product noise. At a fixed orbit O, the density likelihood L_O relative to R has second moment
    E_R L_O² = E_(S,S' iid orbit) exp(t S·S') <= exp(2 chi M t²).
Use the subgaussian inequality conditional on S' and ||S'||²<=4M. Thus chi²(L_O|R)<=exp(2 chi M t²)-1 uniformly over O, for all t. Same bound for any mixture of orbits by convexity, including the |w|² tilt. If a fixed finite rank Gaussian projection is used instead, the same subgaussian argument applies to the projected vector (do not assume gauge equivariance of the projection); the above full-coordinate statement suffices here.

## 3. Remove the radial part exactly; only closed subgraphs can contribute

Fix actual radii r_I and set R_r to the product of noisy independent uniform S³ directions with these radii. For one observed edge and unit u define its likelihood relative to R_r,e:
    k_u(y)=exp(sqrt(t) r u·y)/Z4(sqrt(t) r |y|).
The reference is normalized density exp(-t r²/2) Z4(sqrt(t) r |y|) relative to standard Gaussian. Haar average of k_u equals 1 pointwise. Define H_e(u,v)=E_Rr [(k_u-1)(k_v-1)]. Gaussian mgf and Z4>=1 give
    E_Rr k_u² <= exp(3 t r²/2),
    |H_e(u,v)|<=eta(t):=exp(6t)-1.
Average H_e over either u or v uniform Haar gives zero. For two independent Haar gauge transforms g,g' of an orbit representative, the likelihood second moment relative to R_r is
    1+chi²(P_O,t|R_r)=E_(g,g') prod_(e∈I)(1+H_e(U_e^g,U_e^g')).
On expanding, a term vanishes exactly if its selected-edge graph has a leaf: integrate the gauge at that vertex in one replica. Thus only nonempty subgraphs with every nonisolated vertex of degree>=2 survive. A connected component of such a graph contains a cycle, so its size is >= girth g of I. If I is a forest all terms vanish, exactly recovering §1.

For line graph max degree<=10, at most M*100^(k-1) connected edge subsets of size k: root and deterministic depth-first traversal of a spanning tree of the induced line graph, length 2(k-1), encodes the set (possibly overcount). Sum absolute weights over disjoint connected leafless components, then over ALL collections of connected subsets, to obtain for 100 eta<1
    chi²(P_O,t|R_r) <= exp[M*100^(g-1)*eta^g/(1-100 eta)]-1.        (C)
Same for any mixture of orbits at fixed r_I and for any normalized invariant square tilt there. In cubic simple graph g>=4. At t<=1/2400, eta<=12t and 100 eta<=1/2, so
    delta_g=exp[2 M*100^(g-1)*(12t)^g]-1
is an explicit uniform bound. This is intentionally coarse. It removes the order t² radial contribution by changing to the EXACT common radial reference, not by changing the action or dropping cross terms. For g=4 and M growing, it gives a fixed retained fraction on t=O(M^-1/4) rather than O(M^-1/2) after conditioning on radii. It is not a volume-independent estimate on the entire interval [0,beta]. For g large use the actual factor (100 eta)^g. No arbitrary graph approximation.

### Convert the common-reference estimate to a relative variance lower for all sources

If every conditional observation law q_O has chi²(q_O|R)<=delta, their pair affinity is >=(1-2delta)_+, since ||sqrt(q_O/R)-1||_2²<=delta, triangle gives squared Hellinger distance <=4delta. Under any orbit prior let p be the observation marginal. The posterior variance pair kernel is κ(O,O')=int q_O q_O'/p, which by Cauchy is >=affinity². This is the same exact COL-01 one-arm variance kernel, now on the hidden orbit. Hence for arbitrary L² physical w,
    E Var(w|observation) >= (1-2delta)_+² Var(w).
For the radius-conditioned comparison apply it conditionally at the SAME r_I:
    V_w(t) >= E Var(w|r_I, observation)
             >= (1-2delta_g)_+² E Var(w|r_I).
The first inequality uses further conditioning. If w has large radial prediction, E Var(w|r_I) can be tiny. No claim it has a uniform positive lower for neutral Wilson low states. In the unconditional pure-noise comparison take delta=exp(2 chi M t²)-1 and no radius conditioning. These are direct variance-retention inequalities for real physical source functions, not pointwise bounds on the old worst K_w.

## 4. Exact first nonradial coefficient: midpoint plaquette overlaps

Take fixed finite observed graph, girth>=4. Given r_I, subtract E[w|r_I] to obtain centered f. Under product standard Gaussian reference, signed numerator
    N(y)=E[f exp(sqrt(t) S_I·y-t||S_I||²/2)|r_I]
has Hermite expansion by degree. All tensors of order <4 vanish: center parity rules kill open paths and odd multiplicities; repeated-edge moments on a forest are pure Haar functions of radii, so kill f by conditional centering. At degree4 only simple 4-cycles contribute (including possible winding length4 on L=4). The fixed-graph, fixed-radius Parseval coefficient of the squared numerator norm is
    t^4/64 * sum_(simple 4-cycles C in I) [prod_(e∈C) r_e²] |E[f B_C(U)|r_I]|².
For the integral of two independent gauge copies along a k-cycle, write h_v=g_v^-1 g'_v, each Haar independent. The product of edge dot products is prod h_source·(U_e h_target U'_e^-1); reverse orientation transposes its orthogonal matrix. Integrating h_v gives factor 1/4 per vertex and the trace of composed left/right quaternion multiplications equals 4 B_C(U) B_C(U'). This is exactly 4^(1-k). The k! permutations of k distinct links cancel the Hermite k! denominator. This proves the coefficient; zero radii make that term zero. For complex f use conjugate replicas. The actual posterior prediction norm divides the squared numerator by the positive marginal likelihood p^gamma(y), which converges pointwise to 1 and is bounded below by exp(-t sum r_e²/2) by Jensen and gauge mean zero. At fixed finite dimension, bounded signal and conditional L² f justify the Taylor remainder in Gaussian L² and dominated passage. Thus for fixed geometry,
    E Var(w|r_I,Z_t)=E Var(w|r_I)
       - (t^4/64) E_r sum_C (prod r_e²) |E[(w-E[w|r_I]) B_C(U)|r_I]|²
       + o(t^4).
The remainder is not uniform in cutoff or volume. This is a precise separation of the earliest radial/electric information from midpoint magnetic loop information in the original Gaussian clock.

For actual X and Y, on r_e>0 one has ||X_e-U_e||²=2-r_e<=1-X_e·Y_e. Telescoping a plaquette product and Cauchy therefore gives |B_C(U)-B_C(X)|²<=4 sum_(e∈C)(1-X_e·Y_e) for an elementary square. With all spatial plaquettes, every edge counted four times. The actual normalized low-band weighted average error is at most 16 E[|w(X)|² U_el/n], with U_el=sum(1-X·Y), n=3V. COL-10's previously derived low-band bound gives O(beta^-1+sqrt(aE0)); a stronger independently reviewed linear-energy version can be substituted. This does not pay relative O(a) source overlap or a long-range covariance estimate. It connects the leading midpoint observable to the original physical curvature rather than asserting it is a new independent field.

## 5. Radial price for forest observations, and its limit

The law on a forest conditional on orbit is generated by independent Haar directions, then Gaussian noise. Couple the SAME directions for two radius vectors r,r'. The affinity of the joint laws (directions, observations) equals exp(-t||r-r'||²/8); discarding directions can only increase affinity (Cauchy for mixtures). Thus the posterior variance kernel for hidden orbits is >= exp(-t||r-r'||²/4). For centered unit w use 1-e^-x<=x and pair formula to deduce
    1-V_w(I,t) <= t( E[|w(X)|² ||2-r_I||²] + E||2-r_I||²).
Here ||2-r_I||²=sum_(e∈I)(2-r_e)². Proof: |w-w'|²<=2(|w|²+|w'|²), ||r-r'||²<=2(||2-r||²+||2-r'||²), and the two orbits independent. This is a true source-weighted bound, not ordinary probability typicality. On a uniformly translated/direction-balanced forest of m edges, average right side <=2tm/n times the sum of actual source-weighted and vacuum electric defect totals, since (2-r_e)²<=2(1-X·Y). With COL-10 it is O(tm(beta^-1+sqrt(aE0))) at fixed physical E0. For fixed-size forest and bounded precision it tends to zero in the assumed weak bare coupling limit. For a macroscopic forest m~n this is not useful. No uniform whole-radial variance retention proved. The main neutral-sector obstruction is precisely correlated radii and closed-cycle information across observed components.

No assertion of a bound on COL-23 int K_w. New paid inputs: uniform prior subgaussian initialization, exact forest reduction, finite girth-based conditional likelihood/variance bound, leading midpoint-cycle coefficient, and actual low-band source-weighted forest price. The next physical work must control neutral collective correlations; neither gauge symmetry nor these small-precision bounds supply it automatically.
