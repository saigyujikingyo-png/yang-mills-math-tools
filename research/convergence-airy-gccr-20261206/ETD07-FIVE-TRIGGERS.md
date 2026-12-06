# ETD-07: five actual obstacle–retrieval–distill–reattack cycles on the physical charged-slab gate

2026-12-06. Baseline 209e2134f441936d9f46885055b46dd7aef90e7d. Physical target P1-TWO-SECTION-OCCUPATION / P1-CLASS-FRAME; read the live collective-neutral packet and ETD06 state before attacking. User clarified that a research cycle means encountering a substantive obstacle, triggering ETD, retrieving and distilling a usable source mechanism, then returning to the gate. Five mere construct/review subtasks are NOT five ETD cycles. Below are five linked new retrieval/attack events, with their actual blocked estimates and outputs. No private model access, external model dispatch, independent proof review, Lean replay, weak-coupling production or continuum proof.

## Fixed target and normalization

Same finite isotropic SU(2) Wilson torus (N0,N1,N2,N3>=2, independent directed positive links including period 2), original temporal twist average k=(k1,k2,k3), single magnetic m23=m. Quantize along direction 2. The two twists k1,k3 become static magnetic signs on each transverse (0,1,3) slice; their four background weights are kept. k2 and m are now center insertions along transverse 0 and 3. Write H_s for the gauge-invariant Hilbert space, C0,C3 the commuting center involutions on it, P_{0+}=(I+C0)/2, P_{3±}=(I±C3)/2. Use probability Haar and the same additive action constants in both sectors.

Let M be the positive static magnetic half multiplier for each background. Let K(A,B) be the exact gauge-averaged electric kernel, with arbitrary nonnegative strengths J_e when considering a marked slab (J_e=beta for actual Wilson). The complete slab integration is over direction-2 links u_x in S3:
  K_{k,m}(A,B)=int exp[sum_{e=(x,y)} J_e (-1)^(k t0(e)+m t3(e)) u_x^T R_e u_y] du,
  R_e=L_{B_e} Right_{A_e^-1} in SO(4).
A/B convention can be reversed consistently. t0,t3 supported on positive wrap edges in the corresponding transverse directions. This is SF1. K_{k,m}=K C0^k C3^m (up to choosing the acted-on endpoint). K is PSD and gauge projected; M commutes with centers. For each fixed background, T=M K M. Set
  K_+=(K00+K10+K01+K11)/4=K P0+ P3+,
  K_-=(K00+K10-K01-K11)/4=K P0+ P3-,
  T_±=M K_± M.
K_+ is strictly positive pointwise, K_- may have either sign pointwise, and both are PSD operators. Always |K_-|<=K_+. Global original imbalance
  b=(Z_n,0-Z_n,1)/(Z_n,0+Z_n,1)
   = sum_background Tr(T_-^N2) / sum_background Tr(T_+^N2).
This is a ratio of actual common traces, not an average of independent normalizations. All four background coefficients are the same original temporal averages. b>=0 from the already proved finite reorientation. The odd sector is the reoriented 3-electric sector with original-time center 0 even, not the whole physical vacuum complement.

## R1 / obstacle: no actual probability for the full dual-section hypothesis

Attempt: use ETD06 C5 pointwise two-section completion. It gives a cost if both sections are near-parallel, but supplies no actual probability of this event. Simply optimizing more frozen matrices does not pay the missing Gibbs weight.

ETD source retrieval: Benassi–Ueltschi, Loop Correlations in Random Wire Models, CMP 374 (2020), https://doi.org/10.1007/s00220-019-03474-9 , especially Sec. 6 sphere/wire representation. Reused OpenAI family 079 coherent Gram current, source reopened at https://github.com/openai/math/blob/231fff3d84657fd4e36282e32c099d048bbe6b68/preprints/Local-smoothing-for-the-Euclidean-wave-equation-October-25-2026/build/sections/current.tex (blob a1089851ed66a1e9c5ebde9accd52103dac4405d). No Euclidean half-wave theorem is applied to Wilson time.

Distill: expand scalar products, pair all incidences at each vertex, but retain the signed coherent boundary functions before taking an absolute value.

Reattack (RW1). Expand each edge exponential into multiplicities n_e>=0 and label its n_e occurrences. At each vertex the total number of incidence ends must be even, 2d_x. Sphere moments equal sum of all pairings of the incidence ends, each with factor [4*6*...*(4+2d_x-2)]^-1. Proof via independent real Gaussian normalization: Isserlis pairing formula divided by E|G|^(2d_x). Pairings of ends yield closed unoriented wires gamma, traversing R_e or R_e^T depending on orientation. Their contraction is a product of tr R_gamma. Quaternion left/right multiplication commutes, hence
  tr_R4 R_gamma=4 Re H_gamma(B) Re H_gamma(A).
Consequently
  K_{k,m}(A,B)=sum_omega c_omega (-1)^(k w0(omega)+m w3(omega)) f_omega(A) f_omega(B),
  f_omega(A)=prod_gamma Re H_gamma(A),
  c_omega=4^(#wires) prod_e J_e^n_e/n_e! prod_x [prod_(j=0)^(d_x-1)(4+2j)]^-1 >=0.
Here wi=sum_e n_e ti(e) mod2; the parity support n_e mod2 is an even graph. Re H is independent of starting vertex, orientation reversal preserves real trace, gauge invariance holds. All multiplicities, self intersections and pairings retained. Absolute sum dominated by all transports identity (sum c_omega=aligned finite spin partition <= exp(sum J_e)); |f|<=1. No sign free replacement at fixed A,B.

Hostile control: individual f(A)f(B) can be negative (one winding holonomy changed by center sign); c>=0 alone is not a pointwise probability representation. This is exactly the next obstacle. Executed 64 exact rational sphere tensor vs paired SO4 wire checks, including repeated edges. Status PROVED-DRAFT.

## R2 / obstacle: signed frozen wires, and no relative winding measure

ETD retrieval: Wilson reflection positivity and transfer construction, Osterwalder–Seiler DOI 10.1016/0003-4916(78)90039-8, public source navigation https://the-omega-institute.github.io/trureturing-mdbook/Library/HilbertOperators/osterwalderseiler1978lattice.html ; public expert local-smoothing exposition https://arxiv.org/abs/2611.30274 (method of preserving positive Gram structure). Reuse actual positive transfer from our reviewed FLUX/H3 and the recent affine character Gram packet. Distill: use SAME reflected exterior operator on both boundaries, not independent absolute-valued boundary samples.

Reattack (RW2). Isolate one marked slab in each fixed static background, W=M T^(N2-1) M. W is PSD and has nonnegative kernel. Expand trace against K_{k,m}, sum k2. Each term with w0=0 has nonnegative sewn coefficient
  a_omega=c_omega <f_omega,W f_omega>.
The series is absolutely summable (bounded W and sum c finite). For m=0 and k2 averaged, normalize a_omega to a probability (also sum static backgrounds with their actual weights). Then
  b=Pr(w3=1)/Pr(w3=0), not Pr(w3=1) itself.
The corresponding even and odd masses are precisely the projected transfer traces above. W is kept fixed when marking the single slab's couplings. PSD does NOT imply all products of three or more arbitrary distinct wire factors are positive; the one marked slab and actual same exterior matter.

New exact subset-parity bound. For any nonempty edge set S of marked slab, let O be the event all n_e on S are odd, E all even. In the sewn trace their unnormalized weights are obtained by replacing the corresponding exponentials by sinh and cosh, respectively, averaging k2, and integrating with W's nonnegative exterior weight. Pointwise |sinh(J_e z)|<=tanh(J_e) cosh(J_e z), |z|<=1 (the center signs may be included in z). All other exponential factors positive. The resulting integrated O,E are nonnegative by the wire Gram formula. Therefore
  Pr(O)<=v_S Pr(E), v_S=prod_(e in S) tanh J_e;
  Pr(O)<=v_S/(1+v_S).
O,E disjoint. No conditional independence or stochastic domination of arbitrary decreasing events asserted. An odd winding wire parity support has a simple odd winding circuit; union bound gives an actual sewn positive-circuit gate, with the odd/even normalization still paid.

Attack: v approaches one at large beta; the union count is ineffective, even on perfectly aligned SO4 spin graphs. No actual weak-coupling bound follows from the new positivity. Need a better comparison for the full local ratio and a way to amplify it. 1920 exact finite positive parity-subset controls (finite scalar positive analog, not Wilson Haar integration). Status PROVED-DRAFT.

## R3 / obstacle: one-slab absolute walk count and the arbitrary background sign problem

ETD retrieval: Ising even-subgraph/random-cluster relation, https://www.combinatorics.org/ojs/index.php/eljc/article/download/v16i1r46/pdf/ (retrieved Theorem 1.7 passage; use only elementary even-subgraph expansion derived here), OpenAI family 215 O(n) sign/amplitude and pinning comparison, source reopened https://github.com/openai/math/blob/231fff3d84657fd4e36282e32c099d048bbe6b68/preprints/Exponential-decay-in-two-dimensional-classical-On-models-September-23-2026/build/sections/clusters.tex (blob 85ef3fef924c1d2a0d4bfb8a75850dc31b79bb19). Also inspected Google public Aletheia workflow https://deepmind.google/blog/accelerating-mathematical-and-scientific-discovery-with-gemini-deep-think/ and pinned output README; Anthropic public Nov 17 black-hole report https://www.anthropic.com/research/claude-black-hole-physics for method of separating numerical proposal and exact certificate. These latter two are workflow inspiration, not mathematical hypotheses. No ferromagnetic association theorem from 2D O(n) is assumed for the signed Wilson system.

Distill: condition on projective spins, retain full binary graph rank, compare only with its unfrustrated envelope; use exact circuit deletion in the latter.

Reattack (GR1). At fixed A,B, write u_x=(-1)^sigma_x q_x with q a measurable projective S3 lift. At fixed q the effective binary law has a_e=J_e q_x^T R_e q_y, sign arbitrary, |a_e|<=J_e. Average both k2,m and all sigma. Its augmented row matrix C=[graph incidence, t0,t3]. The positive active expansion from CB-Z2 is valid verbatim for these GRAPH rows. Conditional on q, actual law is unfrustrated Bernoulli-rank law times decreasing compatibility indicator, normalized. Rank submodular -> unfrustrated FKG; monotone likelihood ratio under increasing p=1-exp(-2|a|) -> comparison to J_e. A detecting event for m is increasing. In the unfrustrated z=0 reference all determined m labels equal zero, so its detection probability is EXACTLY the projected Ising imbalance. Hence uniformly for every frozen exterior,
  |K_-(A,B)/K_+(A,B)| <= r_I(J),
where r_I is pure ferromagnetic binary graph spin (not 4D Z2 gauge) with the same two twist averages and target 3. This does not require q independent, any good frame, or positivity of individual conditional b. Conditional q marginal is the actual common one. For inhomogeneous J use corresponding reference law.

For uniform J, v=tanh J, let Gamma have probability proportional to v^|Gamma| on all even binary edge subgraphs. Direct high-temperature expansion of the Ising graph (expand exp(J sign)=cosh J(1+v sign) and sum spins) gives
  r_I = Pr(w0=0,w3=1)/Pr(w0=0,w3=0).
The determinant signs here are graph winding parities; no 4D area count on graph cycles. For any simple cycle C, deleting C from every even graph containing it yields injective even graphs; weight ratio v^|C|. Therefore Pr(C subset Gamma)<=v^|C|. An odd winding even graph contains a simple cycle of odd winding: decompose even graph into edge-disjoint simple cycles and sum parities; parallel-edge 2-cycles allowed at periods 2. Let S_i be sum over all such circuits of v^length. Then
  Pr(w_i=1)<=S_i,
  r_I<=min(1, S3/(1-S0-S3)) when S0+S3<1.
The min(1,.) uses positivity of both projected real partition functions; otherwise trivial r_I<=1. Both neutral and target parities paid, avoiding losing a factor two by treating projection as a generic event of mass>=1/2. At large J this graph Ising comparison is ordered/near-one and cannot by itself exploit actual non-Abelian directions. The new gate is uniform one-slab, still insufficient for a very small box target unless amplified. 256 exact arbitrary signed graph controls, including direct spin partition sums, even subgraph projection, deletion and monotone envelope.

## R4 / obstacle: local ratio not small enough and possible loss of normalization when multiplying blocks

ETD retrieval: de Forcrand/von Smekal, https://doi.org/10.1103/PhysRevD.66.011504 , electric-flux Fourier; compare Tomboulis 0707.2179 and Kanazawa https://doi.org/10.1016/j.physletb.2008.11.017 on pitfalls of different effective numerator/denominator couplings. Reopened OpenAI O(4) regulator proof winding and common normalization section: https://github.com/openai/math/blob/231fff3d84657fd4e36282e32c099d048bbe6b68/preprints/Exact-mass-asymptotics-for-the-two-dimensional-O4-lattice-model-October-5-2026/build/sections/05-rg.tex (blob 819fe3df6b26778646ec7daa3d083e653274b0fa). Distill: move identical center projectors into every slab, preserve all shared slice variables, sum the correct common weights. Use exact integer counting rather than floating eigenvalue extrapolation.

Reattack (MT1). K_±=K P0+P3±, and M commutes with both projectors. Thus T_±^N2= T^N2 P0+P3± (a genuine identity, because projectors commute and are idempotent). K_+>0 pointwise and |K_-|<=K_+. Under the actual even periodic slice path measure with density proportional to prod_i T_+(A_i,A_(i+1)), for each static background, exactly
  Tr T_-^N2 / Tr T_+^N2 = E_even prod_i b_i(A_i,A_(i+1)),
  b_i=K_-/K_+.
The full b is the same average with the actual static even trace weights. No independence. In fact b_i changes sign upon a C3 flip at either endpoint and K_+ is invariant; a single mean b_i can vanish even when the full loop product is nonzero. A uniform absolute local gate r gives
  0<=b<=r^N2
and, separately, ||T_-|| <= r ||T_+|| by |T_-f|<=r T_+ |f|. Actual Perron of T is in the even sector by positivity improvement and center commutation. This is a charged-sector relative spectral gate at finite cutoff, not all excitations. The high-coupling physical missing input remains.

For finite graph N=(N0,N1,N3), degree 6, any odd simple cycle hits a wrap edge, oriented positively after reversing if needed. Root at fixed positive wrap; count all nonbacktracking closed walks of length L beginning at that root with odd parity, including repeated vertices as an upper bound. Exclude last step inverse of initial (required for simple cycles). Dynamic program over (vertex, last directed step, winding parity) with exact integer counts c_L. For L>Lmax, c_L<=5^(L-1); hence for 5v<1
  S_i <= (#wrap_i) [sum_(L<=Lmax) c_L v^L + v (5v)^Lmax/(1-5v)].
This is finite rigorous combinatorial envelope with full winding marks, not Monte Carlo. In actual 4^3x8 torus, reoriented N2=4 and transverse graph N=(8,4,4). Lmax=60. For target 3 root, first counts at L=4,6,8,10,12 are 1,24,618,15348,367461. For direction0 compute permuted graph (4,4,8). At rational beta=41/250=.164, exact positive Taylor exponential upper bound for e^(2 beta), convert to upper tanh beta. Then
  S0 <= .000649316508082455...,
  S3 <= .06382280845138424...,
  r <= .06822117240346154...,
  b <= r^4 < 2.166091082955e-5 < 1/40000.
The accepted comparison is rational, decimal displays rounded. beta=.165 fails this sufficient bound (b upper ~2.6514e-5). Previous .049 certificate is surpassed on the same ORIGINAL finite Wilson box by ~3.35x, no effective-action approximation. This is strong coupling only, not physical RG entry or full neutral gap. 128 exact finite common-path multiplication controls and actual integer/rational path calculation executed.

Attack: near beta->infty, uniform absolute Ising ratio gives no meaningful refinement rate, and multiplying a single mean would be invalid. Must establish a genuine conditional probability of good non-Abelian frame geometry (or its signed-loop analogue) on the even path/bridge. This triggers R5.

## R5 / obstacle: no actual good-frame probability and expensive two-sided rank completion

ETD retrieval: finite-energy conditional Gibbs property (retrieved scope in https://doi.org/10.1111/j.1467-9574.2008.00394.x), SU2 Haar S3 projection/Hopf geometry (reference discovery https://airr.science/papers/ARR-2026-2PB36YR0B89WSB71/versions/v2/ , elementary Beta(1,1) proved below), Bandeira–Singer–Spielman https://arxiv.org/abs/1204.3873 on connection synchronization. Consulted pinned Anthropic formal-math catalogue and previous rank/moment cards for spectral objective/rank safeguards, and pinned Google Aletheia README for reproducible outputs; do not invoke a theorem from those sources to assert Wilson probability. Distill: one-sided quaternionic frame, maximal tree gauge, codimension-two eigenspaces, actual uniform conditional lower bound rather than independent good-event probabilities. The following proof is elementary.

Reattack (GF1): let Vs=N0*N1*N3 and Es=3Vs. On one transverse boundary slice B choose fixed spanning tree avoiding all target-3 wrap edges (connected after deleting these edges). Tree gauge g_x sets tree links to I by recursive multiplication, fixing root gauge. The non-tree lifted links B'_e=g_x B_e g_y^-1, K=Es-Vs+1=2Vs+1, are independent probability Haar under product Haar reference (conditional on tree links). This is only reference Haar, not the interacting path law.

Fix a pure unit imaginary n in S3. Q_x=L_(g_x^-1 n g_x) is an orthogonal Haar map on private spin u_x. For R_e=L_B Right_A^-1,
  ||Q_x^T R_e Q_y - tau_e R_e||op
   =|n^-1 B'_e n - tau_e B'_e|.
Here tau_e is 3-wrap sign; other temporal seam sign k2 multiplies both sides and does not affect the bound. Tree defects zero. For B'_e=(a_e,v_e), unit n vector in R3, half squared residual is computed by the conjugation eigenplanes:
  d_e(n)^2=|v_e|^2-(n.v_e)^2, tau=+;
  d_e(n)^2=a_e^2+(n.v_e)^2, tau=-.
Indeed residual norm=2 d_e(n). Both good eigenspaces are real 2-planes in R4. The negative plane exists because SU2 conjugation by imaginary n flips the two perpendicular imaginary components; there is no corresponding U1 adjoint plane. No assumption on the OTHER boundary A. Actual log ratio cost <=2 sum J_e d_e(n), by pointwise Haar change of variables both directions. Averaging k2 keeps the same bound since all terms positive.

Optimized one-sided frame energy (GF2):
  E_min(B)= C + lambda_min(G),
  C=sum_(+) |v_e|^2 + sum_(-) a_e^2,
  G=sum_(-) v_e v_e^T - sum_(+) v_e v_e^T,
where sums are non-tree links. This follows by minimizing the explicit quadratic E(n)=sum d_e² over unit n. For isotropic J,
  |b_i(A,B)|<=tanh(J sqrt(K E_min(B))).
The same holds using the other boundary and right multiplication, taking the better valid bound. This is a new computable three-dimensional spectral objective for actual source-weighted slice geometry; not a low eigenvalue of a signed matrix relaxation without rank. Gauge tree is fixed; changing tree changes cost, but every fixed tree yields a valid certificate. The event or selection is a measurable function of the frozen slice (eigenvector degeneracies harmless; bound uses eigenvalue).

Actual finite-energy good-event lower bound (GF3). For fixed n require d_e(n)<=delta for all K non-tree edges, 0<delta<=1. Under reference probability Haar on slice, probability exactly delta^(2K): squared projection onto a fixed two-plane of S3 is uniform on [0,1], by normalizing independent chi-square(2) Gaussian coordinates. The tree gauge change preserves product Haar; no action-free claim. On this event |b_i|<=r=tanh(beta K delta), independently of all other slice links.

Under the actual EVEN path law, K_+ represents independently averaged k2 and m on EACH slab (already proved exact projector identity), and private time links can be restored to this positive Wilson mixture. Condition all other links and all discrete twist bits. Only 3Vs purely transverse faces on the slice and 6Vs adjacent temporal plaquettes depend on its links, at most 9Vs terms. Each signed half-trace in [-1,1]. Hence conditional density relative to slice product Haar bounded below by exp(-18 beta Vs). This estimate survives marginalizing private variables, twist bits and conditioning on all OTHER transverse slices. Thus
  Pr_even(G_delta(slice i) | all other slices) >= eta=exp(-18 beta Vs) delta^(2K).
No statistical independence. Assign each good slice to its outgoing slab (reverse orientation if it is the A rather than B boundary, using right-sided frame); all such assigned slabs distinct. Since every |b_i|<=1, conditional product/tower gives
  b <= E_even r^(# good slices) <= [1-eta(1-r)]^N2.
Proof of last step: for each remaining slice, condition on all others and bound E r^1_G <=1-eta(1-r); remove the slice factor, iterate. All backgrounds use the same finite-energy bound.

More importantly, the identical argument holds for the actual positive even bridge between FIXED endpoint transverse slices, with n fine reoriented steps. The ratio of odd to even endpoint kernels is
  T_-^n(A,B)/T_+^n(A,B)
  = E_even_bridge prod_i b_i.
The n-1 internal slices have the same conditional finite-energy bound regardless of endpoints. Therefore
  |T_-^n(A,B)| <= [1-eta(1-r)]^(n-1) T_+^n(A,B).
Using pointwise absolute kernel domination on |f|, then operator norms and spectral mapping for PSD operators, let n->infty at FIXED beta and Vs to obtain
  lambda_-/lambda_+ <= 1-eta(1-r).
This is an actual relative reoriented odd-sector spectral estimate, not a vacuum-energy absolute bound. Does not imply a gap in all neutral modes or original-time Hilbert space. For a physically blocked even bridge the same product principle would apply if actual marked coarse kernels have conditional good-block bounds with nondegenerate r,eta; their existence is the unpaid input.

Hard refinement audit. At beta=2.3, Vs=128, choose r=1/2, delta=atanh(r)/(beta K) ~.0009293, then log10 of the guaranteed eta is about -3859.78. This is an ANALYTIC lower-bound value, NOT a measured probability. At physical refinement Vs~a^-3 and beta~log(1/a), this explicit bound degenerates exponentially in Vs log(beta Vs); multiplying N2~a^-1 cannot repair it. Even improving an O(Vs) exponent constant is not enough. Do not infer the actual probability itself is as small as this conservative lower bound. The bound also cannot be applied unchanged to general blocked nonlocal interactions. This is the next hard trigger: find a genuinely non-Abelian conditional bridge good-event mechanism at a fixed positive physical scale, or prove relative marked block/loop screening rather than requiring raw microscopic alignment. The new proof gives exact target form and operator consequence, no weak-coupling closure.

Executed: 1024 floating one-sided quaternion identities (max error 1.11e-15), 480 actual spanning-tree/frame edge identities over three transverse geometries (max error 1.89e-15, quadratic min check 1.42e-14), 64 exact correlated conditional product controls. No production Gibbs sampling. All five cycles remain proof drafts awaiting external independent audit.

## Outcome ledger

R1 failure actual double-section probability -> random wires and coherent paired kernels. R2 failure frozen signs -> positive actual sewn weights and joint parity inclusion. R3 failure dense raw wire union -> conditional full rank Ising comparison and exact deletion. R4 failure local insufficient/nonmatching ratios -> exact center projector replication/bridge product and finite rational certificate at beta=.164. R5 failure uniform high-beta envelope -> one-sided geometric frame optimization, actual finite-energy good-event bound, full odd/even bridge domination; its physical scaling fails. Each distinct event included actual targeted public-source retrieval and new attack; not five independent agents and not five generic derivations retroactively named ETD. Reopened OpenAI 079 and 215 source passages; inspected Anthropic public research/formal-math tree and DeepMind pinned public Aletheia index, plus original mathematical literature. Some cross-lab material was only methodological or catalogue-level, not a new source theorem for the current gate. No model-private data. The exact computations and source hashes are in ETD07-CHECK-RECORD.md; local executable archive supplied. No claim that prior ETD06 five construct/review cycles satisfied this clarified definition.

Next ETD-08: improve the actual even-bridge good-slice/marked-coarse-block rate eta*(1-r) at fixed physical scales, not stronger raw tree alignment. Investigate conditional holonomy class balance with full source weights, signed coherent wire relative screening, or coarse connection geometry with quantified large-field residual. Keep CB-Z2 alternative, neutral thermal spectrum, seven electric sectors or dense local-vacuum matching, actual spatial extension, and continuum phase gates. Physical continuum mass gap remains OPEN.
