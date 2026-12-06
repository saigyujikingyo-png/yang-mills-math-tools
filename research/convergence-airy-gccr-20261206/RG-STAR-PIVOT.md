# RG-STAR / CB-3B: exact Haar decimation, rank obstruction, and strong-pivot topology
2026-12-06. Additive draft on ff786dc6eedcbf161d7161c16c1d5fac227e454f. Inputs: HARMONIC-RG-DISTILLATION.md, CB3A-WEIGHTED-TOPOLOGY.md, the independent Neon-IV review packet. First event-triggered distillation round. No weak-coupling physical RG entry, spatial ascent, continuum mass gap, independent external model invocation, or Lean replay. Prior main and parallel work preserved.

## 1. ETD trigger and source provenance

Concrete blocked task: turn the original isotropic four-dimensional Wilson action into an actual center-activity ledger, rather than postulating a small coarse beta. The first trigger is exact local integration; the second is its high-beta rank obstruction.

Public sources consulted in this round:
- NIST DLMF 10.21.15, https://dlmf.nist.gov/10.21.E15 (Bessel zero product).
- One-link integration and complete families: https://computoergosum.com/en/principia/papers/index.html (2026 note, finite lattice Bakry–Emery improvement only; the complete-family construction is not claimed new here). The standard one-link Haar integral and Bessel coefficients are classical. We independently give a periodic selection rule and prove a different center-topology bound, not a physical transfer implication from diffusion.
- OpenAI family 079 (coherent Gram current, determinant cancellation) and 215 (exact regulator matching, marked winding records), pinned in HARMONIC-RG. Reuse our own J4 Bessel product and CB-3A. OpenAI public proof methods, not private model traces.
- Anthropic Aug 10 2026 https://www.anthropic.com/research/riemann-zeta (indefinite quadratic form, rank from moment data, and source-level methodology). This motivates the Gram-rank moment obstruction below; the number-theoretic theorem is not applied to gauge fields.
- Anthropic Sep 4 2026 https://www.anthropic.com/research/formalizing-fermats-last-theorem (separate declarations/proofs and a searchable theorem DAG); Nov 17 2026 https://www.anthropic.com/research/claude-black-hole-physics (public report of borrowing an OpenAI sphere-packing proof mechanism for modular bootstrap). Methodology only. No access to unreleased models or private reasoning.
- Tomboulis arXiv:hep-lat/0409019 and 0707.2179 for context. Do not use approximate decimation as an exact relative twist-preserving RG theorem or evade Ito–Seiler's U(1) objection.

## 2. STAR1: actual first-layer Wilson decimation, all temporal twists and m retained

Let each period N_i be even >=2, and write the parities of a site as (a,b,c,d)=(x0,x1,x2,x3) mod2. Select the positive links of direction:
  0: b=c=d
  1: c!=a and d=a
  2: b=a and d!=a
  3: c=a and b!=a.
For each direction its own coordinate is free. Checking the six plaquette orientations on the 16 parity sites gives exactly one selected edge in each plaquette. This is a finite exhaustive proof (the script explicitly enumerates); parity lifts to all even periods, including period 2 with independent positive links. Every selected edge is in six plaquettes. Thus exactly 1/4 of the 4V links are selected and their six-face stars partition all 6V faces. Their Haar integrals factor conditionally on every retained link. This is an exact one-quarter-link decimation on the original cell complex; it is not a spacing-doubling RG map.

Write retained links as (-1)^sigma q, with any measurable SU2 lift q of SO3. Keep three original temporal twist bits and m23. In a star e, cyclically write each face half-trace as the Euclidean inner product U_e dot v_i, i=1,...,6, where v_i in S3 is the product (or inverse product) of the other three retained unit quaternions. The center factor s_i includes their link bits and the actual face twist. No selected link is in another selected star. Haar integration gives, with normalized Haar,
  I_e(s)=int exp(beta U dot sum_i s_i v_i) dU
        = Z4(beta |sum_i s_i v_i|), Z4(r)=2I1(r)/r, Z4(0)=1.
The decimated log weight is the sum R_e(s)=log I_e(s); common Wilson additive constants unchanged. It gives EXACTLY the original partition functions for each k,m, not independently normalized partition functions.

Let G_ij=v_i dot v_j. Then |sum_i s_i v_i|²=6+2 sum_(i<j)G_ij s_i s_j. R_e(-s)=R_e(s), so its Walsh coefficients vanish for odd-cardinality subsets A. Assign each nonempty even A its original star-face binary filling F_A. Its boundary cancels the erased central edge, and all other erased edges are absent from the star. Thus these terms have precisely the character/filling form of CB-3A with retained ordinary center bits, unchanged temporal/spatial twist columns, and no new unmarked scalar. Empty coefficients are independent of ALL these bits. A coefficient's magnitude may depend on the actual retained q. Keep each star's terms separately; if some characters coincide globally, retaining separately is a valid positive activity envelope.

## 3. STAR2: marked Bessel–Walsh bound and actual improved strong-coupling certificate

Use Bessel positive zero product
 Z4(r)=prod_(nu>=1)(1+r²/j_(1,nu)²), sum 1/j_(1,nu)²=1/8.
The last follows from Z4(r)=1+r²/8+O(r⁴). Consequently
 R_e(s)=C_e+sum_nu log(1+B_nu(s)),
 B_nu(s)= [2 beta²/(j_nu²+6 beta²)] sum_(i<j) G_ij s_i s_j.
Define weighted Walsh algebra norm ||f||_w=sum_A |fhat(A)| exp(w|A|), w=alpha+kappa>0. Multiplication is XOR convolution, |A xor B|<=|A|+|B|, hence submultiplicative. Define marked seminorm ||f||_(w,i) with only A containing i. In a product, if final XOR contains i, at least one factor contains i; the marked norm satisfies the corresponding product-rule inequality (sum over marked factors).

Let S_G=sum_(i<j)|G_ij|, g_i=sum_(j!=i)|G_ij|,
 r_nu=||B_nu||_w=2 beta² exp(2w) S_G/(j_nu²+6 beta²),
 r_(nu,i)=2 beta² exp(2w) g_i/(j_nu²+6 beta²).
Uniform total r_nu <=rho=beta² exp(2w) S_G/4 and sum_nu r_nu<=rho. If rho<1, all log series converge absolutely in the finite Walsh algebra, also summably over nu. The marked product bound gives
 ||log(1+B_nu)||_(w,i) <= sum_(k>=1) [k r_(nu,i) r_nu^(k-1)]/k
                           = r_(nu,i)/(1-r_nu).
Therefore
 sum_(A contains i) |Rhat_e(A)| exp(w|A|)
 <= beta² exp(2w) g_i/[4(1-rho)].                    (STAR2.1)
No replacement of q by a random independent staple model. Haar positivity and evenness are exact, coefficient signs arbitrary.

For every effective interaction r, p_r=1-exp(-2|a_r(q)|)<=2|a_r(q)|. Use S_G<=15, g_i<=5, x=beta² exp(2w). For any original face p, sum of weighted activities with F_r containing p is <= (5/2)x/[1-(15/4)x]. Each original edge meets six faces, so
 sup_e sum_(r:e touches F_r) p_r exp(w|F_r|)
 <= L=15x/[1-(15/4)x].                              (STAR2.2)
Require (15/4)x<1 and L<=alpha/4. This is exactly the edge-incidence gate of CB-3A. Stack-root sum is bounded more sharply by (N0*N1)L/6, charging roots to one stack face, rather than to an edge. Conditional q budgets hold for every q, so no bad-q allowance needed here. The actual Wilson balance obeys
 0<=b<= (N0*N1 L/6) exp(-kappa N2 N3).                (STAR2.3)
No density approximation or twist-relative error is incurred by the link integration. The old CB-3A nonbacktracking pure-plaquette threshold and this new bound are sufficient estimates, not physical critical couplings.

Actual 4^3 x 8 example: N=(8,4,4,4), beta=18/625=.0288, alpha=2/5, kappa=5/8, w=41/40. Positive exponential Taylor series + geometric tail certify exp(2w)<39/5. With rational x=(39/5)beta²,
 L<=0.09945742861040856 < 1/10, root<=0.5304396192555123.
Divide root by a rational lower bound for exp(10) to get
 b<2.408192145743947e-5 < 1/40000
 p=b/(1+b)<2.408134153246410e-5.
The accepted comparison is exact rational; displayed decimals rounded. This improves the previously certified point beta=.0049 on the same box, roughly 5.88 times, but remains strong coupling. It certifies single neutral spatial twist imbalance, not all original-time sectors or interacting neutral thermal purity. The proof has not been independently reviewed or Lean-checked.

## 4. STAR3: rank-moment obstruction forces large local oscillation at high beta

This is the hard second trigger. One cannot make the isolated six-staple star ledger small just by trying to align better quaternion axes or exploit noncommutation of the six staples.

For any six unit vectors in R4, G is PSD, tr G=6, rank G<=4, so tr G²>=36/4=9 by Cauchy-Schwarz on eigenvalues. For independent uniform s on the six-bit cube, X=|sum s_i v_i|² has mean 6 and
 Var X=4 sum_(i<j)G_ij²=2(tr G²-6)>=6.
A random variable of range D has variance <=D²/4, so max X-min X>=2 sqrt(6). Also 0<=X<=36. These independent sign choices really are available locally at fixed q and k,m on the actual decimated even torus: choose the distinct retained side-link at the tail of e for each of the six +/- transverse staple paths. Each occurs in exactly one face of this star; they can be independently center flipped. Even for period 2 the positive directed bonds are independent. Other stars may of course change, so this is a LOCAL oscillation obstruction, not a global lower bound on the sum of star actions.

Write A(r)=I2(r)/I1(r). The elementary Riccati comparison A(r)>=r/(r+4) for r>0 follows from A'=1-A²-3A/r: A=r/4+O(r³) near 0 exceeds r/(r+4), and at a first equality the derivative difference is 5r/(r+4)²>0. Hence
 d/dX log Z4(beta sqrt(X))=beta A(beta sqrt(X))/(2 sqrt(X))
 >= beta²/[2(6 beta+4)]
 on [0,36], using continuity at 0. Thus the local full sign oscillation satisfies the rigorous uniform lower bound
 Omega_e(q)=max_s R_e(s)-min_s R_e(s)
 >= sqrt(6) beta²/(6 beta+4).                         (STAR3.1)
This grows linearly as beta->infty for EVERY retained staple geometry, not just flat aligned configurations. Even the most incoherent six unit quaternions cannot have all Gram overlaps zero. The number-theoretic source motivated using rank and moments, but the proof is elementary and self-contained.

As there are 31 nonempty even Walsh characters, max |Rhat_e(A)|>=Omega_e/62. For sufficiently large beta at least one uncombined star interaction has p_r>=1/2 and |F_r|>=2. Its contribution alone violates the absolute per-star CB-3A edge gate for any alpha>0,kappa>=0: (1/2)e^(2alpha)>alpha/4. This is a no-go for applying the uncombined STAR2/oscillation ledger uniformly at weak coupling; not a no-go for other decompositions, exact cross-star cancellations, joint block integration, or Yang–Mills mass generation. The same rank obstruction has an Abelian analogue; it is not by itself the wanted non-Abelian source of contraction.

Flat aligned diagnostic: as beta->infty, R_e/beta -> |sum s_i|. Its Walsh coefficients for any subset of cardinality 0,2,4,6 are respectively 15/8,3/8,-1/8,3/8, checked by exact enumeration. Integrating one quarter of the links does not just generate a smaller pure plaquette coupling; higher even interactions can be leading order. This is a direct example of why one effective beta is inadequate.

## 5. CB-3B: strong-pivot contraction, a genuine generalization of the positive detector gate

The rank obstruction motivates an exact way to allow some large interactions without charging them as weak activities. This is a new algebraic/probability adapter, not yet a proof that the actual weak-coupling effective action has a useful such decomposition.

In the general CB-3A action, let row r have binary filling F_r, row D_r in ordinary/temporal bits x, twist t_r, and amplitude a_r(q). Choose a strong set S with no amplitude bound. Choose an equal-size set I of ordinary center-link columns to eliminate such that D_(S,I) is invertible over F2. Define for r not in S the unique coefficients c_rs with
 D_(r,I)=sum_(s in S)c_rs D_(s,I).
Replace the residual filling by
 Ftilde_r=F_r + sum_s c_rs F_s  (mod2),
 and Dtilde_r,tildet_r similarly. All pivot columns vanish in Dtilde. Ftilde may grow or become disconnected; its full support area and shared-edge adjacency are paid. A selection depending measurably only on q is permitted if bounds are conditional on q in the original common measure. Never select based on unretained sampled bits and then assume independent activities.

Detector implication (CB-3B.1): for ANY original active set B, if Det(B), then the projected residual active set B\S detects the twist with rows Dtilde,tildet. Proof: a detector is a binary sum of active rows with ordinary/temporal total zero and twist total one. Its restriction to I forces the coefficients of the strong rows to equal the XOR of c_r over its residual subset (zeros for inactive strong rows). The projected residual sum therefore has zero Dtilde and twist one. No strong-only witness is possible. If every strong row is active, the implication is an equivalence; otherwise this is a conservative relaxation. Thus under the ACTUAL original law, joint active inclusion bounds for the residual terms still hold, with no p_s factors or smallness assumption on a_s. Apply the entire CB-3A rooted connected filling proof to the projected residual Ftilde_r, discarding projected trivial characters if desired. The resulting weighted activity budget only charges p_r (r not in S) and |Ftilde_r|, not p_s. Strong pivot rows cannot conceal a pure twist term with no ordinary pivot.

Exact conditional integration gives another useful view. Fix q and nonpivot bits. Change variables y_s=D_s x+m t_s for s in S; invertible pivot block is a bijection of the uniform pivot bits. Strong weights become independent exp(a_s (-1)^y_s). Expand each residual factor via cosh a_r [1+tanh a_r (-1)^parity]. Integrating the pivot bits gives a COMMON scalar prod_(all r) cosh a_r, times
 sum_(Y subset residual) prod_(r in Y) tanh a_r *
   prod_(s in S with XOR_(r in Y)c_rs=1) tanh a_s *
   (-1)^[ (sum_Y Dtilde_r) x_nonpivot + m sum_Y tildet_r ].
This retains all correlations from eliminated strong bits, with their exact signed factors. It is NOT a claim that taking a log immediately yields a local positive independent action. Detector gate above does not need such a claim. The filling projection is a discrete Schur/pivot elimination preserving the topological obstruction, akin to our existing exact elimination methods.

Controls: exact 2x2 binary torus with three strong plaquette rows and one weak row. Strong pivots can have arbitrary signed amplitudes. The residual projected filling is the full plane, row zero and twist one; exact b=prod_i tanh a_i. At tanh coefficients (999/1000,-99/100,98/100,1/10000), b=-4846149/50000000000, abs(b)<1/10000. Sign is not Wilson reflection positivity in this artificial model. In actual 2^4 geometry, rank delta_1=45=3V-3, 16 strong pivots selected one per Haar-erasure star, 80 residual pair fillings rank 29, twist still detected. In general on a four-torus rank delta_1=4V-(V-1+4)=3V-3; at most this many independent strong rows can be removed by ordinary center pivots. All high bare beta plaquette couplings cannot be made weak by this operation alone. Need actual non-Abelian joint block integration/relative cancellation to make the residual cycle amplitudes small, and keep their filling support localized. No new weak-coupling input proved.

## 6. Next attack: not another uniform single-star bound

We have a genuine actual Wilson step, a quantitative strong-coupling improvement, and a new rank obstruction that invalidates optimizing the raw star ledger as a weak-coupling proof. CB-3B gives a way to remove large pivotable terms exactly, so the next target is the actual residual connected block cycle activity and its relative winding ledger. Need a joint block integration with external links, common temporal/spatial twist labels, and actual large-field probability; use RG-DW marked relative determinant where its hypotheses are verified. Try to combine ROT-04 fourth commutator variation and paired-seam/tube conditioning to bound residual cycles after exact elimination, not the uncombined local oscillation. Center-even terms arbitrary; twist-dependent scalars always retained. No assumption of independent q, no physical mass inserted as Gaussian regulator, no U(1) group-blind weak-to-strong inference. Even if single projected balance is proved, neutral dynamics, charged trace or local-vacuum matching, and spatial extension remain.

## 7. Actual checks

Local Python scripts /mnt/data/etd_rg/checks.py and /mnt/data/etd_rg/pivot_checks.py executed successfully without optimization. First: complete families in four even geometries, 5,088 signed plaquette/staple checks, 96 radial integral comparisons (max log error 1.78e-15), marked Walsh checks on all actual stars, 256 exact rational Gram/variance/range tests, exact flat coefficients and rational gate at beta=.0288. Second: 16,384 exact detector implications/equivalences on random binary arrays; 2,048 exact conditional pivot partition sums; 2x2 and 2^4 cell-complex checks. Floating checks are diagnostics, not the proof; rational gates exact. These checks are not interacting Monte Carlo, actual physical RG entry, or continuum proof. Proposed independent review via Fable/Codex/Neon handoff; no external sessions invoked.

### Subsequent integration review, 2026-12-06

The [event RG packet](event-rg-20261206/README.md) independently reviewed
STAR1--STAR3 and the strong-pivot witness adapter and actually replayed both
published scripts. The finite rational beta=18/625 gate and the raw-star
rank obstruction passed with their stated scope. Its
[pivot/local-bad corollary](event-rg-20261206/PIVOT-LOCAL-BAD-COROLLARY.md)
allows paid local failures after elimination, on the original common law;
the full projected fillings and actual joint bad prices remain required.
This review does not supply the open weak-coupling residual RG input.
