# ETD-05 / CB-Z2: parity-aware closed-surface count, sharp rank-law envelope, and the dense topological-label adapter

2026-12-06. Additive research draft on a6ec423b41fb4b1f3dc5b55894e440a82087dfbe, incorporating the user-supplied new Neon report and the reviewed CB4 Haar witness gate. The name CB-Z2 avoids collision with our already established CB-3B strong-pivot theorem (Neon reused that number for a ceiling claim). No new independent model session, Lean replay, production Wilson simulation, physical RG entry, or mass-gap claim.

## 0. ETD ticket and source scope

Gate: improve the unsigned detector estimate, determine the limits of background-independent comparison, and identify a rigorous signed mechanism at dense activity. Neon proposed parity-aware surface enumeration and a Z2 ceiling. During source audit the 2025 Duncan–Schweinhart theorem was found to require characteristic !=2: https://doi.org/10.1007/s00220-025-05322-5 , Theorem 8. A targeted search found exactly the missing characteristic-2 result:

Tejasvi Singh Tomar, Homological percolation in characteristic two: the Ising gauge case, https://hexagonmath.org/2611.00468v2 , PDF https://hexagonmath.org/pdf/2611.00468v2 (displayed manuscript version 8, 2026-11-28; landing record dates differ). Theorem A and Corollary B, page 2, and proof page 6 inspected in text and rendered pages. See also https://doi.org/10.5281/zenodo.24644636 (listed by author; DOI retrieval not successful in this session). The paper extends homological percolation to q=2^r and F2 on equal-sided 2i-tori using electric-flux transfer positivity, rather than the unavailable characteristic-2 irreducibility. It is a recent preprint with mixed human/AI-generated text, NOT an independently re-proved theorem in this project. The asymptotic self-dual statements below explicitly depend on its Theorem A or Corollary B. The finite comparison, surface counting and finite error budgets are derived here independently. We do not import the theorem for Bernoulli q=1, unequal aspect ratios, or interacting SU2 without the comparison proved below.

Other method cards reused: CB3A-WEIGHTED-TOPOLOGY, CB4-AFFINE-BLOCK-PAIR, verified CB4 Haar witness bounds in event-rg-20261206/LATE-CB4-WITNESS-REVIEW.md, SLAB-FRAME-ETD04, HARMONIC-RG, and the original center expansion. This round is a concrete example of ETD resolving a specific external theorem hypothesis.

## 1. Neon CB-3.1: correct conditional domination

Fix q (all SO3 lifts), write p_r=1-exp(-2|a_r(q)|), z_r sign bits, D ordinary/temporal columns, t magnetic column, C=[D,t]. Joint common-law active set conditional on q has mass proportional to

  w_p(B) 2^(-rank C_B) 1_{z_B in im C_B},
  w_p(B)=prod_(r in B) p_r prod_(r notin B)(1-p_r).

This follows directly from the binary integral with all allowed twist bits averaged. Conditional on q, the factor f(B)=2^(-rank C_B)1_compatible is decreasing in B (probability that a uniform binary variable satisfies all chosen equations). Neon's subset summation proof is valid, giving Pr(S subset B|q)<=prod_(r in S)p_r. Alternatively condition on the actual original bits; the active decisions are independent with probabilities either p_r or zero. Keep actual q marginal. The signs of arbitrary real coefficients do not obstruct this finite statement.

For a general center-blind q background the bound is on |b|, NOT automatically b>=0. The latter was proved for the original Wilson reoriented positive transfer; arbitrary center-blind additions need not preserve that property. §3.3 gives a concrete limiting negative example.

## 2. CB-Z2.1: full parity-aware surface count, including periodic cells

Fix a finite cubical 4-torus, every period >=2, with independent positive-direction links even at period 2. A face has four distinct edges, and each edge is incident on at most six distinct faces. Let N_r(A) count edge-connected closed mod2 face supports of size A containing root face r. Starting at r, process discovered but unprocessed edges in a fixed deterministic total order. At each such edge choose precisely the not-yet-discovered faces of the target surface incident on it, then mark the edge processed and append edges of new faces. To encode a target support, each step has at least one already discovered face. If the discovered incidence is odd, at most five available faces remain and one must choose an odd subset; if even, at least two are known, at most four remain and one must choose an even subset. Weight a choice introducing j new faces by x^j. The sum of possible branch weights is bounded by

  f_odd=5x+10x^3+x^5,
  f_even=1+6x²+x^4,
  M=max(f_odd,f_even).

An accepted closed support with A faces has at most 2A edges because each edge has even positive incidence at least two and total incidence is 4A. The traversal visits all faces by connectedness, introduces exactly A-1 new ones and is injectively decodable from its choices. To make the variable stopping depth rigorous, for this A truncate the exploration tree at depth 2A and pad a completed branch with one weight-one dummy child up to that depth. Because M>=1, the sum of weights at depth 2A is <=M^(2A); acceptance paths are a subset. Ignoring impossible choices at already processed edges can only enlarge this tree. Thus

  N_r(A) <= x^(1-A) M^(2A).

At x=6/25=.24, M=1.34891776, M²/x=7.581579680180907<759/100. The strict comparison is rational. Thus Neon's .24*7.59^A bound is valid, with the above explicit padding/periodic proof. It counts closed supports, not arbitrary covering patches or Wilson loop polymers; retain the mixed-filling CB3A budget for those.

Detector witness has a connected closed component with odd 23 pairing; each component is closed even though it need not separately annihilate temporal twists. The component hits the fixed twist stack (N0*N1 possible roots) and has area >=A0=N2*N3. For p=1-exp(-2 beta_eff), 7.59 p<1,

  |b|<=Pr(Det)<= (6/25) N0 N1 (7.59 p)^A0/(1-7.59 p).
  beta_eff < -.5 log(1-1/7.59)=.07063912144656... is sufficient.

This holds for arbitrary bit-independent q background with amplitude envelope beta_eff, all original averaged twists, and no independent plaquette approximation. It is a sufficient constant, not a sharp threshold or actual RG input.

### 2.1 Combine with the previously reviewed original-Wilson Haar witness bound

On even periodic tori STAR1 eliminates exactly one link per face; every closed witness contains an even k=2,4,6 faces at each used star. Condition on retained links and all twists. The reviewed CB4 half-Haar moments give specified k-face joint inclusion <=

  p2=.5 beta² exp(4 beta+beta²/3),
  p4=beta^4 exp(2 beta+2 beta²/3),
  p6=(5/2) beta^6 exp(beta²).

One specified subset per distinct star factors conditionally and then the same envelope survives averaging. Therefore for any closed witness C,
 Pr(C subset B) <= pbar^|C|,
 pbar=max(p2^(1/2),p4^(1/4),p6^(1/6)).
Unlike a general polymer tree count, CB-Z2.1 counts the actual closed support, so use 7.59 pbar in the displayed bound. This is a useful combination of Neon's geometric count with our prior exact Haar star integral; do not apply it to arbitrary face subsets of odd cardinality at a star.

Exact rational finite certificate on ordinary 4^3 x 8, beta=49/1000, pbar<=7 beta/6 via rational Taylor enclosures of the three exponentials. Put r=(759/100)(7/6)beta. Then
  b <= 32*(6/25)*r^16/(1-r)
    < 2.141009321831e-5 < 1/40000,
  p_2^n=b/(1+b) < 2.140963483603e-5.
This advances the prior certified beta=.0308 point by ~1.59 times on the same geometry. Strong coupling only, single projected spatial twist only; no neutral thermal or full seven-sector spectral certificate.

## 3. CB-Z2.2: exact finite rank-law envelope (not independent Bernoulli)

For a fixed real amplitude vector J_r=|a_r(q)|, define the unfrustrated augmented-rank probability

  mu^0_{p,C}(B) proportional to w_p(B) 2^(-rank C_B).

Because row rank is submodular, the weight is log-supermodular, so the finite FKG inequality applies. The actual conditional law is this reference conditioned on the DECREASING compatibility event z_B in im C_B. For any increasing event E, FKG of E and the negative of the compatibility indicator gives

  Pr_actual(E|q) <= mu^0_{p(q),C}(E).

For p(q)<=p* componentwise, the likelihood ratio mu^0_{p*,C}/mu^0_{p(q),C} is increasing (product of per-row odds ratios), so the same FKG comparison gives <=mu^0_{p*,C}(E). Zero probabilities follow by limits. The detector D={t_B notin im D_B} is increasing. In the unfrustrated z=0 model every compatible forced label is m=0, hence the exact center-expansion identity gives

  mu^0_{p*,C}(D) = b_Z2^n(J*),

where b_Z2^n is the actual pure binary gauge imbalance with the SAME temporal and single magnetic twist averaging, uniform J* if p*=1-exp(-2J*). Inhomogeneous amplitudes also work. Consequently the finite theorem is

  |b_SU2| <= E_actual_q mu^0_{p(q),C}(D) <= b_Z2^n(J*).   (Z2.2)

This strengthens the Bernoulli union bound, keeps all rank constraints, does not assert FKG for the frustrated actual measure, and uses the actual q marginal. It applies with arbitrary common center-blind background and plaquette amplitudes <=J*, even before a continuum limit. For general filling interactions the same finite rank-law comparison holds with their incidence rows, but the homogeneous nearest-neighbor Z2 threshold theorem is not that mixed-action model.

For ordinary pure Z2 plaquettes, rank C_B=rank(delta1)_B+d_B where 0<=d_B<=4 (three temporal and one magnetic columns). Thus its law differs from the standard q=2 plaquette random-cluster law by the factor 2^-d_B between 1/16 and 1, followed by normalization. Both directions of probability transfer have a factor at most 16. Equivalently use the original finite twist sums. This pays the neutral projection rather than silently substituting the ordinary ensemble.

### 3.1 Conditional asymptotic sharpening to the self-dual threshold

Using the recent Tomar v8 preprint, Theorem A / Corollary B, as explicitly scoped external input on equal-sided growing tori, p_sd=sqrt(2)/(1+sqrt(2)), J_sd=.5 log(1+sqrt(2))=.4406867935... . Below it standard q=2 F2 homology is trivial with probability ->1, so the bounded tilt implies mu^0_C(Det)->0. Above it standard homology is full with probability ->1, so Det holds with probability ->1 under the bounded tilt. Alternatively all 15 nonzero allowed k,m twist ratios tend to 1 below or 0 above by Corollary B, giving the same limits for b_Z2^n.

Therefore, *conditional on that external result*, for EVERY family of common bit-independent SO3 backgrounds with only plaquette amplitudes bounded above by J*<J_sd, |b|->0 uniformly in the background on equal-sided tori. No explicit finite-size rate, no actual SU2 flow into that window, no extrapolation to asymmetric chimney boxes, and no physical gap. This is much stronger than our sufficient .0706 count but qualitatively different: a thermodynamic comparison via a recent external theorem rather than an explicit small finite-box threshold.

### 3.2 Independent conservative high-side obstruction if the preprint is not used

In mu^0_C the one-face conditional inclusion probability is >=p/(p+2(1-p))=tanh J, since a rank increment is 0 or 1. Thus conditional joint inactive probabilities <=(1-tanh J)^k by successive conditioning. Nondetection is equivalent to existence of a closed inactive dual 2-chain in the t23+temporal affine class (CB-0 complement lemma); one component has odd 01 homology, area >=N0*N1. Apply parity-aware count on the dual complex with N2*N3 roots on a fixed dual stack. Whenever 7.59(1-tanh J)<1,

  1-b_Z2^n <= (6/25) N2 N3 [7.59(1-tanh J)]^(N0 N1)
                      /[1-7.59(1-tanh J)].
This gives an independent explicit high-side result for J>1.32591626055... on comparable growing boxes, not the exact self-dual critical point.

### 3.3 Correct Neon's ceiling argument and prove the exact worst-background envelope

Flat adjoint plaquettes alone do NOT select the trivial SO3 global bundle/holonomy class. A single twist eater has all SO3 plaquettes identity and nontrivial lift sign class. Thus the limit beta_A->infty of a local adjoint plaquette action cannot simply be identified with the unfrustrated pure Z2 partition function; relative weights among flat backgrounds must be paid. This is the same flat-topology obstruction already encountered in H3.

However the arbitrary-common-background theorem admits backgrounds concentrating near a fixed flat lift geometry. On every finite lattice take q near the trivial lift (or its SO3 gauge orbit, with a gauge-invariant concentration weight); then all |h_p|->1 and z is trivial modulo edge signs. Conditional b(q)->b_Z2^n(beta). Because the finite conditional partition functions are continuous in a local choice of lifts (and invariant under lift changes), positive center-independent background densities concentrating there approach this value. Likewise concentrate near a single m23 twist eater: |h_p|->1 and z equals t modulo coboundary; the twist labels interchange and b(q)->-b_Z2^n(beta). Concentration may depend on the finite geometry; the claim is uniform over all permitted backgrounds, not a claim about one fixed local adjoint potential. Gauge-invariant concentration can be defined near the relevant compact gauge orbit; no measure-zero background is assumed to be a Haar density.

It follows at each finite geometry that the supremum of |b| over such arbitrary common backgrounds at fixed fundamental beta is exactly b_Z2^n(beta) (supremum, not necessarily attained by a finite smooth action). This both repairs the sign issue and proves optimality of (Z2.2). The exact .44068679 asymptotic ceiling for this broad class then follows conditional on Tomar; independently the explicit high-side bound above already rules out arbitrary large uniform thresholds. Do NOT confuse this with the actual center-even local RG background of SU2 or a physical phase transition at its bare beta.

## 4. CB-Z2.3: dense-side topological label recovery with all six twists retained

This is a second, complementary bridge, not another attempt to make unsigned detection small above the Z2 threshold. Form the actual common Wilson law with ALL SIX binary temporal and spatial twists tau uniformly averaged, only for this auxiliary construction. Retain q and its actual full common marginal. The original law (three temporal and m23 averaged, other two spatial twists zero) is recovered by conditioning tau on the four-dimensional coordinate subspace H=<01,02,03,23>. No independent per-sector normalizations.

On the good set G of q for which the sign cochain z is closed, write z=delta sigma0+zeta(q), using a fixed basis of the six cohomology classes. The class zeta(q) is lift invariant. A sufficiently admissible geometric interpolation may identify it with w2; closedness alone is enough for the following discrete identity. The conditional partition with twist tau is EXACTLY
  Z_q(tau)=Z^+_{J(q)}(tau+zeta(q)), J_p(q)=beta|h_p|,
where Z^+ is the unfrustrated inhomogeneous binary gauge partition. This follows by a common center sign change sigma->sigma+sigma0. On G, the conditional full q weight sum_tau Z_q(tau) has no explicit sign-class offset, but J(q) and q measure remain correlated with zeta. No class equipartition is asserted.

With the ordinary (no averaged twists) unfrustrated q=2 rank law mu_delta,p(q), the exact ratio
  r_tau(q)=Z^+_q(tau)/Z^+_q(0)=mu_delta,p(q)(tau_B in im delta_B)
is the probability that tau annihilates all active closed cycles; it is decreasing in every p. If p(q)>=p_- uniformly, each r_tau(q)<=r_tau(p_-) for tau!=0. More robustly set a lower envelope p_- on a q-dependent retained set of good faces, zero on others, and compare to the corresponding inhomogeneous ordinary rank law. Its full-homology event S yields r_tau<=1-mu(S). These are rigorous finite comparisons, not an assertion that S is typical for the actual good-face set.

Let R(q)=sum_(tau!=0) r_tau(q). Conditional under the full common actual law,
  Pr(tau!=zeta(q)|q)=R(q)/(1+R(q)).
Define zeta arbitrarily on G^c. Hence in the common joint law the expected probability of mismatch is bounded by
  epsilon = Pr_full(G^c)+E_full[1_G R/(1+R)].
This controls the TV difference of (q,tau) and (q,zeta(q)) by a direct coupling, with all actual background normalization retained. For uniform lower J_->J_sd on G, on equal-sided tori Tomar implies max_tau!=0 r_tau(J_-)->0, whence epsilon<=Pr_full(G^c)+63 max r_tau(J_-). This external implication is optional; use any finite r_tau upper certificates or a local-good-face comparison instead.

Recover original H-conditioned imbalance b=E_full[(-1)^tau23 | tau in H]. Put c=Pr_full(zeta in H)>0, a=Pr_full(tau in H)>0, and b_geom=E_full[(-1)^zeta23|zeta in H]. On the same coupling, |a-c|<=epsilon; if a,c>0,
  |b-b_geom| <= 2 epsilon/max(a,c).
Proof: compare the two unnormalized signed numerators. Their difference is <=2P(mismatch and both membership events)+P(membership XOR). The difference of denominators costs at most P(membership XOR). Divide by the larger denominator using |conditional signed mean|<=1. This pays the exact conditioning cost; if c tiny, the estimate may be useless. The original H mass is never replaced by independent uniform magnetic weights. The estimator b_geom requires actual signed SO3 topological weight balance, not just a local unsigned detector rate.

This gives two honest endpoints: dilute-rank comparison below the Z2 threshold, and dense-label recovery above it, leaving the truly non-Abelian input as geometric class balance, relative seam/slab frame costs, or the real RG crossing. Do not assert that all quantum fine plaquette deficits are small, or that G or the lower amplitude envelope has high probability at physical refinement. Need large-field/monopole exceptions and conditional joint geometry under the ACTUAL law. In particular unsigned detection saturation is not itself a proof of b small. This is a useful complement to SF5: exploit the exact label reduction when valid, and attack the source-weighted frame/tube estimate on the remaining geometry. The recent external paper's proof uses FKG in its unfrustrated model; actual sign/annealed Wilson law need not be FKG. No transfer of its sharp-threshold argument to SU2 without new comparison.

## 5. Verification, next gate and evidence

Executed locally: 64 finite arbitrary binary systems with 4 rows, every one of the 168 increasing events, 10,752 exact domination comparisons; 64 signed/unfrustrated detector partition identities; 1,024 exact cocycle-offset full twist shifts; 995 randomly constructed closed connected components on three actual periodic four-dimensional cell complexes, deterministic queue encode/decode and incidence/closure checks; exact rational count and Haar certificate above. The 995 geometry cases are checks, not exhaustive enumeration of all 4D surfaces; the proof is the weighted padded tree argument. Code/log attached in chat and script to be committed. No numerical Monte Carlo or empirical statement at beta~2.2, no full Lean or external preprint proof verification.

Next gate: P1-CLASS-FRAME / ETD-06. On actual matched physical-scale Wilson laws, control the bad-q probability and topology conditional mass in CB-Z2.3, or exploit SF1–SF5 and CB1 to bound signed class imbalance. For the low-activity route extract all center-sensitive interactions and prove the actual relative RG entry; the Z2 ceiling is optimal only for background-independent pure-plaquette comparison, not for arbitrary mixed RG actions or sign-sensitive estimates. Use relative log-det/winding ledgers, CB4 affine blocks, and good-frame/holonomy probability; all physical neutral/charged trace, spatial extension and continuum matching remain open. No model dispatch implied by the GitHub handoff.
