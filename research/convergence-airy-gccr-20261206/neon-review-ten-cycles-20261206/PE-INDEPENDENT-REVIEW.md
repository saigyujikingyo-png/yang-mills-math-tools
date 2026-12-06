# Scoped independent review of PE1, PE2 and PE3

Reviewer: neon_geometry_audit, a separate active subagent from the author.
Date: 2026-12-06. Baseline: c189657eb3f7e2cd2400d4bf42d21093aaf1bb56.
This review is not a new ETD cycle. It is an internal independent proof
review, not an external Fable session, Lean replay or upstream-source audit.

## Verdict

**PASS within the stated finite/conditional scope.** No mathematical defect
was found in the requested PE1 actual-reference/KL construction, PE3 global
one-half Lipschitz constant, or interval product certificate. PE2's exact
tail accounting, adapted-success adapter and elementary original-Wilson
incidence cap also pass the checks described below. The needed actual
thermal-law estimates remain OPEN; this review does not promote them.

Read in full:
- neon10-parity-work/PE1-COLLECTIVE-PARITY.md;
- neon10-parity-work/PE2-THERMAL-LOWER-TAIL.md;
- neon10-parity-work/PE3-ROBUST-PARITY.md;
- the baseline CONCURRENT-ETD08-LAYER-REVIEW.md, and ETD08 LF1/EB1--EB3
  passages, to check that the actual conditional product premise is the
  one retained by this packet.

## 1. PE1: the actual variables and correct KL direction

At fixed endpoints and static background the genuine LF1 extension is

  nu(deta,ds,du)=mu(deta) p_eta(s) nu(du|eta,s),
  p_eta(s)=product_j(1+s_j b_j)/2.

The skeleton mu already includes the product of integrated layer sums;
it is not the bare exterior law. PE1 uses this actual mu. With
B=product b_j and tau=product s_j, its proposed conditional density ratio
is 1/(1+tau B). Summing it separately over the two parity events gives
exactly 1/2 for each event and total mass one. It preserves p(s|tau),
mu and every actual interior law nu(du|eta,s).

The full reference-to-actual log-density therefore depends only on the
same skeleton and parity. Its conditional expectation is

  -(1/2)log(1+B)-(1/2)log(1-B) = -(1/2)log(1-B^2).

This verifies both the direction and the exact full-law KL in PE1.3.
Strict positivity of finite layer weights gives |b_j|<1, so the formulas
are pointwise finite; their outer expectation may be infinite as stated.
For any other conditionally parity-fair q, disintegration over parity
gives C_M+D(q||p*) exactly. Thus the uniqueness claim is correct within
that conditional problem. PE1 explicitly does NOT claim optimality among
references allowed to alter the skeleton or exploit cancellation between
opposite skeleton biases.

The comparison with the cheapest layer follows because product b_j^2
is no greater than each b_i^2. The equal-bias example and the strictness
conditions are correct. On pushing allocations to canonical parity, only
data processing (an upper bound on KL) is justified. The paper uses that
inequality, consistently with the baseline LF1 gauge map; it does not
move a seam for free at an already frozen skeleton.

## 2. PE2: rare almost-deterministic skeletons remain fully priced

The identity C(A)=integral_A^infinity [2(e^t-1)]^-1 dt gives PE2.1 by
Tonelli, including A=0 and A=infinity as extended values. A lower-tail
power bound integrates to PE2.2. The two-atom countercontrol correctly
shows that a positive average A cannot control this logarithmic singularity.

For adapted indicators, conditional success probability at least p
indeed yields the conditional Laplace factor 1-p(1-e^-t). Iterating keeps
the original law and does not require independence of the skeleton
coordinates. The resulting Chernoff bounds, including e^-pM/8 at the
half-mean threshold, are valid. The bad-event entropy term is retained;
the sharper positive-part replacement is also valid if B0 is below the
chosen good-event bound. Marginal success probabilities alone do not
supply the adapted hypothesis, as their common-Bernoulli counterexample
correctly records.

For the original LF1 cylinder, flipping all endpoint direction-3 links
of one layer changes one terminal (2,3) plaquette per transverse (0,1)
site. Spatial endpoint plaquettes contain zero or two flipped links and
are unchanged. Thus exactly N0*N1 temporal faces change, and each Wilson
face changes its action by at most 2*beta. The bound |F_j|<=2*beta*N0*N1
follows under the unchanged same-condition interior integral. This is an
analytic incidence review; the author's 60-geometry enumeration was not
independently replayed. It cannot be transferred to a coarse action
without paying its additional interactions, a limitation already stated.

## 3. PE3: a dimension-free collective derivative budget

Put x_j=tanh^2(F_j/2) and P=product x_j. Differentiating gives

  |d_j C| = sqrt(x_j)(1-x_j) product_(k!=j) x_k / [2(1-P)].

For any ordering, sqrt(x_j) product_(k!=j)x_k <= product_(k<j)x_k.
Summing and telescoping gives sum |d_j C|<=1/2. No division by x_j is
used, so zero biases are harmless. C is smooth for every finite F; line
integration proves the global l-infinity one-half Lipschitz bound. The
large-positive common shift approaches equality, so the sharpness claim
is correct. This is a maximum-error price, not an error sum.

For a measurable subset selected using only the skeleton and its
comparison data, reweighting by 1/(1+tau_I B_I) balances its parity and
leaves the complementary product law independent of it. Total parity is
therefore fair while all actual conditional interior laws remain intact.
The same KL chain rule proves the displayed subset-reference equality.
The threshold-prefix optimization is valid: enlarge any candidate subset
with maximum residual t to all layers with residual at most t; the cost
cannot increase and the penalty remains t/2. Infinite uncertified prices
require omission or a paid fallback, as stated.

Finally C is nondecreasing in each |F_j|. The largest independent absolute
value on [Fhat_j-kappa_j,Fhat_j+kappa_j] is |Fhat_j|+kappa_j, so PE3.5 is
exactly the rectangle maximum, not merely a heuristic product bound.
Every extra finitely certified factor can only reduce it. A neutral factor
one is valid for an unbounded uncertified layer, but at least one finite
bound is needed for a finite nontrivial cost.

## 4. Independent exact controls actually run

I wrote and ran parity_independent_checks.py independently of the author's
checker. It uses standard-library Fraction arithmetic, not floating-point
logarithm evaluation or Monte Carlo:

- 780 sign/reference and derivative-budget cases, with positive, negative
  and zero biases and one through four layers;
- 22,220 checks retaining a nonconstant actual private interior law and
  its exact reference/actual likelihood ratio;
- 340 interval rectangles, verifying their product extrema exactly.

All passed. The log-KL identities were verified via their exact parity
likelihood factors and the proof above; no numerical transcendental value
is used as an acceptance test. Output: PE-INDEPENDENT-CHECKS.json.

## 5. Promotion boundary and relation to the geometry workstream

The finite probability adapters may be marked REVIEWED with this scoped
artifact. The true Wilson conditional success bound, refinement-uniform
interval data, thermal expectation and heat trace remain unproved.
Backgrounds stay separate unless a genuine common operator is built; the
thermal-row law remains pi_therm,m(dA) Q(A,dB). Gauge-orbit averaging is
still needed for a physical-space bad set when the reference selection is
not equivariant.

Equation (GQ6) in the geometry packet supplies a possible same-condition residual
price with an explicit mean anchor and a variance/gradient term. PE3 can
consume such a complete price if its hypotheses are actually paid. It
cannot consume a within-sector curvature bound alone: sector-dependent
normalization constants have zero gradient and can retain arbitrarily
large parity bias. The two workstreams agree on this unpaid input.
