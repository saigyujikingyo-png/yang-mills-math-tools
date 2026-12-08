# BT3 — Legal interacting blocks and occupation of finite message prices

Status: geometry and expectation consequence **PROVED-DRAFT**; exponential occupation **CONDITIONAL** on the inherited ETD11 joint corrected-face tail. This is occupation of transport-admissible messages, not occupation of signed phase reserve.

## Obstacle and targeted retrieval

The fields in BT2 are retained random Wilson functions, not independent parameters. Impagliazzo–Kabanets, *Constructive Proofs of Concentration Bounds*, 24 August 2010, Theorem 3.1 and its entire proof in section 3.1 (pp. 6–7), show how subset-success bounds imply a relative-entropy concentration tail without independence. The new return below constructs the required witnesses for genuinely interacting blocks and propagates them through the actual outer marginal.

## A deterministic incidence-legal family

On a periodic four-dimensional lattice, take N0,N1 even and at least four, N3 divisible by four and at least four, and N2 at least three. For every base x with x0,x1 even and x3=0 mod 4, pair the direction-2 links based at x and x+e3. All x2 are allowed. There are n=V/16 pairs.

Every Wilson plaquette has at most two marked links. Two marked links occur only in a direction-23 plaquette and belong to exactly the same pair: shifting x0 or x1 changes parity, and the selected direction-3 positions are the isolated runs (4j,4j+1). A plaquette in a plane not containing direction 2 has no marked link. Thus distinct blocks have disjoint sets of incident plaquettes. Each block has exactly eleven incident faces, one internal and ten external. Conditional on the unmarked links and all original discrete labels, the marked pairs are truly independent with the BT1 densities. No interaction has been removed. Restricting to a deterministic subset avoids any original source support; this costs only the corresponding block count.

The full retained marginal is still exp(S0(z)) product_i Z(theta_i(z)) times its original prior, source, and cap factors. It is not a product distribution of fields.

## Actual bad-field witnesses

For a block let a=beta sum_{j=1}^5 v_j be its first external field, in the quaternion frame of BT1. For the actual first link u,

    |a| >= a·u = beta [5-sum_{j=1}^5 d_{p_j}],
    d_p=1-W_p >=0.

Thus |a|<4 beta forces sum_j d_{p_j}>1, and one of the five actual corrected faces has deficit >1/5. The same applies to b. Write B_i for failure of |a_i|,|b_i|>=4 beta, and B=sum_i 1_{B_i}. Failure is measurable in the retained variables, so its probability after integrating the blocks is exactly its probability before integration.

If the actual mean-energy bound E d_p<=C_E/beta holds for each face, then

    P(B_i) <= min(1,10 C_E/beta),
    E B <= 10 n C_E/beta,
    P(B>=epsilon n) <= min(1,10 C_E/(epsilon beta)).

The last implication is already unconditional in any actual law satisfying that mean-energy input; it needs no tail, no independent boundary sampling, and no fixed good exterior. The previously proved ASR20 AT2 supplies an explicit C_E=C_*(beta,N,p0), with C_E=O(1) only along its stated fixed-physical-volume/logarithmic-coupling regime.

## Joint-tail upgrade

Assume exactly the inherited statement (JT): for each specified distinct face set S,

    P(d_p>=d for every p in S) <= p_beta(d)^|S|.

For a specified block set I, choose one of its at most ten witness faces per bad block. All chosen faces are distinct, by the incidence property. Therefore

    P(B_i for every i in I) <= q^|I|,
    q=min(1,10 p_beta(1/5)).

The outside fields can be arbitrarily correlated subject to this inequality. For t>=0, expanding the finite product gives

    E exp(t B)
      = E product_i [1+(exp(t)-1)1_{B_i}]
      <= [1+q(exp(t)-1)]^n.

For q<gamma<=1, optimize exponential Markov to obtain

    P(B>=gamma n) <= exp[-n D(gamma||q)],
    D(gamma||q)=gamma log(gamma/q)+(1-gamma)log[(1-gamma)/(1-q)].

This is also the source paper's subset-to-threshold mechanism. No unproved negative association is introduced.

## Actual consequence and source boundary

Outside the displayed bad event, at least (1-gamma)n actual domino messages satisfy the normalized minorization of BT2 with coefficient (8/9)^(3/2), and the exact nonlinear scalar remainder log R is at most (3/2)log(9/8) on each of those blocks. This is a real occupation theorem for a precisely stated local transport certificate. It does not show any block changes the target m, pays an outer boundary map, or contributes signed phase frustration.

The mean and joint-tail inputs here are for the actual merged Wilson law in which they were established. If an extra source/cap reweights that law, its density and normalizer are retained in S0; the tail is transferable only with an explicitly proved change-of-measure price. In particular, an arbitrary cap does not inherit (JT). No source bound is silently imported; this is the separate source-price gate being handled by the coordinator.

Primary source: https://www2.cs.sfu.ca/~kabanets/papers/RANDOM2010.pdf (Theorem 3.1 and proof). Inherited inputs: ASR20 coarea_tail/REPORT.md AT2; commutator_realization/REPORT.md (JT).

## Zero-count replacement of the old joint-tail input in a restricted proved regime

After the five-cycle chain was completed, the coordinator requested an interface check against the incoming ETD30B R2. The complete R2-COCHAIN-REFLECTION-MOMENTS.md was read. Its section 6 supplies a different, weaker joint estimate on dyadic rectangular periods at least four, the source-free law, and a uniform prior on a coordinate subgroup of twists. With K4=1536, t4=1/32, and d0=1/5, it gives

    P(d_p>=1/5 for all p in S) <= p_new^ceil(|S|/1536),
    p_new=min(1,M_(beta,V) exp[-beta/160]).

Thus this section may be instantiated with

    p_eff=p_new^(1/1536),  q=min(1,10 p_eff).

The BT3 witness and subset-to-threshold proof then applies verbatim. This restricted instance uses the new R2 proof, not the old ETD11 constants. Its leading single-witness exponent is beta/245760, with the stated M factor, and no stronger constant is asserted. Arbitrary priors, affine nonzero forbidden fluxes, non-dyadic tori, extra sources, and arbitrary caps are outside this corollary. The old (JT) version above remains CONDITIONAL. This late input translation adds zero cycles; BT5 uses only (E) and remains independent of either joint-tail input.
