# Strong pivots followed by local bad-patch control

2026-12-06. This combines the concurrent exact CB-3B adapter in
[RG-STAR-PIVOT.md](../RG-STAR-PIVOT.md) with the present
[local-bad theorem](LOCAL-BAD-PATCH.md). The combination is a conditional
finite-lattice theorem, not an assertion that the remaining physical cycle
interactions have become small.

## 1. The new rank obstruction changes the target

The concurrent exact one-quarter-link Wilson integration produces a
six-staple local potential

    R_e(s)=log Z4(beta |sum_(i=1)^6 s_i v_i|),   v_i in S^3.

Its self-contained Gram/range calculation gives, for every retained
background q,

    osc_s R_e >= sqrt(6) beta^2/(6 beta+4).

Thus a fixed small oscillation threshold fails at every raw star when beta
is sufficiently large. These events cannot be treated as rare bad stars
under the local-bad theorem: their actual probability is one. Localizing
the exceptional-set estimate does not evade a deterministic local
obstruction. The original star decomposition, a different joint block
potential, and a residual potential after elimination must be distinguished.

## 2. A precise combined theorem

Start with the exact common positive action (LB4), before any approximate
replacement of its q marginal. Let S be a strong set of rows, with no bound
on its amplitudes, and I an equally large set of ordinary center columns
such that D_(S,I) is invertible over F2. The temporal and compared magnetic
bits are retained. For every residual row i outside S choose c_(i,s) by

    D_(i,I) = sum_(s in S) c_(i,s) D_(s,I),

and set

    Ftilde_i = F_i + sum_s c_(i,s) F_s,
    Dtilde_i = D_i + sum_s c_(i,s) D_s,
    ttilde_i = t_i + sum_s c_(i,s) t_s.                   (PLB1)

All sums are binary. Ftilde_i is the full chosen projected filling, with
its possibly enlarged or disconnected support; its I columns vanish.

Partition residual rows into fixed groups, and choose deterministic group
footprints P_g containing the union of their projected fillings. Let the
good envelopes and bad patches satisfy the local-bad hypotheses, using
the **original actual common law**, the original residual amplitudes
a_i(q), and these projected footprints. If

    Htilde = sup_e [sum_(g:e touches P_g) pbar_g exp[(kappa+alpha)|P_g|]
                   +sum_(b:e touches P_b) r_b exp[(kappa+alpha)|P_b|]]
            <= alpha/4,

then

    |b_original| <= N0 N1 Htilde exp[-kappa N2 N3].       (PLB2)

No small-activity factor is charged to the strong rows. A projected row
with Dtilde_i=0 and ttilde_i=1 is a genuine topological residual and must
remain; it cannot be dropped because it has zero ordinary boundary.

A row with (Dtilde_i,ttilde_i)=(0,0) may be omitted from the detection and
marker bookkeeping. This does not remove its original factor from the
action or from the actual common law. In particular omit an empty
projected filling as a marker; all retained marker footprints are nonempty,
as required by the local-bad theorem.

## 3. Proof without assuming a new independent residual Gibbs law

An original detection witness is a binary vector y supported on the
original active set with yD=0 and yt=1. Restriction to the pivot columns
forces

    y_s = sum_(i outside S) y_i c_(i,s),   s in S.

Substitution gives

    sum_(i outside S) y_i Dtilde_i=0,
    sum_(i outside S) y_i ttilde_i=1.

There is no strong-only witness because the pivot block is invertible.
Hence original detection implies detection among the projected residual
active rows, even when some of the strong rows are inactive.

Conditional on the original (q,x,m), the residual activations are still
the same independent Bernoulli draws as before elimination. Their row
matches use the original parity, not a fabricated independently sampled
projected parity. This distinction does not affect the upper envelopes:
the probability that a residual group has some active member is still at
most 1-exp[-2 sum_group |a_i(q)|]. Apply the local-bad uniform coupling to
these groups, then its closed-chain projection and weighted-tree argument
to the projected detection witness. This proves (PLB2).

In particular the argument never takes the logarithm of a signed subset
sum and never asserts that integrating strong bits creates a product
positive residual action. It uses the original positive joint law and a
deterministic implication between witnesses.

## 4. Scope of the pivot choice

For fixed pivots the proof is immediate. A q-dependent pivot rule requires
either a deterministic footprint envelope valid for every chosen rule,
or an explicitly typed marker family with its actual joint probability
prices. Moving footprints cannot be assigned fixed local costs silently.

After the exact Haar star integration, pivot columns must be among its
retained ordinary links; erased links no longer provide independent bits.
The construction in this note does not select a useful weak-coupling
pivot family or establish small residual amplitudes. The original
four-torus ordinary coboundary has rank 3V-3, so all 6V bare plaquette
rows cannot be independently eliminated in this way.

The exact 2x2 binary-plane control in the concurrent script illustrates
the cost: three strong pivots leave one weak row whose projected filling
is the *whole plane*. Strong amplitude is removed from the activity
budget, but the topological area survives. On large boxes a pivot choice
that makes residual fillings span the box may fail the local incidence
budget even when its residual coefficients are small.

## 5. Revised physical attack

The current concrete target is a jointly integrated, correctly normalized
Wilson block action, followed by localized strong-pivot elimination, for
which the residual cycle groups have a paid good/bad joint budget. The
interacting relative winding terms must be retained separately. The
Wilson double-winding theorem supplies exact finite-order cancellations
and a strong-coupling control; a weak-coupling RG construction must prove
its own matched-record and marked-tail hypotheses. Neutral purity and
spatial extension remain separate requirements.
