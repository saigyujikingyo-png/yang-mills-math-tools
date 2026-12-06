# Directed review of cycles 2 and 3 / EC and EP

Reviewer: root integrator, distinct from the entropy drafting agent.
Date: 2026-12-06. Derivation baseline: 52a56fa0f82c8cab32da432da231fa4862b282c2.
Scope: the complete two finite proofs, executable checks and author outputs.
This is an internal separate-agent review, not a Fable or other externally
dispatched session, not a Lean replay, and not a Wilson ensemble computation.

## Decision

**REVIEWED**, with the two proof-display/justification repairs below applied.
The finite statements and stated conditional interfaces pass. Actual Wilson
weight identification, useful entropy budgets, reflected sewing and physical
limits remain conditional.

## Cycle 2: EC1–EC6

1. The feasible set is nonempty and compact. Strict concavity gives uniqueness.
   A strictly positive feasible reference rules out a zero coordinate of the
   maximizer: along the feasible segment, its positive \(t\log(1/t)\) gain
   dominates all finite linear terms. No unproved interior-point assumption.
2. Stationarity is taken in the kernel of the full constraint matrix including
   normalization. The gradient lies in its row space, without a full-row-rank
   requirement. Substitution gives exactly
   \(\mathcal F_w(p_*)-\mathcal F_w(q)=D(q\Vert p_*)\).
3. The residual variational identity uses \(D(p\Vert q)\); evaluating its
   maximum and then applying EC1 controls the reverse direction
   \(D(q\Vert p_*)\). These two directions have not been confused.
   The Gibbs log-moment and oscillation-squared bounds follow by independent
   finite variational and tilted-variance arguments.
4. EC3 is the chain rule for the actual event and its complement, followed
   by binary data processing. Its factor is the reference mass
   \(\alpha=q(H)\). It is not replaced by one or silently exchanged for
   \(p_*(H)\). Empty complement terms are explicitly omitted.
5. Balanced conditional reference gives
   \(d_{\rm bin}(1/2\Vert(1+b)/2)=-\log(1-b^2)/2\).
   The three-state rare-event example attains the bound. Hence the conditioning
   penalty is necessary, including when the global divergence tends to zero.
6. The wrong-constraint example correctly rejects application to the actual
   Gibbs law. The finite six-bit example is explicitly an invented calibration
   law, not integrated Wilson data. Its log-moment budget is
   \(-\log(1-\eta^2)/8\), whereas the global range budget loses its support
   localization. The exact log enclosures accept \(B=1/40000\) at
   \(\eta=1/50000\), and reject the coarser budget for that same target.

**Repair requested and applied:** the EC3 displayed chain rule initially
omitted the two plus signs before its conditional-divergence terms. The
surrounding argument was the intended chain rule; the displayed equation
now explicitly includes both signs.

## Cycle 3: EP1–EP11

1. Pair averaging under the involution gives the exact geometric-reference
   identity. Its minimizer is the normalized square-root product. Fixed
   points and zeros in the symmetric reference are covered.
2. The affinity/TV estimate is direct Cauchy–Schwarz. The contraction
   \(U_A\) and partner identity \(U_{JA}=U_AC_v\) imply the full odd
   operator bound by total variation. No separate diagonal estimate or
   factor exponential in relation rank enters.
3. The actual relation probabilities contain the rank factor
   \(2^{-r(A)}\) and conditional scalar weights. Adding constraints is
   allowed only when this same law satisfies them. Declaring a phase
   symmetric is not itself a certificate.
4. EP7 retains the actual matched reflected trace, even trace \(h_+\),
   odd dimension \(D_-\), optional Hilbert–Schmidt term \(\eta_j\), and
   common retained skeleton. All products remain inside the expectation.
5. EP9 uses the joint law \(Q(x)\pi_x(A)\). Its affinity equals
   \(E_Q\mathfrak a_x\). Jensen/Cauchy–Schwarz therefore bounds the actual
   mean odd norm. The symmetric reference may have a different skeleton
   marginal; this does not produce a supremum-in-\(x\) conclusion.
6. Wrong-prior and common-bad-skeleton controls refute the two proposed
   shortcuts exactly. The shear example retains a rank-one collective odd
   Gram with small diagonal entries and fixed operator norm.

**Repair requested and applied:** the cap at one in EP7 needs more than a
positive-semidefinite reflected operator. Here it follows from the actual
entrywise nonnegative Markov kernel and center permutation:
\[
 h_+-h_-=\operatorname{Tr}(S^*S C_v)
       =\sum_{i,k}S_{ki}S_{k,C_vi}\ge0.
\]
The proof now states this hypothesis and calculation. An arbitrary
positive-semidefinite matrix does not receive this cap for free.

## Code and acceptance arithmetic

The reviewer inspected the complete entropy executable. Acceptance uses
integer/Fraction arithmetic, exact rational coefficients of logarithms of
primes, and positive atanh-series logarithm enclosures with an explicit
rational remainder. Outward decimal-style reporting is checked against the
exact intervals and is not an acceptance input. Matrix multiplication and
Walsh controls are finite and rational.

The source checks include feasibility rejection before applying the
extremizer identity, exact KKT factors, three sharp rare-event examples,
nonbalanced binary inversion by trial endpoints, the six-bit failed/coarse
and successful/localized budgets, four sharp positive phase families,
non-diagonal odd Gram, four wrong-prior cases and the \(10^6\) shared-skeleton
error. The author's successful execution was inspected; an additional
integration replay of these exact files is recorded in REPLAY.json.

## Provenance and application boundary

These are classical finite information identities adapted to a particular
current research interface; no novelty claim for KL projection or affinity
bounds is made. The previously audited AlphaEvolve/FE card supplies the
exact-feasibility and residual-certificate operation. New primary-source
read scopes are recorded in PUBLIC-SOURCE-LEDGER.md. None of those sources
pays the missing original-Wilson distribution or continuum estimates.
