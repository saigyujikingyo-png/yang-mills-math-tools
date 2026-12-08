# ETD28 concurrent integration and scoped interface audit

2026-12-08. This packet started at ETD27 commit
`09a6e00cb4e0a00bf80f17fb86662e703b468a88`. Before publication, the live branch
advanced by one additive commit:

- `81ca4851a5bf88ea1d340314e6699fdade6c9683`;
- added only [ETD28-CONDITIONAL-ODD-PARITY-FRUSTRATION.md](../ETD28-CONDITIONAL-ODD-PARITY-FRUSTRATION.md);
- [pinned original](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/81ca4851a5bf88ea1d340314e6699fdade6c9683/research/convergence-airy-gccr-20261206/ETD28-CONDITIONAL-ODD-PARITY-FRUSTRATION.md).

The compare API reported one commit ahead and no divergence. Its file is
preserved byte-for-byte in the publication parent. Distinct descriptive
filenames keep the two ETD28 contributions separate. This integration is not
counted as another retrieval-and-reattack cycle.

## What was actually reviewed

The primary agent read the complete 55-line mathematical draft. A same-model
subagent independently read its R2-R4 derivations and checked their law,
normalization, norm and source assumptions. No blocking algebraic error was
found in the stipulated outside-source case. This is a scoped internal
PROVED-DRAFT review, not an external independent review or formal proof.
The other session's local check scripts/logs are not in the retrieved commit
and were not replayed; all their reported counts are excluded from our
CHECKS.json and CHECK-RECORD.md.

## Paid interface, with the source guard made explicit

Conditioning on the full exterior and the initial globally projective slice
retains the original pooled law. The projective slice is
`SU(2)^M/{simultaneous +/-}`, not `SO(3)^M`. Even positive terminal messages
give genuine conditional Doob transitions, and their actual successive
marginals define the q_i used in both odd and even operators. Auxiliary
slice/algorithmic time is not physical transfer time.

The default source assumption in R2, support outside the full X and Y private
sets, is sufficient. A broader source is admissible only if all of its
dependence actually factors into the chosen adjacent-slice kernels and
endpoint messages. **Center-sign invariance by itself is not enough for this
Markov factorization.** For example a positive factor
`1+epsilon f(V_1)f(V_3)` with bounded nonconstant even f and `0<epsilon<1`
is invariant under every slice sign flip, but can correlate nonadjacent
slices conditionally on V_2. Already with otherwise independent slices it
breaks the asserted nearest-neighbor conditional independence. Incorporating
such a source requires fusing blocks or enlarging the state and recomputing
the actual gamma_i and delta_i. No automatic full-source coverage follows.

For a valid actual joint density q with normalized marginals, write
`T=q xi`, `Q=q`, `B=T*T`, `D=Q*Q`. The direct proof of

\[
\|T\|^2\le1-\gamma\delta_{\rm fr}/8,
\quad
\delta_{\rm fr}=1-\iint|B|,
\quad
\gamma=1-\|D|_{1^\perp}\|
\]

is consistent: the nonnegative loss controls both the D-Dirichlet energy
and the d-weighted squared modulus. Splitting according to
`Var(|f|)>=delta_fr/4` yields the stated constant. This does not assert a
positive gamma uniform in physical refinement. The rare-trap example is the
appropriate guard against replacing gamma by one.

The two-route disagreement expression in R4 is normalized by D under its
actual sampling law and satisfies
`p_fr<=delta_fr<=2p_fr`. Hence the displayed sufficient occupation bound
involving `sum gamma_i delta_fr,i` is algebraically valid under the same
source and chain conditions. Its probability under the actual original
exterior/source law remains OPEN.

## Composition with this packet

1. The topology results agree on what is and is not implied by local UV
   control. Our closed-cocycle proof rules out a retained plaquette surface,
   while our loop and smooth-completion constructions distinguish exact
   flat detection from small-curvature robustness. Neither contribution
   proves actual statistical detector persistence or disappearance.
2. Our toron hybrid obstruction is compatible with signed-transfer
   contraction. It refutes a proposed uniform bound on hybrid action from
   original-replica D_e alone. It does not compute the concurrent actual
   even mixing gamma_i or route-disagreement p_fr,i.
3. Our sharp reference error improves the concurrent substitution without
   changing its actual even kernel. If `|xi_i-d_i|<=e_i`, set

   \[
   e_i=\frac{2\eta_i}{1+\sqrt{1-\eta_i^2}}.
   \]

   Since Q_i is a conditional-expectation contraction,
   `||T_xi-T_d||<=e_i`. Product telescoping under the same normalized D gives
   `|delta_fr(xi)-delta_fr(d)|<=2e_i`. Replacing q_i by a weak-reference
   density is not justified by either assertion.
4. The independent-Haar two-commutator 1/3 contraction is a separate group
   reference, not an identification of the actual Doob transition. Its
   correlated inverse-pair counterexample shows why correct individual
   Haar marginals do not provide the needed joint law. A Wilson embedding
   and a paid relative residual remain necessary.

The parallel source is cited for its own odd-transfer result; our new
commutator, topology, sharp-response and conditional-replica statements are
not attributed to it. Conversely, its reported calculations are not counted
as our fresh execution. Both gates are indexed, all original labels and
source weights remain required, and P1/P2/P3 and the physical gap stay OPEN.
