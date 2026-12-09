# Incoming BDR deduplication and joint-capacity review

Date: 2026-12-09. Incoming actual commit:
`d40e0478e61623c76158b1da538c68f610002103`.
Read the complete incoming
`BDR-ETD40-BDR-JOINT-BOUNDARY-RANK-DRESSED-TRIAL.md` and independently
checked its R2 proof. No remote files were changed.

## Accounting correction after arrival

The parent's central ledger overrides this child packet's chronological
candidate-return ledger: **BC1 and BC2 receive zero new strict event
credit**. BDR-R1 overlaps their representation, collective rank and
Rayleigh return; BDR-R2 supplies a stronger growing-plane rank floor.
The one-irrep estimate in BC2 can be retained as a single-switch
refinement and proof cross-check, without event credit. BC3 and BC4 are
distinct actual-law phase/coherence returns and remain candidates for
new event credit. Historical trigger records are retained as requested,
rather than rewritten to imply that the parallel result was known earlier.

## R2 independent derivation checks

1. The original-edge partition has two mixed planes. Crossing `0j`
   faces provide edges of two tangential torus graphs. A spanning tree
   in each graph has `k=s-2` edges. At a leaf, the partial left gauge
   parameter occurs in exactly one selected face, as a single group
   multiplication or inverse. Conditional leaf Haar integration makes
   that selected half-trace Haar, with a law independent of the remaining
   parameters. Removing leaves proves independence of the selected
   traces under the **auxiliary orbit Haar** law for each frozen original
   configuration. It does not require independence under Wilson.

2. Local deficit occupation and Markov give at most `epsilon` loss
   for the event with at least `(1-epsilon)k` caps, when
   `u0>=C*/(theta epsilon^2)`. The exact auxiliary Haar law then bounds
   this event uniformly by
   `H=2^k[c_H(u0/beta)^(3/2)]^((1-epsilon)k)` once the bracket is
   below one. The integer rounding only decreases this upper bound.

3. The joint orbit evaluation space has matrix-entry dimension
   `d_S=sum_(m in S)D_m^2`, with `D_m=product_x(m_x+1)`. Physical
   multiplicities do not multiply this orbit-function dimension.
   Cauchy–Schwarz and original Haar invariance therefore yield
   `||1_E chi||^2<=d_S H`. Splitting against a physical window vector
   gives `||Q_S F_theta||^2<=2d_S H+2epsilon`. The bound is uniform
   in every finite `S`; it remains applicable when `S` is selected
   afterward from a particular vector's reduced spectrum.

4. The inherited joint kinetic budget and
   `(m+1)^2<=C0 beta 2^Psi_beta(m)` give
   `D_m^2<=(C0 beta)^s 2^u_b`. The two elementary ranges
   `m<=3beta` and `m>3beta` give the stated Gaussian and exponential
   maxima; `b<=6s` makes their logarithmic price `s log beta+O(s)`.
   The simultaneous lower-carrier and upper-budget events together
   lose at most `2epsilon` probability.

5. If `r_m` top Schmidt eigenvalues are selected from a good sector,
   `r_m<epsilon D_m` contributes at most `epsilon p_m` and therefore
   at most `epsilon` after summing. The other sectors form a finite
   `S` of at most `R/(epsilon D_min)` members, independent of the
   potentially infinite multiplicity-space dimensions. Hence
   `d_S<=R D_max^2/(epsilon D_min)`. The probability losses add to
   `2epsilon+epsilon+2epsilon=5epsilon`, with the stated remaining
   `2H R D_max^2/(epsilon D_min)` term.

6. The leading logarithm is exactly
   `log R+[(-1+2epsilon)s+3(1-epsilon)]log beta+O_(theta,epsilon)(s)`.
   Thus `s->infinity` and `beta->infinity`, with
   `log R<=(1-eta)s log beta`, imply vanishing overlap after choosing
   fixed `epsilon<eta/4`, taking the limit, and finally taking epsilon
   arbitrarily small. The full Rayleigh conclusion then follows by
   fixed-theta spectral splitting and only afterward `theta->0`.
   Keeping `s` fixed does leave the displayed two-root loss; it must
   not be suppressed in stating the theorem.

7. Beyond the top `R` eigenvalues of any trace-one reduced density
   matrix, each eigenvalue is at most `1/R`. If the top-`R` mass
   tends to zero, entropy is at least `(1-o(1)) log R`. Sending
   `eta->0` gives the claimed uniform `liminf S/(s log beta)>=1`.
   This is original-link entropy and raw rank, not distillable
   entanglement, variational parameter count or a continuum entropy.

No error was found in these R2 deductions under their explicit inherited
full-window and joint-budget assumptions. The result improves the rank
admission requirement; it still does not determine the joint relative
phases or multiplicity dynamics. The BC3 actual same-marginal wrong-phase
construction remains fully compatible with this stronger requirement.

BDR-R3/R4 were read for coordination but their numerical code and inherited
SC6 convergence theorem were not independently replayed in this review.
Its explicit coordinate-operator A trial and its exact kinetic-image G
trial must not be identified with an unchanged coordinate function of G.
The fixed-graph constructions and connected-cell controls supply no
growing four-dimensional physical-time contraction.
