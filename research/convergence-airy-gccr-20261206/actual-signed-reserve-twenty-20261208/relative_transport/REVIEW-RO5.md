# Scoped independent subagent review: RO5 phase-cycle potential

Reviewer: `relative_transport` subagent, 2026-12-08. Subject:
`../row_occupation/REPORT.md`, §0 and RO5 including the three-state control.
This is an independent derivation within the same team, not an outside-model
run or a review of every preceding RO1–RO4 theorem. It adds **zero ETD cycles**.

## Verdict

**PASS on the stated finite conditional-kernel theorem and its bounded-marker
composition.** No mathematical defect was found in normalization, edge
marginals, the coefficient `1/8`, the range of the row potential, or the
inhomogeneous propagation under the displayed source contract. The actual
mesoscopic occupation estimate remains unpaid.

## Reconstructed argument

1. `D` is a symmetric Markov kernel relative to the actual `pi_Y`. Draw the
   two opposite endpoints with density `D²`, then two conditionally independent
   two-step bridges. Multiplying their densities leaves exactly one denominator
   `D²(y0,y2)`. Integrating either bridge cancels it. This proves total mass
   one, root marginal `pi`, and each of the four edge marginals `D pi²`.
   Terms with a zero denominator have zero numerator and may be set to zero;
   finite positive Wilson kernels have no such ambiguity.

2. `W_- = product(a_e) 1_(negative cycle)` lies between zero and every
   individual `a_e=C_e/D_e`. Consequently each weighted edge marginal is
   bounded by `C pi²`. Taking the edge incident to the root and integrating
   its second endpoint gives `kappa_4(y)<=C1(y)=1-d(y)` pointwise almost
   everywhere. No independence of physical bands is needed.

3. For a negative four-cycle, signed telescoping gives `2 f0` as the sum of
   four signed edge differences. Cauchy–Schwarz gives `|f0|²<=sum |difference|²`.
   Each of the four weighted edge terms is bounded by the same full `C`
   edge integral. Thus `int kappa_4 |f|² <= 4 int C |difference|²`.
   The energy identity has coefficient `1/2` on that edge integral, so its
   edge part is at least `int kappa_4 |f|² / 8`. The separate killing term
   `int d |f|²` is then added without double counting. This confirms
   `I-T* T >= M_(d+kappa_4/8)` also for complex `f`.

4. Since `kappa_4<=1-d`, the new potential is in `[0,1]`. If its sublevel mass
   is at most `r_*`, then for `|f|<=1` the good region carries squared mass
   at least `(m-r_*)_+`. This gives exactly the displayed one-band recurrence.
   Composing the actual `T_i` with their compatible actual marginals is legal;
   composing unrelated `C_i` would not be. The original outside-both-strips,
   target-independent source assumption is retained. General normalized rare
   `L²` sources are not covered by the floor estimate.

5. A gauge/lift sign change conjugates `B` by endpoint signs; negative cycle
   products and amplitudes are invariant. The phase-cycle observable is
   therefore not raw gauge-coordinate disagreement. It remains group-blind
   without a true Wilson occupation theorem, as the report states.

## Independent exact control

A separate short Fraction calculation, written from the three transition
matrices in the report rather than importing its checker, enumerated all
`3^4=81` four-cycle states. It found total mass exactly `1`, all four edge
marginals exactly `D_ij/3`, and

`kappa_4=(1/5,1/5,1/5)`, `ell=(1/40,1/40,1/40)`.

The command returned PASS. The author stream's reported 19,831 assertions
were not replayed in this review and are not counted as reviewer checks.

## Scope qualification

The auxiliary signed phase is the sign of the already integrated `B` kernel,
not an unintegrated microscopic swap graph. When relating this cycle to an
actual eight-leg parity event, its weighted negative-phase indicator is
bounded by the conditional probability of negative parity:
`product |r_e| 1_(product sign r_e=-1) <= (1-product r_e)/2`.
Thus the inherited sufficiently-short-route obstruction is compatible with
the new certificate; it cannot be used at an excluded UV scale. The theorem
creates a stronger lawful observable, not a proof of its occupation.
