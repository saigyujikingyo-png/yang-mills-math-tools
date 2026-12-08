# Scoped same-model cold review of CP4 and CP5

Reviewer: `/root/transport_dynamics`; author: `/root/cycle_physics`.
Date: 2026-12-08. Reviewed files: sibling `cycle_physics/CP4-ACTUAL-COVARIANT-CAPS.md`
and `cycle_physics/CP5-PRIVATE-BOUNDARY-THRESHOLD.md` as present during this
round. This review adds zero ETD cycles and is not external-model or formal
verification.

## Checked

The original-link inequality `p−|B|/beta ≤sum exterior deficits` is valid
before private integration. The source-free actual Markov prices in CP4.2
and CP5.5 follow without independence of exterior indicators. The fixed-R
Haar moments are evaluated only after conditioning on the nonmarked private
links. A product of those moments is valid for the original-face independent
marked set. Integrating the remainder afterward does not discard its
interaction. A source tilt changes the outer probability price unless it
is explicitly paid; the manuscripts correctly separate this requirement.

CP5.1 follows from the difference of squared field lengths: the numerator
is at least `(h−Q)^2` and the denominator at most `2(h+Q)`. The Riccati
barrier calculation in CP5.2 has positive crossing derivative difference
`3/(4h²)` for `y=1−3/(2h)`; it supports the displayed global logarithmic
derivative bound. CP5.3 then gives its exact exponential moment, and the
`p=4`, `delta=1` substitution in CP5.4 is consistent. Values above one are
explicitly treated as vacuous bounds.

The endpoint section changes are quotient-measurable sign multipliers,
so they act unitarily on the signed operator's domain and range. The
covariant staple frame supplies a test function rather than a new norm.
The text correctly withholds identification of its conditional lift parity
with the target magnetic class, and does not apply the sparse-boundary
incidence assumption to a complete transverse private band.

## Scope not rechecked

I did not independently re-audit CP3's signed-power operator definition or
its spectral Jensen step. The approval above is confined to CP4.1–CP4.4,
CP5.1–CP5.6 and the section-unitary reasoning. It does not independently
certify the inherited spectral statements in CP4.5–6 or the corresponding
later CP5 norm paragraph. No physical mass-gap conclusion follows from this
review.

Finding: no algebraic or source/conditioning scope defect found in the
checked portion. The face-independent marked-link conditioning assumption
must remain explicit in any shortened presentation.
