# Scoped read of ETD29 actual-route scale and bounded-source update

Date: 2026-12-08. Read only
`research/convergence-airy-gccr-20261206/ETD29-ACTUAL-ROUTE-SCALE-WEAK-SOURCE.md`
at commit `67af884240291c7073040cc90d420b1e1f4aba7e` using git show. No author
file was changed. No new computation, code replay, external audit or ETD cycle
was performed. This note addresses the main R2/R4 interface and its source
scope; it is not a full audit of R1--R6 or of inherited probability estimates.

## Main bounded-marker claim

The R4 inequality has the correct constants and quantifiers. For `|f|<=1`,
write `g=|f|`, `m=E g^2`, `v=Var(g)` and
`L=m-||Tf||^2`. The inherited absolute-Gram identity gives
`L>=E[dg^2]` and `L>=E_D(g,g)/2`. A bounded-function weak Poincare estimate
`v<=s E_D+omega`, with s>=1, yields by the stated split at `v=delta*m/4`

\[
 \|Tf\|^2\le(1-\delta/(8s))\|f\|^2+\omega/(2s).
\]

The small-variance branch uses
`sqrt(E dg^2)>=sqrt(delta)*sqrt(m-v)-sqrt(v)` and has sufficient constant.
The large-variance branch gives exactly the displayed additive error.

Backward propagation preserves the bound |f|<=1 because `|T f|<=Q|f|` and
Q is Markov with the actual marginals. Under `omega_i<=zeta*delta_i`, the
recurrence has floor `4zeta` and the resulting exponential-reserve expression
is correct. The reserve remains inside the appropriate actual outer law.
The two proposed WPI adapters are consistent with the conventional
`TV=sup_A` normalization used in the text; in particular the second has error
`tau_D/2` because `(g-g')^2/2` lies in [0,1/2].

## Relation to the full-source criterion

This is useful for the prescribed bounded terminal marker and explicitly does
not establish a uniform bound over all normalized L2 sources. An L2-normalized
source can have a large supremum on a rare trap; the condition |f|<=1 is then
unavailable. Centering by itself does not remove that issue. Thus R4 is
compatible with the companion signed-source compression criterion rather than
a proof of its operator-norm gate.

The document also restricts the unchanged conditional factorization to sources
outside both strips and independent of the target label. A changed allowed
outer source changes the outer distribution and therefore any occupation or
failure-probability assertion. The unweighted probability estimates in R2/R6
cannot be reused under arbitrary such tilts without paying the change of law.
The ETD29 contract explicitly separates these uses.

## Actual short-scale obstruction

The four-node posterior density has the indicated exact edge marginals: an
integration over the opposite intermediate point cancels D, and row
normalization completes the marginalization. The negative parity loop's
antipodal-column geometry supplies at least one witness per column. Selecting
one leg with at least `ceil(M/L)` witnesses does not require independent legs.

Subject to the inherited ETD11 joint tail for that leg's actual unweighted
law, the stated pigeonhole/union bound is consistent. The inequality
`1-cos(pi/(Lw))>=2/(Lw)^2` gives the scale condition
`(Lw)^2<=beta/(32 log beta)`, and L=4 gives exactly
`w^2<=beta/(512 log beta)`. On the stipulated fixed-physical refinement, its
decay pays a deterministic sum over at most N3 such bands. The conclusion
excludes a positive reserve from this particular short four-route statistic;
it does not exclude physical confinement, other odd-loss estimates, or the
intended much wider bands of width order `beta log M`.

The separate coordinate-vector test is an auxiliary conditional odd-space
slow direction. It must not be reinterpreted as a legal global physical source
without establishing the relevant gauge/source mapping. The text does not make
that reinterpretation.

## Status

No issue was found in these scoped main claims. Preserve the incoming work
unchanged with its own provenance and conditional dependencies. Actual
long-block weak reserve, source-space coverage, physical transfer matching and
continuum limits remain open. The other ETD29 claims and reported numerical
counts are not promoted by this limited read.
