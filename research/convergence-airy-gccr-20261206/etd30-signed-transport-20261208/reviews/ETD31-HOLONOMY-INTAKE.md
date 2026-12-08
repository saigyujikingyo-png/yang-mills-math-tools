# ETD31 intake: actual bare holonomy transport versus H1–H5

Date: 2026-12-08. Reviewer: `literature_topology`, same-session subagent.
Reviewed incoming `ETD31-ACTUAL-LONG-HOLONOMY-TRANSPORT.md` after the parent
fast-forwarded the live branch through `0329d83`. This review is **zero
count**, does not edit the incoming author's file, and does not turn its
reported numerical checks into independently replayed evidence. The local
companion packet is being named ETD30B to distinguish concurrent ETD30.

## Assessment

No material defect was found in the stated normalized conditional-loop
Haarization or the R3–R4 source/relative-entropy interfaces. Their scopes
are compatible with H1–H5. ETD31 provides a substantive actual-law
realization for a specified collection of long **bare** loop variables:
it integrates original plaquette-independent links and retains the exact
outer class masses. This is more than the isolated-chain reference theorem
in H5, but it still pays normalized loop shapes rather than the outer
conditional class bias.

There is one wording issue to annotate in R5: "over all six classes" must
mean over all `2^6=64` cohomology classes, described by six independent
coordinate flux bits. The minimum-syndrome proof requires minimization over
**every** cochain with the given syndrome. A restriction to six selected
classes would not justify flipping an arbitrary closed component. The
intended all-syndrome-minimizer definition inherited from ETD11 supplies the
correct interpretation; the wording should not be repeated unqualified.

The R5 probability exponent still depends on the specifically stated
joint-tail input. The new ETD30B R2 tail can replace that input only with
new constants and its stricter geometry/prior restrictions, detailed below.

## 1. Original conditional factorization and all-spin bound

If every original plaquette contains at most one selected link, freezing
all other original links really makes the selected links conditionally
independent. Each conditional factor has six staples, hence `h_e<=6 beta`.
The factors `F0(h_e)`, untouched plaquettes, other-label priors and allowed
outside sources remain in the unnormalized marginal at `(R,m)`; none is a
common scalar unless separately shown to be one.

Each selected-link law is a fixed translate of the central `p_(h_e)` law.
Inverting a traversed link changes only the corresponding frozen unitary
translation. A loop that uses each selected link once has Fourier matrices
equal to the product of the scalar Bessel multipliers times a unitary.
Equivalently the central factors commute past all frozen translations
under convolution. This checks the full bound

\[
\|f_{P\mid R,m}-1\|_\infty
\le\sum_{n\ge1}(n+1)^2q_\beta^{nL}
=\frac{1+x}{(1-x)^3}-1,\quad x=q_\beta^L.
\]

The bound `32x` for `x<=1/2` is conservative. It includes the full
representation tail, rather than only the fundamental Wilson trace. At
finite small volumes or parameters where epsilon is not less than one,
the later logarithmic density envelope is not asserted; its physical
refinement use eventually meets that condition.

The checkerboard transverse selection and the four excluded crossing-adjacent
edges prevent all parallel and perpendicular two-selected-edge plaquettes.
Each selected link belongs to exactly one loop word. Common-root transverse
paths are frozen in R and may share links without spoiling conditional
independence. Consequently the joint conditional density is a genuine
product at fixed `(R,m)`, even though the actual R marginal is strongly
correlated and may contain nearly all class information.

Coarsening `R` to a statistic `R0(R)` preserves the uniform envelope by
conditional mixing at fixed m. This permission is precise: it does not
allow a new R0 that additionally contains selected-link trajectories or
loop variables without redoing the conditional argument.

## 2. Compatibility with the H1–H5 fixed-anchor chain

H1 computes the exact law when only P is averaged and Q stays fixed. H2
shows that for every nonzero `Re Q`, the commutator law and its center
translate occupy disjoint surfaces. No amount of angular mixing of P alone
removes that support obstruction. H3 repairs the fixed-anchor setting with
four orbital factors and a complete positive-even-density comparison.

ETD31 uses a different, explicitly paid law: both P and Q of every selected
pair acquire jointly controlled actual near-Haar densities, and two full
commutators provide the inherited center-ratio bound. Therefore its
two-commutator result does not contradict H2's two-**fixed-anchor** support
counterexample. Conditioning on one of those random Q variables is not an
allowed arbitrary coarsening `R0(R)` and cannot preserve the stated full
pair word-density theorem by fiat.

H4–H5 require physical angular motion and reject free gauge-coordinate
randomization. ETD31 meets that requirement for its loop variables by
integrating genuine original links with their actual staple fields. The
side plaquettes are present in those fields; their effect is not removed
by an assumed small oscillation. The common-root gauge transformations
still conjugate the words simultaneously and leave their traces unchanged.
Thus the construction does not exploit gauge redundancy as a false source
of independent Haar variables.

What remains from H5's embedding warning is the scalar part: conditional
normalization produces actual `Z_m(R)` weights. They cannot be set equal
because conditional loop densities look alike. ETD31 explicitly retains
and subsequently exposes this cost.

## 3. Posterior/source bounds retain the scalar bias

The density interval `exp(-Lambda)<=f_m<=exp(Lambda)` gives a posterior
log-odds increment bounded by `2 Lambda`. The displayed bias difference
`2 tanh(Lambda/2)` follows from the maximum difference between two tanh
functions whose arguments differ by at most Lambda. The conditional
mutual-information upper bound follows by comparing with the same product
Haar reference and then applying the chi-square upper bound on relative
entropy.

For a common nonnegative `g(R0,H)`, positivity transfers the multiplicative
density bound to its conditional integral even if g is unbounded. After
integrating the true outer class weights, each class mass is still compared
within `exp(plus/minus Lambda)` to the law tilted by its Haar average.
The loop-only quadratic-source subspace and its actual Rayleigh quotients
therefore have the stated stability, without a supremum norm assumption.

This is stability relative to the original b or the R0 posterior; it is
not a bound making either bias small. It covers sources depending on the
specified loop variables and allowed complement statistic, not all local
link observables or a dense physical source space.

The Haar negative-commutator probability `1/pi` is consistent with the
Lebesgue density of `c=Re[P,Q]`, namely `1-arccos(c)/pi`. The detector-error
formula correctly retains the actual b. Its physical-path failure concerns
the particular bare-loop detector and does not refute a fixed-lattice
zero-temperature detector or a decoder using the collective complement.

## 4. Coarse word reversal and the exact entropy remainder

The inherited two-commutator density and its center ratio `<=1/3` are
correct. Center-even convolutions annihilate a center-odd factor, and the
pointwise odd/even ratio propagates to `3^(-k)`. Multiplicative comparison
survives pushforward from all loops to their ordered word, so the stated
log-ratio bound for the normalized word shapes follows.

For a specified involution T of the coarse statistics, forcing those
statistics to follow T fixes their pushforward marginal. Redrawing the
hidden variables from the original conditional fiber at the new statistics
attains equality in relative-entropy data processing. It minimizes the
displayed relative entropy among transports with those forced coarse
marginals; it is not an efficient local dynamics or a physical-time result.

When only the word is reversed, the marginal `(R0,m)` is unchanged and the
small word-shape cost is the complete coarse cost. When m is also reversed,
the chain rule adds exactly

\[
\mathbb E_{R0}\!\left[
 |b_{R0}|\log\frac{1+|b_{R0}|}{1-|b_{R0}|}\right].
\]

This scalar term cannot be paid by further word Haarization. Taking R0
trivial reduces it to the original global class bias; keeping the full
complement can make it large. These are compatible limiting choices, not
a route from the normalized word estimate to class balance.

## 5. R5 detours and the optional new R2 joint-tail input

The local detour mechanism is compatible with the plaquette-independent
selection: each selected edge has a retained three-edge detour one step
in direction 0; its pivot is unique. Every nonpivot recorded face contains
at most one substituted edge. The corrected angle is bounded by its
original-face and pivot angles, so an erroneous recorded sign has one
actual witness at angle at least pi/4. The claimed conservative witness
reuse bound six is consistent with six plaquettes per four-dimensional
link. This local check does not replay the author's large combinatorial
test or constitute an independent full topology audit.

Under a supplied joint bad-face tail, the minimum-syndrome argument must
range over all 64 classes. A nontrivial closed component of the difference
can be flipped without changing syndrome; global minimality then forces
at least half its faces to be actual recorded errors. This is the precise
reason the class scope in the wording matters.

The new ETD30B R2 proposal supplies, on its own admitted law,

\[
\mathbb P(\delta_p\ge d_0\ \forall p\in F)
\le p_{\rm new}(d_0)^{\lceil|F|/K\rceil},
\quad p_{\rm new}=\min\{1,M e^{-t_d\beta d_0}\},
\quad K={d\choose2}4^d.
\]

Its coloring and multi-function chessboard conditions have been checked
against the full Biskup Section 5.3 statement and proof, with details in
`LITERATURE-R1-R2-REVIEW.md`. For the ETD31 witness argument, one may use
`p_eff=p_new^(1/K)` as a product-form parameter, then

\[
p_{\rm rec}=\min\{1,2p_{\rm new}(d_*)^{1/(6K)}\}.
\]

Keeping the separate animal-counting/decoder lemma gives leading exponent
`t_d d_*/(12K)`, or `d_*/589824` in dimension four. It does **not** preserve
ETD31's inherited `d_*/48` exponent. This is a new-tail substitution on
dyadic periods at least four, uniform coordinate-subgroup pooling, and the
unweighted original law. It does not validate all earlier ETD11 constants
or extend the detours to an additionally erased full band/collar.

## Remaining research gate

The actual long bare loops now have a paid joint normalized law. Their
non-Abelian coarse word is genuinely movable at small entropy while the
class information can remain in R. The unresolved next object is the actual
class posterior after a specified collective coarsening/integration R0,
with physical source compatibility retained. Neither adding more bare
loops nor replacing their conditional density by its Haar limit estimates
that posterior. Physical source completion, spectrum matching and the
continuum mass gap remain outside both packets' conclusions.
