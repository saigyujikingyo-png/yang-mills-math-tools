# Scoped integration review: concurrent ETD31 and this ETD31B transport packet

Date: 2026-12-08. Same-model internal review, not external verification.

Reviewed text: `/workspace/scratch/3e5a7983e702/context/ETD31-ACTUAL-LONG-HOLONOMY-TRANSPORT.md`,
reported concurrent branch `0329d83a`, frozen parent baseline
`2585ba1ca1a4ca6edbe2f1004f3b335e1f423bc8`. The complete supplied Markdown was read.
This review checks the stated finite derivations and their interface with QT1–QT5.
The concurrent packet's `/mnt/data/etd31/checks.py`, archive, raw logs and claimed
checksums were not available here and were not replayed. Its inherited ETD11
reflection-positivity/joint-tail proof was not independently audited in this task.

## 1. The new result genuinely improves the actual-law interface

R1/R2 is not an independent-Haar substitution for the exterior. Conditional on
all complementary original links R and the original target m, the chosen
plaquette-independent links really have a product Wilson conditional law. Their
single-link fields obey the deterministic bound `h_e <= 6 beta`. A loop using
distinct selected links once has all-representation Fourier norm bounded by
`q_beta^(n L)` in the `(n+1)`-dimensional representation. The full Peter–Weyl sum
then gives the stated uniform density error. This is stronger than a bound on
the fundamental trace.

The even-transverse loop selection in R2 is consistent with the incidence rule:
consecutive collinear links on the same directed coordinate loop do not share a
plaquette; distinct even transverse positions are not nearest neighbors; and
the two excluded links around each crossing remove all mixed selected pairs.
Consequently the selected variables used by different loop words are disjoint
and conditionally independent. Shared root-transport paths are frozen in R and
therefore do not invalidate the conditional product statement. Their common
root is also necessary for a gauge-covariant product of distinct commutators.

The resulting joint density envelope

\[
 e^{-\Lambda}\leq f_{m,R}(H)\leq e^{\Lambda}
\]

is retained under actual conditional mixing from R to `R0=R0(R)`. Every original
class mass `Z_m(R)` remains in the outer measure. Thus the normalized-shape
realization missing in a merely formal QT4 factorization is now supplied for
these specified bare long-loop coordinates. The statement is about original
bare loops on the stipulated refinement path. It does not establish a bound on
physical renormalized loop insertions or on the class prior.

## 2. The actual word transport and the remaining scalar are separated correctly

R4 combines the actual joint envelope with the inherited `2k`-commutator law.
Pushing forward a multiplicative density envelope gives

\[
 e^{-\Lambda}p_{2k}(w)\leq g_{m,R0}(w)\leq e^{\Lambda}p_{2k}(w).
\]

The reference odd/even bound then gives the stated uniform logarithmic shape
comparison, hence the actual word-only reversal cost

\[
 D(\mu\Vert\mu^{\mathrm{wordflip}})
 \leq 2\Lambda+2\operatorname{atanh}(3^{-k}).
\]

This is a valid existence-level stochastic transport on the original finite
configuration space: after changing W, redraw every hidden original variable
from the actual conditional destination fiber. It does not assert efficient
sampling or spatial locality. It leaves m fixed and cannot by itself yield a
small signed class bias.

For a simultaneous label and word reversal, the first KL chain-rule term is

\[
 \mathbb E K(b_{R0}),\qquad
 K(t)=t\log\frac{1+t}{1-t},
\]

and the second term is the conditional normalized-shape divergence. This is
exactly the correct distinction. It exposes the actual surviving problem after
the word fibers have been paid. The same structure was independently derived
in QT1 and QT4.3 of this packet. The concurrent derivation must receive credit;
this overlap is not to be counted again as a separate merged research return.
QT1 additionally states the sharp TV optimum, the monotonicity under actual
observation coarsening, and the smooth quotient-transport existence/circularity.

## 3. R5 does not exclude the paired-toron transformation

The concurrent R5 decoder is a statement about retaining its full complement R.
Its short detours use original links in this complement. Subject to the inherited
ETD11 joint bad-face estimate, its posterior-label entropy lower bound prevents
any cheap label reversal that keeps that R fixed, even if all selected long
holonomies may change. It does not assert this lower bound for every coarsening
R0, and specifically states that full-band erasure can destroy its detours.

QT2 changes every direction-2 and direction-3 wrap-seam link in the tree frame.
Many of those links belong to the concurrent packet's R. Therefore QT2 is not
among the fixed-R transports excluded by R5. Its exact identity

\[
 b=\mathbb E[s(1-A)],\qquad
 A=\min\{1,e^{S_{-s}(T_sU)-S_s(U)}\},
\]

retains the full actual Wilson action. The unresolved quantity is the actual
signed rejection, or enough actual acceptance, after those complement links
move. The three-by-three transverse tensors and mixed target corners in QT2.3
are the explicit cost that must now be bounded. The fact that a displayed flat
configuration maps to a flat twist-eater has no asserted positive-measure or
uniform-neighborhood implication.

The proof of R5's geometric projection and the constants in its error-witness
count were inspected at the supplied text level. The asymptotic exponent
`d*/48` is consistent with the displayed input `exp(-beta d*/4+O(log beta))`,
the conservative reuse exponent `1/6`, and the square root in the surface
count. This checks the stated dependence; it is not an independent proof of
the inherited joint probability estimate or of all topology/repair lemmas.

## 4. The smoothness obstruction is compatible with conditional redraw

QT5 proves that there is no global C1 diffeomorphism of `SU(2)^(2g)` implementing
`C_g -> -C_g` pointwise, for any finite g. Its cause is the critical-value
structure: the all-identity input has zero derivative, whereas every input with
word `-I` is regular. This theorem applies even when the reference word density
ratio is bounded, as it is for two commutators.

The concurrent R4 uses a stochastic conditional-fiber kernel. It is not a
diffeomorphism, does not preserve the original word fiber point by point, and
its square redraws within a fiber. It is entirely compatible with QT5. Likewise
QT5 does not exclude measurable transports, singular or piecewise maps, or
smooth proposals that change the corrected word and pay that action change.
The last category includes QT2. No smoothness no-go in this packet may be used
to dismiss the actual conditional redraw theorem.

## 5. Source contracts must be intersected, not silently merged

QT2 permits a nonnegative source supported outside both complete wrap seams,
independent of m. A concurrent R2 private long-loop link can lie outside both
seams. Such a source may depend on that private link, destroying the conditional
single-link product law used in R1/R2. Conversely a source admitted by the
concurrent complement contract may depend on seam links that QT2 moves.

There are two legitimate interfaces. One may restrict to sources supported in
the intersection of the two fixed complements. Alternatively one may use the
concurrent R3 extension when the source has exactly the specified
`g(R0,H)` form, paying its `2 tanh(Lambda/2)` signed change and checking any
remaining source dependence afresh. Neither contract implies complete physical
source coverage. The smooth Moser construction in QT1 also requires sources
constant in the moved variables or separately established regularity; arbitrary
integrability is not a smoothness hypothesis.

## 6. Quotient and orientation bookkeeping stays essential

Both packets use common-root commutator products and can be formulated without
quotienting individual center signs. The legal global quotient remains
`SU(2)^M/{global +/-}`. Its map to `SO(3)^M` has degree `2^(M-1)`, so replacing one
space by the other drops relative center information. Further, common O(4)
reflections preserve quaternion Gram entries while reversing rank-four volume;
they can change four-factor Wilson traces. This entire rank-four identity and
orbit obstruction was already proved in ETD28B `34ba90ce...` SG3; QT3 is an
inherited control, not a new counted cycle. It remains a useful control on
attempts to implement a cheaper actual transport with Gram-only
coordinates. It neither contradicts conditional Haarization nor attributes
probability to rank-four configurations.

## 7. Integration recommendation

Keep the concurrent actual word transport as an established finite conditional
shape result, with its label entropy explicitly open. Keep QT2 as a concrete
proposal that changes the previously retained information reservoir, with exact
actual action and signed acceptance identities. Use QT1 to choose which
observation really remains fixed and to state the unavoidable class entropy at
that observation. Retain QT3–QT5 as finite constraints on quotient, orientation,
density distortion and smooth implementation.

Do not count the independently overlapping entropy chain rule twice. Do not
count the inherited Bingham/root adapter or the ETD28 `1/3` reference constant as
new cycles. The post-review local cycle count is four, with QT3 excluded because
ETD28B already contains its complete result; no replacement cycle is asserted.
This integration establishes no actual cutoff-uniform signed
rejection estimate, no full source coverage, no physical spectral matching, and
no mass gap. Those statements remain OPEN.

## 8. Later publication-stage check of concurrent WG5

At the parent's request, the new ETD30-WORD-FIBER main entry at `907ed433` section
4.1 was checked, then the specific map in `GEOMETRY-CONTINUATION.md` C5 was read.
This is a scoped proposal-attribution check, not an audit of that packet's
twenty-event ledger, other theorems, or execution archive.

Its C17 is `X_0 -> X_0`, `X_2 -> i X_2`, `X_3 -> j X_3`, in a region integrating
all three 0/2/3 seams. On the coherent exterior this is the same basic map as
QT2 with the identity common frame. Its C18 proves the exact worst raw cost
`2 beta F_4`, and its C19 retains every potentially affected face at arbitrary
exterior. It also states that axes can be transformed together under root
conjugation, and that source ratios must be included if the source changes.

Thus the collective idea, basic left-Haar mechanism, and flat twist-eater
control overlap independently and require shared attribution. QT2's retained
extension is narrower than a new collective strategy: it constructs an explicit
tree-based site-gauge-covariant augmented involution for arbitrary exterior,
provides the exact transverse-tensor/corner action cost, and writes the original
signed scalar as its source-compatible signed rejection. The broader actual
three-seam kernel and the sharp raw worst price belong to the concurrent WG5
source. QT2 does not improve that worst price by an established probability
estimate. Its contribution is an exact signed interface for this shared family
of proposals. This comparison adds no cycle.
