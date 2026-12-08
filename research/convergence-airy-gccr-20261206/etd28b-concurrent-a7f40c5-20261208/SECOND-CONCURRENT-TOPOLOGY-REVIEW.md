# Scoped review of the second concurrent ETD28 packet

2026-12-08. Reviewed immutable commit
`a7f40c598a07e87b6ae8cca5f1bada058b23df69`, files
`research/convergence-airy-gccr-20261206/etd28-signed-quotient-20261208/TORON-HYBRID.md`
and `ERASURE-TOPOLOGY.md`, by `git show` in the isolated checkout.
Reviewer: internal same-model `/root/topology_detector` task. No author files
edited. This review contributes **zero new ETD cycles**.

## Verdict

The stated general constructions and deductions are sound within their
displayed finite conditional/topological scope. Their actual-law limitations
are appropriate and must remain explicit when integrating the packets.
No new execution of the author's checker was performed in this scoped review;
the numerical counts below are not independently promoted.

## 1. Flat toron versus our integrated-star flat control

The periodic field with direction-0 wrap links `P` and all other links `I`
is exactly flat: every seam plaquette contains two cancelling wrap links.
It is in the same nonwrap spanning-tree gauge as the identity field, while
its direction-0 holonomy has half-trace zero instead of one. Conjugation at
the root cannot remove this distinction.

At the chosen private direction-2 wrap link, the affected plaquette is
`U0(x) U2(x+0) U0(x+2)^-1 U2(x)^-1`. The exchanged retained link
`f=U0(x+2)` is a non-tree coordinate and changes exactly this one staple
of the central star. The other five central-star paths do not contain f.
Both original stars have all six path vectors equal to `I`. Swapping f gives
one `P^-1` staple in replica one and one `P` staple in replica two.
Consequently `D=5`, `h=beta sqrt(26)`, and the F0 factor ratio are correct.
The displayed Bessel asymptotic has the correct logarithmic-prefactor sign.

The local minimum-factor activation bound is legitimate: that single retained
coordinate permutation is a legal candidate in the factor's minimum. Other
factors can change too, and the text explicitly retains them in the full law.
Radial normalization cancels between original and hybrid ratios and does not
remove the effect.

This is a meaningful addition to our SG1 pure-gauge control, not simply a
second parameter value in its physical interpretation. Our SG1 demonstrates
locking from removable replica frames, with original per-replica Gram defect
zero. The concurrent toron control survives a common tree-gauge convention;
indeed the **complete original six-staple tuples themselves agree**, yet
hybrids of their constituent links differ. It shows that local path data
alone do not determine the cost of a constituent-link exchange. Global
holonomy and overlapping-path realization must still be retained or paid.

The toron construction belongs to an Abelian subgroup and its U1 analogue
persists. Therefore it is a retained physical-holonomy control, not a
non-Abelian confinement discriminator. Neither exact flatness nor the
conditional activation bound implies nonvanishing probability in the actual
Wilson marginal, a joint active-path envelope, or physical long-range
connectivity. The author correctly makes none of those inferences.

## 2. Erasure topology versus our T1 hidden winding

The cochain `omega23` supported at one deleted full slice is closed on every
cube and pairs only with the ambient 23 coordinate class. Its support consists
of unavailable original plaquettes. Hence its pairing annihilates every
retained two-cycle, including arbitrary folds and mixed-orientation faces.
The ambient 23 class is excluded exactly as claimed.

For pure X erasure with a nonempty proper slice set, the five remaining
coordinate classes survive: 01, 03, 13 contain no direction-2 edges; 02 and
12 can be placed on a retained x3 slice. These classes are independent in
ambient H2. Thus the image dimension is exactly five; the text correctly
does not identify this with the dimension of H2 of the punctured subcomplex.
Additional erasures cannot restore the excluded class.

The mechanism agrees with our T1 cochain `t23+delta sigma`, which relocates
the target support into a hidden-incident face stack. The concurrent theorem
states the more general ambient homology-image conclusion for arbitrary
nonempty full-slice sets and explicitly addresses all retained-face
deformations. Our continuous T1 construction is a different additional
statement: two opposite-m configurations share the full flip-orbit observation
and have maximum deficits zero and `1-cos(pi/w)`, with total action cost kept.

Neither chain restriction nor shared finite support settles the statistical
decoder problem. The concurrent paper explicitly separates gauge invariance,
retained measurability and flip-orbit invariance; that distinction is correct.
Its theorem alone does not prove full-orbit ambiguity, and our deterministic
ambiguity alone does not prove high-probability ambiguity. The joint handoff
should retain both limitations rather than turn their combination into a
Wilson occupation theorem.

## Integration recommendation

Preserve the immutable a7f40c59 authorship and theorem IDs. Attribute the
overlapping cochain mechanism explicitly, retain the stronger toron example
as a separate control, and keep the earlier concurrent 81ca4851 continuous
construction attribution in the existing reconciliation. No external model
review, Gibbs sampling or complete physical gap follows from this scoped
integration.
