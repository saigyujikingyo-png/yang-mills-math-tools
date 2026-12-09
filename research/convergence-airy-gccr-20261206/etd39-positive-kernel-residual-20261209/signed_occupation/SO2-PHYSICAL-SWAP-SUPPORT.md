# SO2 — An exact cycle-rank support floor for a whole physical replica swap

2026-12-09; **PROVED-DRAFT**. This is a restriction on an explicitly
specified operation, not a lower bound on the physical gap or on every
possible signed cancellation algorithm.

## 1. What a local realization would have to do

Let G=(V,E) be the connected original spatial lattice graph. Each edge
carries SU2 in each of two actual replicas, x1 and x2. Work under the
true two-copy vacuum law `pi⊗pi`, or any endpoint/source law absolutely
continuous with respect to it. At finite beta and lattice size the
vacuum density relative to product Haar is smooth and strictly positive.

An operation is supported on a set L⊂E modulo gauge if, for each copy i,
there is a site gauge transformation g_i such that its output y_i agrees
with `g_i·x_i` on every edge outside L. The target here is the WHOLE
physical deck swap:

\[
 [y_1]=[x_2],\qquad[y_2]=[x_1],
 \tag{SO2.1}
\]

where brackets denote site-gauge orbits. L and g_i may depend measurably
on both input configurations. This permits optimal gauge alignment and
adaptive support selection; it is stricter than merely flipping a separate
binary wiring label while leaving all path coordinates unchanged.

## 2. Every surviving cycle is a physical replica detector

Suppose the retained graph `(V,E\L)` contains a simple cycle C. Its
Wilson trace `h_C(x)=Tr(U_C(x))/2` is gauge invariant. Agreement on every
cycle edge gives `h_C(y_i)=h_C(x_i)`. The target (SO2.1) then requires

\[
 h_C(x_1)=h_C(x_2).
 \tag{SO2.2}
\]

For a fixed simple cycle, this equality has zero measure under the
actual two-copy law. Indeed freeze every original link except one edge
of C in the first replica. The holonomy is `L u^(±1) R`; it is a
Haar-preserving bijection of that edge. Its trace under Haar has the
continuous SU2 semicircle density on [-1,1]. A strictly positive smooth
Wilson/vacuum density cannot create atoms. Conditional on the second
replica and the other links, equality to the fixed real value h_C(x2)
therefore has probability zero. Integrating the genuine exterior proves
the assertion. No independence of plaquettes is used.

There are finitely many simple cycles in a finite graph. The union of
their zero-measure equality events is still null. Thus, simultaneously
for EVERY adaptive L, almost every input pair satisfying (SO2.1) must
have a retained forest. Consequently

\[
 \boxed{|L|\ge |E|-|V|+1=b_1(G)\quad\text{almost surely}.}
 \tag{SO2.3}
\]

For the periodic three-dimensional spatial slice with all periods at
least four, `|E|=3|V|`, so this is `|L|>=2|V|+1`. A four-link local
Gram flow cannot implement this operation on a large original slice,
even when its relative frame is nonsingular and even after arbitrary
site-gauge alignment. A composition whose UNION of modified original
edges still leaves a cycle is excluded for the same reason.

This is a gauge-invariant detector, not raw-link coordinate locking.
The same support obstruction exists for a continuous U1 law; it is not
a distinctive sign of non-Abelian confinement.

## 3. Sharpness as a support statement

Fix a maximal spanning tree T. For each replica choose the rooted tree
gauge, with root value I, that sets all tree links to I. The gauge
transformations are explicit products of original tree links. Conditional
on those tree links, every remaining chord coordinate is a left/right
Haar rotation of its original link. This is the exact familiar tree-gauge
map; its Jacobian is one and no physical constraint is deleted.

Swap the two lists of chord coordinates, keep the two tree-link lists,
and transform each output back with its OWN original tree gauge. The
output in replica 1 is gauge equivalent to x2, and conversely. All tree
links agree exactly with the corresponding original input, and only the
`|E\T|=b1(G)` chords were changed. The map is an involution because
its retained tree links, hence its two tree gauges, are unchanged.

Thus (SO2.3) is sharp for this whole-slice physical operation. It is NOT
a statement that performing the chord swap at just one time inside a
Wilson bridge preserves the action. All temporal plaquettes incident
to that slice change their matching; their full weight and the desired
signed response still need payment. No local physical-time intertwining
or sampler gap is inferred.

## 4. Relation to R1 and scope of the exclusion

R1's sign belongs to the two-sheeted covering of unordered complete
physical replica pairs by ordered pairs. A local continuous flow that
ends at the deck-transformed pair is a special case of (SO2.1), hence
is subject to (SO2.3). An untouched loop supplies a continuous ordering
on the region where its two traces differ, so such a flow cannot reverse
the sheet while preserving that detector.

This does NOT exclude (i) a signed integral estimate without an actual
configuration swap, (ii) an internal path rewiring that flips a discrete
matching label and pays all changed weights, (iii) an operation whose
support eventually hits all cycles, or (iv) a partial charge-resolved
exchange, which has the non-involutive Gauss compression already proved
in ETD38 R4. Fixed endpoint pinning may concentrate on equal-trace sets
and needs its own measure; the almost-sure claim here is for the stated
actual positive unpinned laws and their absolutely continuous sources.

## Primary proof mechanism and credit boundary

Fadell–Neuwirth, *Configuration Spaces*, Math. Scand.10 (1962), pp.111–112,
Theorem1 and full local-product/cross-section proof; Allen Hatcher,
*Algebraic Topology*, §1.3 Proposition1.30 and the full covering-lift proof
in §1.1, pp.30–31; Appendix 1.A, Propositions 1A.1–1A.2 and their proofs,
pp.84–85. These clarify that a sheet change is a whole-pair deck
operation rather than a local chart relabeling. The cycle-rank lower
bound, the Haar-null actual Wilson detector, adaptive-support argument
and exact tree-chord sharpness are proved above. Existing maximal-tree
gauge identities are reused with zero separate event credit.
