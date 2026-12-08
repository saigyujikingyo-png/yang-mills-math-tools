# Scoped audit of concurrent ETD31 R5

Read-only review of the supplied `ETD31-ACTUAL-LONG-HOLONOMY-TRANSPORT.md`
from concurrent HEAD `0329d83a`. This audit addresses R5's detour-complement
and relative-entropy logic, not the inherited ETD11 tail theorem or the full
global decoding proof. No author script or claimed check count was replayed.
This is not an additional ETD cycle.

## Conditional mathematical finding

The displayed R5 implication is consistent under its stated unweighted
original pooled coordinate-H law and the inherited joint corrected-face tail
and minimum-syndrome lemma.

Every selected direction-2/3 link is on an even transverse layer. Its parallel
link one step in direction 0 is on the odd layer and is retained, and both
direction-0 connectors are retained. Each pivot mixed face contains only its
own selected link. For the closed target 2-cochain c, assigning
`sigma_e=c(pivot_e)` on selected links and zero elsewhere gives
`P(c)=c+delta sigma`, so P(c) is closed, has the same class, and vanishes on
every pivot. This uses the target cocycle, not a false assumption that the
finite-beta plaquette-sign cochain is already closed.

At a nonpivot face the replacement is a product of the old face and one
transported pivot, with the corresponding central corrections. The SU2 angle
triangle inequality therefore makes pi/4 a sufficient error witness threshold.
Every recorded error has at most two possible original witnesses; one pivot
can witness at most its five other incident faces, and a nonpivot original face
is its own witness once. The reuse bound 6 is conservative. Thus n recorded
errors require at least ceil(n/6) distinct original bad faces, and the bound
`p_rec=min(1,2 p_beta(d*)^(1/6))`, `d*=1-cos(pi/4)`, is consistent.

Conditional on the stated inherited minimum-syndrome surface lemma, the rooted
surface factor `80^A` and witness-subset factor `2^A` give
`6V sum_{A>=d}(160 sqrt(p_rec))^A`. Along the stated refinement this has
logarithm at most `-(d*/48-o(1)) beta d`; the powers 1/6 and 1/2 account for
the constant 48.

## What the entropy statement says

For a decoder measurable in the retained complement R with average error
at most epsilon, the actual Bayes error is no larger, giving
`E_R |b_R| >= 1-2 epsilon`. When epsilon<1/2, convexity and monotonicity of
`K(t)=t log((1+t)/(1-t))` give the mean lower bound
`E_R K(|b_R|) >= K(1-2 epsilon)`.

Every stochastic transport preserving this R and reversing the label has
forward KL at least this mean by data processing; redrawing conditional fibers
attains the appropriate coarse marginal KL. The conclusion is an average over
the actual R marginal, not a lower bound at every R. It does not imply that the
unconditional class bias is large: a retained decoder can identify a balanced
hidden label.

## Distinction from ETD30 and complete-band erasure

R5 freezes a microscopic/projective complement that still contains all the
short detours. ETD30's relative transport instead conditions on specific
projected endpoints/middle data. ETD27 full-band integration removes many more
links; the three-link detours needed by R5 may then be unavailable. The strong
R5 decoder and entropy lower bound cannot be transferred to that smaller
sigma-algebra without proving a new decoder.

There is no contradiction with R4's low-cost reversal of an almost Haar
commutator word: reversing that coarse word while keeping the label fixed
and changing its hidden fibers does not pay for reversing the target class.
Nor does R5 rule out a transport that genuinely changes/integrates enough of
the complement. Arbitrary additional sources would need a fresh tail or
change-of-measure argument; R5 explicitly uses the original unweighted law.

The audit finds no new defect in the scoped conditional chain. Its inherited
tail/topological inputs and the distinction between fixed complements remain
material assumptions.
