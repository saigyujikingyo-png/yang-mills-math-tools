# Audit ledger: fourth Neon reply

Date: 2026-12-06. Review baseline:
`b6d33daa2c06226b2fc0adddb1343af4bbd93a17` on the existing research branch.
Final additive integration also includes the concurrent
`a90178f4f0c8e61969ac3c2705c93301f82f6607` result.

## Claim ledger

| Incoming claim | Result | Evidence or outstanding condition |
|---|---|---|
| Antipodal scalar valleys defeat the inherited collar loss | No repair required | Full-S3 tilted-Haar estimate is uniform in direction and projection plane; focused P0 note |
| Detecting witness iff `t_B` is outside `im D_B` | Passed | Exact orthogonal-complement proof over F2 |
| All admissible detecting witnesses yield the same `chi` | Passed on actual reference support | Compatibility with `[D_B,t_B]` |
| A sign-monopole cube cannot have all faces active | Passed | Pair compatibility with its boundary |
| The same statement automatically defines a global rough-field `w_2` | Not established | Explicit rough SU(2) configuration has a monopole away from a compatible detecting plane |
| Multi-container product under a common positive law | Passed with corrected hypotheses | Full temporal labels, genuine separator, full boundary integration |
| Moving magnetic stacks leaves temporal twist cochains unchanged | Passed | Explicit cochain constant in directions 0 and 1; 6,144 exact face equations |
| Fixed-boundary tube factors can simply drop `k2,k3` | Needs correction | A local relocation changes boundary data |
| Independent small average tube biases multiply | Rejected as a probabilistic inference | Correlated sixteen-factor exact countercontrol |
| Negative local tails automatically cancel global bias | Rejected as an inference | Actual finite Z2 gauge model with zero local signed means and nonzero product mean |
| Triangular adaptive left multiplication preserves Haar | Passed | Conditional Haar invariance; smooth Jacobian not required |
| SU(2) seam map is an involution | Correct order is four | Its square is two physical center-cut flips; SO(3) descent needs lift-independent axes |
| Separate plus/minus director transports force the desired corner flip | Rejected | Exact formula contains `-epsilon2*epsilon3`; flat full-lattice counterexample |
| Corrected common-sign paired seam controls actual action change | Inherited and reviewed | PW1--PW3 keep the missing signs and joint magnetic-bit toggle |
| Arbitrary common positive adjoint background preserves activity domination | Passed conditionally on all activity bounds | Domination constructed before marginalizing constraints |
| Such a background can absorb any link-center-invariant RG term | Rejected | Twist-only terms are center-invariant on links but change the compared partitions |
| Short-loop Peierls bound | Passed under explicit filling and adjacency hypotheses | Weighted connected-set proof and separate analytic review |
| Physical FK critical coupling has been calculated | Not claimed | The displayed coupling range is a conservative sufficient bound |
| CB-3A by itself strictly distinguishes SU(2) from U(1) | Rejected | Same finite theorem applies to every group satisfying its binary-law assumptions |
| Real SU(2) RG enters that range uniformly in cutoff | Open | Complete effective action, relative normalization and tail certificate absent |
| APE smoothing plus fitted Wilson activation samples the exact coarse law | Not established | Need actual pushforward action or relative-ratio error budget |
| Vanishing bare single-face inactivity proves detector tends to one | Rejected as an inference | Correlated deleted-stack example; not a Wilson-law counterexample |
| `1/4097` spatial ascent can now be invoked | Not established | Genuine Wilson gluing, neutral purity and volume extension remain open |

## What was actually executed

All four new scripts were rerun by the root and their outputs matched the
submitted JSON records. See `ROOT-REPLAY.json` for exact versions, hashes
and exit status. The first integration-driver attempt used the wrong
location for the inherited seam script after completing the four new
checks; the path was corrected to `../../../scalar/paired_seam_check.py`
and the complete driver then passed. This was a runner path correction,
not a change to a mathematical test or an accepted failure.

The inherited paired-seam program was also replayed successfully. Its
floating tests are recorded separately from the new Fraction, symbolic
Pauli, and GF(2) controls in `PAIRED-SEAM-REPLAY.txt`.

| New check | Actual scope |
|---|---|
| CB01 | F2 incidence and twist relocation; explicit rough SU(2) links; complete finite Z2 container enumeration |
| CB2 | All 4,096 Q8 corner quadruples; exact flat SU(2) lattices at sizes 2 and 4; no spin cutoff |
| CB3A | 16 mixed positive background laws; 512 joint-inclusion bounds; 96 graphs and 432 rooted sums; deleted stacks; five rational finite Wilson gates |
| RG interface | 16 coarse binary star weights; generated twist-only term; 512 exact ratio-error controls and a saturating case |

The finite Wilson gate is a proved analytic upper bound evaluated by
exact rational arithmetic. It is not a Monte Carlo confidence interval.
Failure of the 60-count gate at beta=1/300 means only that this conservative bound does not
meet the displayed budget; it does not show the actual imbalance exceeds
the budget.

## Independent internal review

The CB-3A connected-set and filling-chain proof was checked by a separate
agent after the derivation; the resulting `CB3A-INDEPENDENT-REVIEW.md`
records a passed verdict and its scope. The root separately read all
CB01, CB2 and CB3A proofs and executed the integration replay.

The RG error lemma received a separate read-only review. It confirmed
the factors in `|F-bar F|<=omega` and the tanh addition formula. It caught
and corrected one scope issue in the illustrative example: the
approximate-model premise is `|bar b|<=1/100000`, since a fitted action
need not inherit the Wilson comparison sign. The bound jointly covers
all temporal labels. This review did not rerun the already completed
RG finite controls.

The later concurrent CB3A.1--4 received a further independent analytic
review in `CONCURRENT-CB3A-REVIEW.md`. The root count restricted to the
twist stack, the critical nonbacktracking supersolution, and the mixed
edge-incidence root budget all passed. The concurrent source was replayed:
12 conditional tube cases, 256 generalized witness/area cases, 16 positive
expansions, 800 exact rational rooted sums, a second seam counterexample,
and the exact critical-tree identities. Floating mixed-budget and RG
examples in that script remain diagnostics, not interval certificates.

The current tighter plaquette certificates are recorded independently as
exact fractions in `CONCURRENT-PLAQUETTE-GATES.json`. They use the same
stricter target `1/40000`; beta=49/10000 passes, beta=1/200 does not.
The lower-activity 60-count table remains a valid, looser cross-check.

The concurrent second seam counterexample was also reviewed: starting
from `(P1,P2,P3)=(B,I,I)` produces `(B,A,B)`, hence both `m12` and `m23`.
Toggling only `m23` leaves the unwanted `m12`. This establishes the need
to control global residual magnetic cohomology as well as the local
paired sign. Pointwise solvability of a center correction is not by
itself a measure-preserving algorithm. A correction depending only on
the SO(3) base and translating the binary fiber can be a legitimate
additional sufficient construction; it is not ruled out here.

These are internal collaborative audits. They are not external peer
review, Fable approval or a formal proof-assistant certificate.

## Limits and next proof obligations

The finite Peierls theorem is uniform in a common center-blind background
once its quantified activity hypothesis holds. Therefore an extra
adjoint-coupling ceiling is **not needed to make this conditional theorem
valid**. An adjoint-driven phase transition can still prevent a proposed
RG estimate from establishing that hypothesis. This distinction avoids
both overstating the result and weakening it unnecessarily.

For the actual problem, three separate missing estimates remain:

1. An exact or relatively certified coarse-action output for every
   required twist, with all center-sensitive rows and tails retained.
2. A physical-scale balance bound through CB-3A, true correlated
   containers, or a paired-seam overlap estimate, uniform in refinement.
3. Neutral heat-trace control, all needed electric-sector comparisons,
   and an actual Wilson spatial extension compatible with the continuum
   limit and the intended physical source space.

This packet makes the first two interfaces explicit; it does not replace
any of these estimates by a name, a fitted coupling or a free-oscillator
calculation.
