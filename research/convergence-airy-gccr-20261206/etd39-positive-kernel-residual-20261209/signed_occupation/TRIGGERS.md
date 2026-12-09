# ETD39 signed occupation — triggers before primary retrieval

Baseline: `22df1319d068a766aaba15e5e0357a74a13317a3`.
All claims start OPEN. Root owns publication and global quota. Inherited
SN1–SN5, R1, SMA20 PM1–PM5 are read; their mechanisms count zero.

## SO1 — 2026-12-09 01:22:02 UTC

Gate: P1-PHYSICAL-WINDOW-SIGNED-LOCAL-TRANSPORT.
Failure: SN3 controls a one-slice actual Doob insertion but explicitly does
not control the normalized joint source Gram on the two endpoints of an
actual finite bridge. Applying its spectral-window bound separately at the
two endpoints leaves a possibly singular joint Gram and loses the actual
normalizer. Target: use genuine interior Wilson variables, with both
endpoint configurations retained, to derive a pointwise bridge-kernel bound
for redundant local inverse-Gram weights. Then determine exactly which
complete endpoint-source matrices it dominates. No endpoint source is to be
declared independent of an interior configuration that it actually uses.
Primary reading to seek: reciprocal/Markov bridge disintegration with fixed
endpoints, and positive-kernel insertion proofs. A plain tensorization or
restatement of SN3 alone receives zero credit.

## SO2 — 2026-12-09 01:22:02 UTC

Failure exposed while trying to use an interior Gram flow for R1: the target
sign is the global matching of two complete physical configurations, while
the paid SN5 flow moves only four links. An untouched gauge-invariant loop
can label the replicas. Need decide whether that surviving detector forbids
any local continuous path implementing the matching deck transformation,
and distinguish this from an internal path reweighting or from a physical
class twist. Primary reading to seek: configuration-space exchange covering
and path lifting proofs. Actual physical-loop detector and its positive
Wilson exceptional-set measure must be paid, rather than asserted from a
finite toy permutation.

## SO3 — 2026-12-09 01:25:54 UTC

Failure: an interior one-replica frame does not control the relative frame
of two replicas after gauge alignment. Holding a chosen relative root
rotation fixed is invalid if a later construction selects that rotation
using the same private links; raw-link comparison would reintroduce gauge
locking. Target the worst alignment directly:
lambda_rel = inf_{O in SO(3), n in S2} sum_i |Ad(A_i) O Ad(B_i)^(-1) O^T n-n|^2.
With four independently Haar-integrated conditional private links in the
first replica, fixed (O,n) has eight small-ball constraints, but optimizing
five parameters may reduce the negative-moment threshold from 2 to 3/2.
Need prove a finite uniform negative moment under the actual bounded-field
bridge law, with exact covering dimensions and the actual source matrix;
generic ambient-dimension nets would destroy the needed p>1 range.
Primary mechanism to seek: quantitative sphere/manifold epsilon-net proofs,
then derive the continuous Hopf-fiber small-ball estimate directly and
return to the physical paired source/bridge law. No unpriced chosen-gauge
independence is allowed.

## SO4 — 2026-12-09 01:27:39 UTC

Failure after the SO3 construction: its p<3/2 relative-frame inverse
threshold is weaker than the inherited one-replica p<2 estimate. It might
be merely a net-loss artifact; using the old p range would give a better
source-gradient scale but has no proof. Target: construct a regular
nine-dimensional degeneracy manifold in the twelve-dimensional space of
four actual relative holonomies, verify its tangent rank exactly, and decide
whether p>=3/2 really diverges under the positive Wilson density.
Primary reading to seek: local tube-volume/constant-rank proof rather than
assuming a dimension count is enough. The actual local holonomy maps and
positive density lower bound must be retained.

## SO5 — 2026-12-09 01:31:14 UTC

Failure after SO3/SO4: four anchors give a sharp p<3/2 threshold and the
uniform-alignment price O(beta^(8p/3)); this is too costly for repeated
relative-frame source transport. A fixed change of moment p cannot repair
that sharp threshold. Target: a physically shrinking patch containing a
growing number of genuine noncofacial private plaquettes, r=O(log beta),
and a normalized frame r^-1 sum_i. Test whether an actual conditional
small-ball/tensorization argument, retaining all endpoint source Gram
weights, pays EVERY fixed inverse moment at O(beta^p), without treating
the unconditioned original patch as independent. Need quantitative
geometry, r-dependent covering/tail constants, and the complete physical
two-copy source consequence. Primary mechanism to seek: small-ball
tensorization and uniform lower bounds by one-sided lower-tail control,
not covariance concentration for an independent surrogate.

## Late intake outcome, 2026-12-09

The trigger entries above are preserved. After reading the concurrent
`c7e803a2dade74b161a27aac43c107afbccc9828` work, SO1 was reduced to zero
new credit because GI2 already contains its pointwise bridge/product
mechanism. SO2–SO5 retain four new returns in total. The public packet is
ETD40-PKR; the historical working identifiers stay unchanged. The later
cached-arXiv re-read of the SO5 primary proof was only a hashable source
refresh and received zero new credit.
