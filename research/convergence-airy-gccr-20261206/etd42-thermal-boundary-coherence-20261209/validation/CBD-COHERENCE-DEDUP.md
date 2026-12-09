# Late CBD intake: coherence overlap and retained returns

Date: 2026-12-09. Reviewer: same-model sibling agent
`/root/final_coherence_intake`. This is an internal proof comparison, not an
external model/human review, Lean verification, or a replay of the incoming
packet's programs. No frozen source, proof, check result or manifest was
changed for this review.

Incoming commit:
`8da5f3ff505dde4059d4eb5ff61f67d6458363e4`, full identifier
`ETD40-COHERENT-BOUNDARY-DRESSED-VACUUM` (CBD).

## 1. Material actually read

- Complete CBD main manuscript and `OPEN-INPUTS.md`.
- Complete CBD `boundary_audit/BA3-ACTUAL-CHARGE-COHERENCE.md`, including
  its normalized full S3 harmonic coefficient, Haar orbit isometry,
  nonnegative vector decomposition, charge-atom estimate, arbitrary finite
  charge-set estimate and phase-gradient bound.
- Complete local BW1, BW2, BW3 and BW4 manuscripts.
- Local BC3 through the exact same-marginal/phase-window/Rayleigh arguments
  and phase-energy corollaries; complete BC4 parity-pinching manuscript.

The separate CBD R2 low-curvature orthogonal-vector proof was not retrieved
by this reviewer. Its statement and scope below are taken from the read
main manuscript and are not recorded as a full proof audit. Likewise,
CBD's Gaussian-locality and slab manuscripts are for the infrared review,
not credited as independently audited here.

## 2. BW1: retain the proof, withdraw the new-event count

CBD BA3.1--BA3.4 establish the actual original-plaquette block norm
`||Q_(n+1) W Q_n|| <= 1/2` on the complete orbit space and its positive
amplitude/alignment decomposition. The restriction to physical Gauss
vectors retains all internal multiplicities and original interactions.
Its actual full-window application inherits ETD39's curvature input and
its SD5/reflection-positivity draft hypotheses.

The important overlap is BA3.10, uniform in the location of any finite
set S of s partial-charge labels:

`||Q_S G Q_S||/lambda <= min{1, 3 (C_* s^2/(2 beta))^(1/3)}`.

This is stronger for the present purpose than BW1's inherited
dimension-weighted charge-set bound followed by a kinetic tail cutoff.
It immediately bounds every interval of at most w labels by

`alpha = min{1, 3 (C_* w^2/(2 beta))^(1/3)}`.

BW1's specified channel has the form
`Phi_mu(G)=integral exp(i t N) G exp(-i t N) dmu(t)`, with mu a probability
measure and `mu_hat(k)=0` for `|k|>=w`. Partition the labels into intervals
of length w. Each diagonal interval block of the channel has norm at most
`alpha lambda`, since it is a norm-contractive phase average of that block
of G. Positivity bounds each off-diagonal block by the geometric mean of
the adjacent diagonal bounds; only the main and adjacent interval
diagonals can be nonzero. The scalar tridiagonal comparison therefore gives

`||Phi_mu(G)||/lambda <= min{1, 9 (C_* w^2/(2 beta))^(1/3)}`.

In particular, `w=o(sqrt(beta))` implies the whole averaged operator loses
its Perron scale. Shifted-bin pinching and the Fejer average satisfy the
same conclusion directly with the sharper factor 3 instead of 9. The
result still concerns these specified phase-average approximations, not
every independently optimized band matrix.

**Counting decision: BW1 = 0 new event.** Its complete-operator packaging
and independently worked tail proof remain useful implementation material,
but after BA3 arrives the model-specific obstacle is covered by a stronger
input and the remaining block argument is a short direct consequence. Do
not count this deduction as another return. Do not replace BA3's inherited
full-window assumptions with an unconditional statement.

## 3. BW2, BW3 and BW4: distinct retained returns

| Local return | Why CBD does not cover it | Count recommendation |
|---|---|---:|
| BW2 | Actual kinetic-tilt operator moments yield a bounded double commutator; an explicit positive fourth-power Jackson phase channel has finite charge bandwidth and full Perron-relative norm error `C_J beta/w^2`. This is an upper approximation theorem and needs no ETD39 full-window/RP input. BA3 instead controls low-window vectors and charge-set compression. | 1 |
| BW3 | The actual one-face Jackson-filter cold kernel has strict root loss at each finite thermal-width multiple, with leading constant `C_0>0`, and a strictly positive leading change of the normalized nonvacuum eigenvalue ratio. CBD has no analysis of this channel or this normalized spectral distortion. | 1 |
| BW4 | The full rooted angular comparison, retained correlated bridge/Gauss channel, and exact many-switch filtered norm product prove an extensive approximation price on the connected continuous Wilson cactus. CBD's recurrence normalization overlaps one ingredient, but it does not establish this collective filtered operator identity. | 1 |

BW2 positivity is Hilbert-space operator positivity, not a new positive
coordinate kernel or Wilson probability law. BW3/BW4 use the stated
successive cold limits and do not establish a joint `beta~log L` estimate.
Their Abelian analogues and finite/control geometries remain explicit.
No modification of those scopes is warranted by this intake.

## 4. BC3 and BC4 remain zero; CBD R2 receives credit

The central phase and parity content was already deduplicated against
BCV-IR1/IR2. CBD R1 reports that same overlap and independently assigns its
own event zero. The two full regional density matrices and the phase-energy
corollaries do not justify restoring BC3 or BC4 to the new-event count.

CBD R2 states a stronger, different reverse test: it constructs a smooth
charge phase with exactly zero actual-vacuum overlap while preserving both
complete marginals and all spatial plaquette deficits at order `1/beta`.
Its proof depends only on the vacuum curvature input rather than the
full-window RP theorem. This is credited to CBD, not local BC3/BW1, and
must not be represented as a fixed physical-energy-window vector. The
complete R2 proof has not been audited in this review.

## 5. Result for central accounting and next gate

For this reviewer’s subset, withdraw one further event (BW1) from the
pre-CBD ledger, keep BW2/BW3/BW4, and retain BC1--BC4 and BD1 at their
already-zero statuses. Infrared overlap is decided by the separate IR
intake. The central final ledger supersedes historical local event files;
there is no reason to rewrite frozen code or its checksums.

The surviving constructive inputs are a paid full-operator coherence band
and the finite-graph complete-spectrum certificate, not a new four-
dimensional mass bound. CBD's stronger local coherence constraints and
orthogonal small-curvature trial reinforce the need to prove the SAME
actual joint trial's Perron reserve and complete nonvacuum contraction at
fixed physical time, with growing geometry and multiplicities retained.
`P1-ACTUAL-THERMAL-BOUNDARY-DRESSED-GLUING` remains OPEN.
