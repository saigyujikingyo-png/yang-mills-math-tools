# Scoped cold review of PS1 and PS4

Reviewer: sibling agent `cycle_physics`, same model family, 2026-12-08 project date.
This is a **zero-cycle proof review**, not independent external-model or Lean
validation. The complete PS1 and PS4 drafts were read.

## PS1: sparse bare sources and the physical spectral limit

The finite-time trace formula, fixed-lattice Perron limit, passage from
bounded gauge-invariant observables to the full source `L2` closure,
duality bound `||P Pi_Gamma|| <= delta`, low-energy overlap estimate, and
Hamiltonian Jensen lower bound check correctly. No continuum/vacuum limit
exchange or common centering of different measures is silently used.

One hypothesis clarification was requested: disjoint fine edges alone,
for arbitrary straight paths, do not prohibit two perpendicular paths
crossing at an interior even vertex. Such a crossing could select two
edges of one plaquette. The inherited ETD32 argument applies to the
rectangular coordinate mesh with perpendicular paths at coarse mesh
coordinates, or to the corresponding explicit no-interior-crossing
hypothesis. The PS1 wording should state that geometry rather than rely
only on fine-edge disjointness. This is a source-incidence condition, not
a change to the spectral proof.

No other substantive defect was found. The all-source statement is
properly confined to the specified graph source space, and its failure
to approximate bounded physical energy states is not advertised as a
physical mass gap.

Resolution: the author subsequently made the rectangular Cartesian mesh
and absence of interior crossings explicit. The requested incidence
clarification is therefore resolved.

## PS4: exact Maxwell reflection guard

The heat-flow covariance has the displayed error-function form. Its
second derivative at zero is strictly negative. For the two nominal
positive times, the quadratic reflection form has leading term
`C_s''(0) epsilon^2`; the absolute fourth-order remainder coefficient
`217/12` and the sufficient range `6 |C_s''(0)| / (217 M4)` are correct.
The leading determinant has coefficient `C_s(0) C_s''(0)`.

The distinction between a nonlocal flowed insertion and a functional
supported in positive original time is explicit. The original Maxwell
measure has not lost reflection positivity. Spatial-only heat flow
retains a positive spectral atom and passes the same two-time test.
No interacting nonperturbative error or gap estimate is imported.

The author subsequently identified this Maxwell reflection example as an
ETD16 result. It is a zero-count regression, not a fresh research return.
The actual replacement PS4 theorem was reviewed separately below.

## Current PS4: original flow locality and positive-half physical price

The complete `PS4-POSITIVE-HALF-FLOW-PRICE.md` draft was read. No substantive
defect found in the displayed deterministic and original-law theorems.

1. For a single plaquette and unit-round sphere metrics, each diagonal
   Hessian block is a scalar of absolute value at most one. The mixed
   bilinear block is a quaternion-product derivative bounded by one.
   Six incident faces and four distinct links per face give row sum 24.
2. Parallel transport along each actual flow trajectory trivializes the
   first-variation equation without adding an uncontrolled term. Iterated
   Volterra integration is dominated entrywise by `exp(tau N)`. The
   interaction distance then removes all powers below `d`; row sums give
   the stated factorial tail with parameter `24 tau`.
3. The exterior-only product geodesic moves each exterior link by at most
   the unit-sphere diameter `pi`. The resulting conditional oscillation
   estimate gives the displayed `pi L_S T_d` bound after averaging under
   the **actual** Wilson conditional law. The symmetries preserve both the
   measure and retained sigma algebra, so conditional projection preserves
   gauge invariance and each compatible global electric character.
4. Ordinary conditional orthogonality is used only for the ordinary
   variance identity. The physical reflection Gram keeps its distinct
   possibly-null denominator. Unitarity of reflection gives the stated
   absolute scalar and matrix errors; no physical Gram lower bound is
   silently obtained from ordinary variance.
5. The Poisson Chernoff estimate and sufficient collar `d >= 48 e tau`
   are correct. The fixed-physical-flow refinement argument describes a
   failure of this worst-case bound, not a lower bound on the actual
   localization error or a general impossibility result for gradient flow.

This outgoing review is still zero-cycle and same-model. It does not
certify an actual-law diffusive influence estimate, low-energy source
coverage, or a physical mass gap.
