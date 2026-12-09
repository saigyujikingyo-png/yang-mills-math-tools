# Late intake — ETD35 relative polynomial low-spectrum interface

2026-12-08. Same-team manuscript intake by `joint_block`. **Zero ETD
cycles.** Requested integration tip: `59566bd`.

Read in full the 68-line manuscript
`research/convergence-airy-gccr-20261206/ETD35-RELATIVE-POLYNOMIAL-LOW-SPECTRUM.md`,
including its contract, R1–R6, validation record, failure disclosure, and
routing. No incoming program was executed, no ZIP was replayed, and no
additional research cycle was started. This note reviews the displayed
interfaces, not the unavailable execution bytes or an independent model.

## Finding

No blocking algebraic inconsistency was found in the displayed relative
operator comparison, monotone spectral argument, polynomial projection
bound, or the stated connection to exact continuous Haar arithmetic.
ETD35 adds a useful admission interface for an entire low-energy subspace
in a growing polynomial space. It does not supply contraction in that
space or remove the spatial rank and physical matching obligations.
Its overlap with the inherited positive Poisson envelope and concurrent
rational realization is explicitly acknowledged and is not counted here.

## 1. Relative comparison and the physical operator

The common positive scalar shift is essential when comparing static
magnetic backgrounds. The pointwise relative envelope survives the
positive Gauss integration and restriction of the continuous kernel to
the actual pin domain. It gives
`||(A - A_tilde)|| <= eta lambda0`; it does not by itself give quadratic
form order.

R2 correctly supplies a separate two-stage argument. Replacing only the
ordinary kinetic operator preserves PSD order. Replacing the magnetic
multiplication factor then compares the nonzero eigenvalues through
`L_J^(1/2) M^2 L_J^(1/2)`, rather than asserting the false general form
order `M_J L_J M_J <= M L_J M`. The common center symmetries are needed
to apply this reasoning sector by sector. The normalized enclosure
`|a_j - b_j| <= eta` follows from monotonicity of both the unnormalized
eigenvalues and the Perron root, together with the relative norm error.

For the pinned operator this is a statement on its own Haar domain and
its continuously restricted kernel. It is not restriction of arbitrary
L2 equivalence classes to a null subset. Returning to the original
physical transfer still requires ETD34's separate `E_spec(N)` budget.
The relevant nonvacuum bound includes the neutral second mode and all
seven charged maxima; a local signed channel alone does not cover it.

## 2. What R3 does and does not admit

Since the polynomial operator has range in the degree `D = 5J` space,
the actual operator satisfies

```
||(I - P_D) A|| <= eta lambda0,
||(I - P_D) E_theta(N)|| <= eta / theta^(1/N).
```

The second inequality controls the whole actual low-energy spectral
subspace, including arbitrary linear combinations, with the same Hilbert
norm. It is stronger in scope than testing finitely many selected source
vectors. For the stated energy window `theta = exp(-N a E)`, its factor
is `eta exp(a E)`. Thus no small vacuum denominator or long-time inverse
factor is introduced in this projection estimate.

The projector and the actual transfer must use the same full or pinned
Haar domain and the correct gauge or residual-gauge span. The inequality
does not show that any fixed family of continuum fields spans the low
energy space, does not identify a signed defect observable with a physical
source, and does not control a near-vacuum second eigenvalue inside the
polynomial range. A bound on `qtilde` at fixed positive physical time is
still required.

## 3. Relation to JB4 and SM4/SM5 source matrices

JB4 retains all cross terms of a finite internal polynomial source frame
and compares the two complete local class matrices after an explicit
degree-dependent price `R_int`. SM4/SM5 control finite-degree source
moments under their displayed strong-field exterior hypotheses, with
constants depending on the source degree and moment order. These are
conditional original-Wilson statements; ETD35 instead approximates the
physical Gauss-averaged transfer in operator norm.

They are compatible but do not imply each other's missing hypotheses.
In particular:

- R3 can supply admission into a **growing** polynomial space without
  deriving it from scalar local response or finitely many sampled source
  moments.
- The fixed-degree bounds in JB4 and SM4/SM5 are not uniform bounds for
  all degrees `D = 5J = O(log(1/a))`. Their complete degree dependence
  must be paid before using them on R3's growing space.
- JB4's available factor contains
  `(1 + 6 beta)^(2 sum_i L_i)`. If the degrees grow with beta, the argument
  that a fixed polynomial price is dominated by `exp(-beta)` no longer
  applies. This is a limitation of the present estimate, not a proof
  that all growing source spaces fail.
- Source-free exterior occupation estimates do not automatically become
  full source-Gram estimates on the growing spatial polynomial space.
  The number of spatial links and the full source support also matter.

The local defect label in JB and the physical center/electric sectors
of ETD35 remain distinct objects until an actual source and transfer
matching theorem identifies the relevant maps. JB's retained outside
factor `C_s(R)` must not be discarded in that step.

## 4. Continuous Haar certificates and retained interactions

R4's sphere monomial reduction and rational Haar moments provide a
continuous-group integration mechanism. With a genuine independent
polynomial basis, `G > 0`, and the generalized pair `H = G C G, G` has
the finite operator's nonzero spectrum, with appropriate zero padding.
It is appropriate to use exact inertia for certification. This mechanism
does not replace SU(2) by a finite group or require entrywise positivity
of the coefficient tensors.

The reported R6 certificates concern the original continuous four-edge
one-face graph, with exact rational Gram entries and a disclosed failed
initial Rayleigh denominator. Their displayed factor budget and final
fractions are arithmetically consistent: `F = 6`,
`eta_plus = 3/4096`, and `q + eta_plus` gives the reported bounds.
The executions and checksums are taken as the manuscript's provenance
claims; this intake does not assert that their bytes were reproduced.

This certificate differs from JB's 21-face conditional block. JB retains
twenty additional original external faces and its true exterior law;
R6 is explicitly a smaller graph. Its certified ratio cannot be
transferred to JB or to a periodic four-dimensional Wilson volume by
identifying their loop holonomies. Conversely JB's positive numerical
Haar convolution diagnostics are not exact rational inertia certificates.

The local tensor construction in R4 is compatible with JB5 only when
all common-link contractions and original factors remain. For the full
target sheet, that includes the `8M` mixed faces and the complete `13M`
affected-face integral. Polynomial completion does not legalize a product
of independent elementary-block messages that omits those interactions.

## 5. Spatial rank and remaining target

R5's rank statement concerns the complete approximate range, using
edge-disjoint unpinned plaquette characters. It does not count physical
low-energy eigenvalues. The distinction matters: small per-link degree
can coexist with an exponentially large spatial source space, while the
actual low-energy range might admit a much smaller representation only
after an additional estimate.

The compatible next interface is therefore an actual spatial block or
tensor residual-norm estimate, or a full physical signed-power estimate
with neutral complement control. It must retain the true boundary law,
all center sectors, magnetic weights, source matching, and the pin-to-full
spectral budget. This intake establishes no uniform physical contraction,
continuum limit, or mass gap. All remain **OPEN**.
