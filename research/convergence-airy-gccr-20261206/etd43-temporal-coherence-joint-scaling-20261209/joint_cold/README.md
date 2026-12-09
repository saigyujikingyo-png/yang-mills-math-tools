# ETD43 joint cold-limit workstream

**Three retained source-to-return events. All new mathematics remains
PROVED-DRAFT. The physical four-dimensional mass gap remains OPEN.**

Baseline: `09b434494a4fb1aa8c26fca410f9e54113dd3ead`.
Gate: `P1-ACTUAL-THERMAL-BOUNDARY-DRESSED-GLUING`.
Scope: the original free-boundary planar SU(2) magnetic seed and its exact
coarse holonomy, retaining every original face. The associated temporal
kernel is retained exactly when a coordinate change is made; its joint-scale
operator convergence is not proved here.

## Returns

| Event | Actual new result | What it pays |
|---|---|---|
| [JC1](JC1-ACTUAL-SEED-ORTHOGONALITY.md) | One-face Hellinger affinity is `1-1/(32 beta²)+O(beta^-3)`; actual M-face seed fidelity has `-log F=M/(16 beta²)(1+O(beta^-1))` | Proves the existing Gaussian-seed norm step fails along M=L², beta~log L. Covariance retuning leaves the positive fourth-Hermite cost5/(192 beta²). |
| [JC2](JC2-NONLINEAR-SEED-TRANSPORT.md) | A positive cubic radial transport changes the leading affinity loss to2721/(81920 beta⁴); an exact CDF map makes the entire actual seed Gaussian for every finite M,beta | Finite-order repair still has an extensive budget. Exact transport removes that seed budget while explicitly retaining the true nonlinear kinetic kernel. |
| [JC3](JC3-COARSE-HOLONOMY-COMPARISON.md) | Original boundary holonomy is an exact Wilson convolution power; complete Bessel tails give TV-to-Haar control and uniform heat-kernel convergence when M/beta->t>0 | Demonstrates that fine-law orthogonality does not preclude excellent comparison for a retained coarse observable. |

Gaussian covariance optimization is part of JC1. Polynomial transport and
exact quantile completion are part of JC2. They are not split to increase
the event count. Exact moments, numerical checks, internal reviews and source
discovery also count zero. The workstream's aspirational five-return target
is short by two; the root ledger handles the inherited round-wide20 target.

## Why the repair is useful but does not close the dynamics

The fixed-graph proof's actual normalized magnetic seed is precisely the
square root of a product of single-face Wilson densities on a planar disk.
Its Gaussian approximation therefore has a real extensive norm error.
Making a width adjustment cannot erase the fourth Hermite score. The
explicit nonlinear transport postpones that error from M/beta² to M/beta⁴,
but every displayed finite-order budget still diverges on logarithmic bare
coupling paths with polynomially growing spatial size.

The exact radial CDF removes that artificial seed obstruction completely.
The transformed transfer kernel has the exact form

\[
\widetilde A(y,y')=Z_{\rm mag}^{M}
\sqrt{\gamma_M(y)}\,k_{\rm actual}(Q_\beta(y),Q_\beta(y'))
\sqrt{\gamma_M(y')}.
\]

The remaining task is to control this complete nonlinear kinetic operator,
its Perron normalization and fixed physical-time residual at growing
geometry. The map is not a construction of the unknown true vacuum and
does not remove the temporal interactions. In a three-dimensional spatial
slice, face constraints also prevent applying independent face CDF maps
without another exact coordinate construction.

JC3 supplies an important counterweight: when M=L² and beta~log L the
complete fine-law Gaussian approximation fails in total variation, yet
the actual outer holonomy converges to Haar in total variation. A global
probability-norm obstruction is not a physical gap obstruction. The same
coarse convolution mechanism has a U(1) analogue and is not by itself a
non-Abelian mass-generation mechanism.

## Reproduce

```bash
python checks.py --output checks.json
```

Requirements: Python3, SymPy and mpmath; the frozen run used Python3.12.16,
SymPy1.14.0 and mpmath1.3.0, with70 decimal working digits.

* Exact symbolic score cancellation, normalization moments and geometric
  tail identity.
* Seven independently integrated affinity triples on the actual continuous
  SU(2) Haar law, including beta4,8,16,32,64,128,256.
* Twenty exact-CDF inversions with independent finite-difference derivatives.
* Twenty-four independent Haar character integrals;576 Bessel bound checks.
* Fifteen heat comparisons with explicit analytic infinite-tail budgets.
* Four simultaneous-geometry examples computed from the actual one-face
  integrals, not just their leading asymptotics.

The symbolic identities are exact finite algebra. The continuous integrals
are high-precision numerical diagnostics, not rigorous interval enclosures.
The infinite-tail inequalities are proved analytically in JC3; their decimal
evaluations remain floating point. See [checks.json](checks.json),
[stdout](checks.stdout.log), [stderr](checks.stderr.log),
[sources](SOURCES.md), [triggers](TRIGGERS.md) and
[event ledger](EVENTS.json).

## Open inputs

1. A paid joint-scale comparison for the complete nonlinear transformed
   actual kinetic operator, including the real Perron root.
2. An actual three-dimensional spatial construction respecting face
   constraints, boundary charges, multiplicities, phases and all electric
   sectors; planar coordinate independence cannot be assumed there.
3. Complete fixed-physical-time nonvacuum contraction that distinguishes
   four-dimensional non-Abelian dynamics from abelian and massive Gaussian
   controls. No result in this packet alone supplies it.
