# ETD35 signed transport: live triggers, before retrieval

Base: afbccabc773be13c5164844eda5b67dc888bc015. Prior QT2 is inherited.

## ST1: auxiliary Haar axes need not yield useful acceptance even at zero curvature

Attempt: use QT2's exact zero-cost trivial-flat to twist-eater pair plus actual small plaquette energy to deduce a high acceptance bound. Obstacle encountered algebraically: corrected-flat untwisted torons X=exp(alpha n), Y=exp(gamma n) carry nontrivial commuting holonomy. Left multiplication by an anticommuting pair a,b need not produce an anticommuting pair aX,bY. For generic alpha,gamma no auxiliary orientation makes both outputs traceless and orthogonal. Need a rigorous full-action lower cost and continuous Haar-axis integral, rather than a worst raw-coordinate mismatch. Search target: SU(2) character/commutator trace identities and flat torus moduli; spherical endpoint Laplace asymptotics.

## ST2: fixed anticommuting multipliers miss flat toron moduli

ST1 gives a strictly positive complete action loss at every auxiliary orientation for generic commuting holonomies. Attempted repair by choosing a better orientation cannot work. The remaining candidate is to integrate the entire independent collective-left SU(2) action on each seam. Obstacle: a general group average can hide the original Haar disintegration and all mixed corner actions. Need an exact finite-coordinate orbit model, including arbitrary actual exterior and source weights. Search target: Bingham distributions on spheres, Haar disintegration, quadratic matrix integrals; the new result must derive the full original plaquette polynomial, not merely invoke a reference integral.

## ST3: an exact orbital Bingham kernel still suffers orientation mismatch

ST2 yields actual conditional matrices M_s(Q), but direct root identity/half-turn comparison pays raw matrix differences even when the normalized conditionals differ only by an orthogonal eigenframe. Need optimize only maps P->O(Q)P that keep the frozen Q and invariant shape data, so Haar preservation is exact. Search target: von Neumann trace rearrangement, Ky Fan majorization, Bingham partition convexity. Return must give the exact optimum over O(4), preserve scalar shifts and legal source conditions, and distinguish a conditional shape improvement from the actual class partition ratio.

## ST4: high scalar acceptance does not carry sources moved by a toron map

ST2/ST3 move root holonomies and therefore generally move physical source amplitudes crossing a seam. QT2's matrix identity assumed pointwise invariant amplitudes. The inherited ETD28B signed-source adapter shows covariance/off-diagonal hazards but does not give a finite accepted-flux source-defect identity. Need retain the source products at both ends of the actual accepted flux, with a quantitative full-frame bound that does not divide by individual source/class masses. Search target: reversible Metropolis Dirichlet forms and involution even/odd projections. Return must pay finite source displacement, not reuse ETD33 infinitesimal Ward estimates as if displacement were free.

## ST5: can full acceptance plus source-space covariance replace pointwise invariance?

ST4's exact accepted-flux formula contains even/odd amplitude interference. An attempted simplification would only require the finite source space to be stable under the involution, or infer a source-uniform bound from perfect scalar acceptance. The old ETD28B counterexample is an abstract factor model and does not settle whether this failure occurs inside a complete isotropic Wilson conditional. Need an explicit original 4D geometry whose five non-target staples cancel, whose other target-stack score is zero, and whose gauge-invariant source remains target-label independent. Search target: exact SU(2) one-link heatbath/von Mises–Fisher moments and exponential-family covariance; no typical-exterior or continuum conclusion may be inferred.
