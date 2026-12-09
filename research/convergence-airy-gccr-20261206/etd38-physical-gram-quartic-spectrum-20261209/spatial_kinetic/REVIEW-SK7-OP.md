# Independent same-team cold review of SK7

2026-12-09. Reviewer: orbit_physical stream, at root's request.
**Finding: no blocking defect found at the stated fixed one-site graph
scope.** This is a separate same-team analytic review, not an external
model/human audit, Lean run or interval spectral certificate. It adds
zero ETD events and does not upgrade the physical mass-gap status.

The complete `SK7-ACTUAL-CENTER-AGMON-BOUND.md` was read. I also read the
full SK3–SK5 arguments supplying its geometry, trial constant, compact
uncertainty and smoothing, and the complete SK6 proof. The source papers
newly cited by SK7 were not independently reread in this review. Their
mechanism is not needed as an unproved external hypothesis: the actual
weighted identity and quantitative estimates are derived in SK7 and
checked below.

## 1. The object, normalization and raw-kernel step are correct

Every estimate uses the same original `A=MKM`, where K is the product
of three **normalized** Wilson convolutions and M contains all three
commutator faces. Positivity, compactness and `0<A<=I` are retained.
The positive raw Perron vector is invariant by uniqueness under both
simultaneous conjugation and the three center transformations. It is
therefore the physical Perron vector with the same eigenvalue.

The raw pointwise kernel satisfies `a(U,V)<=k(U,V)` because `0<M<=1`.
The proof uses this representation only on invariant trial vectors.
It does not assert the generally unjustified pointwise inequality between
a separately Gauss-averaged kernel and k. The distance weight and every
clipped source are invariant, so this use is legitimate throughout.

## 2. The global barrier holds on all L2 vectors in the physical space

I derived the barrier independently before reading SK7. Apply homogeneous
SK5 smoothing to `Af`, not to a purported inverse image of a weighted
Perron vector. Then

    sqrt(2) int R|Af|^2 <= 9D(f)+(3/beta)||f||^2.

Together with `||f-Af||^2<=D(f)` and `R<=3`, the weighted triangle
inequality gives exactly

    int R|f|^2 <= (9 sqrt(2)+6)D(f)
                   +(3 sqrt(2)/beta)||f||^2.

Thus `C0=9sqrt(2)+6` and `b0=3sqrt(2)/C0` are correct. There is no
assumption that `exp(rho)Omega` belongs to the domain of `A^-1` or a
differential Hamiltonian. The bounded form `I-A` is sufficient.

## 3. The Gamma increment control includes its exact normalization

For one true Wilson increment, `t=1-ReW` has the Gamma(3/2,rate beta)
density multiplied by the nonincreasing factor
`sqrt(2-t) 1_[0,2]`, then normalized. The covariance argument therefore
gives stochastic domination, including the discontinuity at 2. The
three increments are independent because this is the exact kinetic
product kernel, not the interacting vacuum measure.

Using `theta^2<=pi^2 t/2`, the stated domination of
`Z^2=beta sum theta_i^2` by `(pi^2/2)Gamma(9/2,1)` follows. To check
the constant in SK7.4 directly, at `s=1/(2pi^2)` the majorant has

    E[Y exp(sY)]=(9pi^2/4)(4/3)^(11/2).

Multiplication by `alpha^2/2` and by at most `exp(1/2)` gives precisely

    Cm=(9pi^2/8) exp(1/2)(4/3)^(11/2).

The moment comparison uses an increasing function; differentiating an
inequality is not needed. Markov's bound at `s=1/pi^2` gives the stated
`2^(9/2)` tail and the second-moment constant `9pi^2/(4beta)`.

## 4. Weighted Perron identity and localization

Expand both sides of SK7.6 and use `A Omega=lambda0 Omega`; the two
diagonal square terms equal `lambda0 ||w Omega||^2`. This verifies the
factor `1/2` and the sign. For `w=exp(rho)`,

    (w(U)-w(V))^2/[w(U)w(V)]
       =2[cosh(rho(U)-rho(V))-1].

This factor 2 cancels that `1/2`, producing the stated cosh integral.
Symmetry and `g(U)g(V)<=(g(U)^2+g(V)^2)/2` then yield the row bound
with **no extra factor 2**.

The distance to the closed center cap is bounded and 1-Lipschitz on the
compact configuration space, hence `rho=alpha sqrt(beta)distance` is a
legal bounded weight for each beta. Gauss and center invariance preserve
that distance. Combining the barrier with SK7.7 gives the coefficient
`1-lambda0+Cm alpha^2+b0/beta`. The three assigned budgets
`v/8`, `v/4`, `v/8` sum to `v/2`, so the weighted outside norm is at
most the weighted inside norm. The latter is at most one because the
weight equals one there. Thus the factor 2 in SK7.9 is paid by the
**true** interacting Perron measure.

## 5. Character trials, compression and all denominators

The cap geometry is correct: for nearest-center angles,
`theta_i<=pi|u_i|/2`; consequently `R<=1/4` implies product distance
at most `pi/8` from a center triple. A point in N is within `3pi/16`
of that same triple; a further jump smaller than `pi/16` stays within
`pi/4`. Every scalar clipping factor then equals its center sign.

The product trial has Lipschitz constant at most `sqrt(2|S|)<=sqrt6`.
It is already gauge invariant. The physical Gauss projection leaves it
unchanged, and its designated center-character projection leaves it
unchanged. Distinct nonempty S give mutually orthogonal trial vectors
under the actual center-invariant `Omega^2` law. Their A cross terms
also vanish because A commutes with the center action. Thus physical
and character compression incur no hidden loss of rank or norm.

The remaining norm loss is exactly the clipping region:
`||F_S Omega||^2>=1-2exp(-c sqrt(beta))`. It is kept in the Rayleigh
denominator. The proof neither replaces it by one nor resets a class
prior. Orthogonality to the vacuum is exact, not asymptotic.

There is a second factor `1/2` in the trial Dirichlet loss after applying
AM–GM to the Perron product. Independently recomputing the two regions:

    outside N: (1/2)*6*9pi^2/(4beta)*pi(N^c),
    inside N:  (1/2)*4*2^(9/2) exp(-beta/256).

This gives SK7.13. Paying `lambda0>=1/2` and the trial norm squared
at least `1/2` multiplies that bound by at most four, producing exactly

    (54pi^2/beta) exp(-c sqrt(beta))
       +2^(15/2) exp(-beta/256).

Every nonempty S has the same constants. Strictly positive relative
loss at each finite beta follows from the unique strictly positive raw
Perron vector; positivity of A also supplies a nonzero leading eigenvalue
in each of the nontrivial physical character spaces.

## 6. Constants are explicit but extremely conservative

The threshold in SK7.14 pays every hypothesis, including the SK3 beta>=64
condition. With the displayed constants it is approximately

    C*=132.1150,    Cm=89.07638,
    c=0.0024036643, beta0=4.96335e14.

This very large sufficient threshold must not be described as a useful
moderate-coupling numerical estimate. It is an explicit asymptotic
theorem. Direct floating evaluation of its tiny upper bound underflows;
the independent helper stores its logarithm, not a false exact zero.

## 7. Independent helper checks and scope

`REVIEW-SK7-OP-CHECKS.py` exited zero with empty stderr. Its saved JSON
and log record:

- 98 exact Fraction checks of the Perron square/cosh identities on a
  positive two-state operator with the actual chosen Perron root;
- 20 independent continuous **one-link** radial integrals testing the
  Gamma moment majorants;
- 1000 constructed continuous SU(2) cap/jump geometry cases checking
  the clipping identity and center-radius bound;
- direct evaluation of every threshold and displayed constant.

These are review helpers, not substitutes for the analytic inequalities,
full Perron quadrature, physical sampling or an interval spectrum. The
finite two-state check is only an algebra check and is not represented
as a Wilson-model experiment. They add zero research cycles.

The result remains a nonoptimal exponential **upper bound** for seven
electric splittings on the original fixed one-site three-link graph.
It proves neither a matching lower bound nor an optimal tunneling law.
No four-dimensional physical-time matching, growing-geometry control or
continuum mass-gap conclusion follows. The analytic claim retains its
PROVED-DRAFT status after this scoped cold review.
