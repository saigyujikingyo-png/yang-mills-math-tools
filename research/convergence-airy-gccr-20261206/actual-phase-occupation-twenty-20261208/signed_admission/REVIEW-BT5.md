# Zero-count same-team review of BT5

Reviewer: `signed_admission`, 2026-12-08. This is a separate-task
same-model derivation, not an outside-model/human audit or a research
cycle. Reviewed sibling file `BT5-ACTUAL-LAW-PRODUCT-OBSTRUCTION.md`.

## Reconstructed arguments

1. For the one-color Gaussian with `rho=1/6`, writing
   `t=sqrt(1-rho^2)`, the square-root-density kernel applied to
   `exp(-x^2/(4t))` gives eigenvalue `sqrt(2t/(1+t))` by direct Gaussian
   integration. Weighted Cauchy--Schwarz using this positive
   eigenfunction proves the global operator-norm bound. Tensoring the
   three colors gives the stated power `3/2` in `a_star`.
2. At aligned parameters the compact action has a unique maximum and
   tangent negative Hessian with two block eigenvalues `5,7`, each in
   three colors. A fixed small chart and the compact outside gap make
   uniqueness and the lower Hessian bound uniform in a sufficiently
   small parameter neighborhood. The separate centered charts preserve
   the product-approximation question. Uniform square-root-density
   convergence follows by localization and dominated convergence in
   fixed dimension six. No growing-dimensional saddle is used.
3. The near-flat witness is correctly normalized:
   `sqrt(10 D_a)+sqrt(10 D_b)+5 sqrt(2 d_shared)<=sqrt(70 D_i)`.
   Its existential reference vector can be the original sampled `u`;
   this proves containment in a retained-parameter event without
   incorrectly declaring that vector retained.
4. Given the exact retained marginal, Hellinger affinity is the retained
   expectation of the product of normalized conditional affinities.
   Markov's inequality on the number of bad blocks needs no outer
   independence. The bound is simultaneous for every conditional
   product replacement with that same outer marginal.

No blocking mathematical error was found in these steps.

## Required scope clarification communicated to the author

The exact disintegration can retain arbitrary exterior sources/caps,
but the inherited actual energy theorem used to obtain occupation is
source-free. A retained-source tilt does not automatically preserve
that energy bound. The TV separation theorem is valid under its
explicit assumption (E); its cited unconditional Wilson instance must
retain the source-free scope. The author was asked to state that
distinction explicitly.

The author subsequently reported adding that clarification to BT5 and
the stream report, including the need to keep any internal source/cap
inside the true eleven-face conditional. This follow-up is an author
response, not a second independent proof or an additional cycle.

This review does not independently audit the prior mean-energy proof,
the complete BT3 geometry, full source coverage, or continuum spectra.
It does not alter any sibling file.
