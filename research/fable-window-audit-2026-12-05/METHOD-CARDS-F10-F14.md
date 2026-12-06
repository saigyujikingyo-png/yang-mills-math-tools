# Method cards F10–F14 (Fable, COL-81–86 cold audit, 2026-12-06)

Numbering continues the local `F` series (`METHOD-CARDS-F1-F5.md`, `PROPOSALS-F6-F9.md`). Each card carries
the four review fields of the repository. Sources and proofs are in `AUDIT-COL81-86.md`; test ids refer
to `col81_86_audit/`. **No mass gap is claimed.** F10–F13 are proved tools with stated scope; F14 is a
prediction and a measurement protocol, `OPEN`.

## F10 — Slice baseline for loss comparisons (Lemmas S, S′, R)

For a stationary reversible chain with `P >= 0`, an observation that contains a time slice at distance
`k` from the source has loss `I - Q*Q <= I - P^(2k)`, whatever the conditional law of the rest. If only
the cells of the adjacent slice are recorded and the transition density varies by at most `e^D` inside a
cell, the loss is at most `[1 + (e^D - 1)^2/2](I - P^2)`. Conversely an observation of rank `n` that
satisfies `I - (Q P^l)*(Q P^l) <= C (I - P^s) + eta` forces `lambda_(n+1)(P)^s <= 1 - (1 - eta)/C`. Source:
section 3.

- 正向衔接: a two-line gate for every observation design: "buffer `k` between source and recorded
  slices: …; labels: … against the one-slice baseline `M^N`". It turns (83.3), (86.2) and (91.5) into
  `min{1 - x^(2k), 2(1 - x^s)}` and shows where the Riccati contraction of the packets carries information
  (`k > s`; for `k = 2s`, `x^s > 0.5437`). Lemma R converts a proved bound of type (86.3) into the number
  of labels a successful scheme must keep: the number of eigenvalues of `P^s` above the pivot.
- 怀疑派核查: Lemma S is monotonicity of conditional variance and uses nothing else. Lemma S′ needs the
  ratio bound pointwise in the cell; for the Wilson pair `D <= 2 beta N eta`, extensive in the number `N` of
  links, so the cells shrink with the volume and the baseline `M^N` is itself enormous. The card says
  only that a scheme recording more than this has not yet compressed anything. The converse in Lemma R
  needs `C >= 1` and `2l <= s`.
- 反例或否证条件: a reversible chain and an observation containing a slice at distance `k` with loss
  above `I - P^(2k)`; a partition with ratio bound `D` and loss above the constant of Lemma S′; a rank-`n`
  observation with a pivot below `lambda_(n+1)^s`.
- 复算入口: `python3 -B col81_86_audit/check_col81_83.py` (C6, C7) and
  `python3 -B col81_86_audit/check_col84_86.py` (F5, F6; G3, G4 for the application to COL-97).

## F11 — Exact floor of a covariant Laplacian from its Bloch symbol; frames at the magnetic length (Lemmas Λ, M)

For a constant non-commuting `SU(2)` background (`U = exp(theta i)`, `V = exp(theta j)`) the adjoint covariant
Laplacian of a plane is the matrix multiplier `K(k) = 4 sum_mu sin^2((k_mu + 2 theta S_mu)/2)`. Its floor is
`(7/4) theta^2 + O(theta^4)`, proportional to the field strength as for a Landau level, while frames built
from elementary loops see `theta^6`. For square loops of side `l` through each vertex,
`16 l^2 E_cov >= sum_v xi_v^T L_v^(l) xi_v` on any plane; for the constant background the best side is
`0.62/theta` and gives `0.26 theta^2`. Source: section 4.

- 正向衔接: replaces the "scale limitation" of 83a. With plaquette defect of order `1/beta` the floor is
  `beta Lambda ~ 1.24 beta^(1/2)`; the worked example of 83a closes at lag one (`rho = 0.412`). The loop
  inequality at general `l` is a tool for any background: choose the scale at which the loop Gram is best.
- 怀疑派核查: the scope is a frozen, static, coherent background. At Wilson equilibrium the field is not
  coherent over the magnetic length: the median of `beta lambda_min(L^(l))/l^2` falls from `1.50` (`l = 1`)
  to `0.69` (`l = 2`) and `0.33` (`l = 3`) at `beta = 2.5`, and the block floor is `beta Lambda_B = O(1)`
  (section 8). The expansion is second-order perturbation theory, checked numerically up to `theta = 0.3`.
- 反例或否证条件: a torus whose floor is below `Lambda(theta)`; a plane violating
  `16 l^2 E_cov >= sum_v L_v^(l)`; a `theta` at which `Lambda/theta^2 - 7/4` is not `O(theta^2)`.
- 复算入口: `python3 -B col81_86_audit/check_col81_83.py` (C3–C5); tables `C3_exact_floor`,
  `C3_torus_floor_theta0`, `C5_with_exact_floor` in `check_col81_83.json`.

## F12 — Sharp anchors: tube constant, tail for `k` loops, exact conflict graph (Lemmas T, K, section 5.3)

Tilted Haar tube: `Pr(|Pi_E U| <= t) <= m_2(r) t^2` for all `t <= 1`, `m_2(r) = r I_0(r)/(2 I_1(r)) <= 1 + r/2`,
attained. Axis lemma for any number of loops: `min_i N_i <= 2 lambda_min(M)`. Hence for `k` conditionally
independent private loops `Pr(lambda_min L_v <= u) <= k (m_2 u/2)^(k-1)/(k-1)!`. The conflicts between anchor
tests are enumerated on the four-dimensional lattice instead of being bounded by a distance rule: two-loop
tests conflict exactly at `(0, +-1)`, `+-(1,1)`, `+-(1,2)`, `+-(1,3)`, so `y mod 4` is a proper colouring and four
colours are necessary.

- 正向衔接: (84.2) becomes `16 eps^2`; (84.3) becomes `2q delta_B I + 4q (I - P)` with `q = 8` or `16`
  space-time colours in place of 98; the block factor of (89.3) becomes `2^(-B^2/4)`; four loops give
  `mu = [5B^2/4 + 890 beta]^-1`. The constant of Lemma B (`AUDIT-COL63-64.md`) improves from `27/8` to `3/2`.
  The recipe (enumerate the conflict graph, then colour it) applies to any local randomised test.
- 怀疑派核查: the constant of Lemma T is attained (`H` orthogonal to `E`, `t -> 0`); the constant 2 of
  Lemma K is sharp for `k = 2` and the exponent `k - 1` is sharp, but for `k >= 3` the constant was only
  compared with Monte Carlo (largest ratios `0.24`, `0.13`). The colourings need side lengths divisible
  by 4 (and by 2 in the first direction for four loops) and time parity. None of this changes the order
  of magnitude of `mu`, which stays far below the measured floor.
- 反例或否证条件: a tilt and a plane with tube probability above `m_2 t^2`; axes with
  `min_i N_i > 2 lambda_min(M)`; a conflicting pair of tests with the same colour; an empirical tail above
  the bound of Lemma K.
- 复算入口: `python3 -B col81_86_audit/check_col84_86.py` (D1–D8, G2).

## F13 — Deletion budget: cap ceiling and the race of constants (section 7)

In a guarded scheme a site can be free only if its link lies in a cap of geodesic radius `r` around a
frame that does not depend on that link. Given all other links the link is tilted Haar with `|H| <= 6 beta`,
so the expected free fraction is at most the mass of the mode-centred cap,
`cap(6 beta, r) ~ sqrt(2/pi) x^3/3`, `x = r sqrt(6 beta)`. A convexity proof with chart constant `C` (`C = 5` in
(85.1)) needs `beta mu > 8 (C + 1) x^2/6` at large `beta`.

- 正向衔接: one number decides whether a guarded scheme deletes anything: `x`, the cap radius in natural
  standard deviations. It is `1.5e-89` for COL-84–85 and `1.2e-3` for COL-89; a useful scheme needs `x` of
  order one, hence `beta mu >= 8` (`C = 5`) or `2.2` (`C = 0.67`), against a measured floor `beta Lambda_B` of
  `0.4` to `1.15`. This is the target any replacement of the anchor argument has to meet.
- 怀疑派核查: the ceiling is an upper bound on the free fraction, valid for every frame that is a
  function of the other links, including frames at a conditional minimiser; it is not an estimate of the
  fraction. The budget inequality is specific to link charts with a pointwise Hessian bound. The value
  `0.67` is a search result, and the measured floors are short runs on `12^4`.
- 反例或否证条件: a guarded scheme whose measured free fraction exceeds `cap(6 beta, r)`; a chart in which
  positivity of the Hessian on caps of `x` standard deviations does not require
  `beta mu > 8 (C + 1) x^2/6`.
- 复算入口: `python3 -B col81_86_audit/check_col84_86.py` (F1–F4); tables `F3_ceiling_with_measured_floor`,
  `F3_ceiling_with_col89_mu`, `F3_budget_needed_for_natural_caps` in `check_col84_86.json`.

## F14 — Natural-scale layer test (`OPEN`: a prediction and a measurement protocol)

The conditional law of a released layer given its complement is a three-dimensional sigma model in a
frozen non-Abelian background. Linearised at the conditional minimiser its slice Hessian has floor
`beta Lambda` and its time blocks are `beta`, `-beta`, so the message recursion of (81.2)–(81.4), which is
sharp for the Gaussian chain (section 6), predicts an adjacent-slice correlation `e^(-theta)` with
`2 cosh theta = 2 + Lambda`. With the plane floors measured in section 8 (`beta Lambda = 0.97`, `1.08`, `1.15`)
this is `0.54`, `0.60`, `0.71` at `beta = 2.5, 4, 10`: a conditional correlation time `1/theta` of `1.6`, `1.9`,
`3.0` lattice steps, about `sqrt(beta)`. Source: sections 6, 7.3, 8.

- 正向衔接: decides between two continuations. If frames at the conditional minimiser admit caps of
  about one standard deviation with a positive Hessian, the convex route of COL-81–86 reopens with
  non-empty deletion and lags of a few steps. If not, the layer has to be treated without pointwise
  convexity (renormalised potential, stochastic localisation), and the prediction above is the number
  such a method has to reproduce.
- 怀疑派核查: nothing here is proved for the layer. The prediction is Gaussian; the floors were
  measured for the adjoint Laplacian of one plane of an equilibrium configuration, not for the Hessian
  at the minimiser between two different planes; the minimiser need not be unique. The statement is
  about typical frozen configurations, which is the pattern of the conjecture refuted by COL-87b.
- 反例或否证条件: a measured adjacent-slice canonical correlation of the conditional layer clearly above
  `e^(-theta)` (slow non-convex modes); an admissible cap radius below a tenth of a standard deviation at
  the minimiser (link-chart convexity closed); several minimisers of comparable action on typical
  configurations.
- 复算入口: not run. Protocol in `CODEX-HANDOFF.md` (tickets after the COL-81–86 audit, P1 and P2).
  Building blocks: `col81_86_audit/wilson_plane.py` (heat bath, floors), `qlib.py` (`cov_laplacian`,
  `best_ell`), test E6 (the Gaussian chain attains the bound).
