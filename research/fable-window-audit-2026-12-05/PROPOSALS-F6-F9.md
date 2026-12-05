# Proposals F6–F9 — new gates, a positive control, and two tools (Fable, 2026-12-05)

Independent Claude Fable 5.2 session. Numbering continues the local `F` series of
`METHOD-CARDS-F1-F5.md`. Each card states what is **proved here**, what is **computed here**, what is
**quoted from the literature** and what is `OPEN` or `CONJECTURE`, and carries the four review fields of the
repository. Every number is reproduced by `gccr_audit/calibrate_proposals.py` (20 checks, 0 failed, about 25
seconds; tables in `calibrate_proposals.json`).

**No mass gap is claimed.** None of the cards closes the open step (retained positivity uniform in the
volume). They are meant to make the next attempts cheaper to test and harder to fool oneself with, and to
remove two artificial constraints (`e^(2 beta)` time separations, lattice-scale labels) from the GCCR line.

Why these four. The audit (`AUDIT-GCCR.md`) found the GCCR inequalities correct but (i) valid verbatim
for `U(1)`, (ii) limited by worst-label contraction bounds that are attained by atypical labels, and
(iii) formulated with lattice-scale labels, so that the retained operator is as hard as the original one.
F6 and F7 are controls for (i); F8 addresses (iii); F9 addresses (ii).

---

## F6 — Shadow gates: the Abelian shadow and the five-dimensional shadow (negative controls)

A proof step counts toward the four-dimensional non-Abelian gap only if it stops being true in at least
one of two neighbouring theories where the conclusion is false or believed false:

* **Abelian shadow**: compact `U(1)` in four dimensions at large `beta` (Coulomb phase, no exponential
  clustering: Guth 1980, Fröhlich–Spencer 1982, for the Villain form — quoted). The discriminating regime is
  spatial size `L -> infinity` at fixed lattice spacing; at fixed physical volume a free photon also has a
  gap `2 pi/l`.
* **Five-dimensional shadow**: `SU(2)` in five dimensions at large `beta` (a deconfined weak-coupling phase
  behind a first-order transition; numerical evidence going back to Creutz 1979 — quoted from memory, to be
  checked before citing; not a theorem).

Proved here: nothing beyond the classification. Computed here: the `U(1)` link kernel has ratio
`I_1/I_0 = 1 - 1/(2 beta) - …`, memory `2 beta` steps, the same power law as `SU(2)` (S8); every inequality of
COL-66–80 has a `U(1)` version with the same proof (table in `AUDIT-GCCR.md` 4.1), and none of them uses
the dimension. So both shadows pass through the whole audited chain, and the group and the dimension
currently enter only through the scale contract `beta(a) ~ c log(1/a)`.

- 正向衔接: a one-line gate for every future packet: "hypothesis that fails for `U(1)_4`: …; hypothesis
  that fails for `SU(2)_5`: …". It localises the missing idea: the retained positivity must use the
  self-interaction of the gauge field (quartic toron potential, centre structure, or the Haar density as in
  F7) and the marginality of four dimensions.
- 怀疑派核查: the gate is necessary, not sufficient. In three dimensions compact `U(1)` does have a gap
  (Polyakov; Göpfert–Mack 1982 — quoted from memory), so the Abelian shadow is specific to four dimensions and must not
  be used against three-dimensional arguments. The five-dimensional statement is numerical.
- 反例或否证条件: the gate would be wrong as a tool if a step valid for `U(1)_4` at large `beta` implied a
  bound uniform in `L`; that would contradict the quoted theorems. A packet falsifies its own claim of
  progress if it cannot name the failing hypothesis.
- 复算入口: `AUDIT-GCCR.md` 4.1; `calibrate_proposals.py` S8, table `u1_shadow_link_kernel`.

## F7 — Hierarchical positive control (Migdal–Kadanoff lattice)

On a hierarchical lattice of Migdal–Kadanoff type the renormalisation recursion is exact and the theory
is a one-plaquette class function `f`. For `d = 4` and scale factor 2 one step is: decimation
`c_j -> c_j^4` on the character coefficients (four plaquettes in series), then bond moving `f -> f^4` (four
plaquettes in parallel). For these models confinement and lower bounds on the mass gap at every coupling
are theorems (Ito 1985; Müller–Schiemann 1985, 1988 — quoted from abstracts). They are therefore a
**positive control**: a proposed chain of estimates should close there with explicit constants, where the
answer is known.

Computed here (MK1, MK2, table `mk_hierarchical_flow`), with `beta_eff` defined by the fundamental character
coefficient:

| start | `SU(2)`: `beta_eff` after 1, 2, 3, … steps | `U(1)`: `beta_eff` after 1, 2, …, 12 steps |
|---|---|---|
| 16 | 15.12, 14.10, 13.08, 12.05, …, 0.78 (step 14) | 16.097, 16.103, …, 16.103 |
| 8 | 7.06, 6.00, 4.91, 3.78, 2.52, 1.06, 0.07 | 8.102, 8.108, …, 8.109 |
| 4 | 2.82, 1.40, 0.18 | 4.121, 4.128, …, 4.126 |

`SU(2)` loses `1.01`–`1.03` per step and reaches strong coupling after about `beta_0` steps; `U(1)` stays where
it is. The mechanism is one line: for the heat kernel on `S^3`, four-fold convolution gives `K_(4t)`, and
`K_(4t)^4 ∝ (theta/sin theta)^4 exp(-theta^2/(4t)) = (theta/sin theta) exp(-theta^2/(4t) + theta^2/2 + O(theta^4))`,
i.e. `beta -> beta - 1 + O(1/beta)`; the decrement is the Haar density factor `(theta/sin theta)^3`. For `U(1)` the
factor is absent and the periodised Gaussian is reproduced up to terms `e^(-c beta)`. In the hierarchical model
this factor *is* asymptotic freedom, and it is the only place where the group enters.

- 正向衔接: (a) it is the exactly solvable instance of F8: the block label is the coarse plaquette
  holonomy, the retained Schur complement is the same model one scale up, and the chain closes by
  iteration down to strong coupling; (b) it shows what a non-Abelian input looks like in an estimate that
  is otherwise group-blind — a measure factor that makes each elimination step lose a fixed amount of
  coupling; (c) proposed ticket: evaluate the GCCR quantities (pivot of one elimination step, scale
  contract, number of steps) along this flow with interval arithmetic.
- 怀疑派核查: Migdal–Kadanoff is not the Wilson theory; its decrement (`1` per factor 2, i.e.
  `beta ~ 1.44 log(1/a)`) is about four times the one-loop value `0.37 log(1/a)`. The hierarchical `U(1)` model
  at `beta_0 = 2.3` also flows to strong coupling (in 8 steps) and at `beta_0 = 4` drifts by `0.003` in 15 steps:
  the recursion does not have a true Coulomb phase, only an exponentially slow flow. The control tests
  bookkeeping and constants, not truth in four dimensions.
- 反例或否证条件: a chain of estimates that needs time separations `e^(2 beta)` or lattice-scale labels will
  fail to close in the hierarchical model within `beta_0` steps; that failure is then a property of the
  estimates, not of the theory. The card is falsified if the recursion above is not the exact recursion of
  the cited hierarchical models (the order of the two operations is a convention; both orders give the
  same decrement to leading order — not checked here beyond the stated order).
- 复算入口: `calibrate_proposals.py` MK1, MK2 (`mk_flow_su2`, `mk_flow_u1`).

## F8 — Block-scale labels with exact nested Schur complements

GCCR observes labels at the lattice scale (cells of mesh `eta`, single carriers), so the retained operator
is again a lattice-scale object and all the difficulty stays in it. Proposal: take as labels the block
averages at a scale `B`, use the exact equivalence (67.2) (`P^s <= zeta` on the non-vacuum space iff the
Schur complement of the retained block is nonnegative) and bound the omitted pivot by the conditional
canonical correlation of the fine fluctuations across a time lag `s` given the block labels. The retained
operator is then the transfer operator of the block-label process: the same kind of object one scale up,
so that the step can be iterated (as it is, exactly, in F7).

Computed here, in the free scalar control (cubic blocks of side `B`, all functions of the block averages
retained; B1–B4, table `block_pivot_gaussian`):

| `B` | pivot at lag 1 | lag `B` | lag `2B` | lag `4B` |
|---|---|---|---|---|
| 2 | 0.268 | 0.072 | 0.0155 | 0.0020 |
| 3 | 0.382 | 0.056 | 0.0149 | 0.0019 |
| 4 | 0.473 | 0.052 | 0.0146 | 0.0018 |

The pivot is independent of the volume and of the mass, and at short lags it equals
`exp(-s eps(pi/B))`, `cosh eps(k) = 2 - cos k`, i.e. about `exp(-pi s/B)` (B4: 0.2679, 0.3820, 0.4734 at lag 1,
agreeing to four digits). So with block labels the time-separation contract is **`s` of order `B`**, a
relativistic scaling, not `e^(2 beta)`; and the scale contract of `AUDIT-GCCR.md` 4.2 would not be needed.

- 正向衔接: replaces the lattice-scale observation `Q_p` of COL-72 by a block observation and keeps the
  whole algebra of COL-66–67 and COL-80 (absorption) unchanged, since that algebra is label-agnostic. The
  missing analytic input becomes: a bound on the conditional maximal correlation of fine fluctuations given
  gauge-covariant block averages, for which F9 is the proposed tool on small fields.
- 怀疑派核查: this is the block-spin renormalisation group (Balaban's programme for lattice gauge
  theories) written as an operator inequality; no claim of novelty for the idea. Three known difficulties
  are not addressed: gauge-covariant averaging, the non-Markov label process (the retained Schur complement
  is not a nearest-neighbour transfer operator; (67.3) and the first-return expansion are the natural
  bookkeeping), and large fields. The table is Gaussian; in a Gaussian model the exterior only shifts the
  mean, so the worst-exterior clause is not tested (the same weakness as F2).
- 反例或否证条件: in the control, a pivot at lag `2B` above `1/2` for some `B`, or a dependence on the volume;
  for Wilson, an exterior for which the conditional correlation of fine modes given block labels does not
  decay on the scale `B` (the released-layer `O(4)` model of `AUDIT-GCCR.md` 4.3 is exactly such an example
  when the labels do not pin the block zero modes — the labels must carry them).
- 复算入口: `calibrate_proposals.py` B1–B4 (`block_pivot`).

## F9 — Small-field convexity pivot (Lemma LC)

The contraction `tanh(beta)` used for pins and carriers is attained, but only by unary weights concentrated on
antipodal pairs (`check_gccr.py` T1d). On labels for which the conditional action is convex in suitable
coordinates, the maximal correlation is governed by a *local* quantity:

**Lemma LC (proved here).** Let `mu(dx,dy) ∝ exp(-V(x,y)) dx dy` on a product of convex domains
`Omega_x x Omega_y` in `R^m x R^n`, `V` smooth, with blocks `A = V_xx`, `B = V_xy`, `D = V_yy`. Assume `A > 0`,
`D > 0` and, pointwise, `B^T A^-1 B <= rho^2 D` for some `rho < 1`. Then for every `f` with finite variance

    Var( E[f(X) | Y] ) <= rho^2 Var f(X),

i.e. the maximal correlation of `X` and `Y` is at most `rho`. For Gaussian `V` this is an equality with the
largest canonical correlation.

*Proof.* (1) The conditional law of `X` given `y` has potential `V(·,y)` with Hessian `A > 0` on a convex
domain; by Brascamp–Lieb, `Var(g | y) <= E[ (grad_x g)^T A^-1 grad_x g | y ]`. (2) The marginal potential
`W(y) = -log ∫ exp(-V(x,y)) dx` has `Hess W = E[D | y] - Cov_(x|y)(grad_y V)`; applying (1) to
`g = xi·grad_y V`, whose `x`-gradient is `B xi`, gives `xi^T Hess W xi >= E[ xi^T (D - B^T A^-1 B) xi | y ] >=
(1 - rho^2) xi^T Dbar xi`, `Dbar(y) = E[D | y]`. (3) For `F(y) = E[f | y]`, `xi·grad F = -Cov_(x|y)(f, xi·grad_y V)`,
hence by Cauchy–Schwarz and (1), `(xi·grad F)^2 <= Var(f | y) rho^2 xi^T Dbar xi`. (4) With (2),
`(grad F)^T (Hess W)^-1 grad F <= rho^2/(1-rho^2) Var(f | y)`. (5) Brascamp–Lieb for the marginal (convex
domain, `Hess W > 0`) gives `Var F <= rho^2/(1-rho^2) E Var(f | Y)`; since `Var f = Var F + E Var(f | Y)`, this is
`Var F <= rho^2 Var f`. ∎

Computed here: 400 random convex non-Gaussian potentials, no violation, best ratio true/bound `1.0000` (LC1);
equality for a Gaussian, `0.635085` against `0.635085` (LC2); **failure without convexity**: for double wells with
`|V_xy|/V_xx = 1/(8 lambda)` at the minima the maximal correlation is `0.68 / 0.72 / 0.74` for
`lambda = 2 / 4 / 8`, near the two-state value `tanh(1) = 0.76` (LC3). The exactly diagonalised link chain in an
aligned field `h = 2` has ratio between `0.19` and `0.267` for `1 <= beta <= 64` (S3–S4), increasing to the value the
lemma gives for the Gaussian chain, `rho = exp(-arccosh(1+h/2)) = 0.268`, against `tanh(beta)`.

`OPEN` (the Wilson statement): on a block of side `B`, in a gauge-fixed chart and for exteriors and labels in
a small-field class, the conditional law of the fine fluctuations given the block labels satisfies the
hypothesis of Lemma LC with `rho <= rho_Gauss(s/B) + C(B) beta^(-1/2)`, where `rho_Gauss` is the value of F8. The
non-quadratic terms of the Wilson action change the Hessian by a relative amount of order (field
amplitude) x (block size)^2 in units of the lowest fluctuation eigenvalue `~ B^-2`; so a one-step statement
can only be expected for `B` up to a power of `beta`, and larger scales need iteration (F8) with the
effective action of the previous step. A version of the lemma on spheres (geodesically convex caps,
Bakry–Émery with the Ricci term) would avoid charts; it is not proved here.

- 正向衔接: gives a sign-free replacement for the positive matching expansion in exactly the situation
  where COL-80 records the signed-path barrier: convexity is local and does not need a globally aligned
  axis, so slowly rotating fields are admissible as long as neighbouring variables stay within the convex
  region. It also replaces the Birkhoff contraction in COL-70/72 on good labels; bad labels are then paid by
  a source-weighted estimate of the type (79.2) and absorbed as in (80.1)–(80.3).
- 怀疑派核查: (i) the hypothesis is pointwise on the whole domain, so every non-convex direction kills it:
  toron valleys, centre copies and any double-well structure are precisely where LC3 shows that a tiny
  local coupling coexists with correlation `0.7`; these are also the physically slow modes, so the lemma
  cannot by itself control them — they have to be labels. (ii) Sup-over-exterior versions fail, because
  large fields persist between bad neighbours; the statement must be relative (source-weighted), like
  (79.2). (iii) The lemma is elementary and may be in the literature in another form; no novelty is claimed.
- 反例或否证条件: a convex potential with maximal correlation above the pointwise bound falsifies the lemma
  (add it to `section_lc`). For the `OPEN` Wilson statement: a small-field exterior on which the conditional
  Hessian of the fine fluctuations given the block labels has a non-positive direction at `B` fixed and
  `beta -> infinity`.
- 复算入口: `calibrate_proposals.py` LC1–LC3, S3–S4, O4a–O4c; `check_gccr.py` T1c, T1d.

---

## How the cards fit together, and what is still missing

1. **Controls.** Negative: `U(1)_4`, `SU(2)_5` (F6). Positive: hierarchical `SU(2)` (F7). Calibration: free
   scalar and link controls (F2, F3, F8). A step should be run through all of them before Wilson compute is
   spent on it.
2. **A possible architecture** (a programme, not a proof): block labels at scale `B` (F8); on small-field
   labels the omitted pivot from Lemma LC (F9); large-field and weak-field labels paid by source-weighted
   estimates and absorbed ((79.2), (80.1)–(80.3), already proved by the Chat side); iterate over scales with
   the first-return bookkeeping of COL-67; the non-Abelian gain per step is expected to appear as in F7.
3. **The terminal step is not addressed by anything here.** After the iteration reaches the scale of the
   correlation length there is no small parameter. A finite-size criterion of the R13/Knabe type needs
   windows of about 34 correlation lengths per side (FWA-3, FWA-7), which is out of reach of rigorous
   numerics in four dimensions; the present rigorous strong-coupling range for the gap is very small
   (Shen–Zhu–Zhu 2023: `|beta| < 1/(16(d-1))` for the action `N beta Re Tr`, i.e. `beta < 1/12` in the
   normalisation used here for `SU(2)`, `d = 4` — conversion mine, to be checked). In the hierarchical model
   the terminal step is the flow itself reaching strong coupling (F7). For Wilson it is `OPEN`, and it is
   the place where a genuinely new idea is needed.

## Considered and set aside (to save others the time)

* **Influence-matrix (Dobrushin/Hayes) gates for raw links.** In the Gaussian link control the row-sum
  criterion fails (degree 14 against diagonal `6 + mu^2`), while the spectral norm of the signed influence
  matrix gives the exact gap; so only signed, covariance-based criteria can work. Criteria of the
  spectral-independence type require all pinnings, and pinning two layers produces an ordered `O(4)` model
  (`AUDIT-GCCR.md` 4.3). Not pursued.
* **A lower bound in the direction opposite to `nonabelian/PROOF.md` (8)** valid for all `beta`: impossible in
  that form, since the Polyakov-loop variance is small in the confined regime.
* **Rigorous toron lifting in small volume** (the Lüscher effective Hamiltonian as a theorem): it would give
  the neutral gap at fixed lattice `L` and large `beta`, the regime where the flux sectors are degenerate
  (`AUDIT-GCCR.md` 4.4); it does not help with the volume-uniform statement. Not attempted.
