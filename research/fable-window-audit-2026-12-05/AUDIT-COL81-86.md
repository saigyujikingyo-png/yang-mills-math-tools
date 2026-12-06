# AUDIT-COL81-86 — cold audit of COL-81–86 (convex blocks and time messages, holonomy lift, random anchors, guarded observation)

Independent Claude Fable 5.2 session, 2026-12-06 UTC. This is the reply to the two tickets addressed to
Fable in `gccr-convex-block-holonomy-1205/CODEX-FABLE-HANDOFF.md` (item 1, COL-81–83) and
`gccr-random-holonomy-guarded-blocks-1205/CODEX-FABLE-HANDOFF.md` (P0, COL-84–86): check the chart signs,
the supports, the message recursion, both marginal blocks and the LC hypothesis; time reversal and the
good event in (83.3); the plaquette identity, the loop incidence and the small-angle behaviour of
(83.1–2); the tube constants, the two-axis reduction, the private links and colours; the exponential
derivatives; variable masks; the fixed-cap obstruction (86.1); whether the guarded fallback claims useful
deletion; replay both `check.mjs`; produce a counterexample if there is one.

Inputs (read-only, none modified): chat branch `research/chat-erasure-curvature-2026-12-04` at `8a51293`,
packets `gccr-convex-block-holonomy-1205` (COL-81–83) and `gccr-random-holonomy-guarded-blocks-1205`
(COL-84–86); PR #1 branch `research/chat-dynamics-review-2026-12-03` at `128b02f` (unchanged). While this
audit was being written the chat branch moved to `2cf0bc2` and gained four packets (COL-87–98). They were
read in part and are **not audited here**; section 9 says where they overlap with this audit, records an
error of mine that COL-87 found, and gives two pointers (to (91.5) and (97.2)) that follow from section 3.

**No mass gap is claimed, and COL-81–86 do not claim one.** Everything below concerns conditional
estimates at a fixed finite cutoff.

Notation of the packets: `P >= 0` the centred gauge-invariant transfer operator of the ordinary `SU(2)`
Wilson model in its raw temporal representative, `d(w) = <w,(I-P)w>`, `Jw = w(X_t0)`; a released layer is
the set of direction-three links between two adjacent horizontal planes, `q_v in S^3`; graph chart
`q = G Q(x)`, `Q(x) = (sqrt(1-|x|^2), x)`; exponential chart `q = n exp(x)`; `beta m`, `beta c`, `beta kappa`
the bounds on the slice Hessian, the temporal diagonal block and the temporal mixed block; `ell` the
message curvature and `rho = kappa/(m + c + ell)`; `E_cov(xi) = sum_(uv) |xi_u - Ad(U_uv) xi_v|^2` on a
horizontal plane; `L_v = sum_i (I - Ad H_i)^T (I - Ad H_i)` over the loops based at `v`; `F` an observation
sigma-field, `Qw = E[Jw | F]`, `Q_g = 1_G Q`. Added here: `m_2(r) = r I_0(r)/(2 I_1(r))`; `Lambda`, the
smallest eigenvalue of the form `E_cov` ("floor"), and `Lambda_B`, the same on an open `B x B` block; the
natural standard deviation of a link, `(6 beta)^(-1/2)`.

## 1. Verdict

1. **No error was found in any displayed statement of COL-81–86.** Each was re-derived from its statement
   and attacked numerically: `col81_86_audit/check_col81_83.py` (47 checks, 0 failed) and
   `col81_86_audit/check_col84_86.py` (48 checks, 0 failed). Both `check.mjs` replay byte for byte (1,284
   and 4,108 assertions). One misprint: in (81.1), "`Hess(edge)[xi,eta]^2`" is the quadratic form
   `Hess(edge)[(xi,eta),(xi,eta)]`.
2. **(83.3) and (86.2) are true, and they follow from the Markov property alone (section 3).** If the
   observation contains a full time slice at distance `k` from the source slice, then
   `I - Q*Q <= I - P^(2k)` with no estimate on the conditional law (Lemma S), and for `k <= s` the right
   side is at most `2(I - P^s)`. In 86b the endpoint slice next to the source is recorded, `k = 1`, so
   (86.2) holds with `I - P^2` on the right for every guard rule, every cap radius and every `mu`, and
   already for the observation "slice `t = 0`" alone. The convexity, anchor and Riccati estimates of
   COL-84–85 do not enter it. The same is true of (83.3) whenever the slab boundary is within `s` of the
   source slices. With the full observation the kernel of `Q P^l` is `{0}`, so the omitted pivot of (86.3)
   is a statement about the finite partition only; and for an observation of rank `n` a bound of the form
   (86.3) forces all but `n` eigenvalues of `P^s` below the pivot (Lemma R). A loss comparison of this
   type has content only (a) with a buffer `k > s` between the source slices and every recorded slice,
   and then only on the part of the spectrum near 1, or (b) together with a bound on the retained rank or
   label count that beats the one-slice baseline.
3. **The "small-angle failure" of 83a belongs to the elementary-loop bound, not to the layer
   (section 4).** For the constant connection `U = exp(theta i)`, `V = exp(theta j)` the exact floor of the
   covariant Laplacian is `Lambda(theta) = (7/4) theta^2 + O(theta^4)` (Lemma Λ), against
   `lambda_hol ~ 4 theta^6`. With plaquette defect `2 sin^4 theta` of order `1/beta` this is
   `beta Lambda ~ 1.24 beta^(1/2)`, which grows, instead of `beta lambda_hol = O(beta^(-1/2))`. In the worked
   example `U = (3+4i)/5`, `V = (3+4j)/5` the floor is `0.8763` against `0.1062`, and the same hypotheses
   give maximal correlation `0.412 < 1/2` at lag one instead of lag five. Loops of side about
   `0.62/theta` recover the power `theta^2` constructively, with the constant `0.26` (Lemma M). None of this
   helps for an incoherent field: at Wilson equilibrium larger loops are worse than elementary ones
   (section 8).
4. **Random anchors (section 5).** The constant `200(1+r)` of (84.1) can be replaced by the sharp
   `m_2(r) <= 1 + r/2`, for all `0 <= t <= 1` (Lemma T; announced in `AUDIT-COL63-64.md` section 7 and since
   adopted as (89.1)). New here: an axis lemma for any number of loops with the constant 2 (Lemma K),
   which gives `Pr(lambda_min L_v <= u) <= k (m_2 u/2)^(k-1)/(k-1)!` for `k` private loops; the exact
   conflict structure of the anchor tests, for which `y mod 4` (two loops) and `(x mod 2, y mod 4)` (four
   loops) are proper colourings and four colours are necessary, in place of 49; hence
   `16 delta_B I + 32 (I - P)` in place of `196 delta_B I + 392 (I - P)` in (84.3), and, with the choice
   `eps = 1/16` of COL-89, the block factor `2^(-B^2/4)` in place of `2^(-B^2/98)`. Four loops give
   `mu = [5B^2/4 + 890 beta]^-1` at that block factor. By-product: the constant of Lemma B of
   `AUDIT-COL63-64.md` improves from `27/8` to `3/2`.
5. **Chart estimates (section 6).** (85.1) holds with room: the largest constant needed in seven parameter
   pairs was `0.67`, against `5` (numerical only). The temporal diagonal bound `1 - 2(r+delta)^2` is nearly
   attained (`-1.94`). The bound (81.4) with the best `ell` is attained by the homogeneous Gaussian chain,
   so it cannot be improved in this generality; on exact nonlinear `S^3` chains the measured maximal
   correlation is within 1.3% of it at `beta = 4096`.
6. **(86.1) is correct and more robust than stated (section 7).** The complement bound `p_R` holds with a
   factor `8e5` to spare. The true worst-case complement decays like `exp(-3 beta R^2)`, not
   `exp(-16 beta R^2)`, so the conclusion holds for `beta <= c log(1/a)` with `c < 128/3`, not only `c < 8`.
   At `beta = 4` a fixed chord cap of radius `1/8` holds at most 5.5% of a link's conditional mass.
7. **The guarded fallback does not claim useful deletion, and with these charts it cannot deliver it
   (section 7).** A site can be free only if it lies in its cap, so the expected free fraction is at most
   the cap mass at the mode with `|H| = 6 beta`: `1e-267` with the constants of COL-84–85, `5e-10` with
   those of COL-89 (whose own (89.5) uses `4.7e-8`), and at most `1.5e-4` if `mu` is replaced by the
   covariant floor measured at Wilson equilibrium. The obstruction is a race of constants at one scale:
   the proof needs `beta mu > 8 (C+1) x^2/6` for a cap of `x` natural standard deviations (`C = 5` in
   (85.1)), i.e. `beta mu > 32` for `x = 2`, while the measured floor is `beta Lambda_B = 0.4` to `1.15`,
   independent of `beta` and slowly growing in `B`. Better anchor constants cannot close this. `OPEN`.
8. **Erratum (section 9).** The `CONJECTURE` of `AUDIT-COL63-64.md` section 5.5 is false as stated. COL-87b
   gives the counterexample (at `t = beta`, `z = 0` the posterior is a product measure with Haar link
   marginals); I re-derived it and withdraw the conjecture. Only an observation-averaged form is open.
9. **Two pointers outside the scope (section 9; first readings, not audits).** (91.5) follows from
   Lemma S′ for the one-slice observation, with `I - P^2` on the right. The boundary criterion of COL-97
   holds when the buffer between the observation and the tilted slices exceeds `2.6` correlation times
   and fails in two-well models when it is below `0.69` of one, so it is equivalent to the gap at the
   scale of the buffer, and its quantifier `m >= s+2` has to become a buffer of fixed physical length.
   (Note added 2026-12-06: both pointers are confirmed by the audit of those packets,
   `AUDIT-COL87-98.md`; the sharp figures are `2.268` for `2.6` and `log 4 = 1.386` for `0.69`, see the
   note at the end of section 9.)

## 2. Item table

Legend: `[H]` re-derived by hand from the statement; `[H+]` re-derived and attacked numerically (test id:
A, B, C in `check_col81_83.py`; D, E, F, G in `check_col84_86.py`; W in `wilson_plane.py`); `[R]` read,
relied on the packet's checker; `[N]` not audited.

| Item | Statement (abridged) | Status | Remark |
|---|---|---|---|
| COL-81 §0 | pairwise conditional law when every spatial plaquette reads at most two active links; `Re(U^- q' (U^+)^-1 q^-1) = q . L_(U^-) R_((U^+)^-1) q'` | `[H+]` C2 | equal layers give `q . diag(1, Ad U) q'` |
| 81a | `J(x)`, `L(x) >= I`, blocks `A`, `D`, `B` | `[H+]` A1 | finite differences, 200 random `R'` |
| 81a | Haar density `1/z`; Hessian of `log z` is `>= -H_r`, `H_r = (1+r^2)/(1-r^2)^2` | `[H+]` A2 | sign and value correct; attained radially at `\|x\| = r` |
| 81a | diagonal blocks `>= beta c`, `\|\|B\|\| <= beta kappa` | `[H+]` A3 | `r = 1/16`, `delta = 1/8`: diagonal `>= 0.98335` (`c = 0.96875`), `\|\|B\|\| <= 1.003837` (`kappa = 1.003922`) |
| (81.1) | `Hess(edge)/beta >= \|xi - O eta\|^2 - (a_r + b_r)(\|xi\|^2 + \|eta\|^2)` | `[H+]` A3 | share of the error budget used: 0.87, 0.17, 0.83, 0.45, 0.18; misprint (item 1 of the verdict) |
| (81.2) | `Hess W_(t+1) = E[Hess_y E_t] - Cov(grad_y E_t)`, Brascamp–Lieb on fixed convex supports | `[H+]` A6 | exact nonlinear chain: the recursion holds at every slice, least slack `7.8e-3 beta` |
| (81.3)–(81.4) | fixed point `ell_*`, both marginal blocks `>= beta(m + c + ell_*)`, LC, `rho^s` at lag `s` | `[H+]` A6, E6 | attained by the Gaussian chain (section 6) |
| 81c | `c = 31/32`, `kappa = 256/255`, `H_r <= 17/16`, `Hess V_t/beta >= 1/2`, `rho <= 3/5` | `[H+]` A4, A5 | exact fractions; lower bound `0.60636` at `beta = 4`; `rho = 8192/14025`; best `ell = 0.4410` gives `0.5257` |
| 81c | slowly rotating configuration lies in the class for large `L` | `[H+]` A4 | `L >= 51` |
| 81b | cautions: fixed labels, convex supports, no derivative of a moving support | `[H]` | correct and necessary |
| 82a | free-end block Poincaré `4 sin^2(pi/2B) >= 4/B^2` | `[H+]` B1 | `B = 2..40`, path and square |
| (82.1) | `Hess V_t >= (2 beta/B^2) I` | `[H+]` B2, B3 | arithmetic `B = 2..256` (least value of `B^2 x` bound: 3.42); exact Hessians `1.872`, `0.944`, `0.554` against `0.5`, `0.222`, `0.125` |
| 82b, (82.2) | `rho_B <= (1 + 1/(2B))^-1`, lag `2B` gives `1/2` | `[H+]` B2, B4 | exact two-site block chain with fixed means: adjacent `<= 0.2694` (bound `0.8`), lag 4 about `5e-3`; Gaussian limit `2 - sqrt 3` |
| 83a | two opposite loops, every plane edge on four loops | `[H+]` C2 | |
| (83.1) | `E_cov >= (1/16) sum_v xi_v^T L_hol xi_v` | `[H+]` C3 | as a matrix inequality on random planes; `l x l` version in Lemma M |
| (83.2) | `H_+-`, `lambda_hol = min(4 c^2 s^6, 2 c^4 s^4)`, `41472/390625` | `[H+]` C1 | exact rationals; 60 angles |
| 83a | example: `Hess V_t/beta >= 1/16`, `rho <= 6/7`, lag five | `[H+]` C4, C5 | true; the exact floor gives lag one |
| 83a | "scale limitation": `beta lambda_hol = O(beta^(-1/2))` | `[H+]` C3 | true of the bound; the layer has `(7/4) theta^2` |
| (83.3) | `I - Q_g*Q_g <= 2(I - P^s) + J*1_(G^c)J` | `[H+]` C6 | true; implied by Lemma S for `k <= s` |
| (83.4) | absorption with `A(I-P) + eps` | `[H+]` C7 | scalar inequality, `s <= 64` |
| 83b | finite partitions and compactness; no rank claim | `[H]` | correct; Lemma R is the matching lower bound on the rank |
| COL-83 §4 | critical-path notes, shadows | `[R]` | commentary |
| 84a | tilted projected density, Hopf disintegration | `[H+]` D1 | normalisation error `4e-14`; Monte Carlo within 1.7 sigma |
| 84a | `I_0(x) <= 2 e^x/sqrt(1+x)`, `Z_4(r) >= e^(r-1/2)/(24 (1+r)^(3/2))` | `[H+]` D1 | |
| (84.1) | `Pr(\|Pi_E U\| <= t) <= 200(1+r) t^2`, `t <= 1/4` | `[H+]` D1 | largest ratio `5e-3`; sharp constant `m_2(r)` (Lemma T) |
| 84a | private links `(v+e2,1)`, `(v-e1-e2,1)`; independence given the rest | `[H+]` D3 | no shared plaquette in the 4D lattice; each loop reads its own |
| 84a | `xi^T L_v xi = 4 sum \|h_i x xi\|^2`; two-axis inequality | `[H+]` D1, D2 | constant 2 sharp; `k`-loop form in Lemma K |
| (84.2) | `Pr(lambda_min L_v <= 4 eps^2/beta) <= 5600 eps^2` | `[H+]` D4 | `<= 16 eps^2` |
| 84b | colouring at `L-infinity` distance `>= 4`, 49 colours, time parity | `[H+]` D3 | valid; four spatial colours suffice and are necessary |
| 84b | `6000 eps^2 <= e^-392`; `2^n p0^(n/2q) <= e^-n` | `[H+]` D6 | |
| (84.3) | `J*1_(A_bad)J <= 196 delta_B I + 392 (I - P)` | `[H+]` D7 | pattern checked on 12 finite chains; `2q delta_B + 4q (I-P)` for `q` colours |
| (84.4) | `E_cov >= mu \|\|xi\|\|^2` on good blocks, `mu = [5B^2/4 + 16 beta/eps^2]^-1` | `[H+]` D8, W3 | true floor 26 to 773 times `mu` on random planes; 19 to 33 times at Wilson equilibrium with the threshold at the block median |
| 85a | exponential chart: Haar density `(sin\|x\|/\|x\|)^2`, potential convex | `[H+]` E1 | least eigenvalue tends to `2/3` |
| 85a | `\|\|D^k Q\|\| <= 1` (`k <= 4`) and the four consequences | `[H+]` E2 | exact Taylor arithmetic, `\|x\|` up to 3.1 |
| 85a | `\|\|R - Rhat\|\| = \|A - V\|` | `[H]` | left and right multiplications are isometries |
| (85.1) | `Hess(edge)/beta >= (1/2)\|xi - O eta\|^2 - 5(r+delta)^2(...)` | `[H+]` E3 | constant needed at most `0.67` (numerical) |
| 85a | temporal edge: diagonal `>= 1 - 2(r+delta)^2`, mixed norm `<= 1` | `[H+]` E4 | worst `-1.937`, `0.999999` |
| 85b | arithmetic with `r = delta_* = sqrt(mu)/32`; masks changing in time, empty slices | `[H+]` E5, E6 | exact for `sqrt(mu)` from 1 to `1e-40` |
| 86a | every chord cap of radius `R <= 1/8` has complement `>= p_R` | `[H+]` F1 | least ratio `8.4e5` in 324 cases; true exponent `3 beta R^2` |
| (86.1) | `J*1_G J <= (1 - p_R)^M I`; vanishing for `beta <= c log(1/a)`, `c < 8` | `[H+]` F2 | holds for `c < 128/3` with the true exponent |
| 86b | guard rule: fibres are products of the free sites' caps; reflection symmetry | `[H+]` F4 | exhaustive finite model, 4096 configurations |
| (86.2) | `I - Q*Q <= 2(I - P^s)` | `[H+]` C6, F6 | true; `I - P^2` suffices (Lemma S) |
| (86.3) | finite partitions; omitted pivot | `[H+]` F5 | true; necessary rank in Lemma R |
| 86b | deletion non-empty on an open set at fixed `beta` | `[H]` | correct (static equal layers of 83a, vertical links near identity) |
| 86b | centre symmetrisation of the observation | `[N]` | |
| replay | `check.mjs` of both packets | `[R]` | 1,284 and 4,108 assertions, byte-identical |

## 3. The loss comparisons are slice bounds

Setting: the stationary reversible chain `(X_t)` of the packets, `P >= 0` on the centred invariant space,
`Jw = w(X_t0)`, `F` any sigma-field of the path, `Qw = E[Jw | F]`. Then
`<w,(I - Q*Q)w> = E Var(w(X_t0) | F)`, and for `G in F`
`<w,(I - Q_g*Q_g)w> = E[1_G Var(w(X_t0) | F)] + E[1_(G^c) |w(X_t0)|^2]`.

### 3.1 Lemma S (slice bound)

**Lemma S.** If `F` contains `sigma(X_(t0+k))` or `sigma(X_(t0-k))` for some `k >= 1`, then
`I - Q*Q <= I - P^(2k)` and `I - Q_g*Q_g <= (I - P^(2k)) + J*1_(G^c)J`.

Proof. Conditional variance does not increase when the sigma-field grows:
`E Var(w(X_t0) | F) <= E Var(w(X_t0) | X_(t0+k)) = ||w||^2 - ||P^k w||^2`. The second claim follows from the
identity above. ∎

Nothing about the conditional law of the remaining variables is used. On `[0,1]`, for `k <= s`,
`1 - x^(2k) <= 1 - x^(2s) = (1 - x^s)(1 + x^s) <= 2(1 - x^s)`. Hence:

* **(86.2).** In 86b the slab is `t = 1..T`, `T = s + 1`, the endpoint slices `0` and `T + 1` are recorded in
  full and the source is `t = 1`. So `k = 1` and `I - Q*Q <= I - P^2 <= 2(I - P) <= 2(I - P^s)`. The bound
  holds with `I - P^2`, which is smaller at every point of the spectrum, and it holds for the
  observation `sigma(X_0)` alone. The guard rule, the caps, (84.4) and COL-85 are not needed for it.
* **(83.3).** `F` records the frozen complement and both boundary slices of the open slab (COL-81 §0). If
  a boundary slice is at distance `k <= s` from a source slice (`k = 1` for the minimal slab), (83.3) is
  implied by Lemma S; the lag-`s` contraction of (81.4), (82.2) or 83a is not used.
* **What the contraction adds.** Only for `k > s`, and only where `2(1 - x^s) < 1 - x^(2k)`, that is near
  `x = 1`; for `k = 2s` this is `x^s > 0.5437`. The Riccati bounds are uniform in the slab thickness, so the
  packets' estimates do give this buffered statement. It is the one that says something: a mode that
  survives `s` steps with weight above the threshold is determined by the observation, although no
  recorded slice is near it.
* **Nothing is omitted by the full observation.** If `Q P^l w = 0`, conditioning further on `X_0` gives
  `P^(l+1) w = 0`. The one-link kernel `exp(beta x.y)` has character coefficients
  `2(2j+1) I_(2j+1)(beta)/beta > 0`, so the Wilson `P` is injective at finite cutoff and the kernel of
  `Q P^l` is `{0}`. The pivot statement after (86.3) is therefore entirely about the finite partition `F_n`.

Finite models (tests C6, C7): on eight reversible chains with 576 to 4608 labels, (83.3) holds as a matrix
inequality with `G` the set of labels whose conditional maximal correlation is at most `1/2`; in the
packet geometry (`k = 1`, slab `s + 1`) the ratio of `I - P^2` to `2(I - P^s)` is at most `0.500` and the
actual loss ratio is `0.4986` to `0.4998`, i.e. the loss sits on the slice bound. With `k = 3 > s = 2` the
slice bound is `0.514`, `0.749`, `1.048`, `1.416` times `2(I - P^s)` (above 1 exactly when
`lambda_2^2 + lambda_2^4 > 1`), while the actual loss ratio is `0.50`, `0.67`, `0.62`, `0.73`: there the
contraction estimate carries information.

### 3.2 Lemma S′ (rounded slice)

**Lemma S′.** Let `c(.)` be a finite partition of the slice variables and `p(x,y)` the transition density
with respect to the stationary law. Suppose `p(x,y) <= e^D p(x',y)` for all `y` whenever `x, x'` lie in one
cell. If `F` contains `sigma(c(X_(t0-1)))`, then

    I - Q*Q  <=  [1 + (e^D - 1)^2/2] (I - P^2).

(For `F = sigma(c(X_(t0-1)))` itself one also has `I - Q*Q >= I - P^2`.)

Proof. `E Var(w(X_t0) | c(X_(t0-1))) = E sigma^2(X_(t0-1)) + E Var(g(X_(t0-1)) | c)`, with `g = Pw` and
`sigma^2(x) = Var(w(X_t0) | X_(t0-1) = x)`, whose mean is `<w,(I - P^2)w>`. For `x, x'` in one cell and
any constant `m`, `g(x) - g(x') = int (p(x,y) - p(x',y)) (w(y) - m) pi(dy)` and
`|p(x,y) - p(x',y)| <= (e^D - 1) p(x',y)`. With `m = g(x')` and Cauchy–Schwarz,
`|g(x) - g(x')|^2 <= (e^D - 1)^2 sigma^2(x')`. The variance in a cell is half the mean square difference of
two independent points of the cell. ∎

For the Wilson pair, with density proportional to `phi(X) phi(Y) exp(beta sum_e X_e.Y_e)` and cells of
chord diameter `eta` in each of the `N` links of a slice, `D <= 2 beta N eta`: the factor `exp(beta x.y)`
and its normalisation each change by at most `exp(beta N eta)`. The bound is relative, has no additive
error and uses no gap. Test F6: twelve finite chains, `D` from 0.14 to 5.95; the measured excess over
`I - P^2` is at most 1.8% of the excess allowed.

### 3.3 Lemma R (rank floor)

**Lemma R.** Let `Q` have rank at most `n` on the centred space and suppose
`I - (Q P^l)*(Q P^l) <= C (I - P^s) + eta I` with `eta < 1`. Then
`lambda_(n+1)(P)^s <= 1 - (1 - eta)/C`. Conversely, if `C >= 1`, `2l <= s` and this inequality holds, the
spectral projection onto the top `n` eigenvectors satisfies the bound.

Proof. The kernel of `Q P^l` has codimension at most `n`; by Courant–Fischer it contains a unit `w` with
`<w, P^s w> >= lambda_(n+1)(P)^s`. At this `w` the hypothesis reads `1 <= C(1 - <w,P^s w>) + eta`. For the
converse, on the range of the projection `1 - x^(2l) <= 1 - x^s`, and on its complement `x^s` is below
the pivot. ∎

So a bound of the form (86.3) says exactly that at most `rank(Q_n)` eigenvalues of `P^s` lie above the
pivot. With rank zero it is the gap; with unbounded rank it is compactness. Test F5 (min–max on ten
chains).

### 3.4 What follows for the programme

1. A loss comparison `I - Q*Q <= C(I - P^s)` is not evidence about an observation that contains a slice,
   or the cells of a slice, next to the source. The baseline is the one-slice observation: loss
   `(1 + O(D^2))(I - P^2)` with `M^N` labels (Lemma S′).
2. Two reformulations keep the packets' estimates and remove the triviality: state (83.3) and (86.2)
   with an explicit buffer `k`, as `min{1 - x^(2k), 2(1 - x^s)}` in the spectral variable, and take
   `k >= 2s`; and report the label count, or a rank bound, against `M^N`.
3. The tension to resolve is this. Recording the boundary slices in full is what makes the conditional
   law an explicit DLR integral, free of the unknown Perron weight; it is also what makes the loss bound
   trivial. A coarse observation that does not contain a full slice needs the Perron weight on the fine
   boundary variables. `OPEN`.

## 4. 83a: the exact floor of the covariant Laplacian, and loop frames at the right scale

### 4.1 Lemma Λ

On `Z^2` with the constant links `U = exp(theta i)`, `V = exp(theta j)` the tangent transports are
`O_mu = exp(2 i theta S_mu)`, `S_mu` the spin-one matrices (Hermitian, spectrum `{-1, 0, 1}`). On plane
waves `xi_x = e^(i k.x) v` the form `E_cov` acts by

    K(k) = sum_(mu=1,2) (2 - e^(i k_mu) O_mu - e^(-i k_mu) O_mu^T) = 4 sum_mu sin^2((k_mu + 2 theta S_mu)/2).

**Lemma Λ.** `Lambda(theta) := min_k lambda_min K(k)` is the floor of `E_cov` on `Z^2`, every torus has
floor `>= Lambda(theta)`, and `Lambda(theta) = (7/4) theta^2 + O(theta^4)`, with the minimiser at
`|k| = sqrt(15/16) * 2 theta`.

Proof of the expansion. With `k = 2 theta kappa`, `K = 4 theta^2 [|kappa|^2 + 2 kappa.S + S_1^2 + S_2^2]`
up to `O(theta^4)`, and `S_1^2 + S_2^2 = 2 - S_3^2`. By rotation about the third axis take
`kappa = (kappa, 0)`. In the basis `|1>, |0>, |-1>` the vector `(|1> - |-1>)/sqrt 2` has eigenvalue
`kappa^2 + 1`, and on the span of `(|1> + |-1>)/sqrt 2` and `|0>` the matrix is
`kappa^2 + [[1, 2 kappa], [2 kappa, 2]]`, with lower eigenvalue `kappa^2 + 3/2 - sqrt(1/4 + 4 kappa^2)`.
Its minimum is at `kappa^2 = 15/16` and equals `7/16`. ∎

| `theta` | `Lambda(theta)` | `Lambda/theta^2` | `lambda_hol` | `Lambda/lambda_hol` | loop frame of Lemma M |
|---|---|---|---|---|---|
| 0.005 | 4.37e-5 | 1.74998 | 6.2e-14 | 7.0e8 | 0.2602 `theta^2` |
| 0.02 | 7.00e-4 | 1.74967 | 2.6e-10 | 2.7e6 | 0.2602 `theta^2` |
| 0.05 | 4.37e-3 | 1.74796 | 6.2e-8 | 7.0e4 | 0.2550 `theta^2` |
| 0.1 | 0.01742 | 1.74182 | 3.9e-6 | 4443 | 0.2453 `theta^2` |
| 0.2 | 0.06869 | 1.71731 | 2.4e-4 | 291 | 0.2453 `theta^2` |
| 0.3 | 0.15088 | 1.67648 | 2.4e-3 | 62 | 0.2453 `theta^2` |
| 0.5 | 0.38643 | 1.546 | 0.03741 | 10.3 | 0.0374 |
| `asin(4/5)` | 0.87630 | 1.019 | 0.10617 | 8.25 | 0.1062 |
| 1.2 | 0.52521 | 0.365 | 0.02602 | 20.2 | 0.0308 |

(Test C3. Torus floors at `theta = asin(4/5)` by direct diagonalisation: `0.972447`, `1.120486`, `0.901620`,
`0.972447` for `L = 4, 5, 6, 8`, all above `0.8763`.) Consequences:

* (83.1)–(83.2) are valid lower bounds at every angle, and they are loose by a factor that grows like
  `theta^-4`. The floor is of the order of the square root of the plaquette defect `2 sin^4 theta`, not of
  its power `3/2`. In field-strength terms the gap of the adjoint Laplacian is proportional to `|F|`, as
  for a Landau level; the elementary-loop frame sees `|F|^3`.
* The sentence of 83a, "the above curvature proof cannot pay even the Haar Hessian cost", is true of the
  loop bound only. With defect of order `1/beta`, `theta^4 ~ 1/(2 beta)` and
  `beta Lambda ~ (7/4) beta/sqrt(2 beta) = 1.24 beta^(1/2)`.
* In the worked example the same chart, `r = 1/64`, `beta = 64`, `delta = 0`, gives
  `Hess V_t/beta >= 0.8763 - 4[2 r^2 + r^2/(1-r^2)] - 2/beta = 0.8421` instead of `1/16`, then
  `ell = 0.5877` and `rho = 0.4117`: lag one suffices (test C5). The exact Hessian of that layer on a
  `5 x 5` torus has least eigenvalue `1.1050 beta`, against the bounds `0.0625 beta` (packet) and
  `1.1019 beta` (exact floor of the torus minus the chart terms; test C4).
* The scope is unchanged: a frozen, coherent, non-commuting background. Section 8 shows that the Wilson
  equilibrium field is not of this kind.

### 4.2 Lemma M (loops of side `l`)

**Lemma M.** On any horizontal plane, with `L_v^(l)` the Gram of the two square loops of side `l` through
`v` (steps `(+1)^l (+2)^l (-1)^l (-2)^l` and its opposite),

    16 l^2 E_cov(xi) >= sum_v xi_v^T L_v^(l) xi_v,      and      32 E_cov(xi) >= sum_v xi_v^T L_v^(4 loops) xi_v

for the four unit squares at `v`.

Proof. Transporting the residuals of the `4l` edges of a loop to its base point telescopes to
`(I - Ad H) xi_v`, so `|(I - Ad H) xi_v|^2 <= 4l sum_(e in loop) |xi_u - O_e xi_w|^2`. Under translations
each square of side `l` is listed twice and each edge lies on `2l` such squares, so each edge is counted
`4l` times. For the four unit squares each square is listed four times and each edge is counted eight
times. ∎

For the constant connection `lambda_min L^(l)/(16 l^2) = g(l theta)/l^2` with
`g(x) = min(4 cos^2 x sin^6 x, 2 cos^4 x sin^4 x)`, and
`sup_x g(x)/x^2 = (8/81)/arctan(1/sqrt 2)^2 = 0.26072`, attained at `x = arctan(1/sqrt 2) = 0.6155` where the
two branches meet. So loops of side `0.62/theta`, the magnetic length of the background, give
`E_cov >= 0.26 theta^2` up to the rounding of `l` (`0.2453` to `0.2602` in the table), within a factor 7 of
the truth and with the right power. Both inequalities were verified as matrix inequalities for
`l = 1, 2, 3` on random `SU(2)` planes (test C3).

## 5. Random anchors: tube, any number of loops, colours, budget

### 5.1 Lemma T (sharp tube)

**Lemma T.** If `U` in `S^3` has density proportional to `exp(H.U)`, `|H| = r`, and `E` is a two-plane of
`R^4`, then `Pr(|Pi_E U| <= t) <= m_2(r) t^2` for all `0 <= t <= 1`, where
`m_2(r) = r I_0(r)/(2 I_1(r)) = 1 + (r/2) I_2(r)/I_1(r) <= 1 + r/2`. More precisely `T = |Pi_E U|^2` has a
density on `[0,1]` bounded by `m_2(r)`. The constant is attained as `t -> 0` when `H` is orthogonal to `E`.

Proof. Write `U = (rho e^(i phi), sqrt(1 - rho^2) e^(i psi))` along `E` and its orthogonal complement.
Under Haar measure `rho^2` is uniform on `[0,1]` and the two angles are independent and uniform. With
`H = (a, b)`, the density of `T = rho^2` is `I_0(|a| rho) I_0(|b| sqrt(1 - rho^2))/Z`, `Z = 2 I_1(r)/r`. For
`x, y >= 0`, `I_0(x) I_0(y)` is the average of `I_0(|x e_1 + y e_phi|)` over the angle `phi`, hence at most
`I_0(x + y)`; and `|a| rho + |b| sqrt(1 - rho^2) <= r`. ∎

This is the remark of `AUDIT-COL63-64.md` section 7 with a direct proof; COL-89 states it as (89.1) through
the Hopf map. Test D1: 448 cases by quadrature (largest ratio to the bound `1.000000`), attainment
(`0.999985`), Monte Carlo; the constant of (84.1) is 200 to 426 times `m_2`.

### 5.2 Lemma K (axis lemma and tail for `k` loops)

Let `h_1, ..., h_k` be the imaginary parts of the holonomies, `G = sum h_j h_j^T` with eigenvalues
`g_1 >= g_2 >= g_3`, `S = tr G`, `M = S I - G`, so that `L_v = 4M` and `lambda_min(M) = g_2 + g_3`. Put
`n_i = h_i/|h_i|` and `N_i = n_i^T M n_i = sum_(j != i) |n_i x h_j|^2`.

**Lemma K.** `min_i N_i <= 2 lambda_min(M)` for every `k >= 2`. Consequently
`{lambda_min L_v <= u}` is contained in the union over `i` of `{sum_(j != i) |Pi_(E_i) H_j|^2 <= u/2}`, `E_i`
the imaginary plane orthogonal to `n_i`; and if the `k` holonomies are conditionally independent with
tilted Haar laws of field length at most `r`,

    Pr(lambda_min L_v <= u) <= k (m_2(r) u/2)^(k-1)/(k-1)!        (k = 2: m_2 u;  k = 3: (3/8)(m_2 u)^2;  k = 4: (m_2 u)^3/12).

Proof. The average of `N_i` with weights `|h_i|^2/S` is `tr(MG)/S = (S^2 - tr G^2)/S = 2 e_2(g)/S`, and
`e_2(g) = g_1(g_2 + g_3) + g_2 g_3 <= S (g_2 + g_3)`. So some `N_i` is at most `2(g_2 + g_3)`. For the tail,
condition on `H_i`: the other `k - 1` variables `|Pi_(E_i) H_j|^2` are independent with densities at most
`m_2` (Lemma T), and the simplex `{sum t_j <= u/2}` has volume `(u/2)^(k-1)/(k-1)!`. ∎

For `k = 2` this is the two-axis inequality of 84a, whose constant 2 is sharp (test D2, ratio `1.999999`),
and (84.2) becomes `m_2(6 beta) 4 eps^2/beta <= (4/beta + 12) eps^2 <= 16 eps^2` for `beta >= 1`, with no
restriction on `eps` (also (89.2)). The exponent `k - 1` is sharp. Test D4/D5: `10^6` samples in each of
108 cases, largest ratio of the empirical probability to the bound `0.506` (`k = 2`), `0.236` (`k = 3`),
`0.127` (`k = 4`); for two loops with both fields at the identity `Pr = 1 - exp(-kappa u/4)` to leading
order (the smallest eigenvalue of a `2 x 2` Wishart matrix with three degrees of freedom is exponential),
half the bound.

By-product. The same argument with the weights of the observed frame gives, for Lemma B of
`AUDIT-COL63-64.md`, `Pr(lambda_v <= u | S) <= (3/2) u^2` in place of `(27/8) u^2`: the union is over
`{X_j + X_k <= 2u}` instead of `{X_j + X_k <= 3u}`. Test G2 (eight sets of means, `5e5` samples each):
largest ratio `0.23`.

### 5.3 Conflicts and colours

A two-loop test at `v` reads the eight links of the squares `p(v;1,2)` and `p(v-e1-e2;1,2)` and owns the
private links `(v+e2, 1)` and `(v-e1-e2, 1)`. Two tests at the same time conflict if a private link of one
is read by the other or shares a plaquette of the four-dimensional lattice with a private link of the
other. By enumeration on tori (test D3):

* two-loop tests conflict exactly at the displacements `(0, +-1)`, `+-(1,1)`, `+-(1,2)`, `+-(1,3)`. All have
  `dy` in `{+-1, +-2, +-3}`, so `y mod 4` is a proper colouring (side `L_2` divisible by 4), and the four
  vertices `(0,0), (0,1), (1,2), (1,3)` conflict pairwise, so four colours are necessary;
* four-loop tests (the four unit squares at `v`, private links `(v+e2,1)`, `(v-e1+e2,1)`, `(v-e1-e2,1)`,
  `(v-e2,1)`) have 20 conflicting displacements, all with `|dx| <= 1`, `|dy| <= 3`, including `(+-1, 0)`;
  `(x mod 2, y mod 4)` is a proper colouring;
* time parity is needed because the same link at adjacent times shares a temporal plaquette; it also
  puts a full adjacent slice into `F_c`, which is what (84.3) uses;
* the packet's rule (same colour only at `L-infinity` distance at least 4) is conflict-free, as claimed.
  Negative controls (`y mod 3`, `y mod 2`, four loops with `y mod 4` only, no time parity) fail.

So `q = 8` (two loops) or `16` (four loops) space-time colours replace 98, and (84.3) reads
`J*1_(A_bad)J <= 2q delta_B I + 4q (I - P)`.

### 5.4 Budget

Let `p` bound the conditional probability that a vertex is not an anchor and let `q_sp` be the number of
spatial colours. In a bad block (at least `B^2/2` non-anchors) some colour class of size `n_c` has at
least `n_c/2` non-anchors when the classes are balanced, and the Chernoff bound for independent trials
gives probability at most `(4p(1-p))^(n_c/2)`; for unbalanced or empty classes the exponential-moment
argument of (89.3) with thresholds `n_c/4 + B^2/(4 q_sp)` gives `2^(-B^2/q_sp)` when `p <= 1/16` (checked
with exact binomial tails for `B = 2..12`, test D6). With `delta_B = min(1, M_B x block factor)`:

| variant | `p` | block factor | source bound | `mu` | `beta mu` at `B = 8`, `beta = 2.5` | lag `ceil(4/sqrt(mu))` |
|---|---|---|---|---|---|---|
| COL-84 | `6000 eps^2`, `eps = e^-196/100` | `e^(-B^2)` | `196 delta_B + 392 (I-P)` | `[5B^2/4 + 16 beta/eps^2]^-1` | `3.6e-176` | `10^88.5` |
| COL-89 | `16 eps^2`, `eps = 1/16` | `2^(-B^2/98)` | `196 delta_B + 392 (I-P)` | `[5B^2/4 + 4096 beta]^-1` | `2.4e-4` | 407 |
| two loops, 4 colours | the same | `2^(-B^2/4)` | `16 delta_B + 32 (I-P)` | the same | `2.4e-4` | 407 |
| four loops, 8 colours | `(16 eps^2)^3/12`, `eps^2 = 0.0360` | `2^(-B^2/4)` | `32 delta_B + 64 (I-P)` | `[5B^2/4 + 890 beta]^-1` | `1.1e-3` | 193 |
| measured floor (no bound) | | | | `Lambda_B` | `0.4` to `1.15` | 6 to 11 |

The block factor `2^(-B^2/4)` holds for every `B` with two loops, and for `B` divisible by 4 (balanced
classes) with four loops. The four-loop anchor uses `32 E_cov >= sum_v L_v^(4 loops)`, hence `128/tau` in
place of `64/tau` for a threshold `tau = 4 eps^2/beta` (test D8). The gain from the colouring is in the
block side: for a given `delta_B` one needs `B^2 >= 4 log_2(M_B/delta_B)` instead of
`98 log_2(M_B/delta_B)`, and `5B^2/4` enters `mu`. With the tiny `eps` of COL-84 and the present colourings
one would have `eps = e^-4/8` (two loops) or `0.0209` (four loops) for the block factor `e^(-B^2)`, i.e.
`log10 mu = -6.5` or `-4.9` in place of `-175.4` at `B = 8`, `beta = 1`.

All of these remain far below the last row. The scalar Poincaré step of (84.4) alone caps `mu` at
`0.8/B^2`, which at `B = 12`, `beta = 10` is `beta mu <= 0.056` against a measured `0.66` to `0.82`.

## 6. Chart constants, and sharpness of the time recursion

* **(81.1).** Verified as a `6 x 6` positive semidefinite statement for five `(r, delta)`, random search and
  Nelder–Mead on `x, y, R'`: the worst configurations use 87%, 17%, 83%, 45%, 18% of the error budget
  `a_r + b_r` (test A3). The bound is tight within 15% at the parameters of 81c.
* **(85.1).** The smallest `C` with `Hess(edge)/beta >= (1/2)|xi - O eta|^2 - C (r+delta)^2 (|xi|^2+|eta|^2)`
  found by the same search is `0.40, 0.67, 0.28, 0.56, 0.38, 0.65, 0.40` for
  `(r, delta) = (0.01, 0.01), (0.05, 0), (0.02, 0.1), (0.1, 0.02), (0.3, 0.3), (0.5, 0), (0.004, 0.004)`
  (test E3). The packet's `5` is safe. The value `2/3` at `delta = 0` is a search result, not a proof, and
  section 7 uses it only as the best case.
* **Temporal edge.** Diagonal `>= 1 - 2(r+delta)^2` is nearly attained: worst
  `(diag - 1)/(r+delta)^2 = -1.937`; mixed norm at most `0.999999` (test E4).
* **Sharpness of (81.2)–(81.4).** For the homogeneous Gaussian chain with slice curvature `beta m` and
  temporal blocks `beta c`, `-beta kappa`, the message recursion `ell' = c - kappa^2/(m + c + ell)` has the
  fixed point `m + c + ell = kappa e^theta`, `2 cosh theta = (m + 2c)/kappa`, and the adjacent correlation of
  the stationary chain is `e^(-theta)`. So the bound `rho = kappa/(m + c + ell_best)` is attained (test E6,
  gap `2e-14`), also with free masks that change in time and with empty slices. The packets' fixed
  choices of `ell_*` lose a little: 81c has `3/5` where the best `ell = 0.4410` gives `0.5257`.
* **Exact nonlinear chains (test A6).** A single `S^3` site per slice, graph chart cap, field `h`, grid of
  2109 points: adjacent maximal correlation `0.0031, 0.0473, 0.35206, 0.38180` at
  `beta = h = 4, 64, 1024, 4096`, against the bounds `0.4381, 0.3895, 0.3869, 0.3867` and the Gaussian value
  `(3 - sqrt 5)/2 = 0.38197`; with a time rotation `delta = 1/8`, `0.3538 <= 0.3953` and `0.2691 <= 0.2741`.
  The two-site block chain of COL-82 with fixed means (lens-shaped supports) tends to the Gaussian value
  `2 - sqrt 3` (test B4).

## 7. Fixed caps: (86.1), and a ceiling on what the guarded fallback can delete

### 7.1 (86.1)

`p_R = R^3 exp(-16 beta R^2)/1536` is a valid lower bound for the complement of every chord cap of radius
`R <= 1/8` under every tilt `|H| <= 6 beta`: least ratio `8.4e5` over 324 cases (test F1). The extremal case
is the cap centred at the mode with `|H| = 6 beta`, where `kappa (1 - cos psi) = 6 beta R^2/2`, so the
complement decays like `exp(-3 beta R^2)` up to a power of `beta` (measured exponent over `beta R^2` at
`R = 1/8`: `2.871`, `2.987`, `2.9988` for `beta = 1024, 16384, 262144`). The independent set, the conditional
independence and the measurability of `Jw` are as stated, and
`log(M p_(1/8)) = (2 - c/4) log(1/a) - log(5 x 786432)` tends to infinity exactly for `c < 8` (test F2). With
the true exponent the same argument works for `c < 128/3`. For orientation, the largest possible mass of
a chord cap of radius `1/8` is `0.8%`, `5.5%`, `32%`, `89%` at `beta = 1, 4, 16, 64`.

### 7.2 Ceiling on the deleted fraction

In 86b a site can be free only if its cap bit is 1. The frame `n_v` is a function of the frozen
complement, and given all other links the active link is tilted Haar with `|H| <= 6 beta`. The mass of a
geodesic ball of radius `r` is largest when it is centred at the mode and `|H| = 6 beta`, so

    E[fraction of free sites] <= cap(6 beta, r) ~ sqrt(2/pi) (x^3/3),      x = r sqrt(6 beta).

With the packet's rule `r = sqrt(mu)/32` this is `x = sqrt(6 beta mu)/32`:

| `mu` taken from | `x` (standard deviations) | ceiling per site |
|---|---|---|
| COL-84–85 (`eps = e^-196/100`) | `1.5e-89` | `1e-267` |
| four loops, `e^(-B^2)` block factor | `2.8e-4` | `6e-12` |
| COL-89, `mu <= 1/(4096 beta)` | `1.2e-3` | `4.9e-10` (the packet's (89.5): `4.7e-8`) |
| measured floor, `beta mu = 0.38` to `1.15` | `0.047` to `0.082` | `2.8e-5` to `1.5e-4` |

(Test F3.) COL-89 reached the same conclusion with its (89.5), using five sites and the cap constant 404
of COL-78; with the sharp cap mass its five-site bound `3.1e-37` becomes `2.8e-47`. The last row is not a
theorem about `mu`; it says that no improvement of the anchor estimate can raise the ceiling above
`1.5e-4` while `r = sqrt(mu)/32`.

### 7.3 Why: a race of constants at one scale

85b needs `mu/2 - 4C(r+delta)^2 = m > 0` (`C = 5` in (85.1)) and, with `c = 1 - 2(r+delta)^2`, `kappa = 1`,
the condition `c(m + c) > 1` for (81.3). For a cap of `x` natural standard deviations and `delta = 0` this
is, for large `beta`,

    beta mu  >  8 (C + 1) x^2 / 6.

| | `x = 1` | `x = 1.5` | `x = 2` |
|---|---|---|---|
| mass of the cap (per site) | 0.20 | 0.48 | 0.74 |
| `beta mu` needed, `C = 5` | 8.0 | 18.0 | 32.0 |
| `beta mu` needed, `C = 0.67` (best case of section 6) | 2.2 | 5.0 | 8.9 |
| measured `beta Lambda_B` | 0.4 to 1.15 | | |

(Test F3; at `beta = 10` the exact values are 8.02, 18.1, 32.4 and 2.25, 5.13, 9.32.) Both sides are of
order one in natural units. The measured floor does not grow with `beta` and grows slowly with `B`
(section 8), and a free site needs its neighbours in their caps as well. So the shortfall, a factor 2 to
20 for one standard deviation and 8 to 80 for two (the ranges cover both values of `C` and the measured
floors), cannot be removed by tuning `beta`, `B` or the anchor constants. The mismatch `delta` of the
frames, which is also of natural size, only adds to it.

Three directions that are not excluded, none of them established (`OPEN`):

1. *Frames at the conditional minimiser.* The minimiser of the layer action given the frozen complement
   and the endpoints is a function of the frozen data, hence a legal frame. Around it the Hessian is
   positive, the chart error is `O(r(r + delta))` with `delta` the frustration, and the question becomes
   whether `r(r + delta) <= c Lambda` holds with a usable `c`.
2. *Relative caps.* The pair potential is convex in the relative variable up to plaquette angle `pi/2`.
   Caps on plaquettes are gauge invariant and of radius of order one, but their product is not a convex
   set in link charts.
3. *No pointwise convexity.* Covariance bounds for measures that are log-concave only after integrating
   out short scales (renormalised-potential or stochastic-localisation methods, as used for
   log-Sobolev inequalities of non-convex lattice measures). The layer given its complement is a
   three-dimensional sigma model in a frozen non-Abelian background whose Goldstone modes have mass
   squared `Lambda`; the linearised prediction to test is an adjacent-slice correlation `e^(-theta)` with
   `2 cosh theta = 2 + Lambda`, i.e. a conditional correlation time of about `sqrt(beta)` lattice steps.

## 8. Wilson equilibrium data (orientation only)

`col81_86_audit/wilson_plane.py`: Kennedy–Pendleton heat bath on a periodic `12^4` lattice, 200
thermalisation sweeps, 24 configurations 8 sweeps apart, three horizontal planes each (10,368 vertices
per `beta`). Errors ignore autocorrelation. Plaquette `0.65236(18)` at `beta = 2.5` (the value usually
quoted is about `0.652`; from memory, not checked against a source).

| `beta` | plaquette | two loops: `beta lambda_min(L_v)` at 1%, 10%, 50% | four loops | loops of side 2, `/4`: 10%, 50% | side 3, `/9` |
|---|---|---|---|---|---|
| 2.5 | 0.65236 | 0.024, 0.239, 1.50 | 1.20, 2.91, 6.49 | 0.118, 0.685 | 0.056, 0.326 |
| 4 | 0.79962 | 0.021, 0.223, 1.42 | 1.15, 2.80, 6.37 | 0.144, 0.836 | 0.084, 0.472 |
| 10 | 0.92338 | 0.019, 0.214, 1.40 | 1.11, 2.69, 6.36 | 0.141, 0.890 | 0.096, 0.597 |

| `beta` | `beta Lambda_B`, `B = 4` (min, median) | `B = 6` | `B = 12` | torus `12 x 12` | floor / anchor bound, `B = 4`, `6` (median) |
|---|---|---|---|---|---|
| 2.5 | 0.13, 0.380 | 0.35, 0.525 | 0.48, 0.592 | 0.84, 0.974 | 21, 33 |
| 4 | 0.11, 0.388 | 0.22, 0.579 | 0.53, 0.702 | 0.88, 1.076 | 21, 33 |
| 10 | 0.10, 0.373 | 0.36, 0.587 | 0.66, 0.815 | 0.99, 1.153 | 19, 31 |

* The tails obey Lemma K with room: at `beta u = 0.03, 0.1, 0.3, 1` the two-loop frequencies are
  `0.013–0.016`, `0.044–0.047`, `0.12–0.13`, `0.37–0.39` against `0.09, 0.31, 0.92, 1`; four loops:
  `0, 0, <= 2.9e-4, 0.006–0.008` against `6.2e-5, 2.3e-3, 0.062, 1` or more (test W2).
* In natural units the anchor Gram is independent of `beta`: median `beta lambda_min(L_v) = 1.4` to `1.5`.
* Larger loops do not help at equilibrium: `beta lambda_min(L^(l))/l^2` falls with `l`. The gain of Lemma M
  needs a field that is coherent over the magnetic length.
* The block floor is `beta Lambda_B = O(1)`, nearly independent of `beta`, with a slow growth in `B`. The
  anchor bound `[5B^2/4 + 64/tau]^-1`, with `tau` the block median of `lambda_min(L_v)`, is a valid lower
  bound and is 19 to 33 times smaller at the median (6 to 20 times at the minimum; test W3).

## 9. COL-87–98: overlap, an erratum, and two pointers

Read after the tests above were run; not audited.

* **(89.1)–(89.2)** are Lemma T and its consequence `16 eps^2`. Tests D1 and D4 support them.
* **(89.3)–(89.4)** take `eps = 1/16` with an exponential moment and keep 98 colours. Section 5.3 reduces
  the colours to 8, which changes the block factor to `2^(-B^2/4)` and the source constants to 16 and 32;
  the argument is otherwise theirs. Not audited as such.
* **(89.5)–(89.6)** state the small deletion density of the fixed-centre guard. Section 7.2 agrees, with
  a sharper constant, and section 7.3 adds the reason and the size of the shortfall.
* **87a** re-derives Lemma B of `AUDIT-COL63-64.md` and accepts it. Lemma K improves its constant to `3/2`.
* **87b: my error.** `AUDIT-COL63-64.md` section 5.5 conjectured `Cov(S | Z_t = z) <= (C/t) I` and
  `chi_4(z) <= C/t^2` uniformly in `z`. This is false. For unit quaternions `|x + y|^2 = 2 + 2 x.y`, so at
  `t = beta` the factor `exp(beta X.Y - beta |X+Y|^2/2)` is constant and the posterior at `z = 0` is
  `phi(X) phi(Y)` times Haar: `X` and `Y` are independent, every link marginal is Haar by gauge
  invariance, and `Cov(S_e | z = 0) = I_4/2` for every `beta` (test G1). My evidence had only looked at
  typical observations. The conjecture is withdrawn; Lemma C is unaffected (it assumes the covariance
  bound), and an averaged statement, `E ||Cov(S | Z_t)|| <= C/t`, is `OPEN`.
* **(91.5), a pointer.** The observation of COL-91 records the `eta`-cells of every link of the two
  endpoint slices, and the source is the adjacent slice. Lemma S′ with `D <= 2 beta N eta = D0/(3(T+2))`
  then gives `I - Q*Q <= [1 + (e^D - 1)^2/2](I - P^2)`, which is below `C_beta (I - P^s)` for every mesh,
  every `k` and every `s >= 2`, without the transported frames, the row Dirichlet estimate or the
  Riccati comparison. The relative return price (92.5)–(92.6) uses only (91.5), so it is equally
  available for the one-slice observation, whose label count `M^N` is below that of any observation
  containing both endpoint slices. This is a first reading of one inequality. COL-90–92 need their own
  audit, and (91.4), the bound on the retained fraction, is a separate statement that this remark does
  not touch.
* **(97.2), a pointer.** COL-97 uses the full observation `B` of COL-91/93 with source `X_0`: the slab has
  interior times `0..s`, its endpoint slices `-1` and `T = s+1` are recorded in cells, and the tilted law
  is `nu_bd = f(X_-m) f(X_m) mu/c` with `m >= s+2`. Two remarks, by the Markov property alone.
  (i) By Lemma S′ the loss inequality that enters (97.2) holds for the one-slice observation `c(X_-1)`,
  with `d_2(f)` (times `1 + O(D^2)`) in place of `C_beta d_s(f)`. Total variation decreases under
  coarsening, so the sufficient criterion can be stated for the cells of one slice, where it concerns
  the density `(P^(m-1) f)(P^(m+1) f)/c` of `X_-1`: a statement about `P` alone, with no label structure.
  (ii) On the whole segment `X_-1..X_T` the tilted law has density `(P^(m-1) f)(X_-1) (P^(m-T) f)(X_T)/c`.
  If `P` has second eigenvalue `x` and `eps = x^(m-T)`, its total variation from `mu` on the segment is at
  most `(2 E f eps ||g|| + 2 eps^2 ||g||^2)/(2c)`, `g = f - E f`, hence at most `sqrt 2 eps + 2 eps^2` in the
  class of COL-97, which is below `1/8` for `eps <= 0.079`. In a two-well chain (`P w = x w`, `w = +-1`,
  `f = sqrt 2 1_(w>0)`, which is in the class) the total variation on the slice `X_T` is
  `(x^(m+T) + x^(m-T))/(2(1 + x^(2m)))`, at least `1/8` whenever `x^(m-T) >= 1/2`; the tilted density on
  that slice is a function of `w(X_T)`, so the same value holds for every observation that determines the
  sign of `w` there. So the criterion holds when the buffer `m - T` between the observation and the
  tilted slices exceeds `2.6` correlation times, and fails in such models when it is below `0.69` of one.
  Only the distance between the time window of `B` and the tilted slices enters, so the remark does not
  depend on where the window is placed inside the slab. Two consequences for the statement. The
  quantifier `m >= s+2` allows buffer one; it has to be a buffer of fixed physical length, otherwise the
  hypothesis fails in such models as soon as the correlation length exceeds `1.5` lattice steps, whether
  or not there is a gap. And the criterion is equivalent to the gap at the scale of the buffer: it holds
  if `gamma (m - T) >= 2.6`, and by COL-97 it implies `d_1 > 1/(1024 m)`. It is a reformulation of the gap
  in total variation, not a weaker boundary-mixing property. Tests G3, G4. (97.1)–(97.2) themselves,
  COL-96 and COL-98 were not checked.

**Note added 2026-12-06, after the audit of COL-87–98.** The four packets are audited in
`AUDIT-COL87-98.md`. The text of this section is left as it was written; section 7 of that file lists
what changes:

* The two pointers are confirmed and superseded: (91.5) by Corollary S′ (section 4.5 there), (97.2) by
  Lemma W and Theorem W (sections 2.2 and 2.3 there). (97.1)–(97.2), COL-96 and COL-98 are checked
  there.
* `2.6` correlation times is true and is not the sharp form of the argument: with `E f ||g|| <= 1/2` in
  place of a separate bound for each factor it is `2.268`.
* `0.69` of a correlation time came from `x^(m-T) >= 1/2`, a crude sufficient condition for failure. For
  the symmetric two-well chain and a long slab the criterion fails exactly when the buffer is below
  `log 4 = 1.386` correlation times, and "`1.5` lattice steps" becomes `0.72`.
* The averaged statement listed as `OPEN` in the item on 87b is a theorem in two of its readings
  (Lemma E there): `||E Cov(S | Z_t)||_op <= 1/t`, and `E ||Cov(S_e | Z)||_op <= 4/tau_e` for one link.
  With the operator norm of the full matrix inside the expectation, and in the source-weighted form
  that the clock needs (section 5.6 there), it remains `OPEN`.

## 10. Answers to the tickets

COL-81–83, item 1:

* Haar sign in the graph chart: correct, and the price `H_r` is sharp (A2).
* Affine supports, exact message recursion with Brascamp–Lieb: correct, also on lens-shaped supports
  with fixed means (A6, B4). Both marginal diagonal blocks are `>= beta(m + c + ell_*)`; the LC hypothesis
  is pointwise on the support as required.
* Time reversal and the good event in (83.3): correct (C6). The compact approximation is not a rank
  claim, and Lemma R gives the rank it must have.
* (83.1)–(83.2): plaquette identity with equal layers, loop incidence four, exact rationals: correct (C1,
  C2). The small-angle weakness is real for the bound and absent for the layer (section 4).
* Replay: byte-identical. Counterexample: none found. What I found instead is section 3: (83.3) does not
  need its hypotheses when `k <= s`.

COL-84–86, P0:

* Disk projection, tube constants, two-axis reduction: correct; sharp constants in Lemmas T and K.
* Private pairs and colours: correct; four colours suffice (section 5.3).
* Source-square weight and zero extension on blocks: correct (D7, D8).
* Exponential derivatives, Haar sign, quadratic mismatch Hessian: correct (E1–E4).
* Variable masks and reflection-symmetric supports: correct (E6, F4).
* (86.1): verified; no counterexample in its scope; it holds in a wider range (section 7.1).
* "Check that guarded fallback does not claim useful deletion by itself": it does not claim it. Beyond
  that, (86.2) is independent of the guard (section 3) and the deletion it permits is at most `1e-267`
  per site (section 7.2).

## 11. Replay and falsification record

* **Replay.** `node check.mjs` for both packets, on copies outside the repository; the scripts have no
  imports and no file or network access. Standard output is byte-identical to the stored `CHECKS.json`:
  1,284 and 4,108 assertions.
* **Independent harness.** `python3 -B col81_86_audit/check_col81_83.py` (about 30 seconds; 47 checks, 0
  failed) and `python3 -B col81_86_audit/check_col84_86.py` (about 80 seconds; 48 checks, 0 failed). Each
  exits with status 1 on failure and writes a `.json` and a `.log` next to it. They share no code with
  the packets; `qlib.py` holds the common quaternion and chart helpers. A: chart Hessians, Haar price,
  (81.1), constants, exact nonlinear chains. B: block Poincaré, (82.1), exact block chain. C: holonomy
  algebra, plaquette identity, exact floor, loop frames, finite reversible chains for (83.3)–(83.4) and
  Lemma S. D: tube, axis lemma, conflicts and colourings on four-dimensional tori, tails, budgets,
  (84.3), (84.4). E: exponential chart, (85.1), temporal blocks, masks. F: caps, (86.1), ceilings, guard
  rule, Lemmas R and S′. G: the counterexample of COL-87b, the constant `3/2`, and the two statements of
  the pointer to (97.2).
* **Wilson run.** `python3 -B col81_86_audit/wilson_plane.py` (about 90 seconds; 3 checks, 0 failed).
* **Failures on the way** (all mine, none in a packet): a grid maximum at a kink compared with a
  tolerance of `1e-6`; the BLAS thread cap applied after numpy was imported; a threshold `0.25` for the
  loop-frame constant where integer loop sizes give `0.2453`; a cap-tail quadrature that missed a sharp
  peak and returned zero, then an underflow at `beta = 16384`, and adaptive-quadrature warnings (now fixed
  Gauss–Legendre pieces, with identical numbers); a test of (86.1) that asked for growth at
  `log(1/a) = 80` when `c = 7.9`; a first tail for `k` loops with the constants `27/32` and `2/3`, replaced
  by the trace argument of Lemma K; a first colour count of 8 for two-loop tests, where the enumeration
  gives 4; a threshold `2e-47` where the value is `2.8e-47`; a tolerance of `1e-14` on a quantity computed
  from the 1600th power of a matrix; and a first reading of section 7.3 as a shortfall of "10 to 100
  whatever the constants", corrected to the table there.

## 12. Not done, and what would change the conclusions

* Not audited: COL-87–89, COL-90–92, COL-93–95 and COL-96–98 (`eb9b817`, `3a071ac`, `af79bd6`, `2cf0bc2`),
  each with a request to Fable; the two pointers of section 9 are first readings of single inequalities
  and do not replace those audits. Also not audited: COL-60 and COL-65; the files of PR #1 listed in
  `AUDIT-COL63-64.md` section 7; the centre symmetrisation of 86b. No Lean.
  (Note added 2026-12-06: the four packets COL-87–98 are now audited in `AUDIT-COL87-98.md`.)
* The Wilson data are short runs on one lattice size and are used only for orientation. No simulation
  of the conditional layer was made; the prediction at the end of section 7.3 is untested.
* Lemmas S, S′, R, Λ, M, T, K each have one reader and a numerical check. Counterexamples would be: a
  reversible chain and an observation containing a slice with loss above `I - P^(2k)` (C6, F6); a rank-`n`
  observation with a pivot below `lambda_(n+1)^s` (F5); a torus with floor below `Lambda(theta)` or a plane
  violating `16 l^2 E_cov >= sum L^(l)` (C3); a tilt and a plane with tube probability above `m_2 t^2` (D1);
  axes with `min_i N_i > 2 lambda_min(M)` (D2); a monochromatic conflicting pair (D3).
* Section 3 would lose its point for the packets if the intended slab had a buffer `k > s`; then (83.3)
  and (86.2) are not implied by Lemma S, and the question moves to the bad-event term and the rank.
* The constant `0.67` in section 6 and the measured floors in section 8 are not bounds.
