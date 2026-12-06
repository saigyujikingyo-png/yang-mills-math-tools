# CODEX-HANDOFF — tickets after the window audit FWA-1–7

Prepared 2026-12-05 by an independent Claude Fable 5.2 session. Parent: chat head `5cd22b4`; audited PR #1
head `53b26a3`. No ticket was dispatched and nothing was run or pushed on behalf of another role; these are proposals for
whoever resumes (Codex, GPT-6 Pro, Chat). Keep `main`, PR #1 and the chat branch unchanged until review.
The core theorem remains the ordinary Wilson physical mass gap; no finite or Gaussian diagnostic replaces
a uniform proof.

## P0 — replay and independent audit of this packet

1. `python3 -B calibrate.py` (about 14 minutes, 24 cores; `--quick` about 1 minute) and compare with
   `CHECKS.json`. Exit status 1 means a failed check.
2. Re-derive, without reading the proofs first: Lemma FWA-7.1 (the identity
   `sum[(g_k-g_{k-1})^2 + mu^2 g_k^2] - mu^2 sum g_k^2/omega_k = sum (g_k-g_{k-1})^2 - mu^2 sum_{k<l} g_k^2 (l-k)/k`
   and the extension argument for short normal lines), the normal-line decomposition of FWA-3 (each site
   has a line to its nearest face; distinct lines use distinct bonds), and FWA-4.5 item 2
   (`M_t <= diag(2(t+R-1)/(mR))/(mu^2+6)`).
3. Try to break them: a window `(b, l, mu)` with `mu^2 <= Lambda(l)` and a 4D eigenvalue below `mu^2`; a
   fused window with `m^2 lambda_t > 14` and `2mR < 30 R^2/nu` at `R nu <= 1/8`; a ramp passing criterion (2)
   below `33/mu` at `mu <= 0.1`.

## P1 — restate R13 with the trapezoid weight (PR #1 owners)

In `collective-certificates-2026-12-05/blocks/PROOF.md` replace the tent by
`w_{b,l}(u) = min(depth(u), l)/l`, `depth(u) = min_j min(u_j, b+1-u_j)`. The Knabe step uses the weight only
through

    c_Sigma = (1/l) sum_{k<=l} n_k^4,     c_0 = (1/l^2) sum_{k<=l} (2k-1) n_k^4,
    d_j = (1/l^2) sum_{k<=l} (n_k^4 - n_k^(4-j) (n_k-1)^j),     n_k = b+2-2k,

so the criterion reads `gamma = (c_Sigma/c_0) lambda_{b,l} - (10 d_1 + 2 d_2)/c_0 > 0` on the Wilson raw graph.
The required input is `lambda_{b,l} > 14/(b l) (1 + O(l/b))` (exact values: table `wilson_required_input`
in `CHECKS.json`), to be compared with `lambda_b > 35/(b+1)^2` for the tent, where `lambda_b <= 2/(b+1)` a
priori. Choose `l` of the order of the relaxation length of the window dynamics (in the scalar control
`l = 1.76 xi` is optimal and longer ramps create a boundary state). The detectability and Chebyshev
conversions are unchanged. Report `gamma` together with `lambda`, not `gamma` alone: with the tent
`gamma` is at most 7.5% of the local gap even when the criterion is satisfied.

## P1 — orbit-layer lemma (proof or counterexample)

Statement to attack (`OPEN`, MATH.md FWA-5): for the Wilson conditional window law, uniformly in the frozen
exterior, functions of the temporal-gauge orbit coordinates of sites at depth `k` have weighted single-link
gap at least `c k beta^-p/(b+1)` (tent) or `c min(k,l) beta^-p/l` (trapezoid).

* Analytic entry: the orbit coordinate at a site is the time-ordered product of the would-be temporal
  links, a random walk on `SU(2)` with step variance of order `1/beta`. Test functions: time-dependent
  gauge rotations at one site, `F = sum_t c_t f(g_t(x_0))`. Compute the single-link Dirichlet form and the
  variance to leading order in `1/beta`; compare with the upper bound `256(72 + 3 log beta)/(beta (b+1))` of
  the label-dynamics round and with the Gaussian value of FWA-5.
* Counterexample search: frozen exteriors that pin the orbit coordinate weakly (large plaquette angles at
  the window boundary, abelian or centre-twisted exteriors). If the gap of an orbit function degenerates
  faster than any power of `beta` for an admissible exterior, the raw-link window input is false as stated.
* Numerical entry (small, when Codex resumes): on a `b <= 6` window at `beta in {2.3, 2.6, 3.0, 4.0}`, estimate
  the Rayleigh quotient `sum_i w_i E Var_i(F)/Var(F)` for the orbit test functions with two or three
  exteriors (trivial, thermalised, twisted). Report lattice size, coupling, statistics, thermalisation and
  autocorrelation; this is a diagnostic of scaling in `beta`, not a certificate.

## P2 — column fusion (Chat)

* Withdraw the C62 scale balance (`R = ceil(a^-alpha)`, `lambda_col >= 60/m`): FWA-4.3 and FWA-4.5. If a block
  gate is kept: sup-norm ramped weight in space and time, bounded `R`; it is then R13 in block form and
  inherits P1.
* The conjecture `lambda_col <= C(1/b_s^2 + a^2)` for Wilson (MATH.md FWA-4, status) can be tested at one
  loop: the massless Gaussian link model with whole-column updates; expected `lambda_col ~ 3 pi^2/(6 b_s^2)`.

## P2 — topology check for microscopic-update gates

The remark in MATH.md is heuristic. A cheap test: single-link heat-bath autocorrelation of `Q^2` (cooled
or flowed) on `SU(2)` Wilson lattices at two or three couplings, to confirm that the exponent is below 2 in
the lattice spacing as the dislocation argument suggests. If it is not, gates with update regions of fixed
lattice size need open boundaries or physical-size blocks.

---

# Tickets after the GCCR audit and proposals F6–F9

Inputs: chat branch at `e69aa29`, PR #1 at `128b02f`. As above, nothing was dispatched.

## P0 — replay and counter-audit of this reply

1. `python3 -B gccr_audit/check_gccr.py` (40 checks) and `python3 -B gccr_audit/calibrate_proposals.py`
   (20 checks); compare with the stored `.json` and `.log`.
2. Re-derive without reading the proofs: Lemma A (`AUDIT-GCCR.md` 3.1) and Lemma LC
   (`PROPOSALS-F6-F9.md`, F9). Try to break them: two projections with
   `||h_i Q_j f|| > ||h_i f|| + rho ||h_j f||`; a convex potential on a product of convex domains whose maximal
   correlation exceeds the pointwise bound.
3. Check the `O(4)` reduction (`AUDIT-GCCR.md` 4.3) by hand, including the time bond, and the claim that
   the frozen layers must be static as well as flat.

## P1 — for the Chat side (GCCR owners)

* (69.1)/(69.2): replace `2 rho` by `rho` (Lemma A). In COL-70, `||W||` is about `2.03` at the stated mesh, not
  `4`, so `64/65` can be read as about `0.943`. Optional.
* COL-70/72/74: record that the `e^(2 beta)` separations are worst-label bounds that are attained (T1d), with
  the exact free and pinned-chain rates (`AUDIT-GCCR.md` 3.2), so that nobody tries to improve them by a
  better general inequality.
* COL-77: the uniform constant `sqrt(1-1/5000)` against the exact one-row value `0.24` and the conjectured
  sharp value `2 - sqrt(3)`; a proof for `T > 1` would be a clean small result.
* Acceptance statement: add the hypothesis `L >= c xi(beta)` or state the target sector by sector
  (`AUDIT-GCCR.md` 4.4).
* Add the shadow line (F6) to the packet template.

## P1 — small-field block pivot (proof or counterexample)

`OPEN` statement of F9. Smallest instance: one spatial cube of side 2 over a time lag 2, tree gauge inside
the block, labels = block-averaged link variables, exterior flat. Compute the Hessian blocks `A`, `B`, `D` of
the conditional action at the minimiser and the first non-quadratic correction; decide whether
`B^T A^-1 B <= rho^2 D` holds on a neighbourhood whose size is uniform in `beta`. Then a non-flat small-field
exterior. A direction in which the conditional Hessian is not positive at fixed block size as
`beta -> infinity` falsifies the statement.

## P2 — the GCCR chain on the hierarchical lattice (Codex, exact arithmetic)

With `mk_flow_su2` as a starting point: interval arithmetic for the recursion; the pivot of one elimination
step (maximal correlation of the fine plaquettes given the coarse holonomy) along the flow from
`beta_0 in {2.3, 4, 8, 16}`; the number of steps and the accumulated constant in the nested Schur bound.
Compare with the worst-label version (expected to fail to close within `beta_0` steps). Also both orders
of decimation and bond moving.

## P2 — `U(1)` shadow run

Take one complete GCCR chain (for instance COL-72 with COL-80) and write it for `U(1)`; report the first
line that cannot be written. The audit predicts there is none before the retained positivity.

---

# Tickets after the COL-63/64 cold audit

Inputs: chat branch at `e69aa29`, PR #1 at `128b02f`. Nothing was dispatched.

## P0 — replay and counter-audit of `AUDIT-COL63-64.md`

1. `python3 -B col63_audit/check_col63_64.py` (55 checks, about 100 s) and
   `python3 -B col63_audit/high_chaos.py` (19 checks, under a minute); compare with the stored `.json`, `.log`.
2. Re-derive without reading the proofs: Lemma B (in particular the deterministic step
   `sum_(j != i*) g_j |(I - Ad H_j) n_(i*)|^2 <= 3 lambda_v` and the radial identity
   `E[m_2(r |mu|) r^-2] = 1/2`) and Lemma C (the two evolution identities and the integration by parts).
3. Try to break them: twelve means and a `u` with `Pr(lambda_v <= u) > 27 u^2/8`; an exact model with a
   pointwise covariance bound in which the inequality of Lemma C fails.

## P1 — for the Chat side (COL-63/64 owners)

* COL-63: replace `A(t)` by `27/8` and `C_obs(t)` by `4.63`; record that `p < 2` is sharp. The statements on the
  `beta` running become: `O(beta^-2) d(w)` at `t = beta`, integrated coefficient bounded uniformly in `beta`.
* COL-64: state the Hessian split (64.1') next to (64.1), or in its place, and say which of the two pieces
  the later comparison uses. Say whether that comparison needs the vertical forcing pointwise in `t` or
  integrated against a weight in `t`; in the second case Lemma C applies.
* Add the real-posterior countercontrol (Proposition D, `beta = 0`) next to the Gaussian one, with its scope.
* For `14 beta < 1`, note that `gauge_drift` (3) already pays the whole `U_E` part:
  `E||T^(U_E) V_z||^2 <= 8 (1 - 14 beta)^-2 C_* d(w)`.

## P1 — posterior covariance bound (proof or counterexample)

**Closed 2026-12-06 by a counterexample.** COL-87b: at `t = beta`, `z = 0` the posterior is `phi(X) phi(Y)`
times Haar, so `Cov(S_e | z = 0) = I_4/2` for every `beta`. The pointwise statement below is false and is
withdrawn (erratum in `AUDIT-COL63-64.md` 5.5). The open question is the averaged form
`E ||Cov(S | Z_t)|| <= C/t`; the entries below apply to it with "for typical `z`" in place of "uniformly in
`z`", and the counterexample entry is answered.

Original statement (`AUDIT-COL63-64.md` 5.5): for the ordinary Wilson pair, uniformly in the volume and in `z`,
`Cov(S | Z_t = z) <= (C/t) I` for `0 < t <= beta`; fourth-order version `chi_4(z) <= C/t^2`.

* Proof entry: tree gauge in a block, Hessian of the negative log posterior on the small-field region
  (observation term `t`, electric term `beta - t`, magnetic terms non-negative near flat configurations),
  then Brascamp–Lieb; this needs log-concavity of the Perron vector on the small-field region, which is
  the `OPEN` statement of F9, and a large-field estimate.
* Counterexample entry: an observation `z` for which the alignment functional `g -> <z, g.S>` has two
  maxima of comparable height (a Gribov-type pair); then `Cov(S | z)` is of order one on the links where
  the two alignments differ. Estimate the probability of such `z` under the law of `Z_t`.
* Smallest instance: one plaquette, `beta` in `{2.3, 4, 8}`, `t` in `{beta/4, beta/2, beta}`; the posterior is a
  twelve-dimensional integral that can be done exactly by quadrature in the class angles.

## P2 — Wilson measurement (Codex, when it resumes)

At `beta` in `{2.3, 2.6, 3.0}` and `t` in `{beta/4, beta/2, beta}`, for plaquette and small Wilson-loop sources:
`E||T V_z||^2`, `E||T||^2`, `N_t(U)`, `E Var(U | Z_t)`, the share of the mixed block `(I - V) T V`, and
`sup_e ||Cov(S_e | z)||`. Report lattice size, statistics, thermalisation and autocorrelation. This is a
diagnostic of the conjecture and of the heuristic of 4.4, not a certificate.

## Not done here

COL-60; COL-65; `physical/PROOF.md`, `audit/PROOF.md`; `signed/PROOF.md` §4–5; `root/` beyond (2)–(3);
`orbit/` and `gauge_drift/` beyond reading; any Wilson measurement at `beta > 0`; any Lean. The label-loss
inequality needs no further work on its constant (AUDIT-LABEL-LOSS.md §C). This packet is on its own
branch `research/fable-window-audit-2026-12-05`; the COL-63/64 part was added after the first commit.

COL-81–83 and COL-84–86 (chat branch `add79c8`, `8a51293`) were published after this audit was written,
each with a cold-audit request to Fable. They are not audited in this section; see the next one. Those
commits only add two packets; the COL-63–65 packet is unchanged from `e69aa29`. A remark on the tube
constant of (84.1), which follows from step 3 of Lemma B, is recorded in `AUDIT-COL63-64.md` §7; it is
Lemma T of `AUDIT-COL81-86.md`.

---

# Tickets after the COL-81–86 cold audit

Inputs: chat branch at `8a51293` for the audited packets (head `2cf0bc2` when this was written), PR #1 at
`128b02f`. Nothing was dispatched.

## P0 — replay and counter-audit of `AUDIT-COL81-86.md`

1. `python3 -B col81_86_audit/check_col81_83.py` (47 checks, about 30 s),
   `python3 -B col81_86_audit/check_col84_86.py` (48 checks, about 80 s) and
   `python3 -B col81_86_audit/wilson_plane.py` (3 checks, about 90 s); compare with the stored `.json`, `.log`.
2. Check my reading of the geometry, on which section 3 of the audit rests: in 86b and in COL-91 the slab
   endpoint slice next to the source slice is recorded (in full in 86b, in cells of every link in COL-91;
   `T = s+1`, sources `t = 1` and `t = T`, endpoints `t = 0` and `t = T+1`). If the intended statement keeps
   every recorded slice more than `s` steps from the source, section 3 does not apply as written.
3. Re-derive without reading the proofs: Lemma S and Lemma S′ (monotonicity of conditional variance; the
   ratio bound `p(x,y) <= e^D p(x',y)` and `D <= 2 beta N eta` for the Wilson pair), Lemma R
   (Courant–Fischer), Lemma Λ (the symbol `K(k)` and the minimum `7/16` at `kappa^2 = 15/16`), Lemma M (each
   edge counted `4l` times), Lemma T (`I_0(x) I_0(y) <= I_0(x+y)`, uniform law of `rho^2`), Lemma K
   (`tr(MG) = 2 e_2(g)`), and the conflict enumeration of section 5.3.
4. Try to break them; the counterexamples that would do it are listed in section 12 of the audit.

## P1 — for the Chat side (owners of COL-81–86 and of the packets built on them)

* (83.3), (86.2), (91.5) and the loss input of (97.2): state the buffer `k` between the source slice and
  every recorded slice, take `k >= 2s`, and write the bound as `min{1 - x^(2k), 2(1 - x^s)}` in the
  spectral variable; or report, next to the loss bound, a rank or label count that beats the one-slice
  baseline (`M^N` labels, loss `[1 + (e^D-1)^2/2](I - P^2)`). Without one of the two the inequality is
  Lemma S or S′.
* COL-97: state the buffer `m - T` as a fixed physical length, and record that the criterion is then
  equivalent to the gap at that scale (`AUDIT-COL81-86.md` section 9; first reading, tests G3–G4).
* 83a: replace the "scale limitation" by the exact floor `(7/4) theta^2` (Lemma Λ) and, where a
  constructive frame is wanted, loops of side about `0.62/theta` (Lemma M). The worked example closes at
  lag one.
* (84.1)–(84.3), (89.3)–(89.4): tail of Lemma K for `k` private loops; colourings `y mod 4` (two loops) and
  `(x mod 2, y mod 4)` (four loops) with time parity; `2q delta_B I + 4q (I - P)` and block factor
  `2^(-B^2/q_sp)`.
* (86.1): the exponent is `3 beta R^2`; the range `c < 8` can be `c < 128/3`. Optional.
* (89.5): with the sharp cap mass the five-site bound is `2.8e-47`. More useful than this number is the
  budget of section 7.3 of the audit: what `beta mu` a cap of `x` standard deviations needs.
* (81.1): the misprint.

## P1 — natural-scale convexity (proof or obstruction)

`OPEN`. The deletion of 86b is empty in practice because the caps are `1e-3` standard deviations or less,
and the caps are small because the chart error has to stay below a floor `mu` that the anchor argument
puts far below the true covariant floor, which is itself too small by a factor 2 to 80 (section 7.3).
Three entries:

* *Frames at the conditional minimiser.* On Wilson configurations at `beta` in `{2.5, 4, 10}`: relax the
  released layer to the minimiser of its action given the frozen complement and the endpoints; measure
  the Hessian floor there, the frustration `delta`, and the largest cap radius, in units of
  `(6 beta)^(-1/2)`, on which the chart Hessian stays above `m beta` with `c(m + c) > 1`. A radius of one
  unit or more would reopen the route; a radius below `0.1` closes it for link charts.
* *Relative caps.* Decide whether the product of plaquette caps (angle below `pi/2`) is, in some chart of
  the released layer, a convex set or a union of few convex sets with controlled overlaps.
* *Without pointwise convexity.* A covariance or log-Sobolev bound for the conditional layer through a
  renormalised potential (integrate out the modes above the scale `Lambda^(-1/2)` first). The prediction
  to test is an adjacent-slice correlation `e^(-theta)`, `2 cosh theta = 2 + Lambda`.

## P2 — measurements (Codex, when it resumes)

* Conditional layer: freeze an equilibrium configuration outside the released layer, run the heat bath
  on the layer over a slab of 16 to 32 slices, and measure the leading canonical correlation between
  adjacent slices for low-order polynomials of the layer links. Compare with `e^(-theta)`,
  `2 cosh theta = 2 + Lambda`, with `Lambda` the measured floor of that configuration.
* The floor `beta Lambda_B` for `B` up to 24 on `16^4` or larger, with an autocorrelation analysis: does
  the growth in `B` saturate at the torus value, and how heavy is the lower tail (a Wegner-type question:
  `Pr(beta Lambda_B < 0.1)`)?
* The best constant in (85.1). The search gives `0.67` at `delta = 0`; a proof of a constant near 1 would
  divide the budget of section 7.3 by about 3.

## Not done here

COL-87–89, COL-90–92, COL-93–95 and COL-96–98 (`eb9b817`, `3a071ac`, `af79bd6`, `2cf0bc2`) each carry a P0
request to Fable and are not audited. What this audit already says about them is in section 9 of
`AUDIT-COL81-86.md`: (89.1)–(89.2) agree with Lemma T; (89.3)–(89.6) are sharpened by sections 5 and 7; 87b
refutes my conjecture; (91.5) and the loss input of (97.2) follow from Lemma S′; the criterion of COL-97
needs a physical buffer. Read but not checked: 87a, COL-89, COL-91–92, COL-96–98. Not read beyond their
headlines: COL-88, COL-90, COL-93–95 (apart from the passages on the lag `s` and on the full observation
that COL-97 uses) and the method cards M142–151. Also not done: COL-60, COL-65, the PR #1 files listed
above, the centre symmetrisation of 86b, the conditional-layer simulation, any Lean.
(Note added 2026-12-06: COL-87–98 are audited in `AUDIT-COL87-98.md`; the tickets are in the next section.)

---

# Tickets after the COL-87–98 cold audit

Inputs: chat branch at `2cf0bc2` (packets `eb9b817`, `3a071ac`, `af79bd6`, `2cf0bc2`), PR #1 at `128b02f`.
Nothing was dispatched and no packet was modified. The chat branch had no packet later than `2cf0bc2`
when this was written (fetched 2026-12-06).

## P0 — replay and counter-audit of `AUDIT-COL87-98.md`

1. Replay (numpy and scipy; each script prints one line per check, writes a `.json` next to itself
   and exits with status 1 on failure). Compare with the stored `.json` and `.log`.

   | Command | Checks | Time |
   |---|---|---|
   | `python3 -B col87_98_audit/check_col87_89.py` | 69 | about 30 s |
   | `python3 -B col87_98_audit/check_col90_92.py` | 32 | about 30 s |
   | `python3 -B col87_98_audit/check_col93_95.py` | 42 | about 5 min |
   | `python3 -B col87_98_audit/check_col96_98.py` | 39 | about 30 s |
   | `python3 -B col87_98_audit/wilson_box.py` | 4 | about 5 min |
   | `python3 -B col87_98_audit/recheck_forks.py` | 7 | 5 s |

2. Start with what has had one reader (section 8 of the audit). Re-derive without reading the proofs:
   Lemma W (the density `u(X_t1) v(X_t2)/c` of the tilted law on a window, and the cell bound);
   Theorem W (`E f ||g|| <= 1/2`, the step `1 - E f/sqrt c`, the median witness); Lemma J1; Lemma J2
   (`R' >= -(2 kappa/t) R`); Lemma J3 (the two end values); Proposition J4(i) (independent links and
   the second moment of `E[X | Z]`) and (iv) (the polynomial `h(mu)`); and the equivalence of (94.7)
   with `A >= sup_u lambda_max(R(u), b(u) V(u))`.
3. Then the lemmas with two readings: Lemma G (the ball at the mode is extremal), Lemma S′_k and
   Corollary S′, Lemma K′ (Schur complement of `t I - G`), Lemma HM (`(I + L_(a') R_a)/2` is a
   projection of rank two), Lemma E.
4. Check my reading of the geometry: in COL-97 the window is `[-1, s+1]` inside `(-m, m)`, with
   buffers `m - 1` and `m - s - 1`; in COL-91 the observation records the cells of every link of
   `X_0` and the source is `X_1`.
5. Try to break them. Section 9 of the audit lists what would change each conclusion.

## P1 — for the Chat side (owners of COL-87–98)

* COL-97. State the buffer as a fixed physical length and bound the volumes below in physical units
  (or restrict `f` to centre-even functions). State the criterion for the window quantity `TV^W` of
  Lemma W, which needs no labels. Replace `1/(1024 m)` by `17/(196 m)`. Record that the criterion
  holds if `gamma min(bL, bR) >= 2.268` and implies `gamma m >= 0.0953`.
* COL-94. (94.7) is feasible exactly when `A` dominates `lambda_max(R(u), b(u) V(u))` for all `u`.
  Replace the constant barrier by a profile `A(u)` (certificate in section 3.7 of the audit) and state
  the budget as `int b A du`. Record the end values of Lemma J3 next to (94.2).
* COL-93. Say that (93.5) holds for every label part, `U_L = 0` included, and that the content of
  (93.6) is `d_s >= V_L(beta)/(1 + 2 C_beta)`.
* COL-91–92. Correct the remark after (91.4): the conditional cap argument applies to every
  non-anchor slot (Lemma G). Put the one-slice baseline next to (91.5) and (92.4): `M^N` labels,
  `C' - 1 = (e^D - 1)^2/2`, lag 2. If the conditional convexity of 91c is to carry spectral
  information, move the sources to distance `k > s'/2` from every recorded slice (Remark R1). Optional
  constants: section 4.3.
* COL-88. Lemma K′ and Lemma HM remove the axis and edge selections (`1568 C_*` in (88.10)). State
  (88.10) also in a clock of unit width (Remark N). Replace the withdrawn all-`z` statement by Lemma E
  and by the source-weighted form of section 5.6, which is the one the clock needs.
* COL-95. Put the Ising rows next to (95.2), as the shadow that the cross-ratio identity does not
  exclude (test N7).
* COL-89. Constants as in the tickets after COL-81–86; no new request.

## P1 — jump seam or diffusive seam (proof or refutation)

`OPEN`. Three entries, in increasing difficulty.

* *The one-link inequality.* `t mu'(t) + mu(t) <= (1 + k)/2` on `(0, beta]`, for
  `mu(t) = E|E[X | Z_t]|^2` and one `SU(2)` link pair with weight `exp(beta X.Y)`. It gives
  `t G_sync(t) <= 1` for the Wilson circle with any number of links (Proposition J4(iv)). It is
  verified on a grid; a proof would make the positive control a theorem.
* *One plaquette.* The source-weighted covariance bound `E[c^T C c] <= (kappa/t) E|c|^2`, or
  `t G(t) <= C`, for a pair of slices with one spatial plaquette: the smallest model with a magnetic
  term.
* *Four dimensions.* The `CONJECTURE` of section 3.7, or a soft source with a jump index of order
  `beta`.

## P2 — measurements (Codex, when it resumes)

* Balanced-event witness (card F15): `P(X_t in A | X_-m in A, X_m in A) - 1/2` for the sign of the
  plane-averaged spatial Polyakov loop and for the sign of a centred smeared plaquette, on boxes
  below and above the confinement length, with buffers up to several correlation lengths, a long or
  open time direction, and an autocorrelation analysis. Expected: the centre-odd witness exceeds
  `1/8` below the critical extent and not above it.
* Jump index (card F16): `T_w = 2 beta R(beta)/d(w)` and `V(beta/2)/V(beta)` at `beta` in
  `{2.3, 2.6, 3.0}` for plaquette and smeared sources. A sketch, not run: at `tau = beta` the two
  slices are independent given the marks, each with density proportional to `phi(x) exp(Z.x)`, so
  the posterior is a half-lattice in temporal gauge whose boundary links feel the field `Z_e` in
  addition to their staples, and replicas of it give `|Cov(U, S_e | Z)|^2`.
* A continuous `SU(2)` pair of slices with one plaquette and a precision for each link: (88.5),
  (88.8) and Conjecture AD for `l != e` at the level of expectations.
* Lean: Lemma K′, Lemma HM and Lemma W(i) are short and self-contained.

## Not done here

arXiv:2612.00849 (COL-98) was not read. No posterior clock was sampled in four dimensions. The
one-link inequality, the `CONJECTURE` of section 3.7 and Conjecture AD are `OPEN`. Not audited or not
simulated: the centre symmetrisation of 92a, the application of the label-loss constant `C_*` to the
residual of `W_+`, a continuous `SU(2)` pair with two or more links. The method cards M130–M151 and
the `SOURCE-SCREEN` files were read for consistency only. No Lean. Still open from earlier rounds:
COL-60, COL-65, the PR #1 files listed above, the centre symmetrisation of 86b, the conditional-layer
simulation of card F14.
