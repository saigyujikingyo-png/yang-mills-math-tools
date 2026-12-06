# Round review — FWA-1–7 (skeptic pass on this packet)

Independent Claude Fable 5.2 session, 2026-12-05. Inputs read: chat head `5cd22b4`
(`convergence-audit-1205`, `column-window-fusion-1205`, `observed-frame-label-semigroup-1205`), PR #1 head
`53b26a3` (`collective-certificates-2026-12-05/blocks/PROOF.md`, `label-dynamics-2026-12-05/signed/PROOF.md`
§§1–3). Neither branch was modified. No Wilson simulation, no Lean, no continuum statement.

## What actually joins the critical path

1. **A calibration of R13** (PR #1 round 13) in the control it was stated for. The tent criterion is
   scale-consistent — it passes at a window of 39.6–45.5 correlation lengths instead of the proved 16384 —
   but it can certify at most 7.5% of the local gap (FWA-3).
2. **A repair.** The loss is caused by the tent. With the trapezoid weight (ramp of 1.76 correlation
   lengths) the same Knabe proof certifies `1 - 34/(mu b)` of the local gap in the scalar control (FWA-7).
   This is a change of one definition in R13; the remaining Wilson input becomes an almost unweighted
   finite-volume Poincaré inequality with worst-case boundary.
3. **A no-go for C61/C62 as posed.** `lambda_col >= 60/m` is false in the massive Gaussian control at every
   fixed physical window (FWA-4.2–4.4), and letting the fusion length `R` grow makes the necessary time
   extent grow like `R^2` for any spatial weight (FWA-4.5).
4. **A missing lemma.** A raw-link window criterion at `b ~ xi` is only possible if gauge-orbit directions
   relax much faster than physical ones; the Gaussian link control with one common mass fails at
   `b < 49/mu^2` whatever the ramp (FWA-5, FWA-7). For Wilson this must come from compactness: the
   orbit-layer lemma, `OPEN`.
5. **A cold audit of the label-loss inequality**: correct, constant `3789/2`, but ultraviolet; it restates
   the gap problem at label level (AUDIT-LABEL-LOSS.md).

## Where this packet is weak (in decreasing order of concern)

* **Gaussian controls have no worst exterior.** In both controls the frozen exterior only shifts the mean,
  so the "uniform over touching exteriors" clause of R13's window input — the clause most likely to fail
  for Wilson — is not tested at all. A pass in the control says nothing about that clause.
* **The link control is not a gauge theory.** It has the Wilson interaction graph and a mass in every
  direction. It shows what a direction-blind estimate cannot do; it does not model compact orbits. The
  heuristic "orbit coordinates relax on a time scale polynomial in `beta`" is not proved here.
* **Tabulated versus proved.** Proved: FWA-1, FWA-2, FWA-3 (bracket), FWA-4.1–4.4, FWA-4.5 items 1–3, FWA-5,
  FWA-6, Lemma FWA-7.1, the inequality of FWA-7.2. Tabulated only: the constants `39.6`, `45.5`, `7.5%`,
  `39.3`, `34.3` (scans at `mu <= 0.2`; the necessary-side trapezoid scan is exhaustive only for
  `mu >= 0.1`), `30 R^2/nu` (exhaustive scan at `sigma = 0`, `R nu <= 1/8`), and the monotonicity of
  `m^2 lambda_t` used to locate the exact threshold `m_star` (it is false at `m = 2, 3`).
* **`e_N` closed form.** The identification of the free-end constant with the Kummer root rests on a
  continuum Hellmann–Feynman computation; lattice values converge to it but the lattice-to-continuum error
  is not bounded.
* **Two errors of an earlier draft of this packet were found on re-derivation and removed**: the claim
  that a fused gate with the sup-norm tent passes on `O(xi)` blocks for any `R` (false, FWA-4.5), and the
  claim that nested-box tents are forced (the right rule is a ramp, FWA-6/7). The same kind of error may
  remain elsewhere; an independent replay is requested in CODEX-HANDOFF.md.
* **Independent test of the Knabe step.** A separate exact test of R13's algebra on small frustration-free
  models was run in this session (`knabe_audit/`): 110 instances, no violation; the trapezoid weight on
  Ising and Potts rings, 717 claim checks, 0 failed. Small models only.
* **The topological remark** is a heuristic and is labelled as such.

## What this packet does not do

* It proves nothing about the `SU(2)` Wilson measure at weak coupling. Every Wilson statement is `OPEN` or
  `CONJECTURE`. No mass gap is claimed.
* It does not audit `signed/PROOF.md` §4–5, the `root/` and `orbit/` notes, R13's detectability/Chebyshev
  transfer to the physical gap, or `COL-63/64` (the P0 ticket of `CODEX-FABLE-HANDOFF.md` is not done).
* It does not test any window input on Wilson configurations.

## Decision and stop rules

* Keep R13 as the finite-window route, restated with the trapezoid. Stop spending effort on C62's scale
  balance; a block gate needs a ramped sup-norm weight and bounded `R`, and is then R13 in block form.
* The next decisive item for the window route is the orbit-layer lemma (proof or counterexample at a
  worst-case exterior). If it is false for some admissible exterior, the raw-link window input is false as
  stated and the route must move to gauge-invariant, exterior-averaged block statements.
* Do not tighten the label constant `3789/2`; it is irrelevant to the open step.
* A numerical Wilson window certificate with the tent would under-report a true gap by a factor of at
  least 13; use the trapezoid before drawing conclusions from a negative margin.

---

# Addendum — skeptic pass on the GCCR audit and on proposals F6–F9

Added later the same day, after reading the chat branch up to `e69aa29` and PR #1 at `128b02f`.

## What joins the critical path

1. **An independent confirmation** that the displayed inequalities of COL-66–80 and of the audited parts of
   the PR #1 response are correct, with a falsification harness that shares no code with the packets.
2. **Three sharpenings** that change the reading of the estimates: the sharp `rho` in (69.1); the fact that
   the `e^(2 beta)` separations are a property of the worst label; the true rates of the ribbon statements.
3. **Two structural statements**: all audited inequalities hold for `U(1)`; releasing a layer of links is
   an ordered three-dimensional `O(4)` model.
4. **One proved tool** (Lemma LC) and one **computed control** (hierarchical flow) that were not in the
   repository.

## Where this part is weak (in decreasing order of concern)

* **The audit is a single pass by one reader.** "No error found" is not "verified": every `[H]` line of
  `AUDIT-GCCR.md` section 2 was re-derived once, in a few hours. The `[H+]` lines have an additional
  numerical attack, but on small exact models. COL-76 section 2d, (79.3) and the twelve-colour geometry of
  COL-78 were only read. COL-60, COL-63/64, `physical/PROOF.md` and `audit/PROOF.md` were not audited at all
  (COL-63/64 were audited afterwards: second addendum below).
* **The harness failed four times on its own mistakes** (listed in `AUDIT-GCCR.md` section 5), one of which
  looked for a moment like a counterexample to (80.4). The same kind of mistake may remain in a check that
  passes.
* **Group-blindness is an observation about proofs, not a theorem.** The claim is that each proof goes
  through for `U(1)`; this was checked by reading, statement by statement, not by rewriting each proof for
  `U(1)`. The masslessness of `U(1)_4` is quoted for the Villain form.
* **The `O(4)` obstruction concerns raw variables.** The order parameter is not gauge invariant; for
  gauge-invariant slice functions only a conjecture (polynomial decay) is stated.
* **The sharp ribbon constant `2 - sqrt(3)` is a conjecture** outside one row; it rests on exact one-row
  spectra and on the Gaussian limit.
* **F7 is a model, not the theory**; its decrement is four times the one-loop value and its `U(1)` version
  has no true Coulomb phase. F8's table is Gaussian. F9's Wilson statement is `OPEN`, and the lemma excludes
  by hypothesis exactly the slow non-convex modes.
* **Literature items quoted from memory** (Creutz 1979, Göpfert–Mack 1982) or from abstracts (Ito;
  Müller–Schiemann) must be checked before they are cited anywhere else.

## Decision and stop rules

* Do not spend further cycles on the constants of pins, carriers or ribbons: the worst-label bounds are
  attained and the true rates are known in the solvable cases.
* Before a new GCCR step is counted as progress, state which hypothesis fails for `U(1)_4` (F6).
* Next decisive item on this side: the small-field block pivot (F9 `OPEN` statement) for the smallest
  non-trivial block, or a counterexample exterior; in parallel, the GCCR chain on the hierarchical lattice
  (F7 ticket). If the chain does not close there within `beta_0` steps, redesign the labels before returning
  to Wilson.

---

# Second addendum — skeptic pass on the COL-63/64 audit

Added later the same day (`AUDIT-COL63-64.md`, `col63_audit/`).

## What joins the critical path

1. **An independent confirmation** of every displayed statement of COL-63 and COL-64, with a harness that
   shares no code with the packets.
2. **Lemma B**: the tail of the observed three-loop frame is `(27/8) u^2` uniformly in `t`, `S`, `beta` and the
   volume, and the exponent is sharp. The polynomial growth `A(t) = O((1+t)^6)` was an artifact.
3. **The Hessian split** (64.1'): the low-chaos part of the vertical forcing is paid by `N_t(U)` with the
   constant `K(K-1)` and without the frame.
4. **Three statements about the residual**: it is not payable by `N_t(U)` (Proposition D); payment by the
   label loss is a posterior susceptibility bound (pointwise: fourth order; in time average: second
   order, Lemma C); the orbital drift pays only the vertical-output block.

## Where this part is weak (in decreasing order of concern)

* **Lemma B and Lemma C have one reader.** Each proof is short, and each has a numerical check, but the
  Monte Carlo for Lemma B covers 266 hidden fields with `|mu_e| <= 2 sqrt(32)` (and the single-loop step up
  to `|mu_e| = 30`), while the lemma claims all means; and Lemma C is checked on a one-link law only.
* **Proposition D lives at `beta = 0`.** That is inside the stated range of (64.1) and outside the physical
  window `t <= beta`; the continuity argument does not reach `t <= beta`. Its growth is slow at large `t`
  (several thousand links are needed at `t = 8`). It shows that the truncation cannot be removed in
  general, not that it bites for a physical source at weak coupling.
* **"Dominated" is a statement about constants.** `L_z(c_low)` and `T_low V_z` are different pieces of the
  same vector. The comparison in which COL-64 is meant to be used was not audited, so it is not checked
  that it accepts the second piece in place of the first, nor whether it needs the forcing pointwise in
  `t` (quartic bound) or in a time average (Lemma C).
* **The table of the frame majorant (4.2) uses synthetic hidden fields**, not Wilson configurations; the
  factor 55 to 200 is an indication.
* **The conjecture of 5.5 is not proved**, and its only general evidence is a log-concave shadow, which
  excludes by hypothesis the non-convexity of the Wilson posterior (several local maxima of the alignment
  functional). It is ultraviolet in character and cannot by itself give a mass gap.
* **PR statements are quoted, not re-audited**: `gauge_drift` (1), (3), (6), (9)–(10).
* **The harness failed three times on its own mistakes**, and the first version of Lemma B had the
  constant 27 (`AUDIT-COL63-64.md` section 6).

## Decision and stop rules

* Do not spend further cycles on the constants of COL-63: use `27/8`. Do not use the observed frame for the
  low chaos: use the Hessian split.
* The decisive item on this line is the posterior covariance bound `Cov(S | Z_t = z) <= (C/t) I` at weak
  coupling (then Lemma C), or a `z` at which it fails. If it fails on a set of non-negligible probability,
  the payment of the vertical forcing by the label loss has to be redesigned before more is built on it.
* A mass gap cannot come out of this line alone: every proved statement here holds for a flat or an
  Abelian hidden field. The infrared input has to come from the label contraction of COL-65 or from
  elsewhere.

Note added 2026-12-06: the second item above is settled in the negative. The pointwise bound fails at
`z = 0`, `t = beta` (COL-87b; erratum in `AUDIT-COL63-64.md` 5.5). The item becomes the averaged bound, and
the question whether atypical observations of this kind have negligible weight.

---

# Third addendum — skeptic pass on the COL-81–86 audit

Added 2026-12-06 (`AUDIT-COL81-86.md`, `col81_86_audit/`, `METHOD-CARDS-F10-F14.md`).

## What joins the critical path

1. **An independent confirmation** of every displayed statement of COL-81–86, with a harness that shares
   no code with the packets, and a first set of Wilson equilibrium numbers for the quantities they bound.
2. **A baseline for loss comparisons** (Lemmas S, S′, R). An observation that contains a slice, or the
   cells of a slice, within `s` steps of the source satisfies `I - Q*Q <= C (I - P^s)` for free. From now
   on a loss comparison counts only with a buffer or with a rank or label bound below the one-slice
   baseline.
3. **The exact floor** of the covariant Laplacian for the coherent non-commuting background (Lemma Λ) and
   a constructive frame with the right power (Lemma M): the non-Abelian curvature input of 83a is of
   order `theta^2`, not `theta^6`.
4. **Sharp anchor probabilities and minimal colourings** (Lemmas T, K, section 5.3). With the threshold at
   the block median the anchor bound is a factor 19 to 33 below the measured floor.
5. **A quantitative statement of what is missing for deletion** (section 7): the ceiling on the free
   fraction and the budget `beta mu > 8 (C+1) x^2/6` against a measured floor of order one.
6. **An erratum**: the pointwise posterior covariance conjecture of the previous round is false.

## Where this part is weak (in decreasing order of concern)

* **Section 3 may be beside the authors' point.** Lemma S is almost a tautology, and it is correct; the
  risk is in my reading of what (83.3) and (86.2) are for. If they are meant only as the legality of the
  full observation before pruning, the content sits in the pruned statements ((86.3), (91.4), (92.4)),
  and I did not audit whether those beat the one-slice baseline. I checked the geometry in the text of
  86b and COL-91 (endpoint slices next to the sources are recorded), not with the authors.
* **Each of the seven lemmas has one reader.** The proofs are short and each has a numerical check, but
  the checks are finite: Lemma S′ on twelve chains of 18 states, Lemma R on ten chains, Lemma Λ on a grid
  of momenta and four tori, Lemma K by Monte Carlo in 108 cases.
* **The two pointers of section 9 are first readings.** For (91.5) I verified which labels the observation
  contains and nothing else in COL-90–92. For COL-97 I did not check (97.1)–(97.2); the equivalence with
  the gap uses their implication as stated, and the failure for small buffers is shown in two-well
  models, where the constant is `0.69`; for a Gaussian-like slow mode I estimate `0.47`, not tested.
  (Note added 2026-12-06: the estimate `0.47` was wrong by a factor two. The computed value is `0.9605`,
  and the sharp value for the symmetric two-well chain is `log 4 = 1.386`, of which `0.69` was a crude
  sufficient condition: `AUDIT-COL87-98.md`, section 7 and test W9.)
* **The Wilson data are thin**: one lattice size (`12^4`), 24 configurations 8 sweeps apart per coupling,
  no autocorrelation analysis, three couplings. "Independent of `beta`" and "slowly growing in `B`" rest
  on that. The floor at `B = 12` is still below the torus value, so the growth in `B` is not resolved.
* **The ceiling of section 7.2 is an obstruction for these charts, not a no-go theorem.** It assumes the
  packet's rule `r = sqrt(mu)/32` and frames read from the frozen complement. The shortfall "2 to 80" uses
  `C = 5` (proved in the packet) or `C = 0.67` (a search result at `delta = 0`), and floors measured on
  typical configurations.
* **The statements about typical configurations repeat the pattern of my refuted conjecture.** There the
  evidence came from typical observations and the counterexample was an atypical one. Here the floor
  `beta Lambda_B` is reported at the median and at the minimum of 72 to 648 blocks; its lower tail is
  not controlled.
* **The four-loop budget** assumes `B` divisible by 4 and uses `32 E_cov >= sum L^(4 loops)`; the two-loop
  one holds for every `B`. The table of section 5.4 is arithmetic on proved inequalities, except the last
  row, which is measured.
* **The harness failed eleven times on its own mistakes** (section 11 of the audit), among them a first
  version of the `k`-loop tail with wrong constants and a first colour count of 8.

## Decision and stop rules

* Do not count a loss comparison `I - Q*Q <= C (I - P^s)` as progress unless it comes with a buffer
  `k > s` or with a rank or label bound below the one-slice baseline. Apply the same test to (91.5),
  (92.5)–(92.6) and the loss input of COL-93 and COL-97 before building on them.
* Do not spend further cycles on the anchor constants. They cannot close the gap to the measured floor,
  and the measured floor does not suffice.
* Treat the boundary criterion of COL-97 as a reformulation of the gap. It is useful only if the tilted
  class gives a handle that the spectral form does not.
* Next decisive item on this side: the natural-scale layer test (card F14). If frames at the conditional
  minimiser give caps of one standard deviation with a positive Hessian, the convex route reopens with
  non-empty deletion; if the admissible radius is below a tenth of a standard deviation, link-chart
  convexity is closed and the conditional layer has to be handled by a method without pointwise
  convexity.

---

# Fourth addendum — skeptic pass on the COL-87–98 audit

Added 2026-12-06 (`AUDIT-COL87-98.md`, `col87_98_audit/`, `METHOD-CARDS-F15-F20.md`).

## What joins the critical path

1. **An independent confirmation** of every displayed statement of COL-87–98, with six scripts that
   share no code with the packets, and one false prose remark (after (91.4)).
2. **The boundary criterion of COL-97 as a window quantity** (Lemma W, Theorem W). It holds if
   `gamma min(bL, bR) >= 2.268` and implies `gamma m >= 0.0953`; the label structure does not enter. In
   measurable form: no balanced gauge-invariant event may be predictable with probability above `5/8`
   from its occurrence at both ends of the slab. Two quantifiers follow: a buffer of fixed physical
   length, and volumes above the confinement length.
3. **The rate profile of the clock** (Lemmas J1–J3, Proposition J4). The rate is the source-relative
   posterior covariance; every clock has the same integral; in the solvable Wilson circle
   `t G(t) < 1`; and the certificate (94.7) is equivalent to `G_U(u) <= A` for all sources and all clock
   times, so a constant barrier pays `beta sup G`, between `1.9` and `17` times the true `J_s` there.
4. **The one-slice baseline applied to COL-91–92** (Corollary S′): (91.5) and (92.1)–(92.6) hold for the
   cells of one slice with `C' - 1 = (e^D - 1)^2/2`, at lag 2. And the cap ceiling for sampled anchors
   (Lemma G): the scheme of COL-91 deletes nothing at `beta <= 10`.
5. **Two identities for loop frames** (Lemmas K′, HM): `69120 C_*` becomes `1568 C_*` in (88.10).
6. **The averaged covariance bound in its unweighted form** (Lemma E), and the place of what is still
   missing, the source-weighted form (section 5.6 of the audit).
7. **Corrections** of three figures of the previous round (`2.6`, `0.69`, `0.47`).

## Where this part is weak (in decreasing order of concern)

* **The statements of sections 2 and 3 have one reader.** Lemma W, Theorem W, Lemmas J1–J3 and
  Proposition J4 were written and tested by the same session. The proofs are short and each has a
  numerical test, but a test written by the author of a proof shares its blind spots. One error of
  this kind was found only when the method cards were written: a sentence on the barrier profile
  ignored the slack of the local price (section 8 of the audit; now test L8). After that the product
  formula of Proposition J4(i) was given a test that does not use its proof (C3).
* **Two packets were audited by forked sub-sessions of the same model.** A fork shares the context and
  the habits of its parent: it is a second pass, not a second mind. The new lemmas and the findings
  were re-derived and re-tested by the main session (`recheck_forks.py`). The displays of COL-90–92
  other than (91.5), and several remarks on COL-87–89, have had the sub-session's reading only.
* **The conjecture `t G(t) <= C` is extrapolated from a model with independent links.** The Wilson
  circle has no magnetic term and its gap is the rotor gap. The heuristic offered for four dimensions
  (pinning of order `t`) reasons about typical observations, which is the pattern of the conjecture
  that 87b refuted. The one-link inequality behind `t G <= 1` in the circle is itself verified
  numerically only.
* **My reading of the geometry of COL-97 and COL-91.** The window `[-1, s+1]`, the buffers `m - 1` and
  `m - s - 1`, and the fact that the observation records the cells of the slice next to the source are
  taken from the text and were not confirmed by the authors. If the intended observation keeps a
  buffer between the source and every recorded slice, Corollary S′ does not apply as written, and
  Remark R1 says what remains.
* **"The criterion is the gap" is a statement about a class.** The converse direction of Theorem W uses
  the median witness of COL-96. If the criterion is required only for a smaller class of `f`
  (centre-even functions, or a physical image), the converse holds for the sources whose witness lies
  in that class and for no others.
* **The four-dimensional data are thin**: `L^3 x 40` boxes, a periodic time direction a few sector
  lifetimes long, ten jackknife blocks, no autocorrelation analysis, physical scales quoted from memory.
  They show the sign and the size of the centre-sector effect and nothing more. The heat bath behind
  the deletion onset of COL-91 is four configurations per coupling.
* **Conjecture AD has one-link evidence only**, and section 5.6 shows that it would not tell a jump
  seam from a diffusive one.
* **Literature.** arXiv:2612.00849 (COL-98) was not read. No search was made for earlier statements of
  Lemma K′ or of the window form of Lemma W; both are elementary and may be known.
* **The harnesses failed on their own mistakes more than thirty times** (section 8 of the audit), among
  them a false violation of Lemma K′ from an ill-conditioned inverse and a false violation of the
  barrier comparison from an amplified rounding error.

## Decision and stop rules

* Treat the criterion of COL-97 as the gap in total-variation form. Work on it only with a buffer of
  fixed physical length and volumes above the confinement length, and in the window form `TV^W`. Its
  measurable form (card F15) is the one test on this line that can be run now.
* Do not use a `u`-independent barrier. A certificate of the type (94.7) is judged by the profile
  `lambda_max(R(u), b(u) V(u))` that it must dominate. Measure the jump index `T_w` and
  `V(beta/2)/V(beta)` before investing in a proof of either shape (card F16).
* Apply the one-slice baseline (card F10) to every statement built on (91.5): none of (92.1)–(92.6),
  (93.4)–(93.6) or the loss input of (97.2) counts as compression unless it comes with a buffer or with
  a label count below `M^N`.
* Do not spend further cycles on the constants of (88.9)–(88.10) or on the anchors of COL-91. The
  first pay a term of order `beta C_*` in invariant units whatever the constant; the second delete
  nothing below `beta` of order `10^3 B^2`.
* A new hypothesis or certificate passes two gates before anything is built on it: a shadow (card F6)
  and the positive control (card F17).
* Next decisive items on this side: a proof or a refutation of the one-link inequality of Proposition
  J4(iv); the source-weighted covariance bound in the smallest model with a magnetic term (one
  plaquette); and the natural-scale layer test of card F14, which is still open.
