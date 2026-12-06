# AUDIT-COL87-98 — cold audit of COL-87–98 (asynchronous Ward clock, transported anchors, mesoscopic clock, boundary stability)

Independent Claude Fable 5.2 session, 2026-12-06 UTC. This is the reply to the four tickets addressed to
Fable in the `CODEX-FABLE-HANDOFF.md` files of the packets

| Packet (chat branch `research/chat-erasure-curvature-2026-12-04`) | Items | Commit |
|---|---|---|
| `gccr-async-ward-clock-1205` | COL-87–89 | `eb9b817` |
| `gccr-transported-anchor-compression-1206` | COL-90–92 | `3a071ac` |
| `gccr-mesoscopic-clock-locality-1206` | COL-93–95 | `af79bd6` |
| `nonperturbative-stability-distillation-1206` | COL-96–98 | `2cf0bc2` |

all under `research/frontier-method-distillation-2026-12-03/`, read at `2cf0bc2`; none of them was modified.
The requests are quoted and answered one by one in section 6. The standing guidance of the Chat side was
taken as the brief: independent falsification, and proof of a missing lemma where one can be found, not a
further set of sufficient conditions.

**How the audit was made.** COL-93–95 and COL-96–98 were audited by this session. COL-87–89 and COL-90–92
were audited in parallel by two forked sub-sessions of this session (same model, same context up to the
fork), each writing its own harness. Their reports were not taken on trust: every display of COL-87–89
was also re-derived by hand in the main session; the new lemmas of both reports and the findings of the
COL-90–92 report were re-derived by hand and re-tested with separate code (`recheck_forks.py`); and all
scripts were run again by the main session. Section 8 says what has had two readings and what has had
one.

**No mass gap is claimed, by the packets or here.** Everything below is at a fixed finite cutoff, or is
an exactly solvable model, or is labelled `OPEN` / `CONJECTURE`.

Notation of the packets: ordinary `SU(2)` Wilson model, stationary raw temporal path; adjacent slices
have density proportional to `phi(X) phi(Y) exp(beta sum_e X_e.Y_e)`; `P g = K(phi g)/(K phi)` is the
positive self-adjoint transfer operator on `L2(pi)`, restricted to centred gauge-invariant functions;
`d_k(w) = <w,(I - P^k) w>`, `d = d_1`; `S_e = X_e + Y_e`; marks `Z_e = tau_e S_e + sqrt(tau_e) G_e`;
`V_U(tau) = E Var(U | Z, tau)`, `c = grad_z E[U|Z] = Cov(U, S | Z)`, `T = Hess_z E[U|Z]`,
`C = Cov(S | Z)`, `R_l = E|c_l|^2`, `H_le = E||T_le||^2`, `D_le = E c_l^T C_le c_e`;
`W_+ = (w(X) + w(Y))/2`, `Var W_+ = 1 - d/2`, `V_(W_+)(beta, …, beta) = d/2`. Added here: `x`, the norm of
`P` on centred functions, and `gamma = -log x` (the gap in lattice units); for a time window
`[t1, t2]` inside `(-m, m)` the buffers `bL = t1 + m`, `bR = m - t2`; `D`, a bound for the oscillation of
the logarithm of the transition density inside a cell of the partition (`D <= 2 beta N eta` for the
Wilson pair, section 4); for a clock, `G` denotes the rate per unit of precision,
`G = -d log V/d theta`; `k = I_2(beta)/I_1(beta)`.

## 1. Verdict

1. **No error was found in any displayed statement of COL-87–98.** Every numbered display and every
   unnumbered inequality used downstream was re-derived and attacked numerically:
   `col87_98_audit/check_col87_89.py` (69 checks), `check_col90_92.py` (32), `check_col93_95.py` (42),
   `check_col96_98.py` (39), `wilson_box.py` (4) and `recheck_forks.py` (7); none fails. The six packet
   checkers replay byte for byte (5,163; 9,744 and 528; 22,277 and 410; 2,546 assertions). One prose
   claim is false (item 5); no misprint was found in a display.
2. **COL-97: the boundary criterion is the gap, measured at the scale of the buffer (section 2).** For
   every observation on a time window that records the `eta`-cells of the two end slices of the window,
   the total variation between the boundary-tilted law and the stationary law is, up to
   `(e^(2D) - 1)/2`, a quantity `TV^W` that depends on `P`, `f` and the two buffers only (Lemma W); the
   label structure of COL-91 does not enter. With `x = e^(-gamma)`: (a) the criterion holds whenever
   `gamma min(bL, bR) >= 2.268`; (b) if it holds, then `gamma m >= 0.0953` and
   `d_1(w) >= 17/(196 m)` for every centred normalised `w` (Theorem W; the packet's constant is
   `1/(1024 m)`). Between the two, exact examples: a symmetric two-well chain needs
   `gamma b >= log 4 = 1.386`; a Gaussian mode needs `gamma b >= 0.9605`; a slow mode carried by a set of
   probability below `0.0159` needs nothing. So the statement to be proved in P1 of the handoff is the
   mass gap in total-variation form, not a weaker boundary-mixing property.
3. **COL-97: two quantifiers (sections 2.4–2.5).** (i) The text allows `m >= s + 2`, that is a buffer of
   one lattice step. In the exactly solvable Wilson model in two dimensions (a circle of `N` links) the
   criterion then fails at weak coupling although the model has a gap: the witness `{tr H > 0}` has
   `TV = 0.38`, `0.49` at `beta = 40`, `160` (`N = 4`), and needs a buffer of `1.2` to `1.7` correlation
   times. The handoff's P1 already asks for "a common finite physical buffer", which is the right
   form. (ii) "All required volumes" must exclude physically small boxes, or the buffer must exceed the
   lifetime of a centre sector: on `4^3` and `6^3` boxes at `beta = 2.5` to `2.8` the centre-odd witness
   (sign of a spatial Polyakov loop) gives `TV >= 0.25` to `0.33` at a buffer of eight lattice steps,
   while on `8^3` at `beta = 2.3` it gives nothing. A proof of the criterion uniform in the volume must
   therefore use the confinement scale.
4. **COL-93–95: the identities are right; the constant barrier of (94.7)–(94.9) is the wrong shape
   (section 3).** For the synchronous clock the rate is the source-relative posterior covariance,
   `G(t) = E|Cov(U, S | Z_t)|^2 / E Var(U | Z_t)` (Lemma J1), which is the averaged form asked for in the
   COL-87–89 handoff in place of the withdrawn all-`z` conjecture. In the exactly solvable Wilson circle
   the whole clock of the holonomy source is computed (Proposition J4): `t G(t) < 1` at every precision,
   so `V_s(t) <= (beta/t) d_s/2`; for the randomised clock of COL-94, `G` vanishes at zero precision,
   peaks at `0.45/N` to `0.54/N` at mean precision `0.4 N` to `0.8 N` (asymptotically `0.43/N` at
   `0.94 N`), and decays like `1/theta` down to `2/(s beta)`. A `u`-independent barrier `A >= sup G` then
   gives `A beta` between `1.9` and `17` times the true `J_s` in the tested cases, growing like
   `(beta/N)/log(beta/N)`, while `J_s = log(beta/(N s)) + O(1)`. The certificate (94.7) is feasible
   exactly when `A` dominates the rate of every source of the span at every clock time, so this loss
   belongs to the certificate and not to a choice of multiplier. A seam with jumps behaves in the
   opposite way (one Ising link: `G` about `2` at every precision, `V(beta/2)/V(beta) = 54` at
   `beta = 5`), so the `1/t` law is a property of the small-step Wilson kernel, not of the seam
   identities. `CONJECTURE` (`OPEN` in four dimensions): `G <= C/t` for precision
   `t >= theta_0 = O(1)` at weak coupling, along the synchronous clock and, in the mean precision,
   along the randomised one. If it holds, the part of `J` that is linear in `beta` is accrued at
   precision below `theta_0`, a barrier at the critical slope `3 pi^2/11` cannot hold for all `u`, and
   the certificate needs a `u`-dependent barrier (section 3.7).
   Two numbers decide between the two pictures and can be measured: the jump index
   `beta G_sync(beta) = 2 beta R(beta)/d(w)` and the ratio `V(beta/2)/V(beta)`.
5. **COL-90–92: correct, and (91.5) with everything built on it follows from the cells of one slice
   (section 4).** The observation of COL-91 records the cells of the endpoint slice next to the source,
   so Lemma S′ of `AUDIT-COL81-86.md` gives `I - Q*Q <= C' (I - P^2)` with
   `C' - 1 = (e^D - 1)^2/2`, for every mesh, guard rule, `B` and `T`: `1.8e-6` against the packet's
   `C_beta - 1 >= 1` at `beta = 2`, at lag 2 instead of `s`. The transported frames, the row Dirichlet
   estimate and LC do not enter (91.5), (92.1)–(92.6). The count (92.4) is not a reduction against that
   baseline (`M^N` labels). The remark after (91.4), that the conditional cap argument "cannot apply to
   centers depending on the actual anchor labels", is false: it applies to every non-anchor slot, and
   gives `E[1 - f_keep] <= (1 - a_B) cap(6 beta, 1/(32B))^3`, at most `5.3e-11` for `beta <= 10`. So at
   accessible coupling the new observation reads every cell value, like the guarded observation of
   COL-86/89; (91.3)–(91.4) are correct and bind only for `beta > 2.3e9` and `beta > 5.9e11`.
6. **COL-87–89: correct (section 5).** (87.1)–(87.4), the Ward relation, the Hardy step with Gaussian
   conjugation, the incidence 24, (88.5)–(88.10) with the `l = e` case and the acceleration term, and
   (89.1)–(89.6) were re-derived by hand and tested, including on exact non-product posteriors. Two new
   lemmas (a trace form of the axis lemma and an exact harmonic identity for a loop) remove the axis and
   edge selections and improve `69120 C_*` in (88.10) to `1568 C_*`; no conclusion changes. The averaged
   form of the withdrawn all-`z` covariance bound is a theorem in its unweighted reading (Lemma E); the
   source-weighted reading that the clock needs is `OPEN` (section 5.6). `J_rand` is the same number in
   every clock, `log((2 - d)/d)`. As the packet says, (88.9)–(88.10) pay an integrated local label-error
   term and do not bound `J_rand`.
7. **Skeptic's summary.** After these four packets the critical path is unchanged: what is missing is a
   lower bound for the retained collective energy at the physical scale. COL-93 moves the unknown from
   `J_s` to `J_L` at an `O(1)` price, but the label part is the source rounded to cells (item 5), so
   `J_L` is the same problem on an `eta`-net. COL-94 reduces the local production to a price `O(D0/beta)`
   exactly, and leaves the far score `F`, where the whole difficulty sits. COL-97 reformulates the gap
   (item 2). (95.2) is a property of every local action: Ising rows below the critical temperature
   satisfy it exactly and have an exponentially small gap (test N7), so it can exclude the mixture of
   95a and nothing softer; the packet says as much.
8. **Corrections to earlier statements of this packet (section 7).** The pointer to (97.2) in
   `AUDIT-COL81-86.md` section 9 gave `2.6` correlation times as sufficient; the sharp form of that
   argument gives `2.268`. `ROUND-REVIEW.md` estimated `0.47` for a Gaussian-like slow mode, untested; the
   computed value is `0.9605`. The same pointer said that the criterion fails in two-well models below
   `0.69` of a correlation time; that was a crude sufficient condition for failure, and the sharp value
   for a symmetric two-well chain is `log 4 = 1.386`.
9. **Inventory of what is added.** Proved here: Lemma W and Theorem W (section 2); Lemmas J1–J3,
   Proposition J4(i), (iv) and the equivalence of the certificate (94.7) with its conclusion
   (section 3); Lemma G, Lemma S′_k and Corollary S′ (section 4); Lemma K′,
   Lemma HM, Proposition V and Lemma E (section 5). Computed exactly: the boundary criterion and the
   whole posterior clock of the two-dimensional Wilson model. Measured (orientation): centre-sector
   persistence on four-dimensional boxes. `OPEN`: the `CONJECTURE` `t G(t) <= C` of section 3.7,
   Conjecture AD of section 5.5, and the one-link inequality of Proposition J4(iv), which is verified
   numerically only.

## 2. COL-96–98

### 2.1 Item table

Legend for all tables: `[H]` re-derived by hand; `[H+]` re-derived and attacked numerically (test id);
`[R]` read and relied on (source named); `[N]` not audited.

| Item | Statement (abridged) | Status | Remark |
|---|---|---|---|
| 96 | median witness: `f >= 0`, `\|\|f\|\| = 1`, `E f <= 1/sqrt 2`, `d_k(f) <= 2 d_k(w) <= 2k d` | `[H+]` P1 | the support of `f` has probability at most `1/2`; the two parts have squared norms summing to `1 + m^2` |
| 96 | `n_ell >= 1 - 4 ell d`; `x^(2 ell)(1 - x) <= 1/(2 ell + 1)`; (96.1) | `[H+]` P2 | largest ratio of the two sides of (96.1): `0.21` |
| 96 | `lambda phi_h = M_h^2 K phi_h`; `lambda` is the Perron eigenvalue of `M_h K M_h` | `[H+]` P3 | `M^2 (h/Ph) K(phi h) = M^2 (K phi) h` |
| (96.2) | identity and inequality | `[H+]` P3 | |
| 96 | the vacuum of `M_h K M_h` is `h Ph pi/<h, Ph>`; its distance to `h^2 pi` "tends to zero with `\|\|h - Ph\|\|`" | `[H+]` P3 | ground state `phi_h/M_h`; explicit bound `TV <= \|\|h - Ph\|\|`, since `<h, Ph> <= 1` gives `(h^2 - h Ph/<h,Ph>)_+ <= h \|h - Ph\|` |
| 96 | tail of `log(M_h^2/M^2)`; affinity `E h <= 1/sqrt(2 n_ell)`; `TV >= 1 - 1/sqrt(2 n_ell)` | `[H+]` P3, P4 | |
| 96 | `h` strictly positive, bounded, continuous at fixed cutoff ("smoothing") | `[H]` | the kernel of `P` is strictly positive and continuous on a compact space |
| 97 | `c = <f, P^(2m) f> = 1 - d_(2m)(f) > 0`; the interior law of `nu_bd` is the original conditional law | `[H+]` W0 | brute force over all paths of small chains |
| (97.1) | `TV(nu_src, nu_bd) <= sqrt(2 d_m(f)) + d_(2m)(f)/2` | `[H+]` W1 | largest ratio `0.60` |
| (97.2) | lower bound for `TV(nu_bd^B, mu^B)` | `[H+]` W2 | correct; a stronger bound follows from one slice without the label loss (Theorem W(b)) |
| 97 | criterion implies `d_1(w) > 1/(1024 m)` | `[H+]` W6b | arithmetic correct; the constant improves to `17/(196 m)` |
| 97 | quantifiers `m >= s + 2`, `a m <= h_*`, "all required volumes" | sections 2.4, 2.5 | buffer one is allowed by the text and fails; small volumes fail |
| 98 | `Ad(i)`, `Ad(j)` commute, no common fixed vector; `-Delta_tw >= 4 sin^2(pi/(2N))`; `2 cosh omega = 2 + lambda`; `N omega_0 -> pi` | `[H+]` T1–T3 | |
| 98 | commuting holonomies share an adjoint axis: zero mode on the periodic torus | `[H+]` T4 | |
| 98 | statements about arXiv:2612.00849 | `[N]` | the paper is later than the training data of this model and was not read; nothing here depends on it |
| §Checks | 2,546 assertions of `check.mjs` | `[R]` | replayed, byte-identical |

### 2.2 Lemma W (the label total variation is a window quantity)

Setting of COL-97: `mu` the stationary path law on `[-m, m]`, `f >= 0`, `||f|| = 1`,
`nu_bd = f(X_-m) f(X_m) mu/c`, `c = <f, P^(2m) f>`. Let `-m < t1 <= t2 < m`, `bL = t1 + m`, `bR = m - t2`,
`u = P^bL f`, `v = P^bR f`, `u' = P^(bL-1) f`, `v' = P^(bR-1) f`.

**Lemma W.** (i) On the path segment `X_t1, …, X_t2` the law `nu_bd` has density
`u(X_t1) v(X_t2)/c` with respect to `mu`. Hence for every observation `B` that is a function of that
segment,

    TV(nu_bd^B, mu^B) <= TV^W := (1/2) E_mu | u(X_t1) v(X_t2)/c - 1 | .

(ii) Suppose the transition density satisfies `p(x, y) <= e^D p(x', y)` whenever `x, x'` lie in one cell
of a partition, and `B` determines the cells of `X_t1` and of `X_t2`. Then

    TV(nu_bd^B, mu^B) >= TV^W - min{ (e^(2D) - 1)/2 ,
                                     theta ( sqrt(d_2(u')) ||v|| + ||u|| sqrt(d_2(v')) )/c } ,

with `theta = (e^D - 1)/sqrt 2`; the second entry is at most `2 theta/c`.
(iii) For a single time `t` in the window, `TV(nu_bd^(X_t), pi) >= 1 - E f/sqrt c`, and for the cells of
`X_t` alone the bound is `1 - e^D E f/sqrt c`.

Proof. (i) Markov property and reversibility: the conditional expectation of `f(X_-m) f(X_m)` given the
segment is `(P^bL f)(X_t1) (P^bR f)(X_t2)`. Total variation decreases under maps. (ii) Let `g` be that
density and `g_bar` its conditional expectation given the two cells; `TV^W <= TV^cells + E|g - g_bar|/2`.
Since `u(x) = int p(x, y) u'(y) pi(dy)` with `u' >= 0`, `u` varies by a factor at most `e^D` inside a
cell, and so does `v`; hence `|g - g_bar| <= (e^(2D) - 1) g_bar` and `E g_bar = 1`. For the second entry,
`E|g - g_bar| <= 2 E|g - g'|` for every function `g'` of the cells; take `g' = u~ v~/c` with `u~, v~` the
cell averages, and use `||u - u~||^2 <= ((e^D - 1)^2/2) d_2(u')`, which is the computation in Lemma S′.
(iii) The density of `X_t` is `(P^(m+t) f)(P^(m-t) f)/c`; its affinity with `pi` is at most
`sqrt(E P^(m+t) f  E P^(m-t) f)/sqrt c = E f/sqrt c` by Cauchy–Schwarz; inside a cell the density varies by
at most `e^(2D)`, which costs the factor `e^D` in the affinity. ∎

In COL-97 the window is the slab of COL-91/93 (`t1 = -1`, `t2 = s + 1`) and `B` records the cells of both
of its end slices, so with the packet's mesh (`D <= 1/(24 beta (T+2))`) the quantity in the criterion is
`TV^W` up to `D`, which is at most `1.9e-3` (`beta = 2`) and decreases with `beta`. **The criterion is
therefore a statement about `P`, `f` and the buffers `bL = m - 1`, `bR = m - s - 1`.** The label loss
`E Var(f(X_0) | B) <= C_beta d_s(f)`, which the handoff asks about, is not needed for the lower bound:
(iii) gives it from one slice. Tests W0, W3, W4 (1,500 cases, `D` up to `0.24`; the first entry of the
minimum is used up to `8%`).

### 2.3 Theorem W (the criterion against the gap)

Class of COL-97: `f >= 0`, `||f|| = 1`, `E f <= 1/sqrt 2`, `c >= 1/2`. Let `x = e^(-gamma)` be the norm of
`P` on centred functions and `g = f - E f`.

**Theorem W.** (a) For every `f >= 0` with `||f|| = 1`,

    TV^W <= [ E f ||g|| (x^bL + x^bR) + 2 ||g||^2 x^(bL + bR) ] / (2c) ,

and in the class `TV^W <= (x^bL + x^bR)/2 + 2 x^(bL + bR)`. So the criterion `TV <= 1/8` holds for the
whole class as soon as `x^min(bL, bR) <= eps_0 = (sqrt 2 - 1)/4 = 0.10355`, that is
`gamma min(bL, bR) >= 2.268`.
(b) If `TV <= 1/8` holds for the cells of one slice of the window (a fortiori for an observation that
determines them) and every member of the class, then `d_1(w) >= 17/(196 m)` for every centred normalised
`w` when `D = 0`; in general `m d_1(w) >= (1 - (32/49) e^(2D))/4` and
`x^(2m) <= 1/2 + (16/49) e^(2D)`; for `D = 0` the latter is `x^(2m) <= 81/98`, `gamma m >= 0.0953`.

Proof. (a) `u = E f + P^bL g`, `v = E f + P^bR g`, and `c = E[u(X_t1) v(X_t2)]`, so
`u v - c = E f (a + b) + a b - E[a b]` with `a = (P^bL g)(X_t1)`, `b = (P^bR g)(X_t2)`,
`||a|| <= x^bL ||g||`, `||b|| <= x^bR ||g||`; take the `L1` norm. In the class `E f ||g|| <= 1/2`,
`||g|| <= 1`, `2c >= 1`. (b) For the median witness of `w`, `E f <= 1/sqrt 2` and
`c >= 1 - 2 d_(2m)(w) >= 1 - 4 m d_1(w)`. If `c < 1/2` then `m d_1 > 1/8`. Otherwise `f` is in the class
and Lemma W(iii) gives `1/8 >= 1 - e^D/sqrt(2c)`, i.e. `2c <= (64/49) e^(2D)`; with `D = 0`,
`m d_1(w) >= 17/196`. For an eigenfunction (or an approximate one) `d_(2m)(w) = 1 - x^(2m)`, so
`c >= 2 x^(2m) - 1`. ∎

(b) replaces the chain (97.1)–(97.2) (through `nu_src` and the label loss) by one application of
Cauchy–Schwarz and improves `1/1024` to `17/196`, a factor `88.8`. Tests W5 (4,000 cases, largest ratio
to the bound `0.92`), W6a (a search over the class on 24 chains reaches at most `0.78` of the class
bound), W6b.

### 2.4 Exact examples: where between (a) and (b) the criterion sits

`b` is the shorter buffer; the slab is long (`x^(2m)` negligible) unless stated.

| Model | Exact statement | Buffer needed |
|---|---|---|
| Two-state chain with stationary probabilities `p`, `1 - p` | `sup_class TV^W = x^b sqrt(p(1-p))` (W7, to `10^-3`; a block chain with internal states agrees) | none if `p <= 0.0159`; `gamma b >= log 4 = 1.386` if `p = 1/2` |
| Symmetric two-state chain, any slab | one slice at distance `b` from the boundary: `TV = (x^b + x^(2m-b))/(2(1 + x^(2m)))` (W6b) | `gamma b >= log 4` for a long slab: the single slice already attains the supremum |
| Gaussian chain, `f = sqrt 2 1(x > 0)` | `TV^W = arcsin(rho_b)/pi` (W9) | `gamma b >= 0.9605`; between `0.96` and `1.36` for short slabs |
| Wilson circle (`d = 2`, `N` links), `A = {tr H > 0}` | table below (Z2) | `1.22` to `1.70` correlation times |
| Balanced invariant event `A` (`pi(A) = 1/2`), any chain | `f = sqrt 2 1_A` is in the class iff `c = 1 - q_(2m) >= 1/2`, and `TV^W >= P(X_t in A \| X_-m in A, X_m in A) - 1/2` for `t1 <= t <= t2` (W8) | |

The last line is the form in which the criterion can be measured: it requires that no balanced
gauge-invariant event be predictable with probability above `5/8` from its occurrence at both ends of
the slab.

**The Wilson circle.** For the ordinary Wilson action on a circle of `N` links there is no magnetic
term, the stationary pair is a product over links, and on class functions of the holonomy
`P chi_j = (I_(2j+1)(beta)/I_1(beta))^N chi_j`. So `gamma = -N log k -> 3N/(2 beta)`: the gap is positive
and, in the units `beta ~ 1/(g^2 a^2)` of the two-dimensional theory, proportional to `g^2 L`. The
tilted law for `f = sqrt 2 1(tr H > 0)` was computed by quadrature (test Z1, Z2; `s = 1`):

| `N` | `beta` | `gamma` | `TV` at buffer 1 | smallest buffer `b*` with `TV <= 1/8` | `b* gamma` |
|---|---|---|---|---|---|
| 1 | 2.5 | 0.679 | 0.186 | 2 | 1.36 |
| 1 | 10 | 0.158 | 0.376 | 8 | 1.26 |
| 1 | 40 | 0.0380 | 0.485 | 42 | 1.59 |
| 1 | 160 | 0.00940 | 0.503 | 181 | 1.70 |
| 4 | 10 | 0.630 | 0.195 | 2 | 1.26 |
| 4 | 40 | 0.152 | 0.380 | 9 | 1.37 |
| 4 | 160 | 0.0376 | 0.486 | 43 | 1.62 |
| 8 | 40 | 0.304 | 0.287 | 4 | 1.22 |

(At `N = 4, 8` and `beta = 2.5`, and at `N = 8`, `beta = 10`, `gamma > 1.2` and buffer one suffices.) With
`m >= s + 2` read literally the hypothesis of COL-97 is false in this model for all weak couplings,
whatever the gap; with a buffer of `2.268/gamma` it is true by Theorem W(a).

### 2.5 Ordinary Wilson boxes in four dimensions: the centre sector

`wilson_box.py`: heat bath on periodic `L^3 x 40` lattices; `eps_i(t)` is the sign of the spatial
Polyakov loop in direction `i` averaged over the transverse plane of the time slice `t`. It is gauge
invariant and centre odd, so `A = {eps_i = +}` has probability exactly `1/2` and the last line of the
table in 2.4 applies. Measured along the time direction with source lag `s = 1` and `t = t2`; `b` is the
buffer in lattice steps, the error is a jackknife over ten blocks, `c = 1 - q_(2m)`.

| `L` | `beta` | plaquette | `1 - 2 q_b` at `b = 4, 8, 16` | lower bound on `TV` at `b = 1, 2, 4, 8` | `c` at `b = 8` |
|---|---|---|---|---|---|
| 4 | 2.3 | 0.6062 | 0.21, 0.08, -0.04 | 0.302(6), 0.232(7), 0.140(11), 0.045(19) | 0.47 |
| 4 | 2.5 | 0.6536 | 0.48, 0.33, 0.22 | 0.412(5), 0.380(8), 0.324(15), 0.245(21) | 0.60 |
| 4 | 2.8 | 0.6997 | 0.64, 0.48, 0.29 | 0.455(3), 0.440(4), 0.411(6), 0.332(20) | 0.63 |
| 6 | 2.5 | 0.6525 | 0.35, 0.16, 0.06 | 0.352(4), 0.313(6), 0.235(8), 0.115(16) | 0.53 |
| 6 | 2.8 | 0.6997 | 0.60, 0.46, 0.29 | 0.437(6), 0.422(8), 0.391(13), 0.321(20) | 0.63 |
| 8 | 2.3 | 0.6021 | 0.01, -0.02, 0.02 | 0.040(5), 0.012(7), -0.007(5), -0.011(7) | 0.50 |

In the three boxes `4^3` (`beta = 2.5`, `2.8`) and `6^3` (`beta = 2.8`) the witness is in the class and
the criterion fails by more than three standard errors at every tested buffer, up to eight lattice
steps. On `8^3` at `beta = 2.3`, where the spatial loops are disordered, it gives nothing. This is
orientation data: short runs, a periodic time direction of length 40 treated as stationary although it
is only a few sector lifetimes long, no tuning. The size of the effect is what matters, not its third
digit. Its meaning: in a box whose spatial extent is below the confinement length the centre-odd sector
has a gap far below the glueball gap, and `gamma` in Theorem W is that small gap. (For orientation
only, with literature values quoted from memory and not checked here: the string tension gives a
lattice spacing of roughly `0.19/sqrt(sigma)` at `beta = 2.5`, so these boxes have `L sqrt(sigma)` of
about `0.8` and `1.1`, below the critical extent of about `1.4`; the glueball correlation length at
`beta = 2.5` is under two lattice steps.) Two consequences for the statement of COL-97 and for P1:

* the family of volumes in "all required volumes" has to be bounded below in physical units, or the
  criterion has to be restricted to centre-even `f`, or the buffer has to exceed the sector lifetime;
* an argument for `TV <= 1/8` that is local and uniform in the volume cannot be right, because the
  statement is false below a volume that only the confinement scale knows.

### 2.6 What follows for the route, and remarks on COL-96 and COL-98

* P1 asks to "prove TV<=1/8 at a common finite physical buffer". By Theorem W this is equivalent, up to
  the constants `2.268` and `0.0953` and the two scales `b <= m`, to a lower bound on the gap in physical
  units. It is a legitimate target and the total-variation form may suit DLR arguments, but nothing has
  been reduced: any proof must control the influence of a slice across a physical time, which is the
  gap. What the audit adds is the exact window form `TV^W` (no labels), the measurable set form, and
  the two quantifiers.
* COL-96 is correct as a target: a soft source yields a positive near-vacuum `h` with a small
  source-relative residual in the local Perron equation. The same holds in every reversible chain with
  a soft mode (test P4: a two-well chain with `d_1 = 10^-4` gives residual `8.7e-9` against the bound
  `4.9e-6` and `TV(h^2 pi, pi) = 0.500`), as the packet says ("a stability target, not a proof of
  stability"). The statement to prove is therefore a stability theorem for the Wilson Perron equation
  under source-relative perturbations; (95.2) is the only Wilson-specific identity offered for it, and
  item 7 of the verdict says why it is not enough.
* COL-98: the kinematics are correct. The floor `4 sin^2(pi/(2N))` is the free twisted Laplacian and
  vanishes like `(pi/N)^2`; the packet draws the right conclusion from it. The claims of the cited paper
  were not examined.

## 3. COL-93–95

### 3.1 Item table

| Item | Statement (abridged) | Status | Remark |
|---|---|---|---|
| 93a | `E[U_s \| X, Y] = U_v`, `E Var(U_s \| X, Y) = (1 - \|\|v\|\|^2)/2`; (93.1) for every `tau` | `[H+]` M1 | brute force over `(X_-r, X_0, X_1, X_(r+1))` on finite chains with marks |
| 93a | at `tau = beta` the central pair is iid given the marks | `[H+]` M1 | `\|x + y\|^2 = 2 + 2 x.y` for unit quaternions |
| (93.2) | `V_s(0) = 1 - d_s/2`, `V_s(beta) = d_s/2`, `d_s = 1 - \|\|P^r w\|\|^2 + d_1(P^r w)` | `[H+]` M1 | |
| (93.3) | `J_s = log((2 - d_s)/d_s)`; `J_s - J_1 = -log s + o(1)` when `s d_1 -> 0`; implication for `d_1/a` | `[H+]` M2 | |
| 93a | odd-lag convention `s = 4Bk + 1`, `T = s + 1` | `[H]` | the proof of 91c needs only `s >= 4Bk`; see section 4 for what (91.5) is |
| 93b | `\|sqrt(V_s) - sqrt(V_L)\| <= sqrt(C_beta d_s)`; (93.4) | `[H+]` M3 | |
| (93.5) | `\|J_reg - J_s\| <= log(4 + 12 C_beta)` | `[H+]` M3 | true for any label part, also for `U_L = 0`: section 3.2 |
| (93.6) | `J_s <= J_L + log(8 + 16 C_beta)` under `C_beta d_s <= V_s(-inf)/4` | `[H+]` M3 | one-line content: `d_s >= V_L(beta)/(1 + 2 C_beta)` |
| (94.1) | `d V_U/d tau_e = -R_e`, `d R_l/d tau_e = H_le - 2 D_le` | `[H+]` L2, Q0 | re-derived from the innovation form `dh = c.dW`, `dc_l = T_le dW_e - C_le c_e d tau_e`; finite differences on three block structures, `l = e` included |
| 94a | logit-Beta(2,2) clock: `p_u`, score `a = (4x/D - 2)/beta`, `\|a\| <= 2/beta`, `E a = 0`, continuity equation, zero flux, `v/b <= e^\|Y\|`, `E e^(+-Y) = 2`, `int b = beta` | `[H+]` L1 | |
| (94.2) | `G -> 0` at the initial endpoint for invariant `U` | `[H+]` L3 | needs a vertex with two distinct links; end values in Lemma J3 |
| (94.3) | `V' = -R`, `R' = N_U + F_U`, `\|N_U\| <= (2 D0/beta) R`, `\|A_U\| <= R/beta` | `[H+]` L3 | it is the score identity `R' = E[sum_l v_l R_l sum_e a_e]` split by the mask |
| (94.4) | `F_U = E sum_l v_l R_l sum_(e notin N_l) a_e`; by-parts form, diagonal and acceleration | `[H+]` L3 | residual `4.5e-6` with 20 clock nodes, falling with the node number |
| (94.5) | total-variation bound for `F_U/R` | `[H]` | |
| (94.6) | `g' = g^2 + (N_U + F_U)/V`, `G' = b G^2 + (N_U + F_U)/(b V) - (b'/b) G` | `[H+]` L3 | |
| (94.7)–(94.9) | certificate, `G' <= (bG + lambda)(G - A)`, `G <= A`, `J_L <= A beta` | `[H+]` L5, L8 | correct; feasible exactly when `A` dominates the rate of every source at every `u`; the constant `A` is the wrong shape: sections 3.5–3.7 |
| (94.10) | damping with an error term | `[H+]` L5 | |
| 94c | critical slope `3 pi^2/11` for `SU(2)` | `[H+]` L6 | `1/(8 b_0)`, `b_0 = 11/(24 pi^2)` |
| 95a | `K chi = k^4 chi`, overlaps `1 +- B`, `B = eps^2 k^4/4`, `m = (1 - q^n)/(1 + q^n)`, (95.1) | `[H+]` N1–N3 | quadrature on class angles for `n = 2`; Monte Carlo for `K chi` |
| (95.2) | `CR(phi) = CR(K phi)` for separated changes | `[H+]` N4 | holds for every local multiplier; fails with a coupling term (control) |
| (95.3)–(95.4) | cross ratios of `phi_0`, `K phi_0`; `eta >= (eps^2/2)(1 - k^8)`; `1 - k >= e^-1/(4 sqrt(pi) beta)` | `[H+]` N1, N5 | |
| 95c | quasi-fixed-point identity, `L2` norm `<= 2 eps sqrt(d_1(w))` | `[H+]` N6 | |
| §5 | 22,277 and 410 assertions | `[R]` | replayed, byte-identical |

### 3.2 What COL-93 uses, and what it yields

93b uses a single property of the labels, `||U_E||^2 <= C_beta d_s`. Three consequences.

* (93.5) carries no information about the labels. Since `V_reg = V_L + C_beta d_s`, at the terminal
  point `C_beta d_s <= V_reg(beta) <= (1 + 3 C_beta) d_s` whatever `U_L` is (test M3), and at the initial
  point `V_reg` is of order one. So `J_reg = J_s + O(1)` holds even for `U_L = 0`: the regulariser already
  contains the unknown. The packet's caution ("the regularizer is the actual physical quadratic form")
  is the same remark.
* (93.6) is the statement with content, and its content is one line:
  `V_L(beta) <= (sqrt(V_s(beta)) + sqrt(C_beta d_s))^2 <= (1 + 2 C_beta) d_s`, so a lower bound for the
  terminal posterior variance of the label part is a lower bound for `d_s`.
* By section 4, the loss bound holds already for the cells of the endpoint slices, so `U_L` may be
  taken to be `U_s` rounded to those cells. The "finite gauge-averaged label image" is then an
  `eta`-net of all sources, of dimension up to `M^(2N)`, and `J_L` is the original clock on that net.
  COL-93 is a correct change of variables at an `O(1)` price; it does not make the retained problem
  smaller.

### 3.3 Lemma J1 (rate identity) and Lemma J2 (conditional ceiling)

Synchronous clock: all precisions equal to `t`, `V(t) = E Var(U | Z_t)`, `R = sum_l R_l`,
`G(t) = R(t)/V(t)`, `J = int_0^beta G dt = log(V(0)/V(beta))`.

**Lemma J1.** `G(t) = E|Cov(U, S | Z_t)|^2 / E Var(U | Z_t)`, and pointwise
`|Cov(U, S | z)|^2 <= lambda_max(Cov(S | z)) Var(U | z)`. Hence, for every `0 < theta_0 <= beta`,

    J <= theta_0 sup_(t <= theta_0) G(t) + kappa(theta_0) log(beta/theta_0),
    kappa(theta_0) = sup_(theta_0 <= t <= beta) t G(t).

Proof. (94.1) summed over the links, `c = Cov(U, S | Z)`, and Cauchy–Schwarz. ∎

This is the form in which the withdrawn conjecture of `AUDIT-COL63-64.md` section 5.5 survives: not
`Cov(S | z) <= (C/t) I` for all `z` (false by 87b), but the source-relative average
`E[lambda_max(Cov(S | Z_t)) Var(U | Z_t)] <= (C/t) E Var(U | Z_t)`, or directly `t G(t) <= C`. `OPEN` for
Wilson in four dimensions; it holds with `C = 1` in the nine computed cases of section 3.5.

The same statement in terms of the noise. Given `Z_t = z` one has `S = (z - sqrt(t) xi)/t`, with `xi` the
noise of the marks, so `Cov(U, S | z) = -t^(-1/2) Cov(U, xi | z)` and

    t G(t) = E|Cov(U, xi | Z_t)|^2 / E Var(U | Z_t) ,        Cov(xi | z) = t Cov(S | z) .

So `t G(t)` is the part of the posterior variance of the source that the noise accounts for, and it is
at most the mean of `lambda_max(Cov(xi | Z_t))` weighted by `Var(U | Z_t)`. The posterior covariance of
the noise is `(beta/2) I` at the point of 87b (`t = beta`, `z = 0`), and its unweighted mean is at most
`I` (Lemma E, section 5.5): the three statements compared in section 5.6 concern this one matrix. (A
substitution; it has no test of its own.)

**Lemma J2.** Suppose that on `[theta_0, beta]`
`E[c^T C c] <= (kappa/t) R + (1/2) E||T||^2`. Then `t^(2 kappa) R(t)` is non-decreasing there, and if
moreover `R(beta) <= (2 kappa'/beta) V(beta)`, then for `theta_0 <= theta <= beta`

    V(theta) <= V(beta) [ 1 + 2 kappa' ((beta/theta)^(2 kappa - 1) - 1)/(2 kappa - 1) ]

(`V(theta) <= V(beta)[1 + 2 kappa' (beta/theta - 1)]` for `kappa = 1`). So the part of `J` accrued on
`[theta_0, beta]` is at most `(2 kappa - 1) log(beta/theta_0) + O(1)`.

Proof. By (94.1), `R' = E||T||^2 - 2 E[c^T C c] >= -(2 kappa/t) R`. Integrate
`R(t) <= (beta/t)^(2 kappa) R(beta)` from `theta` to `beta`. ∎

The hypothesis is implied by `Cov(S | z) <= (kappa/t) I`, and is again only needed in the
source-weighted mean. Lemma J2 cannot be a consequence of the seam structure alone: section 3.6.

### 3.4 Lemma J3 (end values of the randomised clock)

Clock of COL-94: `tau_e = beta sigma(u/beta + Y_e)`, `sigma(Y_e)` of law Beta(2,2), `theta = beta sigma(u/beta)`,
`G = R_bar/(b V_bar)`.

**Lemma J3.** `G(-inf) = 2 sum_l |Cov(U, S_l)|^2 / Var U` and
`G(+inf) = 2 R_sync(beta)/V(beta) = 2 G_sync(beta)`, where for `U = W_+` one has
`R_sync(beta) = sum_e E|Cov(w(X), X_e | Z_beta)|^2`. The left limit is approached like `k log(1/k)`,
`k = e^(u/beta)`.

Proof. As `u -> -inf`, `v_e/b -> e^(Y_e)` and `tau -> 0`, where `c_l = Cov(U, S_l)`; `E e^Y = 2`. As
`u -> +inf`, `v_e/b -> e^(-Y_e)` and `tau -> beta`. At `tau = beta` the pair is iid given the marks, so
`Cov(W_+, S_e | Z) = Cov(w(X), X_e | Z)`. The rate of approach comes from `E e^(2Y)`, which diverges
logarithmically for Beta(2,2). ∎

For gauge-invariant `U` on a lattice where every link has an end vertex meeting another link the left
value is zero, which is (94.2). The right value is what a constant barrier must dominate at the end of
the clock; it is `2/(s beta)` in section 3.5. Test L3 (`3.5816` at `u = -9 beta`, `3.6445` at `-14 beta`,
limit `3.6450`; right end `0.6692` against `0.6693`).

### 3.5 Proposition J4 (the whole clock of the Wilson circle)

Model of section 2.4: a circle of `N` links, no magnetic term, source `w = tr H` (normalised character
of the holonomy), lag `s = 2r + 1`, so `d_s = 1 - k^(N s)`. Let `mu(tau) = E|E[X | Z]|^2` for one link pair
`(X, Y)` with density proportional to `exp(beta X.Y)` and mark `Z = tau (X + Y) + sqrt(tau) G`.

**Proposition J4.** (i) For every precision vector,

    V_s(tau) = (1 + k^(N s))/2 - k^(2 N r) prod_e mu(tau_e),

with `mu(0) = 0`, `mu(beta) = k`, and `mu'(tau) = E||Cov(X, S | Z)||_HS^2`.
(ii) For `1 << t <= beta`: `1 - mu(t) = (3/4)(1/t + 1/beta)` to leading order, so when `N s << beta`
the synchronous clock has `V_s(t) = (3N/4)(1/t + 2r/beta)`, `t G(t) = 1/(1 + 2 r t/beta)` and
`G_sync(beta) = 1/(s beta)`.
(iii) For the randomised clock, `E[1/tau] = 2/theta - 1/beta`, `V_bar = (3N/2)(1/theta + (2r - 1)/(2 beta))`
and `theta G = 1/(1 + (2r - 1) theta/(2 beta))` in the same range; for `N >= 2` and `beta >> N`,
`G = (2/(3N)) y^2/(e^y - 1)` with `y = 3N/(2 theta)`, so `sup G = 0.4317/N` at `theta = 0.94 N`.
(iv) (Reduction.) The inequality `t G_sync(t) <= 1` for `N` links and every `r` follows from the
one-link inequality `t mu'(t) + mu(t) <= (1 + k)/2`, which says that `t (1 - mu(t)) - t (1 - k)/2` is
non-decreasing on `(0, beta]`.

Proof. (i) Given the marks the links are independent, so `E[tr(X_1 … X_N) | Z] = tr(m_1 … m_N)` with
`m_e = E[X_e | Z_e]`; the directions of the `m_e` are independent and Haar distributed, so the second
moment factorises; `E Var(U_s | X, Y)` and `P^r w = k^(N r) w` give the rest by (93.1). `mu(beta) = k` is
the seam identity `E|E[X | Z]|^2 = E[X.Y]` at `tau = beta`, and `mu'` is (94.1) for the source `X`.
(ii), (iii) Laplace expansion: the midpoint of the pair is observed with precision `4t` per tangent
coordinate and the half-difference has variance `1/(4 beta)`. (iv) With `V = (1 + k^N)/2 - mu^N`,
`t G <= 1` reads `t N mu^(N-1) mu' <= (1 + k^N)/2 - mu^N`; insert the one-link inequality; what
remains is `h(mu) = (1 + k^N)/2 + (N - 1) mu^N - N ((1 + k)/2) mu^(N-1) >= 0` on `[0, k]`, and `h` is
decreasing there with `h(k) = (1 - k)^2 (1 + 2k + … + (N-1) k^(N-2))/2 >= 0`. For `r > 0` multiply by
`k^(2 N r) <= 1`. ∎

(i), (iv) and the limits in Lemma J3 are proved; (ii) and (iii) are leading-order statements, and the
one-link inequality in (iv) is verified numerically, not proved. Test C3 checks (i) without using its
proof: on a circle of two links with values in `Q8` (the argument is the same; the second moment of
`E[X_e | Z_e]` is a multiple of the identity because left and right multiplications by `Q8` act
irreducibly on `R^4`), the posterior variance of `W_+` taken over the joint posterior of the 4,096
hidden states agrees with `(1 + k^2)/2 - mu(tau_1) mu(tau_2)` within `1.6` standard errors (at most
`4e-4`) at five precision vectors. Numerically (`mu` and `mu'` by
quadrature, no numerical differentiation; test C1, C2):

| `beta` | `N` | `r` | `d_s` | `J_s` | synchronous `sup t G` | `V(beta/2)/V(beta)` | random clock `N sup G` at `theta/N` | `G(+inf) beta` | `sup G . beta / J_s` |
|---|---|---|---|---|---|---|---|---|---|
| 10 | 1 | 0 | 0.1458 | 2.543 | 0.9450 | 1.90 | (one link) | 1.89 | |
| 40 | 1 | 0 | 0.0373 | 3.964 | 0.9872 | 1.98 | (one link) | 1.97 | |
| 40 | 1 | 3 | 0.2334 | 2.024 | 0.5398 | 1.12 | (one link) | 0.25 | |
| 40 | 4 | 0 | 0.1409 | 2.580 | 0.9317 | 1.90 | 0.53 at 0.45 | 1.86 | 2.0 |
| 160 | 1 | 0 | 0.0094 | 5.360 | 0.9969 | 1.99 | (one link) | 1.99 | |
| 160 | 4 | 1 | 0.1067 | 2.876 | 0.7443 | 1.31 | 0.51 at 0.42 | 0.63 | 7.1 |
| 160 | 16 | 0 | 0.1397 | 2.589 | 0.9281 | 1.89 | 0.48 at 0.77 | 1.86 | 1.9 |
| 640 | 4 | 0 | 0.0093 | 5.362 | 0.9957 | 1.99 | 0.54 at 0.41 | 1.99 | 16.0 |
| 2560 | 16 | 1 | 0.0277 | 4.264 | 0.8684 | 1.33 | 0.45 at 0.72 | 0.66 | 17.0 |

(With one link the centre flip of (94.2) is not available and `G(-inf) = k^(2r)(1 + k)^2/(1 + k^s) > 0`,
which the computation reproduces; such a lattice is outside the hypotheses of the packet.) In all nine
cases `t G_sync(t) < 1` on the whole precision grid, hence

    V_s(t) <= (beta/t) d_s/2        (0 < t <= beta),

the posterior variance at precision `t` exceeds the terminal one by at most the factor `beta/t`
(Wiener filtering), and `J_s = log(beta/(N s)) + O(1)` is accrued uniformly in `log t`.

### 3.6 Jump seams and diffusive seams

Lemma J2 is not a consequence of the identities of COL-88/93/94. Test L7:

| Seam | `beta` | `J` | `V(beta/2)/V(beta)` | `sup t G` | `G` at `t/beta = 1/4, 1/2, 1` |
|---|---|---|---|---|---|
| one Ising link (`X, Y = +-1`, weight `e^(beta X Y)`) | 3 | 6.000 | 9.5 | 3.45 | 2.39, 2.08, 0.82 |
| one Ising link | 5 | 10.000 | 53.9 | 6.53 | 2.29, 2.13, 0.66 |
| one circle link, 32 points | 6 | 3.083 | 2.04 | 1.06 | 0.68, 0.35, 0.17 |

For the Ising link `J = 2 beta` exactly, `G` is about `2` at every precision and
`V(beta/2)/V(beta)` grows like `e^(beta)`: a source that changes by jumps is revealed at a constant rate
per unit of precision, and a constant barrier is then the right shape. For a link that moves by small
steps the rate is `1/t`. Both seams satisfy (93.1)–(93.3) and (94.1)–(94.6) exactly. Which of the two
the soft sources of the four-dimensional Wilson model resemble is therefore a property of the model, to
be proved or measured, and the two quantities that decide it are

    T_w = beta G_sync(beta) = 2 beta R(beta)/d(w)      (jump index: O(1) diffusive, O(beta) jump),
    V(beta/2)/V(beta)                                  (at most 2 to 3 diffusive, e^(c beta) jump).

### 3.7 Consequence for (94.7)–(94.9), and a proposal

The certificate (94.7) gives `G <= A` for all `u` and then `J_L <= A beta`. If the theory has a finite
physical mass, `d_s` is of order `a s`, the identity (93.3) fixes `J_s = log(1/(a s)) + O(1)`, and the
packet chooses `A beta = log(1/(a s)) + O(1)` (critical slope `3 pi^2/11` at leading order). Then
`int b (A - G) du = O(1)`: the rate has to equal `A` at almost every precision up to `theta = beta`, with
a total deficit of order one.

* In the solvable model this fails as badly as possible. The profile is section 3.5(iii); the smallest
  admissible constant is `A = sup G = 0.43/N` to `0.54/N`, and `A beta/J_s` is `2.0`, `7.1`, `1.9`,
  `16.0`, `17.0` in the five tested cases with `N >= 2`, growing like `(beta/N)/log(beta/N)`. The
  certificate with the best constant proves `d_s >= 2 e^(-0.43 beta/N)`, against the truth
  `d_s = 3 N s/(2 beta)`.
* `CONJECTURE` (four dimensions, weak coupling; `OPEN`, heuristic). `t G(t) <= C` for
  `theta_0 <= t <= beta` with `theta_0 = O(1)`, for the sources in the physical image, along the
  synchronous clock; and `theta G <= C` in the same range of the mean precision along the randomised
  clock of COL-94. (Both hold in the solvable model, section 3.5(ii), (iii).) Reason: at
  precision `t` the posterior couples the two slices with strength `beta - t` and pins every link with
  strength of order `t`, and for a kernel concentrated on small steps the posterior variance of a
  collective coordinate is then inversely proportional to the pinning. If the conjecture holds, the
  splitting of Lemma J1, which applies to either clock because `J = int G d theta`, gives
  `J <= theta_0 sup_(theta <= theta_0) G + C log(beta/theta_0)`, so the part of `J` that is linear in
  `beta` is accrued at precision below `theta_0`, where `G` must be of order `beta` on average; a barrier
  `G <= 3 pi^2/11` for all `u` is then violated by the true soft source, and (94.7) with a
  `u`-independent `A` at the critical slope is infeasible on the physical image. If the conjecture
  fails, the soft sources are jump-like in the sense of section 3.6 and `T_w` is of order `beta`. Either
  outcome is information the route needs. A four-dimensional measurement in the asymptotic-scaling
  regime is out of reach here (section 9); the protocol is to measure `T_w` and `V(beta/2)/V(beta)` for
  plaquette and smeared sources at several `beta`.
* What the certificate is. (94.7) is equivalent to its conclusion, up to the boundary case. Let
  `A_* = sup_u lambda_max(R(u), b(u) V(u))`, the largest generalised eigenvalue of the pencil, that is
  the supremum of `G_U(u)` over the sources of the span and over `u`. If `A > A_*`, then `A b V - R` is
  positive definite for every `u`, and (94.7) holds with `lambda(u) = -Lambda(u)`, `Lambda(u)` the
  positive part of the largest eigenvalue of the pencil `(F + [A b + 2 D0/beta - b'/b] R, A b V - R)`;
  this multiplier is locally bounded because the matrices are continuous in `u` and `V(u)` is positive
  definite on the span. Conversely, by (94.8), feasibility implies `G_U(u) <= A` for every source and
  every `u`, that is `A >= A_*`. So the "matrix pencil feasibility test" is the computation of `A_*`;
  the far matrix `F` decides the size of the multiplier, not its existence. (94.7)–(94.9) are not
  wrong for that. They do not reduce the problem, and the factor `1.9` to `17` above is the loss of
  the certificate itself, not of a choice of multiplier.
* Proposal: a barrier depending on `u`. Repeating the derivation of (94.8) with `A = A(u)` gives the
  sufficient certificate

      F + [A b + 2 D0/beta - b'/b] R <= lambda(u) [R - A b V] + A'(u) b V ,

  under which `G <= A(u)` for all `u` (same initial condition) and `J_L <= int b(u) A(u) du`. A decreasing
  barrier costs the last term, which is negative. By the argument of the previous item it is feasible
  for every smooth barrier that lies strictly above `lambda_max(R(u), b(u) V(u))` at every `u`, so its
  best budget is `int b(u) lambda_max(R(u), b(u) V(u)) du`. For one source that is `J` itself: with
  `delta = A - G > 0` and `e = ((2 D0/beta) R - N_U)/(b V) >= 0`, the slack of the local price, the
  certificate holds with equality for `lambda = (delta' - e)/delta - b G`, and the excess budget is
  `int b delta du`, as small as one likes. (The barrier has to lie strictly above `G`: for `A = G` the
  certificate would need `N_U = (2 D0/beta) R`.) For a span the loss is that of taking the supremum
  over the sources before the integral over `u`. Test L8. In four dimensions, under the conjecture,
  the tail `A = C/theta` costs `C log(beta/theta_0)` and the whole critical slope has to be earned on
  `theta <= theta_0`, where the first-response matrices see the prior correlations of the Wilson
  measure at all scales. The proposal therefore locates the difficulty; it does not remove it.

### 3.8 COL-95

The countermodel is correct and is what it says: a strictly positive reversible seam with the electric
kernel of Wilson, a non-local magnetic multiplier and a gap bounded by (95.1). (95.2) excludes it from
being the Wilson Perron amplitude, and (95.4) excludes uniform-log neighbours. Test N7 adds the
complement: the transfer matrix of Ising rows at `beta_s = beta_t = 0.7` satisfies (95.2) exactly for
non-adjacent flips, while its gap is `1.4e-2`, `1.7e-3`, `2.4e-4`, `3.5e-5` for rows of `4, 6, 8, 10`
sites. So the cross-ratio identity is compatible with exponentially soft collective modes, and a
stability theorem based on it must use something that distinguishes the non-Abelian four-dimensional
case from a discrete symmetry-breaking one. The packet's own warning ("low-temperature coexistence
demonstrates why purely local Perron structure and finite-volume uniqueness are insufficient") is the
same point.

## 4. COL-90–92

Audited by a forked sub-session with its own harness, `col87_98_audit/check_col90_92.py` (tests `K1`–`K32`,
32 checks, none fails; no code shared with the packet). The main session then re-derived by hand the
statements on which the findings rest (Lemma G; Lemma S′_k and Corollary S′, including
`D <= 2 beta N eta`; the two-sided bound for `a_beta`; the closed form for the cap mass; the thresholds
of c7), ran the harness again with identical output, and re-tested Lemma G(ii), Lemma S′_k and the
thresholds with separate code (`recheck_forks.py`, X5–X7). The re-derivation of the packet's displays in
the item table 4.2 and the constants c3–c6 are the sub-session's work and have had one reading
(section 8).

Notation of the packet: `N = 3V` spatial links; `M K M` the transfer operator and `P` its
ground-normalised form; `Jw = w(X_1)`; a slab with endpoint slices `0` and `T+1`, the direction-three
links released at the interior times; `B` the interval length, `r = 1/(32B)`, `eta` the mesh, `M` the
number of cells, `D0 = 6 beta N (T+2) eta`, `C_beta = e^(4 D0)/(1 - 2^-k)`, `s = 4Bk`, `T = s + 1`. Added
here: `D = 2 beta N eta = D0/(3(T+2))`, `C' = 1 + (e^D - 1)^2/2`, `delta' = 1 - 1/C'`; `cap(kappa, r)`, the
mass of the geodesic ball of radius `r` centred at the mode of the law proportional to `exp(kappa q.m)`
on `S^3`; `F_3`, the distribution function of the chi distribution with three degrees of freedom;
`a_B >= 1/B`, the fraction of anchor sites; `C_n = 1/(4 sin^2(pi/(4n-2)))`.

### 4.1 Findings

1. **No error was found in any displayed statement.** (90.1), (90.2), (91.1)–(91.5), (92.1)–(92.6) and the
   unnumbered displays were re-derived by hand with every constant, then attacked numerically. The proof
   of 91c (product support, representatives substituted in the action only, common reference law, mixture
   over the exterior, time reflection) is correct as written. No misprint was found in a display.
2. **One prose claim is false** (91b, after (91.4)): "the conditional cap probability argument there
   cannot apply to centers depending on the actual anchor labels". It applies to every non-anchor slot,
   because the centre `n_v` is a function of anchor and horizontal cells only, never of `q_v` (Lemma G,
   section 4.4). Hence `E[1 - f_keep] <= (1 - a_B) cap(6 beta, 1/(32B))^3`, which is at most `1.1e-13`, `8.9e-13`,
   `5.3e-11` at `beta = 2.5, 4, 10` (`B = 2`). At `beta <= 10` the new observation reads every cell value,
   exactly like the guarded observation of COL-86 and COL-89; no free slot occurred in any sample up to
   `beta = 10^3`. What distinguishes it from (89.5) is that `r` does not shrink with `beta`, not that the
   centres are sampled.
3. **(91.3) and (91.4) are correct and say something only at astronomically weak coupling.** The right
   side of (91.3) exceeds `1.5e7` at Wilson equilibrium for `beta = 2.5, 4, 10`. It is below 1 only for
   `D_slab/(VT) < 1.96e-9` (`B = 3`, the best `B`), that is `beta > 2.3e9`; `A_beta < 1` needs
   `beta > 5.9e11`; with the packet's `B = floor(beta^(1/5))` it needs `beta > 8.2e46`, and
   `epsilon = A_beta/vartheta < 1` in (92.3) needs `beta > 6.8e93`. With every constant sharpened as in section 4.3
   the first two thresholds become `7.4e7` and `3.3e9`. On a `6^3 x 12` lattice the scheme starts to delete
   between `beta = 10^3` and `10^4`; at `beta = 10^6` it reads only the anchors (`f_keep = 1/3` for `B = 3`)
   while (91.3) gives `f_keep <= 814`.
4. **(91.5) and every spectral statement of COL-92 follow from the one-slice baseline, with better
   constants at every point** (Corollary S′, section 4.5). `B_obs` records the cell of every link of `X_0` and
   the source is `X_1`, so Lemma S′ of `AUDIT-COL81-86.md` gives
   `I - Q*Q <= C'(I - P^2)`, `C' <= e^(2D) < C_beta`, for every mesh, every guard rule, every `B`, every
   `T`. With the packet's mesh `C' - 1 = 1.8e-6, 1.9e-8, 4.6e-10, 5.7e-14` against
   `C_beta - 1 >= 1.0, 0.14, 3.2e-2, 9.8e-4` at `beta = 2, 8, 32, 1000`, at lag 2 instead of
   `s = 8, 24, 40, 120`. The transported frames, the row Dirichlet estimate, the conditional convexity and
   LC do not enter. The endpoint cells are what the packet's own proof needs (they make the reference law
   common to all exteriors), and they suffice alone for the stronger statement. This confirms and
   completes the pointer in `AUDIT-COL81-86.md` section 9.
5. **The count reduction of (92.4) is not a reduction against the baseline.** The cells of `X_0` are
   `M^N` labels, a fraction `1/(T+2)` of the logarithm of the full count, with (92.2)–(92.3) holding
   without the additive `epsilon` and (92.5)–(92.6) holding with `delta' << delta`. The bound (92.4) is at
   least `M^(2N+2VT)`, so its logarithm is at least `2 + 2T/3` times that of the baseline. For the packet's
   own parameter choices the ratio "(92.4) over full" is `0.91`, `0.84`, `0.75` at `beta = 32, 10^3, 10^6`
   and comes within `0.001` of `2/3` only near `beta = 10^47`; it is always above `(6+2T)/(6+3T) > 2/3`.
6. **What is not available from the baseline, and is correct:** the source-weighted action densities
   (90.1)–(90.2), which use no gap; the deterministic geometry (91.1)–(91.3); the weighted retained
   fraction (91.4); and the conditional statement inside 91c (under the reference law adjacent free slices
   have maximal correlation at most `rho_B`). The last one becomes spectral information only in a buffered
   geometry, with the sources at distance `k > s'/2` from every recorded slice, where it improves the
   baseline by a factor of at most `2k/s'` near the top of the spectrum (Remark R1, section 4.5). No downstream
   statement of this packet uses it in that way.
7. **Sharper constants**, all proved in section 4.3: `u_beta = 17/beta + 4 e^-N` in (90.1) (`A0 = 5.70` instead of
   `13.87`, kernel ratio `4.53` instead of `256`); `C0 = 2^20` by the packet's own steps and `2^18` with the
   sharp row constant; `(12 + 6/T) u_beta` and `24(T + 1 + 2/T) d(w)` instead of `18 u_beta` and
   `72(T+2) d(w)`; contraction rate about twice `log(1 + 1/(4B))`.
8. **F6 shadows are preserved, and items 4–5 strengthen them.** The baseline proof uses only
   reversibility and a rounded adjacent slice, so (91.5) and (92.1)–(92.6) hold verbatim for compact
   `U(1)` and in any dimension. The packet says as much of its anchor mechanism in its section 4.

### 4.2 Item table

Test ids refer to `check_col90_92.py`.

| Item | Statement (abridged) | Status | Remark |
|---|---|---|---|
| 90a | `K_beta` is a symmetric Markov kernel, `T = M K M`, `P = psi^-1 T psi/lambda` | `[H+]` K4, K5 | one-link spectrum `I_d/I_1 > 0` |
| 90a | `lambda_beta >= exp(-A0 N)`, `A0 = 10 + log 48` (quoted from the PR #1 root proof) | `[H+]` K3 | not taken from the root proof: re-derived with a cap indicator; `-log(lambda)/N <= 11.33` at radius `beta^-1/2`, `5.70` at the best radius |
| 90a | `\|\|1_(V_sp >= uN) P\|\| <= exp[-N(beta u/2 - A0)]` | `[H]` | `\|\|1_B M\|\| <= e^(-beta u N/2)`, `\|\|K M\|\| <= 1` |
| 90a | `a_beta >= e^-1/2 beta^-3/2/48`, `a_(beta/2) <= (beta/2)^-3/2`, ratio `< 256` (`beta >= 2`) | `[H+]` K1, K2 | loose by 48–63 and 1.25–2.4; the ratio increases to `2^(3/2)` |
| 90a | `0 <= T_E <= e^(-beta u N/2) [a_(beta/2)/a_beta]^N K_(beta/2)`; `\|\|P_E\|\| <= exp[-N(beta u/2 - A0 - log 256)]`; `T_E` not positive semidefinite | `[H+]` K4, K5 | negative eigenvalues in 6 of 6 one-link cases and 179 of 180 chains |
| 90a | `u = 64/beta`: both norms `<= e^-N` | `[H+]` K7 | `beta u >= 40.83` needed with the packet's constants, `16.42` with the sharp ones |
| 90b | `\|\|(I-P)w\|\|^2 <= d(w)`; magnetic bad mass `<= 2k^2 \|\|w\|\|^2 + 2d(w)` | `[H+]` K5 | operator inequality on 180 chains |
| 90b | electric identity by pair reversal; bad mass `<= k \|\|w\|\|^2 + d(w)` | `[H+]` K5 | identity error `3.9e-16`, complex sources |
| (90.1) | `E[\|w\|^2 V_sp/N] <= u_beta \|\|w\|\|^2 + 4d`, `E[\|w(X)\|^2 D(X,Y)/N] <= u_beta \|\|w\|\|^2 + 2d` | `[H+]` K6 | exact intermediate constants `u + 4k^2` and `u + 2k` |
| (90.2) | `E[\|Jw\|^2 f_t] <= 2 u_beta \|\|w\|\|^2 + 8(1 + \|t-1\|) d` | `[H+]` K6 | 2,520 operator inequalities, lags 0..6 |
| 91a | pairwise structure of the released layers, transport `R_uv`, degrees 4 and 2, anchor fraction `<= 2/B` | `[H+]` K8 | |
| 91a | frames, cap bits and mask are functions of the horizontal, anchor and endpoint cells and of the cap bits | `[H+]` K12, K13, K31 | a rule reading actual defects fails the same tests (control) |
| 91b | `b_uv^2 = 2(1 - Re U_p)`; rounding moves a transport by `<= 2 eta`; `e_i <= eta + sum(b_j + 2 eta)` | `[H+]` K8 | |
| (91.1) | `E0 <= 4B^2 D_slab + 8B^2 V(T+2) eta^2` | `[H+]` K9 | 408 configurations, lhs/rhs `<= 0.12`; sharper form in 4.3 |
| (91.2) | `sum delta_e^2 <= 24 E0 + 8 D_slab + 32 VT eta^2` | `[H+]` K10 | lhs/rhs `<= 0.13` |
| 91b | `f_keep <= 2/B + [76 E0 + 16 D_slab + 64 VT eta^2]/(VT r^2)` | `[H+]` K10 | lhs/rhs `<= 0.67` |
| (91.3) | `f_keep <= 2/B + C0 B^4 (D_slab/(VT) + eta^2)`, `C0 = 2^21`, `T >= 9` | `[H+]` K10, K11, K29 | valid; `2^20` suffices; vacuous at equilibrium below `beta = 2.3e9` (K28, K32) |
| 91b | `E[\|Jw\|^2 D_slab/(VT)] <= 18 u_beta \|\|w\|\|^2 + 72(T+2) d(w)` | `[H+]` K14 | exact: `(12 + 6/T) u_beta` and `24(T + 1 + 2/T) d(w)` |
| (91.4) | `E[\|Jw\|^2 f_keep] <= A_beta \|\|w\|\|^2 + D_beta d(w)` | `[H]` | `A_beta >= 3.9e9` at `beta <= 10` (K28) |
| 91b | "the conditional cap probability argument there cannot apply to centers depending on the actual anchor labels" | false | Lemma G; K27, K30, K31, K32 |
| 91c | the fibre of a label is a product set | `[H+]` K12, K13 | 68 of 68 resamplings on the quaternion lattice; 24,640 fibres of a `Z_8` analogue, exhaustive |
| 91c | reference action, `D0 = 6 beta N (T+2) eta`, density ratio in `[e^(-2 D0), e^(2 D0)]`, same reference for every exterior | `[H+]` K13, K15 | |
| 91c | retained cells independent restricted Haar under the reference law, independent of the free variables and across times | `[H]` | the reference density depends on the free variables only |
| 91c | the guard puts every reference neighbour of a free variable in its cap, with `delta_e <= r` | `[H]` | |
| 91c | edge Hessian (85.1) with `r + delta <= 2r`; temporal blocks `>= 1 - 2(r+delta)^2`, mixed norm `<= 1` | `[R]`, `[H+]` K18 | `[R]`: `AUDIT-COL81-86.md` tests E3, E4; re-tested on this scheme's frames |
| 91c | row Dirichlet estimate `sum \|xi\|^2 <= B^2 sum(\|xi_u\| - \|xi_v\|)^2` | `[H+]` K17 | sharp constant `C_n`, `C_n/n^2` from 0.25 to `4/pi^2` |
| 91c | `m = 1/(4B^2)`, `c = 1 - 1/(128B^2)`, `kappa = 1`; `1/(2B^2) - 80 r^2 >= 1/(4B^2)`; `(c - l*)(m + c + l*) >= 1`; `m + c >= 1`; `rho_B = (1 + 1/(4B))^-1` | `[H+]` K16, K18 | exact fractions; `1/(2B^2) - 80 r^2 = 27/(64B^2)`; gap `>= 3/(64B^2)` |
| 91c | LC with a different free mask in each slice; independent retained cells do not raise the correlation | `[R]`, `[H+]` K19 | `[R]`: LC of `AUDIT-COL81-86.md` (A6, E6); Gaussian chains with random masks: correlation at most `0.86 rho_B^lag`; tensorisation by hand |
| 91c | `rho_B^s <= 2^-k` for `s = 4Bk` | `[H+]` K16 | `(1 + 1/(4B))^(4B) >= 2` exactly |
| 91c | transfer to the true conditional law at the price `e^(-4 D0)` | `[H+]` K20 | 300 finite laws; the constant is nearly attained (0.991) |
| (91.5) | `I - Q*Q <= C_beta (I - P^s)` | `[H]`, `[H+]` K22, K25, K26 | correct; implied with a smaller constant by Lemma S′ (finding 4) |
| 91c | mesh `eta <= min(r/2, 1/[48 beta^2 N (T+2)])` gives `4 D0 <= 1/(2 beta)`; `C_beta -> 1` | `[H+]` K26 | |
| (92.1) | pruned loss with `A_beta/vartheta` and `(D_beta/vartheta)(I - P)` | `[H+]` K22 | |
| 92a | `1 - x^(2l) + C x^(2l)(1 - x^s) <= C(1 - x^S)`; `x^(2l)(1 - x) <= (1 - x^S)/(2l)` | `[H+]` K21 | the first difference is `(C-1)(1 - x^(2l))`; the second is sharp to 0.998 |
| (92.2) | `I - Qtilde*Qtilde <= Ctilde (I - P^S) + epsilon I` | `[H+]` K22 | 40 chains |
| (92.3) | `\|\|P^S Otilde\|\|^2 <= delta_tilde`, `0 <= Otilde P^S Otilde <= delta_tilde` | `[H+]` K22 | 402 cases with `epsilon < 1`; Lemma R checked on the same chains |
| 92a | asymptotic exponents (`A_beta = O(beta^-1/5)`, `D_beta = O(beta log beta)`, `S = O(beta^(13/10) log beta)`) | `[H]` | onset of `epsilon < 1` at `beta = 6.8e93` (K28) |
| (92.4) | `#good_labels <= 4^(VT) M^(2N+2VT+floor(vartheta VT))`; full count `M^(2N+3VT)` | `[H+]` K24 | |
| 92a | log-count ratio `<= 2/3 + o(1)`, "a meaningful finite-observation count reduction" | `[H+]` K24 | the ratio is right; the baseline has `1/(T+2)` (finding 5) |
| 92a | centre symmetrisation of the observation | `[N]` | |
| 92b | `I - P^s - C_beta^-1 O >= 0`, `A <= delta I`, Cauchy–Schwarz for `F` | `[H+]` K23 | |
| (92.5) | `F*(zeta - A)^-1 F <= (delta/zeta)(I - K)` | `[H+]` K23 | attained to 0.999 with the best `C` |
| (92.6) | `S(zeta) >= (1 - delta/zeta)(I - K) - (1 - zeta) I` | `[H+]` K23 | 106 contractions, non-commuting blocks included |
| §4 | "its weighted retained fraction vanishes, unlike the previous fixed-center tiny-cap guard" | `[H]` | true as `beta -> infinity` only; findings 2 and 3 |
| §5 | 9,744 + 528 assertions of `check.mjs`, `check-schur.mjs` | `[R]` | replayed by the main session, byte-identical |

### 4.3 The false remark, and the sharpened constants

**c1. The remark after (91.4).** Passage: "It is not the complement of the previous fixed-exterior guard
estimate; the conditional cap probability argument there cannot apply to centers depending on the actual
anchor labels." COL-89b itself states the condition under which its argument works: it "holds for any
fixed center, even an exterior-adaptive center determined without reading these active links". In 91a the
centres are "functions of the finite observed horizontal/anchor/endpoint labels BEFORE reading any other
active spin". For a non-anchor slot `v` the centre `n_v` therefore does not read `q_v`, nor any other
non-anchor link, and the argument of 89b applies to every set of non-anchor slots. Lemma G gives the
statement and the proof. Tests: K27 (the ball centred at the mode is extremal, monotone in `kappa`, closed
form), K30 (at equilibrium the conditional cap probability computed from the actual local field of each of
the 4,320 or 5,760 non-anchor slot samples never exceeds the ceiling; at `beta <= 10` the largest is `0.963`
of it; the sum of these probabilities reproduces the observed counts, 312 against 336.0 at `beta = 10^3`
and 3,581 against 3,546.0 at `10^4`), K31 (replacing a non-anchor link changes no frame and no other bit,
12 of 12; replacing an anchor does, 12 of 12), K32 (no free slot in any sample at `beta <= 10^3`).

Consequences, with `p = cap(6 beta, 1/(32B)) <= F_3(sqrt(6 beta)/(32B))/(1 - 1/(8 beta))`:

| `beta` | `p` (`B = 2`) | ceiling `(1 - 1/B) p^3` (`B = 2`) | (`B = 3`) | measured free fraction (`B = 2`, `B = 3`) | right side of (91.3), `B = 2` |
|---|---|---|---|---|---|
| 2.5 | `6.0e-5` | `1.1e-13` | `3.8e-15` | 0, 0 | `7.3e7` |
| 4 | `1.2e-4` | `8.9e-13` | `3.1e-14` | 0, 0 | `4.2e7` |
| 10 | `4.7e-4` | `5.3e-11` | `1.8e-12` | 0, 0 | `1.6e7` |
| `10^3` | `0.31` | `1.5e-2` | `1.0e-3` | 0, 0 | `1.6e5` |
| `10^4` | `0.998` | `0.50` | `0.50` | `0.024`, `1.2e-4` | `1.6e4` |
| `10^5` | `1.000` | `0.50` | `0.67` | `0.500`, `0.571` | `1.6e3` |
| `10^6` | `1.000` | `0.50` | `0.67` | `0.500`, `0.667` | `1.6e2` |

(`6^3 x 12` heat bath, slab of `T = 10`, four configurations per coupling, 8,640 slot samples; orientation
only.) The ceiling `p^3` is below `1%` for `beta < 182 B^2`, and `p^5 = 1/2` needs `beta = 966 B^2`. With a
radius five times larger `p^3` at `beta = 2.5, 4, 10` is still `4.0e-7`, `3.0e-6`, `1.5e-4` (K27), so the
conclusion does not depend on the conservative `r = 1/(32B)`. The measured onset lies between the
necessary `beta ~ 10^3 B^2` of Lemma G and the sufficient `beta ~ 2.4e9 B^4` of (91.4); the frame drift along
an interval behaves like a random walk, which suggests `B^3`. `OPEN`: no proof of the true onset.

**c2. `a_beta` and the kernel ratio (90a).** With the chord variable `t = 2 sin(theta/2)`,
`a_beta = (2/pi) int_0^2 t^2 sqrt(1 - t^2/4) e^(-beta t^2/2) dt`. Since `1 - t^2/4 <= sqrt(1 - t^2/4) <= 1` on
`[0, 2]` and `t^2 (1 - t^2/4) < 0` beyond 2,

    sqrt(2/pi) beta^(-3/2) (1 - 3/(4 beta)) <= a_beta <= sqrt(2/pi) beta^(-3/2)      (all beta > 0),

so `a_(beta/2)/a_beta <= 2^(3/2)/(1 - 3/(4 beta)) <= 4.53` for `beta >= 2`, against 256. Tests K1 (quadrature
against `2 I_1(beta) e^-beta/beta`, relative error `1.1e-12`), K2 (the ratio increases to `2^(3/2)`).

**c3. The Perron constant (90a).** Let `f` be the indicator of the product of the chord caps of radius
`rho = c beta^(-1/2)` about the identity. On its support `1 - Re U_p <= 8 rho^2` and `1 - x.y <= 2 rho^2`, so
`<f,Tf>/<f,f> >= e^(-10 c^2 N) (vol_rho/a_beta)^N` and `-log(lambda_beta)/N <= 10 c^2 + log(a_beta/vol_rho)`.
For `beta >= 1` this is at most `11.33` at `c = 1` (the packet's `A0 = 13.87` is valid) and at most `5.70`
at `c^2 = 3/20`. Test K3. With `A0 = 5.70` and the ratio `4.53`, both bad-event norms are below `e^-N` as
soon as `beta u >= 16.42`; so (90.1), (90.2) and everything downstream hold with
`u_beta = 17/beta + 4 e^-N` (`beta >= 2`). Test K7. The weak-coupling value of `E V_sp/N` is about
`0.75/beta`.

**c4. (91.1) and `C0` (91b).** The packet's own steps give the coefficient
`1024 (304 B^2 + 16)/B^2 <= 315,392` for `D_slab/(VT)` and at most `777,330` for `eta^2` (`B >= 2`, `T >= 9`,
exact arithmetic), so `C0 = 2^20` suffices. Sharper: a sequence with `a_0 = 0` satisfies
`sum_(i<n) a_i^2 <= C_n sum (a_(i+1) - a_i)^2` with the exact constant
`C_n = 1/(4 sin^2(pi/(4n-2))) <= (2n-1)^2/4` (Dirichlet at the anchor, free at the other end), which gives

    E0 <= 4 C_B D_13 + ((8B^2 - 2) T/3 + 2) V eta^2,

`D_13` the action of the plaquettes in the (1,3) planes only; and a cap failure has chord distance above
`2 sin(r/2)`, not merely `r/2`. With both, the two coefficients are at most `91,303` and `160,313`, so
`C0 = 2^18` suffices for every `B >= 2`. Tests K9, K10 (the sharper count is attained, ratio 1.0000, on flat
configurations where only anchors are read), K11, K17.

**c5. The time sum (91b).** The `2T+1` action terms give exactly
`(12 + 6/T) u_beta ||w||^2 + 24 (T + 1 + 2/T) d(w)`, against `18 u_beta` and `72(T+2)`. Test K14.

**c6. Constants of 91c.** The packet's own line gives `m = 27/(64B^2)`; the fixed point of (81.3) with the
best `ell` gives `rho = kappa/(m + c + ell)` with a rate between 1.94 and 2.05 times `log(1 + 1/(4B))`, and
the homogeneous Gaussian chain attains it (`0.7855` against `rho_B = 0.8889` at `B = 2`). So `s = 2.1 Bk`
would do. Tests K16, K19. In K18 the smallest eigenvalue of the slice Hessian is between 32 and 70 times
`beta m`.

**c7. Where the bounds bind.** Test K28.

| Statement | Non-trivial when | Packet constants | Sharpened (c2–c5) |
|---|---|---|---|
| right side of (91.3) `< 1` at equilibrium (`D_slab/(VT)` about `4.5/beta`) | `D_slab/(VT) < (1 - 2/B)/(C0 B^4)`, best at `B = 3` | `beta > 2.3e9` | `beta > 7.4e7` |
| `A_beta < 1` in (91.4) | `beta > 1152 C0 B^4/(1 - 2/B)`, best at `B = 3` | `beta > 5.9e11` | `beta > 3.3e9` |
| `A_beta < 1` with `B = floor(beta^(1/5))` | | `beta > 8.2e46` | |
| `epsilon = A_beta/vartheta < 1`, `vartheta = beta^(-1/10)` | | `beta > 6.8e93` | |

`B = 2` never gives a statement: the anchor term `2/B` is 1. In one-loop units
`beta = (11/(3 pi^2)) log(1/(a Lambda))`, the threshold `5.9e11` is `log(1/(a Lambda)) = 1.6e12`.

### 4.4 Lemma G (cap ceiling with sampled anchors)

Setting of 91a, any `beta > 0`, any partition, `0 < r < pi`, stationary path. `bit_v` is the cap bit of the
interior direction-three slot `v`.

**Lemma G.** (i) Given all other links of the slab, `q_v` has density proportional to `exp(beta q.H_v)`,
where `H_v` is the sum of the four transported spatial neighbours and the two temporal neighbours of `v`;
`|H_v| <= 6`.
(ii) For every unit `n`, every unit `m` and every `kappa >= 0`, the law proportional to `exp(kappa q.m)`
gives the geodesic ball of radius `r` about `n` mass at most `cap(kappa, r)`, and `cap(kappa, r)` is
non-decreasing in `kappa`. Moreover `cap(kappa, r) <= F_3(r sqrt(kappa))/(1 - 3/(4 kappa))` for
`kappa > 3/4`, with `F_3(x) = erf(x/sqrt 2) - sqrt(2/pi) x e^(-x^2/2) <= sqrt(2/pi) x^3/3`.
(iii) Let `p = cap(6 beta, r)` and let `G` be a set of non-anchor interior slots. Then
`P(bit_v = 1 for all v in G) <= p^|G|`, and for every `w`,
`E[|w(X_1)|^2 prod_(v in G) bit_v] <= p^(|G'|) ||w||^2`, where `G'` is the part of `G` at times `t >= 2`.
(iv) A free slot has bit 1 at itself and at each of its interior non-anchor neighbours. If the anchors
sit at the same positions in every row and at every time (the packet's example `0, B, 2B, ...`), these
include `v`, `v ± e_2` and the interior temporal neighbours, so

    E[1 - f_keep] <= (1 - a_B) p^3   (p^4 if T >= 2),
    E[|Jw|^2 (1 - f_keep)] <= (1 - a_B) [p/T + (1 - 1/T) p^4] ||w||^2   (T >= 3).

For an arbitrary division into intervals the same holds with the exponent `|G_v| >= 1`.

Proof. (i) The path density on the slices `0..T+1` with respect to Haar measure is
`psi(x_0) psi(x_(T+1)) prod_t T(x_t, x_(t+1))/lambda^(T+1)`, that is a function of the two endpoint slices
times `exp(-beta [sum_(t=1..T) V_sp(x_t) + sum_(t=0..T) D(x_t, x_(t+1))])`. An interior direction-three link
enters four spatial plaquettes, each as `Re U_p = q_v.g` with `g` a unit quaternion built from the other
three links, and two temporal terms `q_v.q_v(t ± 1)`. No Perron factor contains it.
(ii) The ball about `m` is a super-level set of the density, and every ball of radius `r` has the same Haar
measure. For a set `A` of that measure, the density on `A` minus the ball is at most its value on the
boundary of the ball, on the ball minus `A` it is at least that value, and the two differences have equal
Haar measure. For the monotonicity, `d/dkappa log cap = E[q.m | ball] - E[q.m] >= 0`, because `q.m >= cos r`
on the ball and `<= cos r` off it. For the closed form use the chord variable as in c2: the numerator is at
most `(2/pi) int_0^r t^2 e^(-kappa t^2/2) dt = sqrt(2/pi) kappa^(-3/2) F_3(r sqrt(kappa))` and the
denominator is `a_kappa >= sqrt(2/pi) kappa^(-3/2) (1 - 3/(4 kappa))`.
(iii) Take `v_1 in G` and condition on all links except `q_(v_1)`. The frames depend only on anchor and
horizontal cells, so for `u != v_1` the bit of `u` does not depend on `q_(v_1)`. By (i) and (ii) the
conditional probability of `bit_(v_1) = 1` is at most `p`. Repeat. With a source weight, first bound the
bits at time 1 by 1; for `v_1 in G'` the slice `X_1` does not contain `q_(v_1)` either, and the same
conditioning applies.
(iv) The mask of 91a retains a slot if it or a spatial or temporal neighbour fails its bit. With aligned
anchors the neighbours `v ± e_2` and `(t ± 1, v)` of a non-anchor are non-anchors; spatial periods are at
least 4, so they are distinct. For the weighted bound, a slot at time 1 has the neighbour `(2, v)` at a
time `>= 2`, and a slot at time `t >= 2` has itself, `v ± e_2` and one temporal neighbour at a time
`>= 2`. ∎

The lemma is the extension to COL-91 of the ceiling of `AUDIT-COL81-86.md` section 7.2 and of (89.5). It
is an upper bound on deletion, not a statement about the transfer operator.

### 4.5 Lemma S′_k (rounded slice at distance `k`), Corollary S′ and Remark R1

**Lemma S′_k.** Hypotheses of Lemma S′ (`p(x,y) <= e^D p(x',y)` for `x, x'` in one cell). If `F` contains
`sigma(c(X_0))` and `Q_k w = E[w(X_k) | F]`, `k >= 1`, then

    I - Q_k*Q_k <= (I - P^(2k)) + ((e^D - 1)^2/2)(P^(2k-2) - P^(2k)) <= C' (I - P^(2k)),

and for `F = sigma(c(X_0))` also `I - Q_k*Q_k >= I - P^(2k)`.

Proof. As for Lemma S′, with `g = P^k w` and `h = P^(k-1) w`:
`E Var(w(X_k) | c(X_0)) = <w,(I - P^(2k))w> + E Var(g(X_0) | c)`; for `x, x'` in one cell
`g(x) - g(x') = int (p(x,y) - p(x',y))(h(y) - g(x')) pi(dy)`, so
`|g(x) - g(x')|^2 <= (e^D - 1)^2 Var(h(X_1) | X_0 = x')`, whose mean is `<w,(P^(2k-2) - P^(2k))w>`; the variance
in a cell is half the mean square difference of two independent points of the cell. ∎

**Corollary S′ (baseline for COL-91–92).** Let `Q_0 w = E[w(X_1) | c(X_0)]`, with `c` the packet's partition
applied to every link of `X_0` (`M^N` labels), `E_0` the projection onto the range of `Q_0*`,
`O_0 = I - E_0`. For the Wilson pair `D <= 2 beta N eta`. Then on the full physical space, for every mesh:

1. `I - P^2 <= I - Q_0*Q_0 <= C'(I - P^2) <= C'(I - P^s)` for `s >= 2`.
2. `I - Q*Q <= I - Q_0*Q_0` for the `Q` of every sigma-field containing `sigma(c(X_0))`, in particular for
   `B_obs` of 91a. So (91.5) holds with `C'` in place of `C_beta` and `I - P^2` in place of `I - P^s`, and
   `C' <= e^(2D) <= e^(4 D0) < C_beta`.
3. `||P O_0||^2 <= delta'` and `0 <= O_0 P^j O_0 <= delta' I` for `j >= 2`: (92.2)–(92.3) with `epsilon = 0`,
   no pruning, lag 2.
4. (92.5) and (92.6) hold with `(E_0, delta')` in place of `(E, delta)` at every lag `s >= 2`.
5. By Lemma R at most `M^N` eigenvalues of `P^2` exceed `delta'`. For comparison (92.2) forces at most
   `rank(Qtilde) <= #good_labels` eigenvalues of `P^S` above `delta_tilde`.

Proof. 1 is Lemma S′. 2: conditional variance does not increase when the sigma-field grows;
`1 + u^2/2 <= (1 + u)^2` with `u = e^D - 1`. 3: on the range of `O_0`, `Q_0 v = 0`, so
`<v,(I - P^2)v> >= ||v||^2/C'`, and `P^j <= P^2`. 4: the derivation of 92b uses only
`I - P^s - C^-1 O >= 0`. 5: Lemma R with `l = 0`. ∎

`D <= 2 beta N eta`: the factor `exp(beta x.y)` of the transition density and its normaliser each change
by at most `e^(beta N eta)` inside a cell (the `x`-dependent factor of `p(x, .)` is its normaliser, so no
Perron ratio is needed). Tests: K25 (exact `SU(2)`-valued two-link models, `beta` from 1.5 to 30: `D`
between 0.03 and 0.50, measured loss ratio at most 1.001 against `C'` up to 1.21; `||P O_0||^2 <= delta'`;
`k = 2, 3, 5`), K26 (constants against `C_beta`), K22 (the loss of a path observation is at most that of
`c(X_0)` on 40 chains), K24 (counts).

**Remark R1 (where 91c carries information).** Put the sources at `X_k` and `X_(T+1-k)`, lag
`s' = T + 1 - 2k`. The proof of 91c gives, step by step, `I - Q_k*Q_k <= C (I - P^s')` with
`C = e^(4 D0)/(1 - rho_B^s')`, while Lemma S′_k gives `C'(I - P^(2k))`. The first is the stronger one only
where `C (1 - x^s') < C'(1 - x^(2k))`, which needs `2k > s'` and `x` close to 1, and the gain is at most
`2k/s'`. This is the form in which the conditional convexity of COL-91 says something about `P`; it
follows from the packet's proof and was not tested separately. In the packet `k = 1` and it says nothing
beyond the baseline.

## 5. COL-87–89

Audited twice. The main session re-derived every display by hand: (87.1)–(87.4), the Ward relation,
(88.1)–(88.10) with the case `l = e` and the acceleration term, and (89.1)–(89.6). A forked sub-session
audited the packet independently with its own harness, `col87_98_audit/check_col87_89.py` (tests
`H1`–`H27`, 69 checks, none fails; no code shared with the packet), and found the two lemmas that sharpen
the constants. The main session then re-derived the proofs of Lemma K′ and Lemma HM and the bookkeeping
of Proposition V, ran the harness again with identical output, and re-tested Lemma K′, Lemma HM, the
incidence matrix and Lemma E with separate code (`recheck_forks.py`, X1–X4). The remarks (w3)–(w7) and
the numerical evidence for Conjecture AD are the sub-session's and have had one reading (section 8).

Notation of the packet (87a, 88a): at a vertex `v` three edge-disjoint loops with holonomies `H_i`,
radii `r_e = |z_e|`, conductances `g_i = (sum_(e in i) r_e^-2)^-1`, `w_i = sqrt(g_i) Im H_i`,
`W = sum_i w_i w_i^T`, `L_v = 4[(tr W) I - W]`, `lambda_v = lambda_min(L_v)`,
`X_j = g_j |(I - Ad H_j) n_i|^2` with `n_i` the axis of loop `i`; rates `v_e`, `z' = A^-1/2 z`,
`c' = A^1/2 c`, `T' = A^1/2 T A^1/2`; `M_le`, the number of base vertices `v` with `l` incident to `v`
and `e` in its three loops; the logistic clock `tau_e = beta sigma(u/beta + Y_e)`,
`bar V = E_Y V`, `bar R_l = E_Y[v_l R_l]`, `bar R = sum_l bar R_l`; `C_* = 3789/2`.

### 5.1 Findings

1. **No error was found in any displayed statement.** (87.1)–(87.4), (88.1)–(88.10) and (89.1)–(89.6) were re-derived by hand and attacked numerically. No misprint changes a statement; two cosmetic remarks are in (w8).
2. **The identities that carry the round are exact.** The precision derivatives (88.5), the pointwise backward equations behind them, the clock identities (88.6) with the acceleration term, both integrations by parts of 88c and (88.7) hold to 1e-7 or better on non-product posteriors (H15–H20). The inequality (88.8) was never violated: largest ratio to the bound 0.32 over 27 one- and two-link models.
3. **Two new lemmas sharpen (88.1)–(88.2) by a factor 36** (proofs in section 5.4): `tr(L_v^-1) <= sum_i (X_j + X_k)^-1 <= (1/4) sum_(48 choices) (|Pi_E z'_e|^2 + |Pi_F z'_f|^2)^-1`, with 1/4 sharp. Consequently 288 becomes 8 in (88.4), `6912 (2 + 3/beta)` becomes `8 (48 + 50/beta)` in (88.9), and `69120 C_*` becomes `1568 C_*` in (88.10).
4. **87a and 87b are correct.** The constant 3 of (87.1) is sharp for the longest-axis rule; the best axis gives 2 (Lemma K) and `(3/2) u^2` in (87.2). 87b is the counterexample behind the erratum of `AUDIT-COL81-86.md` section 9. The averaged form of the withdrawn bound is true in every model with an explicit constant (Lemma E).
5. **(88.9)–(88.10) are valid and volume-uniform, but far from the truth where it can be computed.** Their uniformity in beta belongs to the normalisation `u/beta`: in the clock of unit width the same bound reads `13824 (3 + 2 beta) C_*` (Remark N). `J_rand` is path independent, `J_rand = J_sync = log((2 - d)/d)` (Remark P), so no clock can lower it. Both agree with the packet's own caveat.
6. **COL-89 is correct and is dominated, item by item, by statements already in `AUDIT-COL81-86.md`.** Those statements were checked against the packet text and recomputed (H21–H26).
7. **Still `OPEN`:** the signed propagation from the forcing to `J_rand`, the horizontal and far Hessian blocks, and the averaged drift bound (Conjecture AD).

### 5.2 Item table

Test ids refer to `check_col87_89.py`.

| Item | Statement (abridged) | Status | Remark |
|---|---|---|---|
| §0 | `Var(W_+) = 1 - d(w)/2`, `V_(W_+)(beta,...,beta) = d(w)/2` | `[H+]` H15d, H16b, H19f | exact on a Z_2 triangle pair with a non-product weight and on the SU(2) one-link pair |
| §0 | `\|\|U_E\|\|^2 <= C_* d(w)`, `C_* = 3789/2` | `[R]` | the label-loss inequality with this constant is the subject of `AUDIT-LABEL-LOSS.md`; its application to `W_+` was not re-derived here; enters only (88.10) |
| 87a | `F_q = D_q* D_q >= (1/4) diag_v L_v` | `[H+]` H9a | 4^3 torus; anisotropic fields in H9c |
| 87a | `L_v = 4[(tr W) I - W]`, `lambda_v = 4(omega_2 + omega_3)`, Cauchy–Binet | `[H+]` H1a–H1c | |
| (87.1) | `X_j + X_k <= 3 lambda_v` at the axis of maximal length | `[H+]` H2a | correct; 3 is sharp for this rule (2.996 attained); best axis gives 2 (Lemma K, H2b); trace form Lemma K′ (H2e) |
| 87a | Hopf density `I_0(kappa rho)/Z_4`, `rho <= 1`; `m_2 = kappa I_0/(2 I_1) <= 1 + kappa/2` | `[H+]` H3a, H3b | |
| 87a | Rice identity `E[m_2(r m) r^-2] = 1/2` | `[H+]` H4 | to 2e-16, `m` from 1e-3 to 30 |
| 87a | `P(X_j <= x \| S, loop i) <= x/2`; `P(X_j + X_k <= s \| S, loop i) <= s^2/8` | `[H+]` H5a, H5b, H5e | both approached at zero means as `x, s -> 0` (Remark Z) |
| (87.2) | `P(lambda_v(q) <= u \| S) <= min(1, (27/8) u^2)` | `[H+]` H5c | correct; `(3/2) u^2` with Lemma K; observed about `0.38 u^2` |
| 87a | exponent two sharp; no second moment of `lambda_v^-1` | `[H+]` H5d | slope 1.95 |
| 87a | remarks on `K(K-1) t^-2 N_t` and the scope of Proposition D | `[H]` | agree with `AUDIT-COL63-64.md` |
| 87b | posterior at `z = 0`, all precisions `beta`, equals `const phi(X) phi(Y)` | `[H+]` H6a | Q8 triangle pair, 512^2 states, `beta = 1, 4, 12` |
| (87.3) | `E S_e = 0`, `Cov(S_e) = I_4/2`; off-diagonal link blocks vanish | `[H+]` H6b, H6e | non-degeneracy is needed for the off-diagonal blocks only |
| (87.4) | `Var(\|S_e\|^2/2) = 1/4`; source `\|S_e\|^2 - 2` has variance 1 and `T_ee = I_4/4` | `[H+]` H6c | |
| 87b | persistence near `z = 0`; the all-z bounds `C/t`, `C/t^2` are false | `[H+]` H6d, H7, H7b | conjecture withdrawn (erratum); averaged first-order form holds (Lemma E, H7c) |
| 88a | Ward relation `T D_z = D_c`; rate-weighted `T' D_(z') = D_(c')` | `[H+]` H8b–H8d | invariant function with non-local Hessian; fails without invariance |
| (88.1) | `\|\|T' Pi_(z')\|\|^2 = \|\|D_(c') F^-1/2\|\|^2 <= 12 sum_v lambda_v^-1 sum_(l at v) \|c'_l\|^2` | `[H+]` H9b, H9c | correct; the proof gives `4 sum_v tr(L_v^-1) sum \|c'_l\|^2` |
| 88a | chord square = 4 times a squared two-plane projection; `X_j >= \|Pi_E z'_e\|^2` at the smallest-radius edge; `E`, `F` independent of `z'_e`, `z'_f` | `[H+]` H10a, H10c | exact for every edge: `X_j = 4 g_j \|Pi_E z'_e\|^2 / r_e^2` |
| (88.2) | `lambda_v^-1 <= 3 sum_(48 choices) (\|Pi_E z'_e\|^2 + \|Pi_F z'_f\|^2)^-1` | `[H+]` H11a, H11b | correct; sharpened to `tr(L_v^-1) <= (1/4) sum_48`, 1/4 sharp |
| (88.3) | Gaussian conjugation identity; Hardy with constant one, arbitrary mean, anisotropic variances | `[H+]` H13a–H13c | constant one sharp |
| 88a | each loop edge chosen in 8 of 48 terms; `E[lambda_v^-1 \|c'_l\|^2] <= 24 sum_e [...]` | `[H+]` H12, H14a, H14b | sharpened: 2, for `tr(L_v^-1)`; observed 0.05–0.07 |
| 88a | `M_le`: row and column sums 24 | `[H+]` H12 | also `M_ll = 2`; tori 4^3, 4x5x6, 5^3, 6^3 |
| (88.4) | `W_U <= 288 sum_le M_le [v_l v_e H_le + (v_e/tau_e) v_l R_l]` | `[H]`; steps `[H+]` | sharpened: 8 |
| (88.5) | `d_(tau_e) V_U = -R_e`; `d_(tau_e) R_l = H_le - 2 E[c_l^T C_le c_e]`; `dh = c_e.dW_e`, `dc_l = T_le dW_e - C_le c_e dtau_e` | `[H+]` H15a–H15c, H16a, H17a, H17b | all pairs including `l = e`; the wrong factor is detected (H15c) |
| 88b | `\|\|C_le\|\| <= 4`, `2 \|c_l^T C_le c_e\| <= 4(\|c_l\|^2 + \|c_e\|^2)` | `[H]` | |
| 88b | logistic clock: `v_e`, `p_u`, vanishing flux, continuity equation, score and rate bounds | `[H+]` H18 | `beta = 0.5, 1, 7` |
| (88.6) | `bar V' = -bar R`; `bar R' = E\|\|T'\|\|^2 - 2 E c'^T C' c' + A_U`; `\|A_U\| <= bar R/beta` | `[H+]` H19a, H19b, H20 | `A_U` reaches `0.92 bar R/beta`: it cannot be dropped |
| (88.7) | endpoints of `bar V`; `d(w) = 2/(1 + exp(J_rand))` | `[H+]` H19f, H20 | path independent (Remark P) |
| 88c | integration by parts, `l != e` (upper bound `bar R_l/beta`) and `l = e` (`2 bar R_l/beta`) | `[H+]` H19c, H20 | two-sided in fact |
| (88.8) | `E_Y[v_l v_e H_le] <= (1 + 2/beta) bar R_l + bar R_e` | `[H+]` H19d, H19e, H19g, H20 | off-diagonal `1 + 1/beta` suffices; largest ratio 0.32; true coefficient `O(1/beta)` in the one-link models |
| (88.9) | `Wbar_U <= 6912 (2 + 3/beta) bar R_U`; integral `<= 34560 Var U` for `beta >= 1` | `[H]`; H27; truth in H20 | sharpened: `8 (48 + 50/beta) <= 784` |
| (88.10) | `int Wbar_(U_E) <= 34560 C_* d(w)`; `int Wbar_(U_E)/bar V_(W_+) <= 69120 C_*` | `[H]` | sharpened: `784 C_* d(w)`, `1568 C_*`; rests on `C_*` (`[N]`) |
| 88c | closing caveats (cross Gram, far blocks, not an O(1) correction to `J_rand`) | `[H]` | agree; quantified in Remark N |
| (89.1) | `P(\|Pi_E U\| <= r0 \| exterior) <= m_2(\|H\|) r0^2 <= (1 + \|H\|/2) r0^2`, `r0 <= 1` | `[H+]` H21a, H21b | identical to Lemma T of `AUDIT-COL81-86.md` §5.1; attained as `r0 -> 0` |
| (89.2) | `P(lambda_min L_v <= 4 eps^2/beta \| both-private exterior) <= 16 eps^2`, `beta >= 1` | `[H+]` H22a, H22b | coefficient `4 m_2(6 beta)/beta`: 13.15 at `beta = 1`, limit 12; sampled at most `6.7 eps^2` |
| 89 | `E[16^(X_c) \| F_c] <= (31/16)^(n_c)`; pigeonhole thresholds `n_c/4 + n/(4q)`; Markov `2^(-n/q)` | `[H+]` H23 | exact integer arithmetic, `q = 98, 49, 8, 4`, `B = 2..16` |
| (89.3) | `J* 1_(A_bad) J <= 196 delta_B I + 392 (I - P)`, `delta_B = min(1, M_B 2^(-B^2/98))` | `[H]`; COL-84b `[R]` | `2q delta_B + 4q (I - P)` with `q = 98`; see (w5) |
| (89.4) | `mu = [5B^2/4 + 4096 beta]^-1`; lag `ceil(4 sqrt(5B^2/4 + 4096 beta))` | `[H+]` H24a | 407 at `B = 8`, `beta = 2.5`, as in the budget table of `AUDIT-COL81-86.md` section 5.4 |
| 89b | `r <= 1/(2048 sqrt beta)`; `p_cap <= 404/2048^3 < 1/20,000,000` | `[H+]` H24a, H24b; COL-78 `[R]` | sharp value `4.87e-10` at `beta = 1` |
| (89.5) | `E f_free <= p_cap^5 <= 3.125e-37` | `[H+]` H25 | valid when no centre reads a later active site; sharp `2.75e-47` |
| (89.6) | `E[\|Jw\|^2 f_free] <= 2 p_cap^5 \|\|w\|\|^2 + 4 d(w)` | `[H+]` H26 | the `d(w)` term is needed in the source slice only, see (w7) |
| §5 | 5,163 assertions of `check.mjs` | `[R]` | replayed byte-identically, separately |

### 5.3 Sharpened constants and remarks on passages

**(w1) (88.1) and (88.2), lines 55–62: factor 36.**
- The proof of (88.1) gives, before its last step, `tr(D_c' F^-1 D_c'*) <= 4 sum_v tr[(D_c'* D_c')_vv L_v^-1]`.
- `(D_c'* D_c')_vv = (sum_(l at v) |c'_l|^2) I_3` is a scalar matrix: `xi -> xi c` and `xi -> c xi` are `|c|` times isometries of R^3 into R^4, and no link has both ends at `v` on a torus of sides at least 3 (H9c).
- So the natural majorant is `4 sum_v tr(L_v^-1) sum_(l at v) |c'_l|^2`. The packet bounds `tr(L_v^-1) <= 3/lambda_v` (line 57).
- For (88.2) the packet takes the longest axis (factor 3), then the smallest-radius edge in each of the other two loops, then sums over 48 choices.
- Lemma K′ removes the axis selection at no cost and bounds the whole trace. Lemma HM replaces the edge selection by an exact harmonic identity. Together, almost surely:

      tr(L_v^-1) <= sum_i (X_j + X_k)^-1 <= (1/4) sum_(48 choices) (|Pi_E z'_e|^2 + |Pi_F z'_f|^2)^-1.      (88.2')

- The planes are the packet's own, so (88.3) applies to each term unchanged.
- The constant 1/4 is sharp: 0.24995 where one loop dominates, the other two axes are parallel and one edge per loop is short (H11b). Generic frames give about 0.15.
- Following the packet's steps: `E[tr(L_v^-1) |c'_l|^2] <= 2 sum_e [...]` (packet: 24 for `lambda_v^-1`) and `W_U <= 8 sum_le M_le [...]` (packet: 288).
- On the 4^3 example of H9b the true `||T' Pi||^2` is 15.99, the trace majorant 440.6 and the packet's 900.0.
- On a ten-state Gaussian-mixture posterior over the twelve loop edges the observed constants are 0.046–0.048 against 24 and 0.065–0.066 against 2 (H14).

**(w2) (88.8)–(88.10), lines 108–121.**
- For `l != e` the proof gives `(1 + 1/beta) bar R_l + bar R_e`. The second `1/beta` arises only for `l = e`, and `M_ll = 2` (H12).
- Hence `sum_le M_le [E_Y(v_l v_e H_le) + E_Y((v_e/tau_e) v_l R_l)] <= (48 + 50/beta) bar R`, instead of `(48 + 72/beta) bar R`.
- With (w1):

      Wbar_U(u) <= 8 (48 + 50/beta) bar R_U(u) <= 784 bar R_U(u)   (beta >= 1),
      int Wbar_U du <= 784 Var U,    int Wbar_(U_E)/bar V_(W_+) du <= 1568 C_*.

- With (88.8) as printed the figure is `192 (2 + 3/beta) <= 960`. Bookkeeping is in H27.
- Truth where computable: for radial sources of the continuous SU(2) one-link pair, the tangential Hessian energy `E_Y[v^2 3 H'^2/s^2]/bar R` (an upper value for the vertical part) is at most 0.57, 0.15, 0.030 at `beta = 1, 4, 16` (H20). The sharpened bound is 784, 484, 409; the packet's is 34560, 19008, 15120.
- No trivial baseline was found that dominates (88.9). The pointwise bound `||T_le||^2 <= 256 Var(U|z)` costs the number of blocks, and a route through `||C||_op` needs a uniform bound on the full posterior covariance.

**(w3) (87.1)–(87.2), lines 19 and 33.**
- Correct. The constant 3 cannot be improved for the longest-axis rule: the family `w_1 = (1 + delta) e_1`, `w_2 = w_3 = (cos a, sin a, 0)` gives 2.996 (H2a).
- The best axis gives `min_i (X_j + X_k) <= 2 lambda_v` (Lemma K of `AUDIT-COL81-86.md` §5.2, sharp, H2b) and `P(lambda_v <= u | S) <= (3/2) u^2`.
- Monte Carlo at zero means gives about `0.38 u^2` (60 events at `u = 0.02`, H5c). The exponent is 1.95 (H5d).
- The one- and two-loop bounds are asymptotically attained at zero means (Remark Z, H5e).

**(w4) (89.2), line 132.** The two branches with tube radius `sqrt(2) eps/sqrt(beta)` give `4 m_2(6 beta) eps^2/beta`: `13.15 eps^2` at `beta = 1`, decreasing to `12 eps^2` (H22a). Direct sampling of two private links with fields of length `6 beta` gives at most `6.7 eps^2`, with both holonomies tilted to the identity (H22b). The constant is within a factor 2.4 of the truth.

**(w5) (89.3), lines 135–141.**
- Correct with `q = 98` ("padding empty colors").
- A block-time test lies in one time slice, so at most 49 of the 98 classes are non-empty. The same pigeonhole with thresholds `n_c/4 + n/(4·49)` gives `2^(-B^2/49)`.
- With the conflict structure of `AUDIT-COL81-86.md` §5.3 (8 colours, or 4) the factor is `2^(-B^2/8)` or `2^(-B^2/4)`.
- At `B = 8` these are 0.64 (packet), 0.40, 3.9e-3 and 1.5e-5. The prefactors `196, 392` are `2q, 4q`.
- In the scan the exact binomial tail is never closer than a factor 2.07 to the Markov bound (H23), so the gain has to come from the number of colours.

**(w6) (89.5), lines 148–151.**
- `C0 = 155.5 < e^6 < 404` and the arithmetic are right.
- The mass of the chord ball of radius `1/(2048 sqrt beta)` at the mode of the tilted Haar law with field `6 beta` is `4.874e-10` at `beta = 1` and tends to `4.550e-10`.
- In the form `C beta^(3/2) r^3` the sharp constant runs from 4.19 to 3.91 (H24b).
- Five sites: `2.75e-47` against `3.125e-37`. This confirms §7.2 of `AUDIT-COL81-86.md`.
- The repeated conditioning is valid when no cap centre reads an active site conditioned on later (H25, exact 6^5-state Gibbs law). Two centres that read each other give 0.206 against `p*^2 = 0.121`, which is why the packet restricts to centres determined by the frozen exterior.

**(w7) (89.6), line 155.** Correct. The term `4 d(w)` is needed only when the five sites lie in the source slice; elsewhere the complement contains the whole source slice and `E[|Jw|^2 1_G] <= p_cap^5 ||w||^2` (H26: ratios 0.20 and 0.81; without the `d(w)` term the source-slice bound fails by up to 2.16). If the released layer has `T` time slices of equal size, the average is `(1 + 1/T) p_cap^5 ||w||^2 + (4/T) d(w)`.

**(w8) Cosmetic.** In (88.4) `W_U(tau, v)` uses `v` for the rate vector while `v` is a vertex in the same display. In 88a "choose its smallest radius edge" is not needed once Lemma HM is used.

### 5.4 Lemma K′, Lemma HM and Proposition V

**Lemma K′ (trace form of the axis lemma).** Let `w_1, ..., w_k` be non-zero vectors of R^3, not all parallel. Put `W = sum_i w_i w_i^T`, `t = tr W`, `M = t I - W`, `n_i = w_i/|w_i|` and `N_i = n_i^T M n_i = sum_j |w_j x n_i|^2`. Then

    tr(M^-1) + (k - 3)/t <= sum_i 1/N_i,

with equality for `k = 2` and for pairwise orthogonal axes of any lengths. In the notation of 87a (`k = 3`, `w_j = sqrt(g_j) Im H_j`, `L_v = 4M`, `X_j + X_k = 4 N_i` at the axis of loop `i`):

    lambda_v^-1 <= tr(L_v^-1) <= sum_(i=1..3) (X_j + X_k)^-1.

*Proof.*
- Let `G = (w_i . w_j)` be the `k x k` Gram matrix and `a_i = |w_i|^2`. `G` and `W` have the same non-zero eigenvalues `omega_1 >= omega_2 >= omega_3`, and `tr G = t`.
- Put `K = t I_k - G`. Its eigenvalues are `t - omega_a` (and `t` with multiplicity `k - 3`; for `k = 2` they are `omega_2, omega_1`). All are positive because the vectors are not all parallel. Hence `tr(K^-1) = tr(M^-1) + (k - 3)/t`.
- Fix `i`. By the Schur complement, `(K^-1)_ii = 1/(K_ii - k_i^T K_[i]^-1 k_i)`, with `K_ii = t - a_i`, `k_i = -(w_i . w_j)_(j != i)` and `K_[i] = t I - G_[i]`, where `G_[i]` is the Gram matrix of the other vectors.
- `G_[i]` is positive semidefinite with trace `t - a_i`, so `G_[i] <= (t - a_i) I` and `K_[i] >= a_i I`.
- Therefore `k_i^T K_[i]^-1 k_i <= |k_i|^2/a_i = sum_(j != i) a_j (n_i . n_j)^2`, and the Schur complement is at least `sum_(j != i) a_j (1 - (n_i . n_j)^2) = N_i > 0`.
- So `(K^-1)_ii <= 1/N_i`; sum over `i`.
- Equality: for orthogonal axes `k_i = 0`; for `k = 2`, `K_[i]` is the number `a_i`. ∎

Test H2e: `k = 2, 3, 4, 6`, three families, largest ratio 1.0000000; orthogonal frames to 3e-13.

*Remarks.* (i) The packet's chain for (87.1), `N_i |w_i|^2 <= e_2(W) <= lambda tr W`, summed over `i` instead of specialised to the longest axis, already gives `1/lambda <= sum_i 1/N_i` (H2c). (ii) Lemma K′ does not replace Lemma K for tails: it gives `lambda_v >= min_i (X_j + X_k)/3`, Lemma K gives `/2`.

**Lemma HM (harmonic form of a loop).** For a loop `j` with edges `e`, radii `r_e`, `z_e = r_e U_e`, conductance `g_j = (sum_e r_e^-2)^-1`, and any unit imaginary axis `n` that does not depend on the loop:

    X_j = g_j |(I - Ad H_j) n|^2 = 4 g_j |Pi_(E_e) z_e|^2 / r_e^2   for every edge e of the loop,
    1/X_j = (1/4) sum_(e in j) |Pi_(E_e) z_e|^-2.

Here `H_j = A U_e^(+-1) B`, `a' = Ad(A)^-1 n`, `a = Ad(B) n`, and `Pi_(E_e) = (I + L_(a') R_a)/2` for a positively traversed edge, `(I + L_a R_(a'))/2` for a negatively traversed one. `E_e` is a real two-plane depending on `n` and on the other three directions only. Consequently, for two edge-disjoint loops:

    (X_j + X_k)^-1 <= (1/4) sum_(e in j, f in k) (|Pi_(E_e) z_e|^2 + |Pi_(F_f) z_f|^2)^-1.

*Proof.*
- `|(I - Ad H) n| = |nH - Hn|`. For `H = A U B`, multiplying by `A^-1` on the left and `B^-1` on the right gives `|a'U - Ua| = |(L_(a') - R_a) U| = |(I + L_(a') R_a) U|`, because `L_(a')^2 = -I`.
- `L_(a') R_a` is a symmetric orthogonal involution of trace zero, so `(I + L_(a') R_a)/2` is an orthogonal projection of rank two. For `U^-1`, conjugate by `U`.
- This gives the first line. Solving it for `r_e^-2` and summing over the four edges gives the harmonic identity.
- With `x_e = |Pi_(E_e) z_e|^-2`, `y_f = |Pi_(F_f) z_f|^-2`, `a = sum x_e`, `b = sum y_f`: `(X_j + X_k)^-1 = ab/(4(a + b)) = (1/4) sum_(e,f) x_e y_f/(a + b) <= (1/4) sum_(e,f) x_e y_f/(x_e + y_f)`. ∎

Tests H10a–H10c, H11b.

**Proposition V (sharpened (88.1)–(88.4) and (88.9)–(88.10)).** In the setting of 88a–88c, almost surely and for `beta >= 1` in the last line:

    ||T' Pi_(z')||_HS^2 <= 4 sum_v tr(L_v(z')^-1) sum_(l at v) |c'_l|^2
                         <= sum_v sum_(l at v) |c'_l|^2 sum_(48 choices) (|Pi_E z'_e|^2 + |Pi_F z'_f|^2)^-1,
    W_U(tau) <= 8 sum_le M_le [v_l v_e H_le + (v_e/tau_e) v_l R_l],
    Wbar_U(u) <= 8 (48 + 50/beta) bar R_U(u) <= 784 bar R_U(u).

*Proof.* (w1) and (w2): the packet's proof of (88.1) stopped before `tr(L_v^-1) <= 3/lambda_v`; Lemma K′ at each vertex; Lemma HM for each axis; (88.3) for each of the 48 terms; each loop edge in 8 terms (`(1/4)·8 = 2`, `4·2 = 8`); (88.8) with the off-diagonal constant `1 + 1/beta`, `v_e/tau_e <= 1/beta`, row and column sums 24, `M_ll = 2`. ∎

### 5.5 Lemma E, Conjecture AD, and Remarks P, N, Z

**Lemma E (averaged covariance bound).** Let the hidden variables have any joint law, `Z_e = tau_e S_e + B_(tau_e)` with independent Brownian channels of arbitrary precisions, and `G` the sigma-field of all observations and of any data independent of `B_e` (the clock offsets, for instance). Then for every fixed unit vector `a` of R^4:

    E Var(a.S_e | G) <= min(Var(a.S_e), 1/tau_e),      E tr Cov(S_e | G) <= min(E|S_e - E S_e|^2, 4/tau_e).

Hence `E ||Cov(S_e | G)||_op <= 4/tau_e` and `||E Cov(S_e | G)||_op <= 1/tau_e`.

*Proof.* `Z_e/tau_e = S_e + B_(tau_e)/tau_e` is `G`-measurable with mean square error `4/tau_e` (`1/tau_e` in the direction `a`). The conditional mean minimises the mean square error among `G`-measurable estimators. The other bound uses the constant estimator. ∎

- This is the averaged form of the bound whose pointwise version 87b refutes. It holds in every volume with an explicit constant.
- Test H7c: `tau E Var` per coordinate at most 0.747 on the continuous one-link pair (`beta = 4, 16, 64`), and 0.4997 on the Z_2 triangle pair with a non-product weight.
- Under the clock it gives `E[v_e tr C_ee] <= 4 E[v_e/tau_e] <= 4/beta`, where the proof of (88.8) uses the pointwise `v_e ||C_ee|| <= 1`.
- The step from there to the drift term is not automatic, because `c` and `C` are dependent.

**Conjecture AD (averaged drift), `OPEN`.** For the SU(2) pair and `beta >= 1`, `2 E_Y[v_l v_e E c_l^T C_le c_e] <= (K/beta)(bar R_l + bar R_e)` with `K` independent of the volume.
- Evidence, one-link models only:
  - continuous SU(2) pair: full coefficient `E_Y[v^2 H_ee]/bar R` = 0.675, 0.172, 0.032 at `beta = 1, 4, 16`, against the bound `2 + 2/beta` (H20);
  - Z_2 pair with source `S`: `beta` times the coefficient between 2.6 and 5.2, and `beta` times the drift part at most 7.1, for `beta = 8, 16, 32, 64` (H19g).
- (88.8) uses nothing about the model beyond `|S_e| <= 2`, which is why it cannot see this decay.
- If the conjecture holds, (88.9) reads `Wbar_U <= 192 (3 + 2K) beta^-1 bar R_U`, and the bound of Remark N in the unit-width clock becomes uniform in beta.
- A counterexample would need a source whose gradient lives at precisions of order beta on configurations whose posterior covariance stays of order one.

**Remark P (path independence).** For any clock along which `bar V' = -bar R`, `int bar R/bar V du = log(bar V(start)/bar V(end))`. Hence `J_rand = J_sync = log(Var(W_+)/V_(W_+)(beta,...,beta)) = log((2 - d)/d)`, although the intermediate laws differ (H19f: 1.41973 for both clocks on a non-product Z_2 pair; H20 for the SU(2) one-link pair). A bound `J_rand <= log(1/a) + O(1)` is therefore the statement `d(w) >= c a` itself. The randomised clock cannot lower `J`; it only makes the derivative in a single precision available.

**Remark N (normalisation of (88.10); a reading, not a theorem).**
- The clock `tau_e = beta sigma(u/theta + Y_e)` is the packet's clock with `u` rescaled. Rates scale by `beta/theta`, `W` by its square, `bar R` linearly.
- So `Wbar_U <= 6912 (3 + 2 beta) theta^-1 bar R_U` and `int Wbar_(U_E)/bar V_(W_+) du <= 13824 (3 + 2 beta) C_*/theta`. The bound has the dimension of an inverse clock time.
- For `theta = beta` (the packet) the clock lasts a time of order `beta` and the bound is `69120 C_*`. For `theta = 1` it is `13824 (3 + 2 beta) C_*`.
- Since `rho = bar R/bar V` obeys `rho' = rho^2 + bar R'/bar V`, an integrated forcing `Phi` over a clock of duration `D` can move `int rho` by an amount of order `Phi D`. That is of order `beta C_*` in either normalisation (with 1568 in place of 69120 after (w1)–(w2)).
- This agrees with the packet's statement that (88.10) is not an O(1) additive correction to `J_rand`.

**Remark Z (exact law at zero means).**
- For `z_e ~ N(0, I_4)` the directions are Haar and independent of the radii. `H_j` is Haar and independent of the radii and of the other loops.
- For Haar `H` and fixed `n`, `|Im H x n|^2` is uniform on [0, 1] (the squared projection of `H` on the two-plane orthogonal to 1 and `n`).
- Hence `X_j = 4 g_j V_j` with `V_j` uniform, `P(X_j <= x) = E min(1, x/(4 g_j)) <= (x/4) E g_j^-1 = x/2`, and `P(X_j + X_k <= s)` is the mean of the area of `{4 g_j V + 4 g_k V' <= s}` in the unit square, at most `s^2/8`.
- Both ratios tend to one. Conditional estimator on 2e6 radii (H5e): 0.9996, 0.9942, 0.9627 for one loop and 0.9968, 0.9899, 0.9515 for two loops, at thresholds 0.02, 0.1, 0.5.

### 5.6 The clock of COL-88 next to section 3: one identity, one number, one missing step

(Main session.)

* **One identity.** (88.8) and (94.3)–(94.4) are the same computation. When every precision is an
  independent random variable whose law has a bounded score in the clock time, the derivative
  `d R_l/d tau_e` under the average becomes `R_l` times that score, and (88.5) turns it into the Hessian
  energy plus the drift. The inputs are `|S_e| <= 2` and the score bound; no property of the Wilson
  measure enters, which is why the coefficient cannot see the decay observed in H19g and H20. The part
  of COL-88 that uses `SU(2)` is the vertical geometry (88.1)–(88.4), and, as the packet says, the lift
  it exploits is produced by the observation noise.
* **One number.** By Remark P every clock that runs from zero precision to the vector
  `(beta, …, beta)` has the same integral `J = log((2 - d)/d)`. A clock can redistribute the rate; it
  cannot lower the integral. What the certificate of COL-94 constrains is the profile of the rate, and
  in the Wilson circle that profile is known and far from constant (section 3.5).
* **One missing step, in three forms of decreasing strength.**
  (a) `Cov(S | z) <= (C/t) I` for all `z`: false (87b).
  (b) Source-weighted: `E[c_e^T C_ee c_e] <= (kappa/tau_e) E|c_e|^2` at every precision vector. For one
  block this is the hypothesis of Lemma J2; its companion `t G(t) <= C` is the `CONJECTURE` of section
  3.7. The conclusions of both hold in the Wilson circle and fail for the Ising link (sections 3.5,
  3.6).
  (c) Conjecture AD. For `l = e` it follows from (b) with `K = kappa`, because `v_e/tau_e <= 1/beta`:
  in the mean, `2 v_e^2 c_e^T C_ee c_e <= (2 kappa/beta) v_e |c_e|^2`. The converse fails. For the Ising
  link the coefficient of Conjecture AD decays like `1/beta` (H19g) although `sup t G` grows with `beta`
  (L7): there `R` is concentrated at precisions of order one, where `v_e` is of order `1/beta`. So
  Conjecture AD would make the forcing bound uniform in the unit-width clock (Remark N), but it does not
  tell a seam that moves by jumps from one that moves by small steps; the jump index `T_w` and the ratio
  `V(beta/2)/V(beta)` of section 3.6 do.
  What is proved is Lemma E, the unweighted mean. The step from Lemma E to (b) or (c) is the dependence
  between `|c|^2` and `C`: a source whose gradient sits on the observations at which the posterior is
  still spread out, as at `z = 0` in 87b.

## 6. Answers to the four tickets

The requests are quoted from the `CODEX-FABLE-HANDOFF.md` of each packet. Requests addressed to GPT/Chat
or to Codex are answered only where the audit has something to say.

### 6.1 COL-87–89

> P0, independent Fable counter-audit: verify (87.3–4) at the real terminal posterior, the selected
> two-plane Hardy decomposition (no dependence of E/F on the integrated edges), Gaussian conjugation,
> row/column incidence 24, and the rate-weighted Ward relation. Re-derive coordinate precision
> identities, logistic flux and (88.8–10), including l=e differentiation and acceleration. Try to break
> on exact nonproduct posterior. This pays an integrated vertical label-error term, not all of J_rand.
> Keep original Proposition D scope. Complete pending COL-81–86 audit if useful. The all-z C/t and
> C/t² conjectures should be withdrawn or reformulated as averaged/source-relative statements.

**P0.**

1. *(87.3–4) at the real terminal posterior.* Confirmed by exact enumeration of a Q8-valued Wilson pair on a triangle with `phi = exp(0.7 t)(1 + 0.5 t^2)`, `t` the real part of the plaquette.
   - The posterior at `z = 0` with all precisions `beta` is `phi(X) phi(Y)` to 4e-20.
   - `Cov(S_e) = I_4/2`, off-diagonal blocks vanish, `Var(|S_e|^2/2) = 1/4`, `T_ee = I_4/4` (H6a–H6c).
   - At `|z| ~ 0.1`, `beta ||Cov(S_e | z)||` is 2.00 and 6.01 for `beta = 4, 12` (H6d).
   - Extension: for the continuous one-link pair `Cov(S | z = 0, t) = (1 + (I_2/I_1)(beta - t))/2 · I_4 >= I_4/2` for every `t <= beta` (H7).
2. *Two-plane Hardy decomposition, independence of E and F from the integrated edges.* Confirmed (H10a, H10c). With Lemma HM no edge selection is needed.
3. *Gaussian conjugation.* Confirmed to 4e-15 for polynomials and shifted anisotropic Gaussians (H13a). (88.3) holds by exact quadrature for arbitrary means (H13b), and its constant one is sharp (H13c).
4. *Row and column incidence 24.* Confirmed on four tori, with `M_ll = 2` (H12).
5. *Rate-weighted Ward relation.* Confirmed on the 4^3 torus for a gauge-invariant function with a non-local Hessian and independent `v_e` (H8b, H8c; far block of relative size 7e-3). (88.1) confirmed with the directly computed `||T' Pi||^2` (H9b).
6. *Precision identities, logistic flux, (88.8)–(88.10), `l = e`, acceleration.* Re-derived and confirmed.
   - The generator equations `d_(tau_e) h + c_e.s_e + (1/2) tr T_ee = 0` and `d_(tau_e) c_l + T_le s_e + (1/2) Lap_e c_l + C_le c_e = 0` hold pointwise for quaternionic marks, `l = e` and `l != e` (H17). With Itô they give (88.5).
   - Finite differences of exact expectations: all nine pairs `(l, e)` on the Z_2 triangle pair (H15), and `l = e` on the continuous SU(2) pair (H16a).
   - Clock: H18–H20. The acceleration term reaches `0.92 bar R/beta` and the identity fails without it (H19b).
7. *Try to break them on an exact non-product posterior.* Not broken. Models:
   - Z_2 triangle pair, weight `exp(0.6 X_1X_2X_3 + 0.3 X_1 - 0.2 X_2)`, precisions (0.35, 0.5, 0.6);
   - Q8 two-link pair, 4096 hidden states, precisions (0.4, 0.9) and (1.3, 0.2);
   - Z_2 two-link clock at `beta = 1` (largest (88.8) ratio 0.11);
   - 23 Z_2 one-link pairs, `beta` from 1/4 to 64 (0.32);
   - the continuous SU(2) pair at `beta = 1, 4, 16` (0.17).
8. *Scope of Proposition D.* Kept. The packet's description agrees with `AUDIT-COL63-64.md` (`beta = 0`, `t > 0`, outside the physical window).
9. *Withdraw or reformulate the all-z conjectures.* Withdrawn in the erratum of `AUDIT-COL81-86.md` section 9.
   - The averaged first-order statement is a theorem: Lemma E, `E tr Cov(S_e | Z) <= 4/tau_e`.
   - For the operator norm the continuous one-link pair gives `t E||Cov|| <= 0.992` at `beta = 4, 16, 64` (H7b).
   - An averaged fourth-order (`chi_4`) statement was not examined: `OPEN`.
10. *"This pays an integrated vertical label-error term, not all of `J_rand`."* Agreed; see Remarks P and N.

11. *"Complete pending COL-81–86 audit if useful."* Done: `AUDIT-COL81-86.md` (commit `cd1d4fa` of this
    branch).

**P1.** No proof is offered for the signed propagation with its kernel or for the horizontal and far blocks; both are `OPEN`. Four facts for the plan:
- `J_rand = J_sync` exactly, so the target is the same number in every clock.
- In invariant units the paid forcing is of order `beta C_*`, with 1568 in place of 69120.
- Conjecture AD would remove the factor `beta`; Lemma E is the averaged input it needs, and the decoupling of `c` from `C` is the missing step.
- (89.1)–(89.4) are valid, but the constants of `AUDIT-COL81-86.md` section 5 (8 or 4 colours, free `eps`) dominate them. The guard (89.5)–(89.6) should stay demoted.

**P2 (Codex).** Worth doing independently:
- a continuous SU(2) Wilson pair on at least one plaquette with per-link precisions, to test (88.5), (88.8) and Conjecture AD for `l != e` at the level of expectations;
- a formal check of Lemma K′.

The source-relative reformulation asked for in item 9 is Lemma J1 (section 3.3): the rate of the
synchronous clock is `E|Cov(U, S | Z_t)|^2 / E Var(U | Z_t)`. Section 5.6 orders the statements between
the false all-`z` bound and what is proved.

### 6.2 COL-90–92

> Fable independent audit: actual kernel normalization in (90.1), symmetry of electric bad-event source
> identity, cross-time price, exact row transports and guard count; especially the conditional product
> support with rounded observed variables replaced ONLY in the reference ACTION, representatives of
> retained cap-cell intersections, actual exterior mixture and time reflection. Check LC / variable mask
> and B choice. Verify low-retention pruning, longer lag S=s+2ell, and full-versus-pruned relative return
> distinction. Produce an explicit failure if any. Preserve F6 shadows.

1. **Kernel normalisation in (90.1).** Correct. `a_beta` is the Haar integral of `exp(beta(q_0 - 1))`, `K` is
   symmetric Markov, and the Perron bound holds with this normalisation (c3, K3).
2. **Symmetry of the electric source identity.** Correct. The event is symmetric and the stationary pair
   is exchangeable, so `E[|w(X)|^2 1_E] = E[|w(Y)|^2 1_E]`; nothing else is used. `T_E` is indeed not
   positive semidefinite, and the argument does not need it to be (K4, K5).
3. **Cross-time price.** (90.2) is correct for magnetic and electric densities at every integer `t` (K6).
4. **Row transports and guard count.** (91.1)–(91.3) hold for every configuration: 408 adversarial and
   random configurations use at most 0.67 of the count bound, and all inequalities hold on the 56
   equilibrium outputs. Constants in c4.
5. **Product support, representatives in the action only.** Correct. The fibre of a label is the product
   set because frames and mask are functions of recorded cells and of the cap bits; a rule that reads
   actual defects breaks it (K12, K13).
6. **Representatives of retained cap–cell intersections.** Correct; they exist for labels of positive
   probability, lie in the caps, and make every reference neighbour of a free variable compatible.
7. **Exterior mixture.** Correct, and it is the step that needs the endpoint cells: without them the
   reference law would depend on the exterior and the variance between exteriors would be unpaid. Those
   same cells give the baseline of finding 4.
8. **Time reflection.** Correct; schedule, frames and mask are reflection symmetric.
9. **LC, variable masks, choice of `B`.** Correct (K16, K18, K19). `B = 2` is allowed by 91c but makes
   (91.3)–(91.4) empty; the bounds first bind at `B = 3`.
10. **Low-retention pruning.** (92.1)–(92.3) are correct (K21, K22).
11. **Longer lag `S = s + 2 ell`.** Correct; both scalar inequalities hold on `[0, 1]`.
12. **Full versus pruned return.** The distinction is right: (92.5)–(92.6) have no additive term for the
    full `Q`, the pruned one carries `epsilon`. Both are dominated by Corollary S′.
13. **An explicit failure.** None in a displayed statement. Explicit failures: the remark of c1; the
    reading of (92.4) as a reduction (finding 5 of section 4.1); "weighted retained fraction vanishes" at accessible
    coupling: at `beta <= 10` the expected retained fraction is at least `1 - 5.3e-11`, and it was 1 in
    every sample up to `beta = 10^3` (findings 2 and 3).
14. **F6 shadows.** Preserved (finding 8).

The sentence addressed to GPT/Chat, "Full Q has C_beta->1 and relative Schur cost (92.5), so a real
compressed loss >=c as is sufficient with almost no multiplicative return penalty", is true and equally
true of `c(X_0)` with `C' - 1 = O(D^2)`. In both cases the retained space is the range of `Q*`, of dimension
up to the number of labels, and the retained inequality `I - K >= [(1 - zeta)/(1 - delta/zeta)] I` is the
gap inequality on that space; no compression has taken place. The packet says so itself ("The full
retained space has not been made macroscopically small").

### 6.3 COL-93–95

> P0 independent Fable: verify the odd-lag extension of the full COL-91 observation, central conditional
> iid arms, exact endpoints, finite gauge-averaged label image, (93.4–6) constant and unknown physical
> regularizer. Check logit-Beta(2,2) initial convergence, signed integration diagonal/acceleration,
> finite matrix multiplier comparison and error damping. Try to falsify the whole-source comparison and
> original locality exclusion. Audit actual compact SU(2) countermodel, normalized electric
> eigenfunction and its center-even source. Distinguish it from ordinary local Wilson DLR.

1. *Odd-lag extension of the full COL-91 observation.* Correct: the proof of 91c needs only
   `s >= 4Bk`, so `s = 4Bk + 1`, `T = s + 1` is admissible. But the loss bound that 93b takes from it is
   the one-slice bound of Lemma S′ at lag 2 (section 4.5), which holds for every lag and every mesh; the
   odd-lag bookkeeping is not needed for it.
2. *Central conditional iid arms, exact endpoints.* Confirmed by brute force over
   `(X_-r, X_0, X_1, X_(r+1))` on finite chains with marks (M1): (93.1) to `4e-16`; (93.2) to `8e-7` as
   `tau -> 0` and `5e-15` at `tau = beta`; at `tau = beta` the central pair is iid given the marks,
   because `|x + y|^2 = 2 + 2 x.y` cancels the coupling. (93.3) and `J_s - J_1 = -log s + o(1)` (M2).
3. *Finite gauge-averaged label image.* It enters 93b only through `||U_E||^2 <= C_beta d_s`. By section 4
   the label part may be taken to be the source rounded to the cells of the endpoint slices, so the
   image is an `eta`-net of all sources, of dimension up to `M^(2N)` (section 3.2).
4. *(93.4)–(93.6), constant and unknown physical regulariser.* Correct (M3). (93.5) holds for any label
   part, also for `U_L = 0`: `C_beta d_s <= V_reg(beta) <= (1 + 3 C_beta) d_s`. (93.6) has the one-line
   content `d_s >= V_L(beta)/(1 + 2 C_beta)`. The packet's caution about the regulariser is right.
5. *Logit-Beta(2,2) initial convergence.* Correct, with the end values of Lemma J3:
   `G(-inf) = 2 sum_l |Cov(U, S_l)|^2/Var U`, zero for gauge-invariant sources when every link has an end
   vertex meeting another link, and `G(+inf) = 2 G_sync(beta)`. The convergence at the left end is slow,
   like `k log(1/k)` with `k = e^(u/beta)`, because `E e^(2Y)` diverges logarithmically for Beta(2,2)
   (`3.5816` at `u = -9 beta` against the limit `3.6450` in the one-link test of L3).
6. *Signed integration, diagonal and acceleration.* (94.3)–(94.4) confirmed (L3): the identity
   `R' = E[sum_l v_l R_l sum_e a_e]`, its split by the mask, the by-parts form with the diagonal blocks
   and `A_U`, and the prices `|N_U| <= (2 D0/beta) R`, `|A_U| <= R/beta`. The residual of (94.4) is
   `4.5e-6` with 20 clock nodes and `1e-7` with 28.
7. *Finite matrix multiplier comparison and error damping.* The implications (94.7) ⇒ (94.8) ⇒
   `G <= A` ⇒ (94.9), and (94.10), are correct (L5). The comparison is an equivalence: (94.7) is
   feasible as soon as `A` exceeds `A_* = sup_u lambda_max(R(u), b(u) V(u))`, and feasibility implies
   `A >= A_*`, so the pencil test is the computation of the largest rate over the span and the clock,
   and `F` does not decide feasibility (section 3.7, test L8). With a `u`-independent `A` the
   certificate has the wrong shape: in the solvable model the smallest admissible `A` gives
   `A beta/J_s` between `1.9` and `17`, growing like `(beta/N)/log(beta/N)` (sections 3.5–3.7). Section
   3.7 gives the certificate for a barrier `A(u)`, whose best budget is
   `int b(u) lambda_max(R(u), b(u) V(u)) du`.
8. *Try to falsify the whole-source comparison.* Not falsified: (93.4)–(93.6) hold in every case of M3.
   What can be held against it is item 4: it is true for every label part.
9. *Original locality exclusion.* (95.2) confirmed, with the control that it fails when the multiplier
   couples the two changed coordinates (N4); (95.3)–(95.4) and `1 - k >= e^-1/(4 sqrt(pi) beta)`
   confirmed (N1, N5). Its reach is limited: Ising rows below the critical temperature satisfy (95.2)
   exactly and have gaps `1.4e-2`, `1.7e-3`, `2.4e-4`, `3.5e-5` for `n = 4, 6, 8, 10` (N7).
10. *Compact `SU(2)` countermodel, normalised electric eigenfunction, centre-even source.* Confirmed:
    `K chi = k^4 chi` for `chi = Re U_p` (N2, Monte Carlo over the four links: `0.02158 +- 0.00079`
    against `0.02011`); for `n = 2` plaquettes, by quadrature on class angles, the overlaps `1 +- B`, the
    normalisation, `E u = 0`, `m = (1 - q^2)/(1 + q^2)` and (95.1) to `4e-14` (N3); the quasi-fixed-point
    identity of 95c (N6). `chi` is gauge invariant, and centre even because a centre twist changes the
    sign of two links of a plaquette or of none.
11. *Distinguish it from ordinary local Wilson DLR.* The countermodel has the electric kernel of Wilson
    and a non-local magnetic multiplier; (95.2) is the property that the Wilson multiplier has and the
    mixture lacks, by at least `(eps^2/2)(1 - k^8)` in the logarithm of the cross ratio. The distinction
    is right. It does not make (95.2) a gap mechanism: N7 is a model with a local action, the identity
    (95.2) and exponentially soft modes (section 3.8).

### 6.4 COL-96–98

> P0 independent Fable audit: COL96 median supports, smoothing and modified Perron vacuum
> normalization; COL97 actual endpoint tilt identity, TV constants, use of *full* label loss and time
> placement. Try original Wilson counterexample to proposed uniform boundary TV criterion or identify
> missing quantifiers.

1. *COL-96 median supports.* Correct (P1): `f >= 0`, `||f|| = 1`, `E f <= 1/sqrt 2` (largest value found
   `0.690` over 599 sources), `d_k(f) <= 2 d_k(w) <= 2k d`.
2. *Smoothing.* Correct: at fixed cutoff the kernel of `P` is strictly positive and continuous on a
   compact space, so `h` is strictly positive, bounded and continuous.
3. *Modified Perron vacuum normalisation.* Correct (P3): `lambda phi_h = M_h^2 K phi_h`, `lambda` is the
   top eigenvalue of `M_h K M_h`, the ground state is `phi_h/M_h` and the vacuum is
   `h Ph pi/<h, Ph>`. "Tends to zero with `||h - Ph||`" can be replaced by
   `TV(vacuum, h^2 pi) <= ||h - Ph||`.
4. *COL-97 endpoint tilt identity.* Correct (W0, brute force over all paths): `c = <f, P^(2m) f>` and the
   interior law of `nu_bd` is the original conditional law. Lemma W(i) adds the density on any window:
   `u(X_t1) v(X_t2)/c`.
5. *TV constants.* (97.1) and (97.2) are correct (W1, W2). The conclusion `d_1(w) > 1/(1024 m)` improves
   to `17/(196 m)` (Theorem W(b)).
6. *Use of the full label loss.* Not needed. For the lower bound, one slice and Cauchy–Schwarz suffice
   (Lemma W(iii)). For the criterion itself, an observation that records the cells of both end slices
   of the window has `TV = TV^W` up to `(e^(2D) - 1)/2` (Lemma W(ii)), whatever else it records.
7. *Time placement.* The window is `[-1, s + 1]` inside `(-m, m)`, so the buffers are `m - 1` and
   `m - s - 1`; only the buffers enter, not the position of the source inside the window.
8. *Wilson counterexample, or missing quantifiers.* Two quantifiers (sections 2.4, 2.5). (i) With
   `m >= s + 2` read literally the hypothesis is false in the exactly solvable two-dimensional Wilson
   model at weak coupling, although that model has a gap: `TV = 0.38`, `0.49` at `beta = 40`, `160`
   (`N = 4`), and the witness needs `1.2` to `1.7` correlation times of buffer. P1 already asks for a
   physical buffer. (ii) On `4^3` (`beta = 2.5`, `2.8`) and `6^3` (`beta = 2.8`) four-dimensional boxes the
   centre-odd witness gives `TV >= 0.245(21)`, `0.332(20)`, `0.321(20)` at a buffer of eight lattice
   steps, and nothing on `8^3` at `beta = 2.3`: the volumes must be bounded below in physical units, or
   `f` restricted to centre-even functions, or the buffer taken beyond the sector lifetime. Neither is a
   counterexample in the regime the packet intends. There Theorem W says what the criterion is: it
   holds if `gamma b >= 2.268` and implies `gamma m >= 0.0953`.

On P1 ("prove TV<=1/8 at a common finite physical buffer"): by Theorem W this is a lower bound for the
gap in physical units, in total-variation form. The form in which it can be measured is the last line
of the table in section 2.4: no balanced gauge-invariant event may be predictable with probability
above `5/8` from its occurrence at both ends of the slab. On P2: arXiv:2612.00849 was not read
(section 9).

## 7. Corrections and sharpenings of earlier statements of this packet

1. **`2.6` correlation times.** `AUDIT-COL81-86.md` (verdict and section 9, pointer to (97.2)) says that
   the criterion of COL-97 holds when the buffer exceeds `2.6` correlation times. That is true. The same
   argument with `E f ||g|| <= 1/2`, instead of a separate bound for each factor, gives `eps + 2 eps^2`
   in place of `sqrt 2 eps + 2 eps^2`, hence `2.268` (Theorem W(a)).
2. **`0.69` of a correlation time.** The same passage says that the criterion fails in two-well models
   when the buffer is below `0.69` of a correlation time. True, but not sharp: it used `x^b >= 1/2` as a
   sufficient condition for `TV >= 1/8`. For the symmetric two-state chain and a long slab the exact
   condition is `x^b >= 1/4`: the criterion fails below `log 4 = 1.386` correlation times. The remark
   that with buffer one the hypothesis fails "as soon as the correlation length exceeds `1.5` lattice
   steps" becomes `0.72` lattice steps.
3. **`0.47` for a Gaussian-like slow mode.** `ROUND-REVIEW.md` (third addendum) gave this as an estimate,
   marked as not tested. It was wrong by a factor two: the computed value is `0.9605` (test W9).
4. **The averaged covariance bound.** `AUDIT-COL81-86.md` section 9 listed
   `E ||Cov(S | Z_t)|| <= C/t` as `OPEN`. Lemma E settles two readings of it:
   `||E Cov(S | Z_t)||_op <= 1/t` for the full covariance (every fixed direction, also collective ones),
   and `E ||Cov(S_e | Z)||_op <= 4/tau_e` for one link block. The reading with the operator norm of the
   full matrix inside the expectation, and the source-weighted form (b) of section 5.6, which is the
   one the clock needs, remain `OPEN`.
5. **The two pointers of `AUDIT-COL81-86.md` section 9** were first readings, marked as not audited. Both
   are confirmed and superseded here: the pointer to (91.5) by Corollary S′ (section 4.5), the pointer
   to (97.2) by Lemma W and Theorem W (sections 2.2, 2.3).

Notes pointing to this section were added to `AUDIT-COL81-86.md` (verdict item 9, the end of section 9
and section 12) and to `ROUND-REVIEW.md` (third addendum); the original sentences were left in place.

## 8. Replay and falsification record

**Packet checkers.** Run with node v24 on copies of the packet files, in a directory of their own;
the outputs are byte-identical to the results stored in the packets.

| Packet | Checkers | Assertions |
|---|---|---|
| COL-87–89 | `check.mjs` | 5,163 |
| COL-90–92 | `check.mjs`, `check-schur.mjs` | 9,744 and 528 |
| COL-93–95 | `check.mjs`, `check-soft.mjs` | 22,277 and 410 |
| COL-96–98 | `check.mjs` | 2,546 |

As the packets say, these are finite algebraic controls. They are not used as evidence below.

**Scripts of this audit**, in `col87_98_audit/`; each is run as `python -B <script>` (numpy, scipy),
prints one line per check and writes a JSON file next to itself; the logs are stored.

| Script | Subject | Written by | Checks | Failed | Run time |
|---|---|---|---|---|---|
| `check_col87_89.py` | COL-87–89, tests H1–H27 | sub-session; run again by the main session | 69 | 0 | 26 s |
| `check_col90_92.py` | COL-90–92, tests K1–K32 | sub-session; run again by the main session | 32 | 0 | 27 s |
| `check_col93_95.py` | COL-93–95, tests M, L, Q, C, N | main session | 42 | 0 | 256 s |
| `check_col96_98.py` | COL-96–98, tests P, W, Z, T | main session | 39 | 0 | 32 s |
| `wilson_box.py` | four-dimensional boxes, tests B0–B2 | main session | 4 | 0 | 276 s |
| `recheck_forks.py` | second reading of the sub-sessions' lemmas, tests X1–X7 | main session | 7 | 0 | 5 s |

193 checks in all. `qlib.py` is an unchanged copy of the helper file of `col81_86_audit/`. No script
shares code with a packet.

**What was found false.**

1. The remark after (91.4) that the conditional cap argument "cannot apply to centers depending on the
   actual anchor labels" (section 4.3, c1).
2. The hypothesis of COL-97 with `m >= s + 2` read literally: false in the two-dimensional Wilson model
   at weak coupling (section 2.4).
3. The same hypothesis for "all required volumes" without a lower bound on the physical volume:
   contradicted by the centre-odd witness on small four-dimensional boxes (section 2.5; orientation
   data, three standard errors at every tested buffer).
4. Of this packet's own earlier statements: the estimate `0.47` (section 7, item 3).
5. Of this audit's own drafts: a first formulation of the shape statement of section 3.5 ("`sup G`
   exceeds `J_s/beta` by a factor above five in every case") was false, the factor is `1.9` in two of
   the five cases; and a first formulation of test B1 ("`TV >= 1/4` at every buffer") was false at the
   buffer of eight steps on `4^3`, `beta = 2.5` (`0.245(21)`). Both were replaced by the statements now
   tested. A sentence of section 3.7 ("in the solvable model `A = G` itself is admissible") ignored
   the slack of the local price: the barrier has to lie strictly above `G`. It was found when the
   method cards were written and is replaced by the statement tested in L8.

**What was attacked and held.** Every display of the four packets (item tables 2.1, 3.1, 4.2, 5.2);
in particular (97.1)–(97.2) by brute force over all paths and 3,600 coarse observations; (93.1)–(93.6)
on finite chains with marks; (94.1)–(94.6) on exact posteriors with scalar, `2 x 2` and mixed blocks;
(88.5)–(88.8) on non-product `Z_2`, `Q8` and continuous one-link posteriors; (91.1)–(91.3) on 408
adversarial configurations; (95.2) with a control that breaks it.

**Readings.**

| Material | Two readings | One reading |
|---|---|---|
| COL-87–89, displays | main session by hand; sub-session by hand and H1–H27 | |
| Lemma K′, Lemma HM, Proposition V, Lemma E | sub-session (proofs, H2e, H10–H12, H7c, H27); main session (proofs re-derived, X1–X4) | Conjecture AD (evidence), remarks (w3)–(w7), Remarks N and Z: sub-session |
| COL-90–92, displays | (91.5) and what is built on it: both | the other displays (item table 4.2): sub-session |
| Lemma G, Lemma S′_k, Corollary S′, bounds on `a_beta`, cap closed form, thresholds c7 | sub-session (proofs, K25–K32); main session (proofs re-derived, X5–X7) | constants c3–c6, the heat-bath table of c1: sub-session |
| COL-93–95 and COL-96–98, displays | | main session |
| Lemma W, Theorem W, Lemmas J1–J3, Proposition J4, the equivalence of (94.7) with its conclusion, the tables of sections 2 and 3 | | main session (proofs; tests W, Z, B, L, C) |

So the new statements of sections 2 and 3 have been read by their author only; the counter-audit
requested in `CODEX-HANDOFF.md` starts there.

**Failures of the audit's own scripts on the way.** None is a finding against a packet.

* `check_col96_98.py`: P1, one heavy-tailed random source was not normalised to working precision and
  produced `E f = 9`; sources are now required to have unit norm to `1e-9` (599 of 600 remain). W9,
  the Gaussian chain was first discretised too coarsely (errors `3.6e-2`, then `1.1e-3`, now `4.5e-5`).
  W6b with cells, the first family of chains had `D` too large for the hypothesis and exercised no
  case; replaced by split chains (132 cases). W3 was first stated with a weaker constant and was
  sharpened to `(e^(2D) - 1)/2`.
* `check_col93_95.py`: L1 and L2, finite-difference steps and the quadrature of the marks were too
  coarse (errors up to `3.6e-2`; a halving test Q0 was added). L3, the score identity and (94.4) were
  limited by the outer quadrature over the clock offsets (residual `1.3e-2` with the first grid,
  `4.5e-6` with 20 nodes, `1e-7` with 28); the left end value was first evaluated at `u = -9 beta`, where
  the approach like `k log(1/k)` leaves `1.7%`; the check "`R_e(0) = 0`" was evaluated at
  `tau = 1e-5`, where `R_e` is of order `tau`, and is now stated as such. C2, the clock range was too
  short for large `beta` (it now starts at `-(13 + log beta) beta`), and the shape statement was
  reformulated (see above). L8, the first version of the comparison used multipliers so large that
  `G - A` was contracted to the level of the solver's tolerance and then amplified with the wrong
  sign, a false violation; the multipliers are moderate now and the smallest `A - G` is reported.
* `wilson_box.py`: B1 reformulated (see above).
* `recheck_forks.py`: X1, the first version computed `n.M n` as `tr W - n.W n` and inverted a nearly
  singular matrix, which gave a false violation `2e-6` on nearly parallel axes; the cross-product form
  is used now. X7, a `min` in place of a `max` in the selection of `B`.
* `check_col87_89.py` (reported by the sub-session): tolerances below rounding on nearly parallel
  frames and on an enumeration at `beta = 12` (H2c, H2d, H6b); a difference step too large in H15b; the
  trapezoid rule in the logistic offset with spacing one has error `2e-7`, which gave a false failure
  of H19a at early clock times (spacing `1/2` now); `J_rand` integrated over `|u| <= 12 beta` missed
  `2e-4` (range `22 beta` now); the control of H25 first used couplings at which it did not
  discriminate; H5b rests on 21 events at its smallest threshold (ratio `1.05` with a relative standard
  error of `22%`), so H5e, an estimator without rare events, was added; a note that the coefficient of
  (88.8) "stays of order one" for `Z_2` pairs came from `beta <= 4` only, and at `beta = 8` to `64` it
  decays like `1/beta` (H19g); outside the harness, a first guess `1/16` for the harmonic constant was
  false (`1/4`), and an attempt to prove the constant 2 for the longest axis failed (3 is sharp there).
  After its first run the harness was extended from 66 to 69 checks (H5e, H7c, H19g).
* `check_col90_92.py` (reported by the sub-session): a wrong first cap sampler, and a false violation
  `1.2e-7` near `beta = 10^8` from cancellation (K3); an absolute threshold that missed the negative
  eigenvalue of a kernel of norm `1e-13` (K4); a first selection of configurations that contained no
  retained non-anchor (K12); a 61-site chain compared with the infinite-chain value (K19); a tolerance
  below the quadrature noise (K27); a Gram matrix formed by dividing by a Perron vector with entries
  near `6e-17`, which gave a false violation `-2.2e-9` (K25; now formed without division); a first
  version of K30/K32 that compared a measured frequency with the ceiling using a tolerance larger than
  the ceiling, although one slot in 4,320 was cap-positive at `beta = 4` (expected count `0.085`),
  replaced by per-slot conditional probabilities; sharpened coefficients first taken as maxima over
  `B < 200`, below the supremum (K11), and a threshold first computed from a rounded bound (K28);
  sections sharing one random stream, so that a partial run did not reproduce the full one.

## 9. Not done, and what would change the conclusions

**Not done.**

* arXiv:2612.00849, cited by COL-98, is later than the training data of this model and was not read;
  nothing in this audit depends on it (`[N]`).
* No posterior-clock measurement in four dimensions. The protocol is in section 3.7: the jump index
  `T_w = 2 beta R(beta)/d(w)` and the ratio `V(beta/2)/V(beta)` for plaquette and smeared sources at
  several `beta`. It was not run because the asymptotic regime of the conjecture is out of reach of
  the lattices available here, and a run at `beta` near `2.5` would not decide it.
* The four-dimensional data of section 2.5 are short runs on `L^3 x 40` lattices with a periodic time
  direction; orientation only, no autocorrelation analysis beyond a jackknife over ten blocks.
* The one-link inequality `t mu'(t) + mu(t) <= (1 + k)/2` of Proposition J4(iv) is verified
  numerically, not proved; parts (ii) and (iii) are leading-order statements.
* The `CONJECTURE` of section 3.7 and Conjecture AD of section 5.5 are `OPEN`; the evidence for the
  second is from one-link models only.
* COL-90–92: the centre symmetrisation of 92a (`[N]`); the root proof of PR #1 as a text (its bound on
  the Perron eigenvalue was re-derived by another route); (85.1) and LC were taken from
  `AUDIT-COL81-86.md` and re-tested, not re-derived; the conditional statement of 91c was not simulated
  on continuous `SU(2)` variables (the exhaustive test is a `Z_8` analogue, LC is tested on Gaussian
  chains, convexity by numerical Hessians); the heat bath is `6^3 x 12` with four configurations per
  coupling and a cold start, and only the aligned anchor division was simulated.
* COL-87–89: the label-loss inequality with the constant `C_*` was audited in `AUDIT-LABEL-LOSS.md`;
  its application to the residual of `W_+` was not re-derived, and without it (88.10) is void while
  (88.9) is unaffected. "By cutoff approximation and Fatou to `H^1`", the exchange of derivatives and
  expectations at finite cutoff, and the almost sure invertibility of `F_(z')` were checked by hand
  only. The cap bound of COL-78 and the constructions of COL-84–86 used by COL-89 were read, not
  audited again. No continuous `SU(2)` pair with two or more links was simulated: (88.9) was tested
  through its pieces, not end to end; at the level of expectations (88.5) with `l != e` is tested
  exactly for `Z_2` marks only, and for quaternionic marks it rests on the pointwise generator
  equations (H17) and Itô's formula.
* The method cards M130–M151, the `SOURCE-SCREEN` files and the `README.md`/`ROUND-REVIEW.md` of the
  four packets were read for consistency with `MATH.md`, not checked line by line.
* No Lean formalisation. Lemma K′, Lemma HM and Lemma W are short and self-contained and would be the
  first candidates.

**What would change the conclusions.**

* Section 2 (the criterion of COL-97 is the gap at the scale of the buffer): an error in Lemma W(i),
  which is the Markov property, or in the Cauchy–Schwarz step of Theorem W(b). The constants `2.268`
  and `0.0953` are not claimed to be sharp; the examples of 2.4 put the truth for natural witnesses
  between `0.96` and `1.7`.
* Section 2.5 (small volumes): longer runs could move the numbers, not the sign. The statement would
  fail only if the centre sector did not persist in boxes below the confinement length.
* Section 3.7 (shape of the barrier): a four-dimensional soft source with `T_w` of order `beta`, that
  is a jump-like seam. Then a constant barrier is the right shape and the proposal of 3.7 is moot.
* Section 4 (COL-91–92 against the one-slice baseline): an observation that does not contain the cells
  of a slice within `s'/2` of the source (Remark R1), or a bound on the retained rank or on the label
  count below `M^N`. An error in Lemma S′ would restore (91.5) as a statement with content; its proof is
  six lines and it is tested exactly on `SU(2)`-valued finite models (K25) and on random chains (X6).
  For the cap ceiling: a cap radius of several standard deviations `(6 beta)^(-1/2)` of a link at the
  coupling of interest; the radius is fixed by the convexity constants, and a fivefold larger one does
  not help at `beta <= 10` (K27).
* Section 5 (COL-88): a failure of (88.5) at the level of expectations for quaternionic marks, or of
  the boundedness of `R_l` up to the ends of `(0, beta)`, would change the verdict on 88c. A gap in
  Lemma K′ or Lemma HM would restore the packet's constants, not invalidate its statements.
