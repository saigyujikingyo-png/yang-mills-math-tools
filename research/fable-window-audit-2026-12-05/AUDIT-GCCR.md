# AUDIT-GCCR — cold audit of COL-66–80 and of the PR #1 response

Independent Claude Fable 5.2 session, 2026-12-05 UTC. This is the Fable reply requested in PR #1 comment
7438975213 and in the `CODEX-FABLE-HANDOFF.md` files of the five GCCR packets.

Inputs (read-only, none modified): chat branch `research/chat-erasure-curvature-2026-12-04` at `e69aa29`
(packets `coercivity-renormalization-1205` `59fbc61`, `gccr-weighted-column-elimination-1205` `51ed518`,
`gccr-sparse-separator-hybrid-1205` `feac18d`, `gccr-thick-ribbon-loop-killing-1205` `abba5e4`,
`gccr-source-weighted-weak-field-1205` `e69aa29`); PR #1 branch `research/chat-dynamics-review-2026-12-03` at
`128b02f` (`gccr-response-2026-12-05/`).

**No mass gap is claimed, and none of the audited packets claims one.** Everything below is about finite
or conditional statements; the retained Schur positivity `S(zeta_s) >= 0` uniformly in the volume is `OPEN`.

## 1. Verdict

1. **No error was found in any displayed inequality of COL-66–80** or in the audited parts of the PR #1
   response. Each was re-derived from its statement; most were then attacked numerically on exact finite
   models (`gccr_audit/check_gccr.py`, 40 checks, 0 failed). The six `check.mjs`/`check-response.mjs` scripts
   of the five packets were replayed and reproduce their stored outputs byte for byte (section 5).
2. **Three constants are far from sharp, and the sharp values change what the estimates mean** (section 3):
   (69.1) holds with `rho` instead of `2 rho`; the `e^(2 beta)` time-separation contracts of COL-70/72/74 come
   from a worst-case bound, the actual link memory being `2 beta/3` lattice steps; the ribbon statements
   (74.1), (76.4), (77.3) are true with a rate near `2 - sqrt(3) = 0.268` per lattice step, against the proved
   `tanh(beta)` and `sqrt(1 - 1/5000)`.
3. **Every inequality audited is ultraviolet and group-blind**: it holds verbatim, with the same proof, for
   compact `U(1)`, where the four-dimensional weak-coupling theory has no mass gap. Hence none of them, and
   no combination of them, can imply the retained positivity; the non-Abelian input has to enter in the step
   that is still open (section 4.1). This is a statement about where the proof must still be found, not a
   defect of the packets, which say the same about themselves.
4. **Requested test of the split map of COL-76** ("whether any hidden conditioning spoils the split map"):
   none found. The comparison is configuration-by-configuration with all other vertices fixed, so it holds
   conditionally on every matching of the other vertices, which is stronger than what the exploration
   needs. Verified by brute force over all partial matchings of six small multigraphs (section 5, T12e).

## 2. Item table

Legend: `[H]` re-derived by hand from the statement; `[H+]` re-derived and attacked numerically in
`check_gccr.py` (test id in brackets); `[R]` read line by line, relied on the packet's own checker for the
finite combinatorics; `[N]` not audited.

| Item | Statement (abridged) | Status | Remark |
|---|---|---|---|
| COL-66 channel lemma | maximal correlation `<= tanh(Delta/4)`, `Delta` the log cross-ratio diameter | `[H+]` T1a,b | sharp (two-point kernel) |
| (66.2) | `\|\|P O\|\| <= theta` | `[H+]` T2a | |
| (66.1) | `O <= (1-theta^2)^-1 (I-P^2) <= C_delta (I-P)` | `[H+]` T2b, T10e | `C_delta = 2.5430806348`, `theta = 0.4621171573` at `beta delta = 1` |
| COL-66 oscillator inequality | reduced model | `[H]` | correct; reduced model only, as stated there |
| (67.2) | `P <= zeta` iff `S(zeta) >= 0` | `[H+]` T3a | 600 random instances, no disagreement |
| (67.3) | `0 <= S_N - S(zeta) <= (theta/zeta)^N/(zeta-theta) B_2` | `[H+]` T3b,c | |
| COL-68 | return-kernel bookkeeping | `[H]` | hand only |
| (69.1) | `\|\|h_i Q_j f\|\| <= \|\|h_i f\|\| + 2 rho \|\|h_j f\|\|` | `[H+]` T5 | true with `rho`, sharp (Lemma A) |
| (69.2) | centered spectrum of `Qcal*Qcal <= \|\|W\|\|^2/(gamma+\|\|W\|\|^2)` | `[H+]` T6 | holds with `W_ij = rho_ij` |
| COL-70 | mesh, Chebyshev and `R_min` arithmetic | `[H+]` T10b–d | rests on the COL-60 interval comparison `[N]`; `\|\|W\|\| <= 2 + 28 beta eta sqrt(R) + 7 beta eta^2` is about `2.03` at the stated mesh, not `4`, so `64/65` can be read as about `0.943` |
| (71.1)–(71.3) | induced action, toron negative control | `[H]` | |
| (72.1)–(72.2) | coupled sparse separators, `\|\|P^s O_p\|\| <= sqrt(7/10)` | `[H+]` T7a–d | uses `P >= 0` and reversal symmetry (factor 2 otherwise) |
| (73.1) | hybrid bound with the cross term kept | `[H+]` T8 | |
| (74.1) | thin ribbon: `0 <= 1 - Z(Omega)/Z(I) <= eps_(beta,L)` | `[H+]` T10f | exact value is `4 r^L`, `r < 0.27` (3.3) |
| (75.1)–(75.3) | partial-matching expansion, exact twisted ratio | `[H+]` T12a,b | vertex integrals checked against the matching sums to `1e-15` |
| (76.1)–(76.2) | pair-splitting ratio, kill probability `p(h,d)`, `1/4897` | `[H+]` T12c–e | split map valid conditionally on all other vertices |
| (76.3)–(76.4) | high-degree sets, winding bound uniform in `beta`, `T` | `[H+]` T12f | section 2d (open-time realization) only `[R]` |
| (77.1)–(77.3) | angle derivatives, charged strip ratio `<= sqrt(1-1/5000)` | `[H+]` T12k | exact one-row value `0.24` (3.3) |
| COL-78 cap bound, (78.1)–(78.2) | weak-field cap probability, connected weak sets | `[H+]` T12f,g | twelve-colour incidence `[R]` (their 13,869 incidence checks replayed) |
| (79.1)–(79.2) | `J* 1_(B_m) J <= 24 delta_m I + 48 (I-P)` | `[H]` | (79.3) only `[R]` |
| (80.1)–(80.3) | good-label absorption, `C_(s,l) = 10/3 + 20 l/(7 s) + 24/l` | `[H+]` T12h | |
| (80.4) | one-sided partition comparison | `[H+]` T12i | tight: equality as `h -> infinity` |
| COL-80 supplement | signed-path counter-configuration | `[R]` | consistent with section 4.3 below |
| PR #1 `nonabelian/PROOF.md` (1), (4)–(9) | `a_beta`, `A_0 = 13.871`, commutator identity, `gap(I-P) <= 960 L^2/beta` | `[H+]` T11 | |
| PR #1 `nonabelian/LATEST.md` (1)–(4) | strip trace identity, Gaussian limit | `[H]` | |
| PR #1 `root/PROOF.md` (2)–(3) | `\|\|P 1_B\|\| <= kappa` | `[H]` | |
| PR #1 `physical/PROOF.md`, `audit/PROOF.md` | | `[N]` | |
| COL-60 | | `[N]` | |
| COL-63/64 | | separate audit | done later the same day: `AUDIT-COL63-64.md` |

## 3. Sharpenings

### 3.1 Lemma A — the sharp constant in (69.1)

Let `Q_i, Q_j` be orthogonal projections with ranges `M_i, M_j`, `C = M_i ∩ M_j`, `h = I - Q`, and let
`rho < 1` be the cosine of the Friedrichs angle, `rho = ||Q_j restricted to M_i ⊖ C||`. Then for every `f`

    ||h_i Q_j f|| <= ||h_i f|| + rho ||h_j f||,

and the constant `rho` cannot be lowered.

*Proof.* Since `rho < 1`, `M_i + M_j` is closed and `f = c + u + v + n` with `c in C`, `u in M_i ⊖ C`,
`v in M_j ⊖ C`, `n` orthogonal to `M_i + M_j`. Then `Q_j f = c + Q_j u + v` and `h_i Q_j f = h_i Q_j u + h_i v`.
First, `h_i f = h_i v + n` with `h_i v in M_i + M_j` orthogonal to `n`, so `||h_i v|| <= ||h_i f||`; in the same
way `||h_j u|| <= ||h_j f||`. Second, with `T = Q_i Q_j Q_i` on `M_i ⊖ C` (self-adjoint, `0 <= T <= rho^2`),

    ||h_i Q_j u||^2 = <u, Q_j u> - <u, Q_j Q_i Q_j u> = <u, T (1-T) u> <= rho^2 <u, (1-T) u> = rho^2 ||h_j u||^2.

Adding the two bounds gives the claim. In the plane with two lines at angle `phi`, `f` a unit vector of `M_i`
gives `||h_i Q_j f|| = cos(phi) sin(phi) = rho ||h_j f||` and `h_i f = 0`. ∎

Consequence: (69.2) holds with `W_ij = rho_ij` (T6a, 250 exact product-space models). In COL-70 the gain is
small, because `||W||` is dominated by the two unit entries: the packet rounds
`||W|| <= 2 + 28 beta eta sqrt(R) + 7 beta eta^2` up to `4`, while at the stated mesh the left side is about `2.03`
(about `2.01` with Lemma A), which gives a centered spectrum bound of about `0.943` instead of `64/65`. This is
slack, not an error, and it does not change the structure of COL-70.

### 3.2 The memory of a link kernel is `2 beta/3`, not `e^(2 beta)`

COL-70 (`R >= R_min`), COL-72 (`k` with `tanh(beta)^k <= ...`) and (74.1) use the Birkhoff–Hopf contraction
`tanh(beta)` of a kernel with log cross-ratio diameter `4 beta`. That bound is correct and, as a statement about
*all* unary weights, optimal: with unary factors supported on an antipodal pair the link kernel attains
`tanh(beta)` exactly (T1d). But it is not what the free kernel does:

* the free link kernel `exp(beta x·y)` on `S^3` has spectral ratio `I_2(beta)/I_1(beta) =
  1 - 3/(2 beta) + 3/(8 beta^2) + O(beta^-3)` (T1c): a memory of `2 beta/3` steps — 1.36 steps at
  `beta = 2.299188` against 49.7 from `tanh`, 5.0 at `beta = 8` against `4.4e6`;
* with aligned unary fields `h beta` per site (the situation of a link between coherent staples) the ratio
  is below `exp(-arccosh(1+h/2))` for all tested couplings: `2 - sqrt(3) = 0.268` for `h = 2`,
  `3 - 2 sqrt(2) = 0.172` for `h = 4`, a memory below one lattice step uniformly in `beta`
  (`calibrate_proposals.py` S3, S4).

So the consequences `R_min(8) = 15398458`, `k(8) = 3079692` and the scale contract of section 4.2 are properties of
the worst label, not of the theory. Because the worst label is attained, the improvement cannot come from a
better general inequality; it has to come from restricting the labels (typical or small-field labels) and
paying for the rest. That is proposal F8 in `PROPOSALS-F6-F9.md`.

### 3.3 True rates in the ribbon statements

For the one-row ribbon the transfer operator can be diagonalised exactly by conjugation angular momentum
(`calibrate_proposals.py`, `sector_spectrum`). With `r` the ratio of the largest charged eigenvalue to the
Perron eigenvalue:

| Statement | proved bound | exact, one row |
|---|---|---|
| (74.1), `beta = 2.299188`, `L = 8 / 16 / 32` | `5.8e3 / 5.0e3 / 3.6e3` | `4.4e-5 / 4.8e-10 / 5.8e-20` (`= 4 r^L`, `r = 0.2399`) |
| (76.4), open row with both endpoint fields, `beta = 2.299188`, `L = 8 / 32` | capped at 1 | `1.6e-6 / 9.8e-26` |
| (77.3), `\|\|A(I - Pi_inv)\|\|/lambda_0` | `sqrt(1 - 1/5000) = 0.99990` | `0.190 / 0.240 / 0.267` at `beta = 1 / 2.299188 / 64` |

(76.4) is below 1 only from `L` about `1.4e5` at `beta = 2.299188` (T12k), and (79.3) needs
`m` of order `20000 beta e^84`, about `1e41` lattice units. These are asymptotic statements, as the packets say.

`CONJECTURE` (not proved here): the sharp uniform constant in (77.3) is `2 - sqrt(3)`. Evidence: the exact
one-row values increase to it; for every `T` the Gaussian limit of the row operator has lowest charged
excitation `exp(-gamma_0)` with `cosh(gamma_0) = 2` by the formula of `nonabelian/LATEST.md` (4) at the
time-zero mode. A proof would need the non-Gaussian corrections for `T > 1`.

The physical reading agrees with COL-77 section 3c: a ribbon in an aligned field forgets a twist within one
lattice step, so the static aligned two-colour holonomy cannot supply a physical-scale toron lifting.

## 4. What the audit says about the route

### 4.1 Group-blindness (the Abelian shadow)

Replace `SU(2)` by `U(1)` (weights `exp(beta cos)`, unit circle instead of `S^3`). Then, with the same proofs:

| Ingredient | `U(1)` version |
|---|---|
| channel lemma, (66.1)–(66.2), (67.2)–(67.3), COL-68 | identical (no group structure used) |
| (69.1)–(69.2), (73.1), (80.1)–(80.3) | identical (Hilbert-space statements) |
| COL-70, COL-72 pins and carriers | identical with cross-ratio `4 beta`; link memory `I_1/I_0 = 1 - 1/(2 beta) - …` (S8) |
| (74.1), COL-75–77 | trivially true: the adjoint action of an Abelian holonomy is the identity, so `Z(Omega) = Z(I)`; the matching expansion itself (`D_j = 2^j j!`) and the field killing carry over to `O(2)` spins |
| COL-78–79 | cap probability `C beta^(1/2) eps` on the circle; (79.2) unchanged |

(Constants change if the Villain weights are used instead of `exp(beta cos)`; the structure does not.)
In four dimensions compact `U(1)` at large `beta` is in the Coulomb phase, without exponential clustering
(Guth 1980 and Fröhlich–Spencer 1982, proved for the Villain form; quoted, not re-derived). A gap of the
transfer operator on the non-vacuum space that were uniform in the spatial size `L` would give exponential
clustering in infinite volume; so at fixed lattice spacing that gap tends to zero as `L` grows (photon
energies `2 pi/L`). Therefore:

* no combination of the audited inequalities implies a lower bound uniform in `L`;
* a proof of the retained positivity must contain a step that is **false for `U(1)`**; at present the group
  enters the GCCR chain only through the scale contract `beta(a) ~ c log(1/a)`;
* at fixed physical volume the test does not discriminate (a free photon in a box of physical size `l` has
  gap `2 pi/l`), so the discriminating regime is `L -> infinity` at fixed `a`.

This is proposed as a standing gate (F6): before a step is counted as progress toward the gap, state which
hypothesis fails for `U(1)`.

### 4.2 The scale contract

Reading `s ~ e^(2 beta)` lattice steps against a fixed physical time `a s -> 0` needs
`beta(a) <= c log(1/a)` with `c < 1/2`. One loop gives `c = 11 N^2/(12 pi^2)`: `0.3715` for `SU(2)`, `0.836` for
`SU(3)` (T10a). So the contract as written is specific to `SU(2)` and has no margin for `SU(3)`. With the
actual memory of section 3.2 the constraint would disappear, which is another reason to replace the
worst-label bound.

### 4.3 Releasing a whole layer gives a three-dimensional `O(4)` model

If the direction-1 and direction-2 links of two adjacent `n_3` layers are frozen, static and flat (pure
gauge), the conditional law of all direction-3 links joining the two layers is exactly the isotropic
nearest-neighbour `O(4)` model at coupling `beta` on (time) x (directions 1, 2): with
`s(n) = g(n)^-1 U_3(n) g'(n)` the plaquette `(3,i)` is `s(n)·s(n+e_i)` and the time bond is `s_t·s_(t+1)`
(`calibrate_proposals.py` O4a). By the Fröhlich–Simon–Spencer infrared bound this model has long-range order
for `beta > 4 x 0.2527 = 1.011`, and the correlation of slice magnetisations at *any* time distance is at least
`0.568 / 0.752 / 0.876` at `beta = 2.299188 / 4 / 8` (`T = L = 32`, O4b).

Scope of this fact:

* the magnetisation is not gauge invariant (the `O(4)` symmetry is the residual layer gauge freedom), so
  this is an obstruction for every estimate proved through **raw-variable** contraction (Birkhoff, Dobrushin,
  channel lemma) on an unpinned released layer: no such estimate can give a pivot below these numbers at any
  time separation;
* for gauge-invariant slice functions the relevant decay is that of invariant observables in an ordered
  `O(4)` phase, which is expected to be polynomial (massless spin waves), not exponential — `CONJECTURE`,
  not proved here;
* with both end slices pinned the spin-wave (Gaussian) correlation of slices `1` and `n-1` is exactly
  `1/(n-1)`, independent of `beta` and of the volume (O4c): pins help polynomially, not exponentially.

The slowly rotating counter-configuration of the COL-80 supplement is the same phenomenon seen from the
matching expansion: the axis of the local field is a Goldstone direction and is not aligned over a physical
distance.

### 4.4 Fixed `L` versus `L -> infinity`, and which sectors

The response proves `gap(I-P) <= 960 L^2/beta` for `beta >= 29 L^4` on the complete non-vacuum space
(`nonabelian/PROOF.md` (9), audited). So a "uniform positive lower bound on the complete gauge-invariant
non-vacuum space" cannot be uniform in `beta` at fixed lattice `L`: the centre-flux sectors become
degenerate with the vacuum in small physical volume (van Baal–Koller 1987), while the neutral gap stays of
order `beta^(-1/3)/L` (Lüscher 1983; literature, not re-derived here). The acceptance statement therefore needs
either the hypothesis `L >= c xi(beta)` (boxes of a few correlation lengths) or a sector-resolved form.
For `U(1)` the corresponding trial function is the winding loop itself, of modulus one, so the same upper
bound holds for every `beta`.

### 4.5 A complete-integration twist identity (remark)

On the full periodic lattice let `T_2` be the transfer operator in a spatial direction and `R_h` the
left translation by `h` of the Polyakov-loop variable. Then the Polyakov-loop density is
`rho[h] = Tr(T_2^(L_2) R_h)/Z`, `0 < rho[h] <= rho[1]`, and
`rho[1] - rho[h] = (1/2Z) ||(1 - R_h) T_2^(L_2/2)||_HS^2`; it is positive definite in `h` and its decay is
governed by the colour-non-singlet spectrum of `T_2`. This extends the strip identity of
`nonabelian/LATEST.md` (2) from a ribbon to the complete integration. It is one more positivity statement,
not a mechanism, and it is not used elsewhere in this packet.

## 5. Replay and falsification record

* **Replay.** `node check.mjs` (and `check-response.mjs`) for the five packets, run on copies outside the
  repository; the scripts have no imports and no file or network access. Standard output is byte-identical to
  the stored `CHECKS.json` / `RESPONSE-CHECKS.json`: 1,648 / 15,046 / 1,575 / 5,299 + 274 / 16,360 assertions.
* **Independent harness.** `python3 -B gccr_audit/check_gccr.py` (about 4 seconds, exit status 1 on failure;
  log in `gccr_audit/check_gccr.log`, results in `check_gccr.json`): 40 checks, 0 failed. It shares no code with
  the packets. Contents: T1 channel lemma and link kernels; T2 exact reversible models with random cells;
  T3 Schur equivalence and tail; T5–T6 two-projection lemma and weighted scan; T7 pins, carriers and
  COL-72 constants; T8 hybrid bound; T10 constants of COL-66/70/72/74; T11 partner identities; T12
  COL-75–80 (sphere moments, vertex identity, splitting ratio, kill probability, brute-force split map,
  arithmetic, cap bounds, scalar absorption, one-edge case of (80.4)).
* **Calibration of the sharpenings.** `python3 -B gccr_audit/calibrate_proposals.py` (about 25 seconds): 20
  checks, 0 failed; tables in `calibrate_proposals.json` (it also carries the numbers of `PROPOSALS-F6-F9.md`).
* **Failures on the way** (all in my own harness, none in a packet): an asymptotic expansion used as an
  inequality (T1c), a truncated Gaussian used as an equality case (LC2), a missing factor `1/(j+1)` in the
  character expansion of T12i (it produced an apparent violation of (80.4) until corrected), a wrong
  prefactor `6 r^L` for `4 r^L` in a table column. They are listed because a harness that never fails proves
  little.

## 6. Not done, and what would change the conclusions

* Not audited: COL-60 (interval comparison used by COL-70), `physical/PROOF.md`,
  `audit/PROOF.md` (contact certificate), COL-76 section 2d and (79.3) beyond reading, the twelve-colour
  geometry of COL-78 beyond the replay. COL-63/64 were audited afterwards, in `AUDIT-COL63-64.md`.
* Not done: any Wilson simulation, any Lean formalisation, any estimate of the retained Schur block.
* A counterexample to Lemma A, to the brute-force split-map test or to any `[H+]` line of section 2 would
  falsify this audit; `check_gccr.py` is the place to add it.
* The statements in 4.1 and 4.4 about the `U(1)` Coulomb phase and about small-volume `SU(2)` spectra are
  quoted from the literature (references in README.md), not re-proved.
