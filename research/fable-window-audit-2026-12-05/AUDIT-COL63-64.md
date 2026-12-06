# AUDIT-COL63-64 — cold audit of COL-63–64 (observed-frame inverse moments, loss-paid low chaos)

Independent Claude Fable 5.2 session, 2026-12-05 UTC. This is the reply to the P0 ticket of
`observed-frame-label-semigroup-1205/CODEX-FABLE-HANDOFF.md`: falsify COL-63–64 at the exact conditional
law, attack the high-chaos residual with the real posterior, check `t -> 0` and the `beta` running
separately, do not conflate the hidden frame `F_S` with the observed frame `F_z`.

Inputs (read-only, none modified): chat branch `research/chat-erasure-curvature-2026-12-04` at `e69aa29`,
packets `observed-frame-label-semigroup-1205` (COL-63–65) and `family381-holonomy-frame-1205` (F381.1, the
dependency of COL-63); PR #1 branch `research/chat-dynamics-review-2026-12-03` at `128b02f`, files
`dynamics-attack-2026-12-05/gauge_drift/PROOF.md` and `label-dynamics-2026-12-05/{orbit,signed}/PROOF.md`,
read in order to place the residual. Statements of the PR are quoted with their numbers and are not
re-audited here.

**No mass gap is claimed, and COL-63–64 do not claim one.** Everything below concerns conditional
estimates at a fixed finite cutoff.

Notation of the packet: `X, Y` the two slices of the ordinary `SU(2)` Wilson Perron pair, `S = X + Y`,
`Z_t = t S + B_t`, `z = Z_t`, `q = z/sqrt(t)`; `D_q xi = (xi_v q_e - q_e xi_u)`, `F_q = D_q* D_q`, `F_z = t F_q`;
three loops per vertex with radii `r_e = |q_e|`, holonomies `H_i`, weights `g_i = (sum_(e in i) r_e^-2)^-1`,
`L_v = sum_i g_i (I - Ad H_i)*(I - Ad H_i)`, `lambda_v = lambda_min(L_v)`; `h = E[U | Z_t = z]`, `c = grad h`,
`T = Hess h`, `V_z` the vertical projection, `L_z(b) = D_b F_z^-1/2`; `u_S(G) = h(t S + sqrt(t) G)` with Hermite
components `u_(S,k)`, `N_t(U) = E_S Var_G(u_S)`. In addition `V_U(t) = E Var(U | Z_t)` (the label loss) and
`R_U(t) = E|c|^2`.

## 1. Verdict

1. **No error was found in any displayed statement of COL-63 or COL-64.** Each was re-derived from its
   statement and then attacked numerically (`col63_audit/check_col63_64.py`, 55 checks, 0 failed). The two
   `check.mjs` files replay byte for byte.
2. **Lemma B (new, proved in section 3): `Pr(lambda_v <= u | S) <= (27/8) u^2` for every `t > 0`, every
   conditioning field and every `u`.** The packet's `A(t) = O((1+t)^6)` (`9.4e8` at `t = 0`, `1.0e15` at
   `t = 2.299188`) can be replaced by the absolute constant `27/8`. The exponent 2 is sharp, so
   `E[lambda_v^-2 | S] = infinity` and `p < 2` cannot be improved. Consequences: `C_obs = 4.63` for all `t`;
   `C_K(t) = 111.1 K 5^(K-1)/t^2`; at `t = beta` the paid part is `O(beta^-2) d(w)` instead of `O_K(beta) d(w)`;
   the integrated coefficient on `[t0, beta]` is bounded uniformly in `beta` instead of `O(1 + beta^2)`.
3. **(64.1) is correct but dominated.** Splitting the Hessian instead of the gradient gives
   `E||T_low V_z||^2 <= K(K-1) t^-2 N_t(U)` with no frame, no hypercontractivity and no constant `5^(K-1)`
   (section 4.1). The observed frame is not needed for the low chaos. On synthetic hidden fields the frame
   majorant overestimates the true vertical cost by a factor 55 to 200 (section 4.2).
4. **The high-chaos residual** (section 5):
   * it **cannot be paid by `N_t(U)`** without truncation: for the ordinary Wilson pair at `beta = 0` and
     the gauge-invariant sources `U_k = prod 2<X_e, Y_e>` over `k` links, `E||T V_z||^2 / N_t(U_k)` grows
     linearly in `k`, and the chaos of order `<= K` carries an exponentially small share of `N_t(U_k)`
     (exact scope: `beta = 0`, every `t > 0`; inside the stated range of (64.1), outside the window `t <= beta`);
   * it **can be paid by the label loss `E Var(U | Z_t)`** exactly when the posterior quartic
     susceptibility is bounded; this is proved in the PR for `14 beta < 1` and holds for the sources
     above; at weak coupling it is `OPEN`;
   * **Lemma C (new, proved): in a time average only the posterior covariance is needed**, not the quartic
     susceptibility;
   * **signed orbital drift alone does not pay it**: on one link the orbital drift never overpays and
     pays a share 0.23 to 0.90 of the vertical energy (exact); on the lattice the block it can match is
     about one third of the vertical energy of a one-link source.
5. **`t -> 0` and `beta` running** (sections 4.3, 4.4): nothing in COL-63–64 degenerates as `t -> 0` except the
   use of `N_t(U_E) <= ||U_E||^2` in (64.2); nothing grows with `beta` once Lemma B is used. What runs with
   `beta` is the chaos order `K` needed to capture a fixed share of a physical source.
6. **Hidden versus observed frame.** The non-degeneracy of the observed frame is produced by the
   observation noise: it holds with the same constants when the hidden `S` is flat or Abelian, where the
   hidden `F_S` has zero modes. COL-63–64 therefore contain no information about the hidden non-Abelian
   geometry. This is consistent with what the packet says about itself.

## 2. Item table

Legend: `[H]` re-derived by hand from the statement; `[H+]` re-derived and attacked numerically (test id of
`check_col63_64.py`); `[R]` read, relied on the packet's checker; `[N]` not audited.

| Item | Statement (abridged) | Status | Remark |
|---|---|---|---|
| F381.1 geometry | loops `(+1,+2,-1,-2)`, `(-2,+3,+2,-3)`, `(-3,-1,+3,+1)` are the plaquettes `p(v;1,2)`, `p(v-e2;2,3)`, `p(v-e1-e3;1,3)`; twelve distinct edges; private edges `(v+e2,1)`, `(v-e2,3)`, `(v-e1-e3,1)`; every edge on four loops | `[H+]` G1 | tori `4^3`, `4x5x6`, `5^3`, `6^3` |
| F381.1 | `F_q >= (1/4) diag_v L_v`, no bound on the radii | `[H+]` G2 | telescoping, weighted Cauchy (largest ratio 0.36), multiplicity four; flat and Abelian controls |
| COL-63 | Gaussian ball `<= r^4/8`; `E r^-2 <= 1/sqrt(2)`; `E r^2 = 4 + \|mu\|^2` | `[H+]` P1 | sharp value `sup E r^-2 = 1/2` |
| COL-63 | direction density `<= M0 (1 + 2 sqrt(t) r)^(3/2)`, `M0 = 24 e^(1/2)` | `[H+]` P2 | sharp constant `sqrt(pi/2) = 1.2533` in place of `39.57` |
| COL-63 | `(1+x)^(3/2) <= 2(1+x^2)`; `M(t)`, `J(t)`, `B(t)` | `[H+]` P2, P4 | |
| COL-63 | Haar: `Pr(\|(I - Ad H) xi\|^2 <= u) = min(1, u/4)`; one direction: `u^3 prod(M_i/g_i)` | `[H+]` P3 | |
| COL-63 | net of at most `16/eps^2` points, `K = 4 sum g_i`, `16 (u+K) u^2 prod(M_i/g_i)` | `[H+]` P5 | |
| COL-63 | `Pr(lambda_v <= u \| S) <= min(1, A(t) u^2)`, `A = max(1, 16[B^3 + 12 M B^2])` | `[H+]` B3, P4 | true with `A = 27/8` for all `t` (Lemma B) |
| COL-63 | `E[lambda_v^-p \| S] <= (2/(2-p)) A^(p/2)`, `p < 2`; `C_obs(t)` | `[H+]` P4, B3 | `p < 2` is sharp |
| COL-63 | cautions: conditional on `S`, not on `z`; not a bound for the minimum over the volume | `[H]` | correct and necessary |
| COL-64 | Ward identity `T D_z = D_c`; `\|\|T V_z\|\|_HS^2 = \|\|D_c F_z^-1/2\|\|_HS^2` | `[H+]` W1 | exact finite model, deviation `6e-11` |
| COL-64 | `\|\|L_z(b)\|\|^2 <= (12/t) sum_v lambda_v^-1 sum_(e at v) \|b_e\|^2` | `[H+]` W2, W3 | largest `lhs/rhs` 0.018 |
| COL-64 | `E Var(U \| Z_t) = E\|U - E_G u_S\|^2 + N_t(U)` | `[H+]` W5 | |
| COL-64 | `N_beta(W_+) <= d(w)/2` from the seam identity; no claim for `t < beta` | `[H+]` W7 | exact kernel |
| COL-64 | `c_low`, `E_G\|c_low\|^2 <= K Var_G(u_S)/t`, Nelson `5^(K-1)`, vector version | `[H+]` W4, W6 | the growth is real: `(\|\|He_k\|\|_6/\|\|He_k\|\|_2)^(2/k) = 4.28` at `k = 12` |
| (64.1) | `E\|\|L_z(c_low)\|\|^2 <= C_K(t) N_t(U)`, `C_K = 24 C_obs K 5^(K-1)/t^2` | `[H]` | correct; `C_obs = 4.63` by Lemma B; dominated by (64.1') |
| COL-64 | at `t = beta`: `(C_K(beta)/2) d(w)`, "`O_K(beta) d`" | `[H]` | `O(beta^-2) d` by Lemma B |
| COL-64 | cross-term rule `(1+eps)`, Gaussian countercontrol `H_k/sqrt(k k!)` | `[H+]` W4 | correct; a real-posterior version is in 5.1 |
| (64.2) | `U_E = G_path(W_+ - u_B)`, `\|\|U_E\|\|^2 <= C_* d(w)`, `E\|\|L_z(c_low^E)\|\|^2 <= C_* C_K(t) d(w)` | `[H]` | uses the label loss of `signed/PROOF.md` (audited in `AUDIT-LABEL-LOSS.md`) |
| COL-64 | integrated coefficient `O_(K,t0)(1 + beta^2)`; `t = 0` endpoint not covered | `[H]` | bounded uniformly in `beta` by Lemma B; `t -> 0` in 4.3 |
| COL-65 | label semigroup defect | `[N]` | read only |
| replay | `check.mjs` of both packets | `[R]` | 3,034 and 10,295 assertions, byte-identical |

## 3. Lemma B — a universal tail for the observed three-loop frame

**Lemma B.** Let `q_e`, for the twelve edges of the three loops at a vertex `v`, be independent Gaussian
vectors in `R^4` with unit covariance and arbitrary means `mu_e`. Then for every `u >= 0`

    Pr(lambda_v(q) <= u) <= (27/8) u^2.

In particular, for the observed field of COL-63, `Pr(lambda_v <= u | S) <= (27/8) u^2` for every `t > 0` and
every `S`, and for `0 < p < 2`

    E[lambda_v^-p | S] <= (2/(2-p)) (27/8)^(p/2):    3.674 (p = 1),   9.960 (p = 3/2),   C_obs = 4^(2/3) (27/8)^(1/2) = 4.629.

*Proof.* Write `b_i = Im H_i` (the imaginary part of the unit quaternion `H_i`) and `n_i = b_i/|b_i|`.

1. *Algebra.* For a unit quaternion `H` and an imaginary `xi`, `|(I - Ad H) xi|^2 = 4 |xi x b|^2`, `b = Im H`.
   Hence `L_v = 4[(tr W) I - W]` with `W = sum_i w_i w_i^T`, `w_i = sqrt(g_i) b_i`. If `omega_1 >= omega_2 >= omega_3`
   are the eigenvalues of `W`, then `lambda_v = 4(omega_2 + omega_3)`.
2. *Deterministic step.* `e_2(W) = sum_(i<j) |w_i x w_j|^2` (Cauchy–Binet), and
   `e_2(W) = omega_1 omega_2 + omega_1 omega_3 + omega_2 omega_3 <= (omega_2 + omega_3) tr W`. Let `i*` maximise
   `|w_i|`, so `tr W <= 3 |w_(i*)|^2`. Dividing by `|w_(i*)|^2`,

       sum_(j != i*) g_j |(I - Ad H_j) n_(i*)|^2 = 4 sum_(j != i*) |n_(i*) x w_j|^2 <= 3 lambda_v.

   Therefore `{lambda_v <= u}` is contained in the union over `i = 1, 2, 3` of the events
   `{X_j + X_k <= 3u}`, where `{j, k}` are the other two loops and `X_j = g_j |(I - Ad H_j) n_i|^2`.
3. *One loop, one angle.* Fix `i` and `j != i`. Condition on all radii, on the directions of loop `i` and on
   all directions of loop `j` except that of one edge `e`. Then `H_j = A U^(+-1) B` with `A, B` fixed and `U`
   the direction of `q_e`, and `X_j <= x` means `|a' - Ad(U^(+-1)) a|^2 <= x/g_j` for fixed unit vectors `a, a'`.
   Given `r_e`, `U` has density `exp(kappa <m, u>)/Z(kappa)` with respect to Haar measure on `S^3`,
   `kappa = r_e |mu_e|`, `Z(kappa) = 2 I_1(kappa)/kappa`. The map `u -> Ad(u) a` is the Hopf map; its fibres
   are the great circles `u_0 (cos phi + a sin phi)`, on which `<m, u> = rho cos(phi - phi_0)` with `rho <= 1`.
   So the law of `Ad(U) a` has density `I_0(kappa rho)/Z(kappa) <= m_2(kappa) := kappa I_0(kappa)/(2 I_1(kappa))`
   with respect to the uniform probability on `S^2`, and a cap `{|y - a'|^2 <= eps}` has uniform probability
   `min(1, eps/4)`. The edge `e` may depend on the radii, hence

       Pr(X_j <= x | S, radii, loop i) <= (x/4) g_j^-1 min_(e in j) m_2(kappa_e) <= (x/4) sum_(e in j) m_2(kappa_e) r_e^-2.

4. *Radial identity.* The radius of `N(mu, I_4)` has density `r^2 m^-1 exp(-(r^2+m^2)/2) I_1(r m)`, `m = |mu|`.
   Therefore, for every mean,

       E[m_2(r m) r^-2] = (1/2) int_0^infinity r exp(-(r^2+m^2)/2) I_0(r m) dr = 1/2,

   the integrand being the Rice density. With four edges in the loop, `Pr(X_j <= x | S, loop i) <= x/2`.
5. *Two loops, union.* Given `S` and loop `i`, `X_j` and `X_k` are independent (the loops are edge
   disjoint) with distribution functions `F_j, F_k <= x/2`. Then
   `Pr(X_j + X_k <= s) = E[F_k(s - X_j); X_j <= s] <= (1/2) E(s - X_j)_+ = (1/2) int_0^s F_j <= s^2/8`. With
   `s = 3u` and the union over `i`, the bound is `3 (3u)^2/8 = (27/8) u^2`. ∎

**Remarks.**

* No bound on `|mu_e|` is used: the estimate is uniform in `t`, in `S`, in `beta` and in the volume.
* *Sharpness of the exponent.* `lambda_v <= 4(g_j |n_i x b_j|^2 + g_k |n_i x b_k|^2) <= 4(g_j + g_k) delta^2` when
  the axes of `H_j` and `H_k` are within angle `delta` of `+-n_i`. Under Haar measure each of these events has
  probability `1 - cos(delta) >= delta^2/4`, and the density of a private direction is at least
  `exp(-2 kappa_e)`. Hence `Pr(lambda_v <= u | S) >= c(S,t) u^2` with `c(S,t) > 0` for small `u`, and
  `E[lambda_v^-2 | S] = infinity` for every `S` and `t`. Any Hölder pairing of `lambda_v^-1` with `|b_e|^2`
  therefore needs `b_e` in `L^(4+)`.
* *How far from the truth.* For `S = 0` (the law of the frame as `t -> 0`) the measured tail coefficient is
  `Pr(lambda_v <= u)/u^2 = 0.37` (six million samples, `u` from 0.005 to 0.1). Over 26 hidden fields
  (`t` from 0.25 to 32) and an adversarial search over 240 more, the largest observed value is 0.405; the
  largest sample means are `E[1/lambda_v] = 0.985` and `E[lambda_v^-3/2] = 1.55`. So `27/8` is within a factor 9.
  The single-loop bound `x/2` of step 4 is attained at zero means (measured ratio 0.98 to 0.99) and holds
  for 13 sets of means up to `|mu| = 30` (test B5); the loss is in the union over three loops and in step 2.
* *What the lemma does not say.* It is conditional on `S`, not on `z`; it is not a lower bound for the
  minimum of `lambda_v` over the volume; it says nothing about the hidden frame `F_S`.

Constants (`C_1(t)` is `C_K(t)` for `K = 1`; table `constants` of `check_col63_64.json`):

| `t` | packet `A(t)` | packet `C_obs(t)` | Lemma B `C_obs` | packet `C_1(t)` | Lemma B `C_1(t)` |
|---|---|---|---|---|---|
| 0.5 | `1.35e12` | `2.93e6` | 4.63 | `2.8e8` | 444 |
| 1 | `2.08e13` | `1.15e7` | 4.63 | `2.8e8` | 111 |
| 2.299188 | `1.00e15` | `7.97e7` | 4.63 | `3.6e8` | 21.0 |
| 8 | `7.95e17` | `2.25e9` | 4.63 | `8.4e8` | 1.74 |
| 32 | `2.45e21` | `1.25e11` | 4.63 | `2.9e9` | 0.108 |

Observed `Pr(lambda_v <= u | S)/u^2` at `u = 0.05` (one million samples per entry; table
`observed_frame_tail`):

| `t` | flat `S` | random directions | common axis | private edges only | random radii |
|---|---|---|---|---|---|
| 0.25 | 0.228 | 0.226 | 0.244 | 0.332 | 0.314 |
| 1 | 0.079 | 0.063 | 0.064 | 0.271 | 0.241 |
| 2.299188 | 0.044 | 0.021 | 0.024 | 0.231 | 0.117 |
| 8 | 0.022 | 0.001 | 0.012 | 0.214 | 0.041 |
| 32 | 0.024 | 0.001 | 0.009 | 0.216 | 0.007 |

Hidden fields on the twelve edges: "flat" `S_e = 2`; "random directions" `|S_e| = 2`; "common axis"
`S_e = 2 exp(i theta_e)` (Abelian); "private edges only" `S_e = 2` on the three private edges and 0 elsewhere;
"random radii" `|S_e|` uniform in `[0, 2]`. The frame is non-degenerate for a flat and for an Abelian hidden
field as well: the bound comes from the noise.

## 4. COL-64: what (64.1) and (64.2) add

### 4.1 The Hessian split

`Hess_G u_S = t T(Z_t)`, so by the Gaussian energy identity for second derivatives

    E||T||_HS^2 = t^-2 E_S sum_k k(k-1) ||u_(S,k)||^2,

and `||T V_z||_HS <= ||T||_HS` because `V_z` is a projection. Put `T_low = t^-1 Hess_G sum_(k <= K) u_(S,k)` and
`T_high = T - T_low`. Then

    E||T_low V_z||_HS^2 <= E||T_low||_HS^2 = t^-2 E_S sum_(k=2)^K k(k-1) ||u_(S,k)||^2 <= K(K-1) t^-2 N_t(U),      (64.1')
    E||T_high V_z||_HS^2 <= t^-2 E_S sum_(k>K) k(k-1) ||u_(S,k)||^2.

Compared with (64.1): the constant is `K(K-1)` instead of `24 C_obs K 5^(K-1)` (at least `111 K 5^(K-1)`); the
first chaos costs nothing; no frame, no Hölder inequality, no hypercontractivity; the statement holds for
any compact group and any lattice. `L_z(c_low)` and `T_low V_z` are different pieces of the same vertical Ward
vector (`c_low` is not horizontal in `z`, so they are not related by an isometry), but they play the same
role: a piece `A` with `E||A||^2` paid, a remainder `B` unpaid, and the `(1+eps)` rule for the cross term.
With `||U_E||^2 <= C_* d(w)`, (64.1') gives `E||T_low^E V_z||^2 <= C_* K(K-1) t^-2 d(w)` in place of (64.2).

Where the observed frame could still matter is the remainder in gradient form: `L_z(c_high)` costs
`k ||u_(S,k)||^2` per chaos instead of `k(k-1) ||u_(S,k)||^2`, at the price of the weight `lambda_v^-1`. By the
sharpness of `p < 2` this requires `c_high` in `L^(4+)(G | S)`, which Gaussian hypercontractivity does not give
for unbounded chaos. For bounded `U` one has `|c_e| <= 4 ||U||_infinity` pointwise, which makes the pairing
finite at fixed volume but not uniformly in the volume.

### 4.2 What the frame majorant loses (measured)

`4^3` torus, synthetic hidden fields with `|S_e| = 2` (not Wilson configurations): "random" has independent
directions, "smooth" is a gauge transform of a field with curvature of order `t^-1/2`.

| `t` | hidden field | true `tr F_q^-1(v,v)/3` | majorant `4/lambda_v` (mean) | `\|\|L_z(b)\|\|^2` / bound, random `b` |
|---|---|---|---|---|
| 0.5 | random | 0.0425 | 2.47 | 0.017 |
| 2.299188 | smooth | 0.0178 | 1.24 | 0.014 |
| 8 | smooth | 0.0062 | 0.486 | 0.013 |
| 32 | smooth | 0.0020 | 0.422 | 0.005 |

On smooth hidden fields `t^2 tr F_z^-1(v,v)/3` is 0.041, 0.050, 0.064 at `t = 2.3, 8, 32`, approaching
`G_3(0)/4 = 0.063` (`G_3(0) = 0.2527` the diagonal of the inverse lattice Laplacian in three dimensions): the
true vertical Green function has diagonal of order `t^-2`, while the majorant is of order `t^-1`. The
majorant is honest, because the three covariantly constant modes of a flat `S` are lifted only by the
noise (`lambda_min(F_z) = O(t)`), but it prices every local source at that infrared rate. This is a
measurement, not a bound.

### 4.3 `t -> 0`

* Lemma B holds down to `t = 0` (pure-noise frame, tail coefficient 0.37).
* By gauge invariance `Cov(U, S) = 0`, so the first chaos is `O(t^3)` and `N_t(U) = (t^2/2) ||T_0||_HS^2 + O(t^3)`
  with `T_0 = kappa_3(U, S, S)` under the prior. The right side of (64.1) stays bounded for `K >= 2`:
  `C_K(t) N_t(U) -> 55.6 K 5^(K-1) ||T_0||^2`; the right side of (64.1') tends to `K(K-1) ||T_0||^2/2`.
* By `gauge_drift` (6), `E||T V_z||^2 -> ||T_0||^2/4` on a cubic torus. Hence
  `t^2 E||T V_z||^2 / N_t(U) -> 1/2` for every source with `T_0 != 0`: at small `t` the payment by `N_t` is
  universal, and truncation matters only away from `t = 0` or for sources with `T_0 = 0` (section 5.1,
  `k >= 2`). On the `4^3` torus at `beta = 0`, `t = 0.5`, the one-link source has `t^2 E||T V_z||^2/N_t = 0.37`.
* (64.2) as displayed diverges like `t^-2` only because `N_t(U_E)` was replaced by `||U_E||^2`. Removing the
  artifact needs `||T_0^E||^2 <= C ||U_E||^2`, the prior case of the susceptibility bound of 5.2.

### 4.4 `beta` running

With Lemma B no constant of COL-63–64 grows with `t`. At `t = beta`:

    E||L_z(c_low^(W_+,K))||^2 <= 55.6 K 5^(K-1) beta^-2 d(w),        E||T_low V_z||^2 <= K(K-1) beta^-2 d(w)/2,

and the coefficient of (64.2) integrated over `[t0, beta]` is at most `111.1 K 5^(K-1)/t0` (respectively
`K(K-1)/t0`), uniformly in `beta`. What runs is `K`: by section 5.1 a source spread over `k` links has an
exponentially small share of `N_t` in chaos of order `<= K`, and a source of fixed physical size covers a
number of links that grows like a power of the correlation length. At fixed `K` the paid part is then a
vanishing fraction as `beta -> infinity`. This last sentence is exact for the product sources of 5.1 and a
heuristic for Wilson sources.

## 5. The high-chaos residual

### 5.1 It is not paid by `N_t(U)`: a counterexample with its exact scope

**Proposition D.** Take the ordinary Wilson Perron pair at `beta = 0` (`X` and `Y` independent Haar fields)
on a cubic torus of side at least 4, any `t > 0`, a matching `M` of `k` links, and

    U_k = prod_(e in M) phi_e,        phi_e = |S_e|^2 - 2 = 2 <X_e, Y_e>.

`U_k` is gauge invariant, centred, of variance 1. With `H(s) = E[phi_e | |z_e| = s]`, `rho = E H^2`,
`mu = E (E[H | S_e])^2`, one has `h(z) = prod_(e in M) H(|z_e|)`, `N_t(U_k) = rho^k - mu^k`,
`E Var(U_k | Z_t) = 1 - rho^k`, and

    E||T V_z||_HS^2 >= k omega rho^(k-1),    omega = E[3 H'(s_e)^2 / sum_(f at v) s_f^2] >= omega_lb = E[3 H'(s)^2/(s^2 + 5(2t^2+4t))].

Consequently `E||T V_z||^2 / N_t(U_k) >= k omega_lb / rho`, which is unbounded in `k`.

*Proof.* The links are independent and the posterior of `|S_e|` depends on `z_e` through `s_e = |z_e|` only, so
`c_e = a_e z_e` with `a_e = H'(s_e) s_e^-1 prod_(f != e) H(s_f)`. Thus `D_c = A D_z` with `A = diag(a_e)`, and by
the Ward identity `T V_z = A V_z`, `||T V_z||_HS^2 = sum_e a_e^2 tr (V_z)_ee`. The gauge directions at one
endpoint `v` of `e` span a three-dimensional subspace of the range of `D_z` whose projector `P_v <= V_z` has
`tr (P_v)_ee = 3 s_e^2 / sum_(f at v) s_f^2`. In a matching the five other links at `v` are not in `M`, so the
expectation factorises; Jensen's inequality in their radii and `E s_f^2 = 2t^2 + 4t` give `omega_lb`. ∎

One-link quantities by quadrature, and the lower bound `k omega_lb rho^(k-1)/(rho^k - mu^k)`
(`high_chaos.py`, tables `one_link`, `product_sources`):

| `t` | `rho` | `mu` | `omega_lb` | `k = 1` | `k = 8` | `k = 64` | `k = 256` |
|---|---|---|---|---|---|---|---|
| 0.25 | 0.00625 | `3.9e-5` | 0.0193 | 3.10 | 24.7 | 197 | 789 |
| 0.5 | 0.0208 | `4.3e-4` | 0.0135 | 0.665 | 5.21 | 41.7 | 167 |
| 1 | 0.0615 | 0.00378 | 0.00748 | 0.130 | 0.974 | 7.79 | 31.2 |
| 2.299188 | 0.181 | 0.0331 | 0.00230 | 0.0155 | 0.102 | 0.813 | 3.25 |
| 4 | 0.315 | 0.101 | `7.3e-4` | 0.0034 | 0.0186 | 0.148 | 0.594 |
| 8 | 0.513 | 0.269 | `1.1e-4` | `4.6e-4` | 0.0018 | 0.0141 | 0.0565 |

Exact values by Monte Carlo on the `4^3` torus (300 fields, exact `V_z`): `E||T V_z||^2/N_t(U_k)` for
`k = 1, 2, 3` is 1.48, 2.86, 4.19 at `t = 0.5`; 0.036, 0.060, 0.087 at `t = 2.299188`; 0.00105, 0.00135,
0.00167 at `t = 8`; each lies between the proved lower bound and `E||T||^2/N_t`. The exact `omega` is about
2.2 times `omega_lb`.

*Share of the low chaos.* For independent links the conditional chaos spectrum of `U_k` is the `k`-fold
convolution of the one-link spectra, and a factor has order zero with weight `mu/rho`. Hence the part of
`N_t(U_k)` in chaos of order `<= K` is at most `Pr(Bin(k, 1 - mu/rho) <= K)` of the total. For `k = 32`, `K = 4`:
`3.5e-30` (`t = 1`), `3.5e-17` (`t = 2.299188`), `1.1e-10` (`t = 4`), `3.0e-5` (`t = 8`).

*Scope.* `beta = 0` and every `t > 0`. This is inside the stated range of (64.1) ("`t > 0`"), and outside the
physical window `t <= beta`. At fixed box, `k` and `t` the strict inequalities persist for `0 < beta < beta_0`
by continuity, which still does not reach `t <= beta`. The growth is slow at large `t` (at `t = 8` the lower
bound exceeds 1 only for `k` of several thousand). What the example establishes: no inequality
`E||T V_z||^2 <= C(t) N_t(U)` holds with a constant independent of the source and of the volume (on a torus
with `|V|` vertices `C(t) >= (|V|/2) omega_lb/rho`), so the truncation in (64.1) cannot be removed; and the
packet's Gaussian countercontrol is realised by an actual posterior of gauge-invariant variables.

*The same sources are paid by the label loss:* `E||T||_HS^2 <= 0.17 E Var(U_k | Z_t)` for all `k <= 4000` and
the six values of `t` (largest ratios 0.165, 0.12, 0.076, 0.030, 0.016, 0.0056, that is at most `0.36/t^2`).

### 5.2 Payment by the label loss is a bound on the posterior quartic susceptibility

`T^U(z) = kappa_3(U, S, S | z)`, so `<D, T^U(z)> = Cov(U, (S - s_z)^T D (S - s_z) | z)` for symmetric `D`. By
Cauchy–Schwarz and its equality case,

    sup_U ||T^U(z)||_HS^2 / Var(U | z) = chi_4(z) := sup_(||D||_HS = 1) Var((S - s_z)^T D (S - s_z) | z).

Hence `E||T^U V_z||^2 <= E||T^U||^2 <= C E Var(U | Z_t)` for all `U` follows from `chi_4 <= C`, and pointwise in
`z`, over all square-integrable `U`, it is equivalent to it.

* *Known.* `gauge_drift` (1) and (3): `chi_4 <= 8 (1 - 14 beta)^-2` for `0 <= t <= beta < 1/14`. For a product
  posterior (`beta = 0`, any `t`) the same two-step Efron–Stein argument applies with an absolute constant.
* *Log-concave shadow (proved here, three lines).* If the law of `S` had a log-concave density on a linear
  space, the posterior would be `t`-strongly log-concave, and the Brascamp–Lieb inequality would give
  `Cov(S | z) <= I/t` and `Var(U^T D U | z) <= (4/t) E|D U|^2 <= (4/t^2) ||D||_HS^2`, that is `chi_4 <= 4/t^2`. The
  observation supplies the mass `t`. The natural target is therefore `chi_4 <= C/t^2`, the same power as in
  (64.1), for all chaos orders and with `E Var(U | Z_t)` in place of `N_t(U)`.
* *Consequence where it is known.* For `14 beta < 1` and `t <= beta`,
  `E||L_z(c^(U_E))||^2 = E||T^(U_E) V_z||^2 <= 8 (1 - 14 beta)^-2 C_* d(w)`: the whole `E` part, every chaos
  order, with no `K`, no `5^(K-1)` and no `t^-2`. In that range (64.2) is superseded.
* *Weak coupling:* `OPEN`. The statement is ultraviolet in character (it would hold for a Gaussian or
  log-concave prior whatever its correlation length), so it is not where a mass gap can come from. The
  obstruction to a proof is non-convexity: the Wilson posterior lives on a product of spheres, and the
  alignment functional `g -> <z, g.S>` on the gauge group can have several local maxima.

### 5.3 Lemma C — in a time average only the posterior covariance is needed

Two exact identities at fixed cutoff, for every square-integrable `U` (`C_t(z) = Cov(S | Z_t = z)`):

    d/dt V_U(t) = -R_U(t),        d/dt R_U(t) = E||T||_HS^2 - 2 E[c^T C_t c].

They follow from the innovation form `dZ_t = E[S | Z_t] dt + dW_t`: `h_t(Z_t)` is a martingale with
`dh = c.dW`, and `dc = T dW - C_t c dt`. Both were checked on the exact one-link law (relative deviations
`3e-7` and `2e-6`, `high_chaos.py` HC2), and by hand for a Gaussian prior with linear and with quadratic `U`
(there `C_t = (Sigma^-1 + t)^-1`, `dC_t/dt = -C_t^2`, and for `U = S^T B S` both sides equal
`4 tr(B C_t^2 B C_t^2) - 8 tr(B C_t^3 B (Sigma - C_t))`).

**Lemma C.** Suppose `Cov(S | Z_t = z) <= sigma^2(t) I` for all `z` and all `t` in `[t_1, t_2]`. Then for every
non-negative `C^1` weight `w` vanishing at `t_1` and `t_2`,

    int_(t_1)^(t_2) E||T_t||_HS^2 w(t) dt <= max_t (2 sigma^2(t) w(t) + |w'(t)|) (V_U(t_1) - V_U(t_2)).

*Proof.* `E||T||^2 = R' + 2 E[c^T C c] <= R' + 2 sigma^2 R`. Multiply by `w`, integrate by parts, use `R >= 0` and
`int R = V_U(t_1) - V_U(t_2)`. ∎

So the time-averaged full Hessian energy, hence the time-averaged vertical forcing `E||T V_z||^2` of every
chaos order, is paid by the drop of the label loss, given only a second-moment bound on the posterior.
With `sigma^2 <= C_sigma/t` and the window `[t, 2t]`, `w = sin^2`:
`int_t^(2t) E||T_s||^2 w ds <= ((2 C_sigma + pi)/t) (V_U(t) - V_U(2t))`. On the exact one-link law the two sides
are in the ratio 0.15, 0.14, 0.07 on the windows `[0.25, 1]`, `[0.5, 4]`, `[2, 8]` (`sup ||Cov(S | z)||` = 0.47,
0.44, 0.28). The hypothesis is known for `14 beta < 1` (`gauge_drift` (1): `sigma^2 = (2(1 - 14 beta))^-1`) and
for log-concave shadows (`sigma^2 = 1/t`); for the Wilson posterior at weak coupling it is `OPEN`, and it
is weaker than the bound on `chi_4`. Whether the time average suffices depends on how the forcing enters
the comparison of the packet; that comparison was not audited here.

### 5.4 Signed orbital drift

*One link, exact.* For a radial `h = H(|z|)`: `T V_z = (H'/s)(I - e e^T)`, `e = z/s`, so `||T V_z||^2 = 3 H'^2/s^2`,
and the mixed block vanishes. `Cov(S | z)` along `e` splits into an orbital part
`C_orb = E[l^2 v(l s) | s]` (fluctuation of the direction of `S` at fixed `|S| = l`) and a shape part
`Var(l A(l s) | s)`, where `A = I_2/I_1` and `v(kappa) = A'(kappa) = 1 - 3A/kappa - A^2` is the axial variance of
the von Mises–Fisher law on `S^3`. `kappa^2 v(kappa)` increases to `3/2`, with
`3 - 2 kappa^2 v = 3/(2 kappa) + 9/(4 kappa^2) + ...`. Therefore

    2 c^T C_orb c <= ||T V_z||_HS^2        pointwise,

with equality only in the limit `kappa -> infinity`: the orbital drift never overpays. Under the `beta = 0`
law it pays the share 0.23, 0.36, 0.50, 0.68, 0.79, 0.90 of `E||T V_z||^2` at `t = 0.25, 0.5, 1, 2.299188, 4, 8`.
This is the finite-`t`, exact-law form of the Laplace identity `gauge_drift` (9)–(10) on one link.

*Lattice.* By `gauge_drift` (9)–(10) the block that the orbital drift matches is the vertical-output block
`V T V`; the remainder is the mixed block `(I - V) T V`. For a one-link source at `beta = 0`,
`||V T V||^2 = a_e^2 sum_i nu_i^2` and `||(I - V) T V||^2 = a_e^2 sum_i nu_i (1 - nu_i)`, where `nu_i` are the three
non-zero eigenvalues of the edge block `(V_z)_ee`. Their sum averages to 1 exactly (rank count
`3|V| = |E|`); measured `E sum nu_i^2 = 0.39` to `0.40`, and the mixed block carries 0.64, 0.70, 0.70 of
`E||T V_z||^2` at `t = 0.5, 2.299188, 8`. So an exact orbital cancellation would still leave about two thirds
of the vertical energy of a one-link source. Answer to the ticket: by signed orbital drift alone, no.

### 5.5 What remains open

`CONJECTURE` (posterior second and fourth moments). For the ordinary Wilson pair, uniformly in the volume,
in `z` and in `0 < t <= beta`: `Cov(S | Z_t = z) <= (C/t) I` and `chi_4(z) <= C/t^2`.

Evidence: log-concave shadow (proved), `14 beta < 1` (PR), product posteriors and the one-link law
(computed). If true, the whole vertical forcing of every gauge-invariant source is paid by its label
loss with the power `t^-2` of (64.1), and the chaos decomposition is not needed. It would not by itself
give a mass gap.

**Erratum (2026-12-06): the conjecture is false as stated and is withdrawn.** COL-87b
(`gccr-async-ward-clock-1205`) gives the counterexample. For unit quaternions `|x + y|^2 = 2 + 2 x.y`, so at
`t = beta` the factor `exp(beta X.Y - beta |X+Y|^2/2)` is constant and the posterior at `z = 0` is
`phi(X) phi(Y)` times Haar: `X` and `Y` are independent, every link marginal is Haar, and
`Cov(S_e | Z_beta = 0) = I_4/2` for every `beta`, which is not `O(1/beta)`. I re-derived this (test G1 of
`col81_86_audit/check_col84_86.py`). The evidence listed above only looked at typical observations.
Lemma C is unaffected, since it assumes the covariance bound. What remains `OPEN` is an averaged form,
for instance `E ||Cov(S | Z_t)|| <= C/t`; the tickets of `CODEX-HANDOFF.md` that refer to the pointwise
statement are superseded (see `AUDIT-COL81-86.md` section 9).

## 6. Replay and falsification record

* **Replay.** `node check.mjs` for `observed-frame-label-semigroup-1205` and `family381-holonomy-frame-1205`,
  on copies outside the repository; the scripts have no imports and no file or network access. Standard
  output is byte-identical to the stored `CHECKS.json`: 3,034 and 10,295 assertions.
* **Independent harness.** `python3 -B col63_audit/check_col63_64.py` (about 100 seconds, exit status 1 on
  failure; `check_col63_64.log`, `check_col63_64.json`): 55 checks, 0 failed. It shares no code with the
  packets. G1–G3 incidence and the frame inequality on the tori; P1–P5 scalar inputs; B1–B5 Lemma B
  (deterministic step on `1.6e6` frames, the radial identity, 26 hidden fields with one million samples
  each, six million samples at `S = 0`, adversarial search, the single-loop bound for 13 sets of means up
  to `|mu| = 30`); W1–W7 Ward identity on an exact finite model,
  frame bound, Hermite energies and hypercontractive constants, variance decomposition, seam identity;
  C1 constants.
* **High-chaos computations.** `python3 -B col63_audit/high_chaos.py` (under a minute; `high_chaos.log`,
  `high_chaos.json`): 19 checks, 0 failed. HC1 one-link quadrature and the product sources; HC2 the two
  evolution identities, Lemma C and the one-link orbital balance; HC3 exact vertical projector on the
  `4^3` torus at `beta = 0`.
* **Failures on the way** (all mine, none in a packet): a quadrature of a tail `s^-1.05` that does not
  converge numerically (replaced by an exponential substitution); a lower-tail check that demanded a
  coefficient above 0.02 where the true coefficient is 0.001, and then compared two estimates one of
  which had 17 counts (now tested only where there are at least 100 counts); an underflow of `rho^k` at
  `k = 256`; and a first version of Lemma B with the constant 27, which lost a factor 4 by bounding
  `E[m_2 r^-2]` with Cauchy–Schwarz and a factor 2 by treating the two loops separately.
* No Wilson configuration at `beta > 0` was generated.

## 7. Not done, and what would change the conclusions

* Not audited: COL-65 and COL-60; F381.2–F381.7 beyond what COL-63 uses; the comparison in which the
  forcing of COL-64 is meant to be used; `gauge_drift`, `orbit` and `signed` §§4–5 of the PR, which are
  quoted.
* Published after this audit was written and not audited here: COL-81–83 (`add79c8`) and COL-84–86
  (`8a51293`) on the chat branch, each with a cold-audit request. They are audited in
  `AUDIT-COL81-86.md` (added 2026-12-06), where the remark below is Lemma T, with a direct proof and
  tests. Those two commits only add packets; the
  files of COL-63–65 are unchanged from `e69aa29`. One remark for that audit, not covered by the scripts of
  this packet: (84.1) is the hidden-link counterpart of step 3 of Lemma B. The tube `{|Pi_E U| <= t}` around
  a great circle of `S^3` is the preimage of a cap of normalised area `t^2` under a Hopf map, and the
  push-forward of the tilted Haar law with field length `r` has density `I_0(r rho)/Z(r) <= m_2(r)` there
  (`rho <= 1`), so `Pr(|Pi_E U| <= t) <= m_2(r) t^2` for all `0 <= t <= 1`, with
  `m_2(r) = 1 + (r/2) I_2(r)/I_1(r) <= 1 + r/2`, in place of `200 (1 + r) t^2`. With the two-branch reduction
  of 84a unchanged this gives `16 eps^2` in place of `6000 eps^2` in (84.2) for `beta >= 1`.
* Not done: Wilson numerics at `beta > 0`, so Proposition D does not reach `t <= beta`; a non-product exact
  model with the real posterior `h_t`; any Lean formalisation.
* Lemma B and Lemma C have one reader and a numerical check each. They need an independent derivation
  before they are used. A counterexample to Lemma B is a set of means and a `u` with
  `Pr(lambda_v <= u) > 27 u^2/8` (tests B3–B5); to Lemma C, any exact model with a pointwise covariance
  bound in which the inequality fails (test HC2).
* The table of 4.2 uses synthetic hidden fields. The heuristic of 4.4 about Wilson sources is not proved.
  The conjecture of 5.5 is false as stated (erratum there).
* Added 2026-12-06: the constant of Lemma B improves from `27/8` to `3/2` (`AUDIT-COL81-86.md` section 5.2:
  the deterministic step holds with `2 lambda_v` in place of `3 lambda_v`, so the union is over
  `{X_j + X_k <= 2u}`). The moment bounds become `E[lambda_v^-p | S] <= (2/(2-p)) (3/2)^(p/2)`: `2.449` (`p = 1`),
  `5.422` (`p = 3/2`), `C_obs = 4^(2/3) (3/2)^(1/2) = 3.086`. The statements of this document with `27/8` remain
  true as written.
