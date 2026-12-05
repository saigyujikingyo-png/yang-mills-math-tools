# FWA-1–7 — Calibration, falsification and repair of the finite-window gates in exactly solvable controls

Independent Claude Fable 5.2 session, 2026-12-05. Parent: chat head `5cd22b4`; audited PR #1 head `53b26a3`.
This answers the request in `convergence-audit-1205/CONVERGENCE-AUDIT.md` §6: *"audit actual weak-coupling
window sufficiency and attempt to derive or falsify its remaining invariant collective lower … Provide
proof, explicit counterexample or identified missing lemma."*

**Scope.** Every proposition below is about (a) exact lattice geometry or (b) an exactly solvable Gaussian
control. Nothing here proves or disproves a statement about the SU(2) Wilson measure at weak coupling, and
no mass gap is claimed. Statements about Wilson are labelled `OPEN` or `CONJECTURE`. All numbers are
reproduced by `calibrate.py` (`CHECKS.json`, 53 checks, 0 failed; `python3 -B calibrate.py`, about 14 minutes on
24 cores, `--quick` for a 1-minute subset). The later GCCR audit and the proposals F6–F9 are in
`AUDIT-GCCR.md` and `PROPOSALS-F6-F9.md`, not in this file.

Objects audited:

* **R13** — the weighted finite-volume criterion of PR #1,
  `collective-certificates-2026-12-05/blocks/PROOF.md`, eqs. (1)–(2): tent
  `w_b(u) = (2/(b+1)) min_j min(u_j, b+1-u_j)` on `{1..b}^4`, window input
  `sum_i w_b(u_i - z) ||(I-Pi_i)F||^2 >= lambda_b Var(F)`, margin `gamma = (c_Sigma/c_0) lambda_b - B_b`.
* **C61/C62** — the fused column gate of `column-window-fusion-1205/MATH.md`, eqs. (61.1)–(62.2), with flat
  spatial weights, a temporal tent over `2m-1` starts of `R`-step blocks, input `lambda_col`, and the
  "explicit sufficient input" `lambda_col >= 60/m` at `a b_s -> L_ref`, `a R m -> h_ref`, `R = ceil(a^-alpha)`.

Controls:

* **scalar control** (the one used in R13 §5): `J = mu^2 I + Delta_4`, Dirichlet exterior, `kappa = 8 + mu^2`;
  the lattice mass is `mu = a m_phys`, the correlation length is `xi = 1/mu` lattice units.
* **link control** (new here): real variables `A_e(t)` on spatial links, precision form
  `Q(A) = sum (A_e(t+1)-A_e(t))^2 + sum_p (curl A)_p(t)^2 + mu^2 sum A_e(t)^2`, `kappa = 6 + mu^2`.
  Its single-variable interaction graph is exactly the Wilson raw temporal-gauge graph of R13 (degree 14:
  2 electric + 12 magnetic neighbours). It is massive in every direction, with true heat-bath gap `mu^2/kappa`
  and transfer rate `>= 2 asinh(mu/2)` per step.

In both controls the conditional law of a window given its exterior is Gaussian with the exterior entering
only through the mean, so "uniform over the touching exterior" is automatic, and by the tensor-power
argument of R13 §5 every gap below is attained on first chaos.

---

## FWA-1. Exact geometry of the sup-norm tent

With `n_l = b+2-2l`, `1 <= l <= floor((b+1)/2)`, R13 gives
`c_Sigma = (2/(b+1)) sum n_l^4`, `c_0 = (4/(b+1)^2) sum (2l-1) n_l^4`,
`d_j = (4/(b+1)^2) sum (n_l^4 - n_l^(4-j) (n_l-1)^j)`.

**Proposition FWA-1.** (i) These closed forms agree with direct summation over `Z^4` (checked exactly for
`3 <= b <= 9`). (ii) `B_34 = (10 d_1 + 2 d_2)/c_0 = 6391/75398` and `gamma(b=34, lambda=1/35) = 14/37699`,
as stated in R13 §5. (iii) As `b -> infinity`,

    c_Sigma/c_0 -> 3,   (b+1)^2 d_j/c_0 -> 15 j/2,
    (b+1)^2 B_b -> 105  (Wilson raw graph: 10 axial + 2 two-component neighbours),
    (b+1)^2 B_b -> 60   (scalar graph: 8 axial neighbours).

*Proof of (iii).* `sum_l n_l^k = (b+1)^(k+1)/(2(k+1)) + O(b^k)` and `2l-1 = b+1-n_l`, hence
`c_Sigma ~ (b+1)^4/5`, `c_0 ~ (4/(b+1)^2)((b+1)^6/10 - (b+1)^6/12) = (b+1)^4/15`,
`d_j ~ (4/(b+1)^2) j (b+1)^4/8 = j (b+1)^2/2`. ∎

So R13's working bound `B_b <= 128 g/(b+1)^2 = 1792/(b+1)^2` is a factor 17 above the true constant 105.

---

## FWA-2. The boundary-layer constant ("lattice hydrogen")

The tent vanishes linearly at the faces, so the weighted Rayleigh quotient `f^T J f / sum f^2/w` is
governed by a one-dimensional problem in the normal coordinate `y = 1,2,…` with weight `1/y`.

**Proposition FWA-2.** Let `mu > 0` and `f: {0,1,2,…} -> R` finitely supported with `f_0 = 0`. Then

    sum_{y>=1} [ (f_y - f_{y-1})^2 + mu^2 f_y^2 ]  >=  mu sqrt(4 + mu^2) * sum_{y>=1} f_y^2 / y ,

and the constant is optimal. In the continuum, `int (f'^2 + sigma^2 f^2) >= 2 sigma int f^2/y` on `(0, inf)`
with equality for `f = y e^{-sigma y}`.

*Proof.* Put `phi_y = y r^y` with `r in (0,1)`, `r + 1/r = 2 + mu^2`. For `L = (2+mu^2) - shift - shift^-1`,
`(L phi)_y = y r^y (2 + mu^2 - r - 1/r) + r^y (1/r - r) = E phi_y / y`, `E = 1/r - r = mu sqrt(4+mu^2)`, and
`phi_0 = 0`. Writing `f = phi g`, the ground-state identity for Jacobi operators gives
`sum f (L f) - E sum f^2/y = sum_{y>=1} phi_y phi_{y+1} (g_{y+1} - g_y)^2 >= 0`; cutting `g = 1` off far away
shows optimality. The continuum statement is `int |f' - (1/y - sigma) f|^2 >= 0` after one integration by
parts. ∎

This is the s-wave hydrogen ground state: the mass plays the role of the binding energy, the tent weight
that of the Coulomb potential. Two truncated versions are used numerically (tridiagonal eigenvalues):
`E_Dir(mu^2; Y)` with a Dirichlet wall at `Y+1`, and `E_free(mu^2; D)` with no bond beyond `D`.
`E_free` is *not* monotone in `D`: `min_D E_free(mu^2; D) = e_N(mu) mu` with
`e_N(mu) -> e_N = 1.7590250020…` as `mu -> 0` (`e_N(0.01) = 1.75905`, `e_N(0.05) = 1.7596`,
`e_N(0.1) = 1.7611`, `e_N(0.2) = 1.7680`); for `mu >= 1` the minimum is at `D = 1` and equals `1 + mu^2`.

*The constant `e_N`.* In the continuum write `E_free(D) = sigma eps(sigma D)`, with ground state `g`
(`-g'' + g = eps g/y`, `g(0) = 0`, `g'(t) = 0`). Varying the free end gives
`eps'(t) = g(t)^2 (1 - eps(t)/t) / int_0^t g^2/y`, so the minimiser satisfies `eps(t_*) = t_*`: `e_N` is the
unique `x` for which `-g'' + g = x g/y`, `g(0) = 0`, has a positive solution with `g'(x) = 0`, i.e. the
root of `d/dy [ y e^{-y} M(1 - x/2, 2, 2y) ] = 0` at `y = x` (`M` Kummer's function). The minimising length
is `D_* = e_N/mu`. The same number is the critical ramp length of FWA-7.

---

## FWA-3. R13 in the scalar control: sharp window size and efficiency

Let `lambda_b = lambda_min(W^{1/2} J W^{1/2})/kappa` be the exact weighted gap of R13 §5 and
`sigma_b = 2 - 2 cos(pi/(b+1))`.

**Proposition FWA-3 (two-sided bracket).** For every `b >= 3` and `mu > 0`,

    (2/(b+1)) * min_{1<=D<=floor((b+1)/2)} E_free(mu^2; D)
        <=  lambda_min(W^{1/2} J W^{1/2})
        <=  (2/(b+1)) * E_Dir(mu^2 + 3 sigma_b; floor((b+1)/2)).

*Proof.* Upper bound: take `f(u) = g(u_1) prod_{j>=2} sin(pi u_j/(b+1))`. Then
`f^T J f = ||s||^6 [ g^T(mu^2 + 3 sigma_b + Delta_1) g ]` and, since `w_b(u) <= 2u_1/(b+1)` everywhere,
`sum f^2/w >= ((b+1)/2) ||s||^6 sum g^2/u_1`; minimise over `g`. Lower bound: every site `u` at depth
`k = (b+1) w_b(u)/2` has a nearest face, and the `k-1` sites between `u` and that face have the same face
as their *unique* nearest face. Hence the window is a disjoint union of normal lines `v_1,…,v_D` (`v_k` at
depth `k`, consecutive sites adjacent, `v_1` adjacent to the frozen exterior). Distinct lines use distinct
bonds, so `f^T J f >= sum_lines sum_k [(f_{v_k} - f_{v_{k-1}})^2 + mu^2 f_{v_k}^2]`
`>= sum_lines E_free(mu^2; D_line) sum_k f_{v_k}^2/k`, and `sum f^2/w = ((b+1)/2) sum_lines sum_k f_{v_k}^2/k`. ∎

The bracket is tight to about 12% (`e_N` versus 2). The exact four-dimensional eigenvalues of table
`window_4d` lie 1–8% below the upper bound and approach it as `s = mu(b+1)` grows. Edges and corners
lower the face constant only slightly: the quarter-plane constant in two dimensions is 1.3% below the
face value, the three-dimensional corner about 1% (table `corner_vs_face`).

**Corollary FWA-3 (calibration of R13 in the scalar control).** With the scalar-graph penalty
`B_b = 8 d_1/c_0` and `s = mu (b+1)`,

    (b+1)^2 gamma = (6 c / kappa) s - 60 + o(1),      1.759 <= c <= 2    (mu -> 0, s fixed).

Consequently, in the scaling regime (table `window_threshold`, `mu <= 0.1`):

1. criterion (2) **fails** for every window with `b < 39.6/mu` and **holds** for `b >= 45.5/mu`;
   R13 §5 proved sufficiency at `b+1 >= 16384/mu`. The minimal certifying window is therefore between
   39.6 and 45.5 correlation lengths.
2. the certified margin never exceeds **7.5%** of the true heat-bath gap `mu^2/kappa`
   (`sup_b gamma kappa/mu^2 <= 0.0755`, attained near `b ~ 80/mu`), and reaches at least 5.8% (`b ~ 91/mu`).
   In general, for penalty constant `C_B` the threshold is `s_* = C_B kappa/(6c)` and the best efficiency is
   `9 c^2/(C_B kappa)`.
3. direct four-dimensional eigenvalue computations at `mu = 1, 2, 0.5` (table `window_4d`) lie inside the
   bracket and change the sign of `gamma` where the bracket says.

So in its own control R13 is consistent at fixed physical scale, with a window of about `40/m_phys` and a
loss of a factor at least 13 in the heat-bath gap before the detectability and Chebyshev conversions.

---

## FWA-4. C61/C62 cannot pass at fixed physical scale in the scalar control

Scalar control on `Z_t x Z^3`; window = spatial cube of `b_s^3` sites times `T = 2mR-1` time steps,
Dirichlet exterior; a "column" is one spatial site at all `T` times; `Q_x^col` conditions on all other
columns. Let `tau_1 = 2 - 2cos(pi/(T+1))`, `sigma = 6(1 - cos(pi/(b_s+1)))`.

**Lemma FWA-4.1 (exact column gap).** `lambda_col = (mu^2 + tau_1 + sigma)/(mu^2 + 6 + tau_1)`.

*Proof.* On first chaos `sum_x ||(I-Q_x^col) <f,phi>||^2 = f^T D^-1 f` with `D` the column-block part of the
window precision `J_W = D - A_s`, `D = mu^2 + 6 + Delta_t`, `A_s` the spatial adjacency. Hence
`lambda_col = lambda_min(D^{-1/2} J_W D^{-1/2})`. `D` and `A_s` are diagonal in the product sine basis; the
mode `(p, k)` has quotient `1 - alpha_p/(mu^2 + 6 + tau_k)`, minimal at the largest `alpha_p = 6 cos(pi/(b_s+1))`
and the smallest `tau_k`. (Checked against the dense block-Jacobi matrix.) ∎

In particular `lambda_col <= (mu^2 + pi^2/(2mR)^2 + 3 pi^2/(b_s+1)^2)/6`: fusing a whole time column does
not accelerate a *spatially* collective mode, because each update still moves one spatial site.

**Proposition FWA-4.2 (necessary conditions for the derived gate).** Use the block graph of the scalar
control (six spatial neighbours: `S = 6/b_s`, `n_c = 14`) in (61.2), any `kappa_R in [0,1)`, `R >= 1`, `m >= 2`,
`0 < mu <= 1`. If `Gamma > 0`, then

    b_s > 2.1e4 / mu^4      and      m > 80 / mu^2   (time extent 2mR > 160 R / mu^2).

*Proof.* `Gamma > 0` gives `lambda_col > [(2m^2-1)S + n_c]/(m(1-kappa_R)) >= 2mS + (n_c - S)/m`. With the
Lemma, `tau_1/6 <= pi^2/(24 m^2) <= 0.206/m` and `sigma/6 <= pi^2/(2 b_s^2)`, so
`(mu^2 + sigma)/6 > 2mS + (n_c - S - 0.206)/m >= 2 sqrt(2S(n_c - S - 0.206))` by AM–GM. For `b_s >= 3` the
`sigma` term is at most 4.1% of the right side; hence `mu^2/6 > 1.919 sqrt(2S(13.79 - S))`. For `mu <= 1`
this forces `S < 2.8e-4`, and then `mu^4/36 > 101.6 S = 609.7/b_s`. The bound on `m` follows from
`m lambda_col > n_c - S`. ∎

Numerically the first passing window has `b_s mu^4 -> 2.5e4` (table `col61_first_pass`).

**Corollary FWA-4.3 (the C62 scale balance is impossible in the control).** Along `mu = a m_phys`,
`a b_s -> L_ref`, `a R m -> h_ref`, `R = ceil(a^-alpha)`, `0 < alpha < 1`:

    m lambda_col <= (m a^2/6)(m_phys^2 + 3 pi^2/L_ref^2 + pi^2/(4 h_ref^2) + o(1)) = O(a^(1+alpha)) -> 0,

so the "explicit sufficient input" `lambda_col >= 60/m` is violated for all small `a`, and `Gamma < 0`
(table `col62_scale_balance`: `Gamma < 0` at every sampled `alpha in {0.55, 0.7, 0.8, 0.95}`,
`a in [1e-6, 1e-1]`). Equivalently, by FWA-4.2 a passing spatial window has physical side
`a b_s > 2.1e4/(m_phys^4 a^3) -> infinity`.

**Proposition FWA-4.4 (the directly certified variant).** C61 allows replacing (61.1) by a direct
certificate `lambda_w` of the weighted block window. In the control, if each time lies in at most two block
intervals and the weights are at most one, then `lambda_w <= 2(mu^2 + sigma + tau_1)/(mu^2 + 6)`, and
`Gamma' = (c_Sigma/c_0) lambda_w - B > 0` forces `b_s > 35/mu^2` (for `mu <= 1`).

*Proof.* Test `F = <f, phi>` with `f` the lowest product sine mode: `Var F = |f|^2/(mu^2 + sigma + tau_1)`, and
each block contributes `Var(F | rest) = f_I^T J_I^-1 f_I <= |f_I|^2/(mu^2 + 6)`. Then
`3(mu^2 + sigma + tau_1)/(mu^2+6) > 3S + 3(n_c - 2S)/(2m^2+1)`; the `tau_1` term is dominated by the last one,
leaving `mu^2 + sigma > 6S = 36/b_s`. ∎

**Proposition FWA-4.5 (temporal obstruction for fused blocks, any spatial weight).** Use the block family
of C61 in the scalar control: block `(x, j)` is the spatial site `x` at the `2R-1` times
`I_j = {(j-1)R+1, …, (j+1)R-1}`, `j = 1, …, 2m-1`, `T = 2mR-1`, and `tau_j = min(j, 2m-j)/m`. Let `w(x,j) <= tau_j`
be any block weights and `lambda_w` the best constant in
`sum_(x,j) w(x,j) ||(I-Q_(x,j))F||^2 >= lambda_w Var F`. Put `nu^2 = mu^2 + sigma`, `J_t = nu^2 + Delta_T`
(Dirichlet) and `M_t = sum_j tau_j P_j^T (mu^2 + 6 + Delta_{I_j})^-1 P_j`. Then

1. `lambda_w <= lambda_t := lambda_min(J_t^{1/2} M_t J_t^{1/2})`, with equality for C61's flat-times-tent weights;
2. `lambda_t <= 2 E_R(nu^2; T) / ((mu^2 + 6) m R)`, where
   `E_R(nu^2; T) = min_g g^T J_t g / sum_{t=1..T} g_t^2/(t+R-1)` is a tridiagonal eigenvalue; on the half-line
   `E_R <= E_H/(1 - (R-1)(1-r^2))` with `E_H = nu sqrt(4+nu^2)`, `r` as in FWA-2, so `E_R -> 2 nu` when `R nu -> 0`;
3. for C61's weights, `Gamma' > 0` forces `m^2 lambda_w > n_c` (`n_c = 14` on the scalar block graph), hence

       2 m E_R(nu^2; 2mR-1)  >  n_c (mu^2 + 6) R.

*Proof.* (1) Test `F = <s_1 (x) phi, .>` with `s_1` the lowest spatial sine mode: `Var F = |s_1|^2 phi^T J_t^-1 phi`
and `sum w ||(I-Q)F||^2 <= |s_1|^2 phi^T M_t phi`; for flat spatial weights the problem separates and `s_1` is
optimal. (2) `mu^2 + 6 + Delta_I >= mu^2 + 6`; each time lies in at most two blocks, the later one with index
at most `(t+R-1)/R`, so `M_t <= diag(2(t+R-1)/(mR))/(mu^2+6)`. On the half-line take `g_t = t r^t` and use
`t/(t+R-1) >= 1 - (R-1)/t`, `sum r^(2t) / sum t r^(2t) = 1 - r^2`. (3) `c_Sigma/c_0 = 3m^2/(2m^2+1)` and
`B = n_c D_t + S(3 - 2 D_t) >= n_c D_t = 3 n_c/(2m^2+1)` because `D_t <= 1/3`. ∎

Table `fused_time_threshold` scans this for `sigma = 0`: `m_low` is the first `m` at which the rigorous bound of
item 3 can hold (exhaustive scan, so every smaller `m` fails), `m_star` the first `m` with the exact
`m^2 lambda_t > n_c` (bisection; `m^2 lambda_t` is monotone on a grid over the bisection range, not proved).
In every tabulated case with `R nu <= 1/8`, `m_low >= 15 R/nu`; the exact threshold is `m_star ~ 56 R/nu` at
`R = 1`, decreasing towards the bound for long blocks. The first passing window therefore has time extent

    T = 2 m R  >=  30 R^2 / nu ,

quadratic in the fusion length. In the C62 scale balance (`R = ceil(a^-alpha)`, `nu = a M`,
`M^2 = m_phys^2 + 3 pi^2/L_ref^2`) the physical time extent would have to exceed `30 a^(-2 alpha)/M`, which
diverges for every `alpha > 0` — independently of how the spatial weight is chosen.

*Mechanism.* Neighbouring blocks are `R` time steps apart, so the Knabe shift penalty is that of an `R`-step
shift, `Theta(R^2/T^2)`, while the block operator gains only a bounded factor: by the proof of item 2,
`M_t <= [2 (mu^2+8)/(mu^2+6)] M_ss`, where `M_ss` is the single-site operator with the same weight profile
(the factor 2 is double coverage, the rest the removed temporal diagonal).

**What fails, structurally.** The flat spatial indicator has a first-order boundary loss `S = Theta(1/b_s)`,
while any diffusive collective gap is `Theta(mu^2 + 1/b_s^2)`. A flat weight therefore needs
`b_s >~ xi^2` (direct variant) or `xi^4` (derived variant), never `b_s ~ xi`. The temporal tent over `m`
blocks of `R` steps costs `39/m^2` *in block units*, but the block Rayleigh quotient of a collective mode
does not grow with `R`; by FWA-4.5 fusing by `R` multiplies the needed time extent by `R^2` when the
weighted constant is certified directly (by `R` in the derived variant, which already needs `m > 80/mu^2`).

**Status for Wilson.** `OPEN`, with a `CONJECTURE`: for the Wilson conditional window at weak coupling,
`lambda_col <= C (1/b_s^2 + a^2)` (test function: a smeared spatial flux / large smooth Wilson loop, whose
relaxation under single-column updates is diffusive in the one-loop Gaussian approximation). A rigorous
Wilson bound needs weak-coupling control at scale `b_s` and is not given here. What *is* established is that
`lambda_col >= 60/m` fails in the project's own massive Gaussian control at every fixed physical window, so
it cannot be a physical-scale gate as posed. Recommendation: withdraw the C62 scale balance; if a block
gate is kept, it needs the sup-norm tent of FWA-6 *and* a bounded fusion length `R` (FWA-4.5).

---

## FWA-5. Gauge directions: the link control fails R13 at `b ~ xi`

**Proposition FWA-5.** In the link control, for every `b >= 5`,

    lambda_b  <=  24 (mu^2 + tau'_b) / (7 (b+1) (6 + mu^2)),      tau'_b = 2 - 2cos(pi/(b-1)).

Hence criterion (2), with the exact Wilson-graph penalty `B_b = (10 d_1 + 2 d_2)/c_0`, fails for
`b < b_nec(mu)` with `b_nec mu^2 -> 61.4` (table `link_control_threshold`): the window must be of order
`xi^2`, not `xi`.

*Proof.* Take the pure-gauge vector `f = grad(c_t delta_{x_0})`: `f = -c_t` on the three links based at
`(t, x_0)` and `+c_t` on the three links pointing into `x_0`, with `x_0 = (2, h, h)`, `h = floor((b+1)/2)`,
`c_t = sin(pi (t-1)/(b-1))`. It has no magnetic energy, so `f^T J f = 6 sum_t [(c_t - c_{t+1})^2 + mu^2 c_t^2]`
`= 6 (mu^2 + tau'_b) |c|^2`. Five of the six base points have depth 2 and one has depth 1, so
`sum f^2/w = (7(b+1)/4) |c|^2`. (Closed form checked against the dense matrix at `b = 5`.) ∎

**Reading.** A longitudinal (gauge-direction) mode has no spatial stiffness, so it can sit in the
low-weight layer at a spatial face without paying gradient energy: its weighted quotient is
`~ mu_g^2/(b+1)` instead of the hydrogen value `~ 4 mu/(b+1)`. The direction-blind scalar control hides this.
Criterion (2) at `b = C/mu_phys` therefore needs the gauge-direction relaxation scale to satisfy

    mu_g^2  >~  61 mu_phys / C,

which a Gaussian model with one common mass cannot do. For compact Wilson links this is plausible — the
orbit coordinate at a site is a one-dimensional `SU(2)` chain in time with coupling of order `beta`, so
`mu_g^2` should be a negative power of `beta`, far above `mu_phys ~ e^{-c beta}`; the *upper* bound
`lambda_b <= 256(72 + 3 log beta)/(beta (b+1))` of the label-dynamics round is exactly of this type.

**Identified missing lemma (`OPEN`, orbit-layer lemma).** For the Wilson conditional window law,
uniformly in the frozen exterior, functions of the temporal-gauge orbit coordinates of sites in the
depth-`k` layer have weighted single-link gap at least `c k beta^-p/(b+1)`. Without a *lower* bound of this
kind the window input (1) cannot be derived from any estimate on gauge-invariant modes alone; with it, the
gauge directions cost only `b >~ beta^p`. This is a compactness (non-Gaussian) input and is the precise
point where the massive Gaussian analogy stops.

---

## FWA-6. Which weights can work

**Proposition FWA-6.** (i) In every model, the weighted window constant satisfies
`lambda(w) <= min{w_i : w_i > 0}` (test a function of the single variable `i`). (ii) For the product tent
`w(u) = prod_j t(u_j)`, `(c_Sigma/c_0) min w - B < 0`, so the product tent never passes (2) in any model
(checked exactly for `3 <= b < 400`; asymptotically `c_Sigma/c_0 -> (3/2)^4`, `min w = (2/(b+1))^4`,
`B -> 48/(b+1)^2` on the scalar graph). (iii) A weight `0 <= w <= 1` on `{1..b}^4` with a jump of height
`h` across a face has `d_e >= h^2 b^3/2` and `c_0 <= b^4`, so each axial neighbour contributes at least
`h^2/(2b)` to `B`.

So flat windows (`h = 1`) need `b >~ xi^2`, as in FWA-4.4, and products of one-dimensional profiles are
excluded. What the criterion needs is a *ramp*: a weight rising from `1/l` at the faces to its plateau over
`l` layers has `B ~ C_g/(b l)` (`C_g = 8` on the scalar graph, `14 = 10 + 2*2` on the Wilson raw graph), to be
compared with a weighted constant that is at most the bulk gap. The sup-norm tent of R13 is the extreme case
`l = (b+1)/2`; FWA-7 shows that the optimal ramp is `1.76` correlation lengths, independently of `b`.

For an anisotropic box `b_1 x … x b_4` the sup-norm tent `w(u) = min_j (2/(b_j+1)) min(u_j, b_j+1-u_j)` keeps
`c_Sigma/c_0 -> 3` and has shift losses `d_delta/c_0 -> (15/2) sum_j delta_j^2/(b_j+1)^2`, additive over the
components of the shift (table `sup_tent_anisotropic`). With single-step blocks this is R13 on an anisotropic
box. With blocks fused over `R` time steps the temporal face is still governed by FWA-4.5: asymptotically the
gate needs `m^2 lambda_t > 14 (15/2)/(4*3) = 8.75`, i.e. `m >~ 9 R/nu` blocks at least (table
`fused_time_threshold`, columns `*_sup`; exact threshold `35 R/nu` at `R = 1`). A repaired C61 therefore
needs a ramped sup-norm weight **and** a bounded fusion length `R`.

---

## FWA-7. The trapezoid weight: the ramp only has to be 1.76 correlation lengths

Let `depth(u) = min_j min(u_j, b+1-u_j)` and, for `1 <= l <= (b+1)/2`,

    w_{b,l}(u) = min(depth(u), l) / l .

`l = 1` is the flat window and `l = (b+1)/2` the tent (the criterion is invariant under `w -> c w`). The
Knabe argument of R13 uses the weight only through `c_0`, `c_Sigma` and the shift losses, so it applies
verbatim. With `n_k = b+2-2k` the geometry is exact:

    c_Sigma = (1/l) sum_{k<=l} n_k^4,   c_0 = (1/l^2) sum_{k<=l} (2k-1) n_k^4,
    d_j = (1/l^2) sum_{k<=l} (n_k^4 - n_k^(4-j) (n_k-1)^j),

and for `b >> l`: `c_Sigma/c_0 = 1 + (4/3) l/b + …`, `d_1/c_0 = (1/(b l)) (1 + (7/3) l/b + …)`.

**Lemma FWA-7.1 (no boundary state below the critical ramp).** Let

    Lambda(l) = min_{g_0 = 0}  sum_{k=1}^{l-1} (g_k - g_{k-1})^2 / sum_{k=1}^{l-1} g_k^2 (l-k)/k

(`Lambda(1) = infinity`, `Lambda(2) = 1`, `Lambda(3) = (3 - sqrt 5)/2`, `Lambda(l) l^2 -> x_c^2 = 3.0942`, where
`x_c = e_N = 1.7590250020…` is the constant of FWA-2). If `mu^2 <= Lambda(l)`, then for every window size `b`
and every dimension

    mu^2  <=  lambda_min(W^{1/2} J W^{1/2})  <=  mu^2 + 4 sigma_b ,        W = diag(w_{b,l}).

*Proof.* Use the normal-line decomposition of FWA-3. On a line of length `D` with `omega_k = min(k,l)/l`,

    sum_k [(g_k-g_{k-1})^2 + mu^2 g_k^2] - mu^2 sum_k g_k^2/omega_k
        = sum_{k<=D} (g_k-g_{k-1})^2 - mu^2 sum_{k<=min(D,l-1)} g_k^2 (l-k)/k .

If `D >= l-1` this is at least `(Lambda(l) - mu^2) sum_{k<l} g_k^2 (l-k)/k >= 0`. If `D < l-1`, extend `g` by its
last value up to `l-1`: the gradient part is unchanged and the subtracted part only grows, so the same bound
applies. Summing over lines gives `f^T J f >= mu^2 sum f^2/w`. The upper bound is the lowest sine mode with
`w <= 1`. The limit of `Lambda(l) l^2` is the threshold problem `-g'' = x^2 g (1-t)/t` on `(0,1)`, which is the
equation defining `e_N`. ∎

So for ramps up to `x_c` correlation lengths the weighted window gap *is* the bulk gap, up to the
finite-size term `4 sigma_b`: the boundary layer carries no state below the continuum. For longer ramps a
hydrogen-like boundary state appears and the constant drops to `~ 2 mu/l` (FWA-2, FWA-3).

**Proposition FWA-7.2 (R13 with the trapezoid, scalar control).** Let `l_c(mu) = max{l : Lambda(l) >= mu^2}`
(`mu l_c -> x_c`). With `l = l_c` and `s = mu b`,

    gamma  >=  (c_Sigma/c_0) mu^2/kappa - 8 d_1/c_0                      (exact geometry),
    gamma kappa/mu^2  >=  1 - (8 kappa/x - (4/3) x)/s - O(1/s^2),   x = mu l_c
                      =   1 - 34.0/s - 149/s^2 - …                   (kappa = 8, x = x_c).

Consequently (tables `trapezoid_threshold`, `trapezoid_scaling`, `trapezoid_window_4d`):

1. criterion (2) holds for `b >= 39.3/mu` at `mu = 0.1` and for `b >= 38.2/mu` at `mu = 0.05` (asymptotically
   `38.0/mu`, the positive root of `s^2 = 34.0 s + 149`), and no ramp length at all passes for
   `b < 34.2/mu` (Rayleigh upper bounds; exhaustive over all windows and all ramps from flat to tent at
   `mu = 0.2` and `0.1`, on a grid at `mu = 0.05`). For the tent the same two numbers are `45.5/mu` and
   `39.6/mu`.
2. at `mu = 0.1` the certified fraction of the true gap is at least `0.411` at `b = 64 xi`, `0.714` at
   `128 xi`, `0.859` at `256 xi` and `0.930` at `512 xi`, within `0.05` of the Rayleigh upper bound over all
   ramps, and tends to `1`; the tent never exceeds `7.5%`.
3. direct four-dimensional eigenvalues of trapezoid windows lie in `[mu^2, mu^2 + 4 sigma_b]`; at `mu = 1`,
   `b = 39` the trapezoid (`l = 2`) certifies 6.2% of the true gap where the tent certifies at most 0.13%.

*Proof.* Lemma FWA-7.1 and the Knabe inequality with the exact `c_0`, `c_Sigma`, `d_1`. ∎

**Reading.** The 13-fold loss found in FWA-3 is a property of the tent, not of the method: most of the
tent's volume carries small weight, and its long ramp creates a boundary state at `2 mu/l`, far below the
bulk gap. With a ramp of `1.76 xi` the Knabe penalty only sees a thin shell, `B ~ C_g/(b l)`, and the
criterion returns the full local gap as `b/xi` grows.

**What it does not change.** (a) The minimal window: about 34–39 correlation lengths, against 40–45 for the
tent. The gain is in the certified fraction, not in the window size. (b) Gauge directions: in the link
control the pure-gauge trial of FWA-5 gives `l lambda <= 12 (mu^2 + tau'_b)/(7 (6 + mu^2))` for every ramp
`l >= 2` (`lambda <= (mu^2 + tau'_b)/(6 + mu^2)` for `l = 1`), while on the Wilson raw graph the criterion
requires `l lambda > sum_k (14 n_k^3 - 2 n_k^2)/sum_k n_k^4 >= 14/b - 2/b^2`. Hence
`b (mu^2 + tau'_b) > 49 (1 + mu^2/6)(1 - 1/(7b))` is necessary for every ramp: the criterion fails for all
`b < 49.0/mu^2` (table `link_control_trapezoid`, exhaustive over windows and ramps), and the orbit-layer
lemma is needed exactly as before. (c) Wilson: `OPEN`. The repaired window input reads

    sum_i w_{b,l}(u_i - z) ||(I - Pi_i) F||^2  >=  lambda Var(F),      lambda > 14/(b l) (1 + O(l/b)),

uniformly in the frozen exterior, with `l` about `1.76` relaxation lengths of the window dynamics (exact
required values: table `wilson_required_input`; for instance at `b = 34` the tent needs
`lambda > 0.02845`, which is 49.8% of its a-priori cap `2/(b+1)`, and the trapezoid with `l = 2` needs
`lambda > 0.2106`, 42% of its cap `1/l`). This is an almost unweighted finite-volume Poincaré inequality
with worst-case boundary, i.e. a finite-size condition of Stroock–Zegarlinski/Martinelli–Olivieri type at
the physical scale; nothing here proves it.

---

## Remark (risk, heuristic): topological sectors and microscopic-update gates

`CONJECTURE`-level, not used above. Gates that ask for a gap `>= c a^2` of a dynamics with update regions of
fixed lattice size (R13 with single links; BP at fixed `n`) see the topological charge `Q` as a test
function. If a single update changes `Q` with probability `r ~ a^p` and `Var Q = chi_t a^4` per site, the
Rayleigh quotient of `Q` is `~ a^(p-4)`, so the gate needs `p <= 6`. With `p = (11N/3) f`, `f` = dislocation
action over instanton action: for SU(2) Wilson the literature places `f` below `6/11` (dislocations dominate),
so `p < 4` and there is no obstruction; for SU(3) the measured dynamical exponent of `Q^2` is about 5
(`p ~ 9`), and such a gate would be false with periodic boundary conditions. Blocks of fixed *physical* size
or open boundaries avoid the issue. This limits the microscopic-update route to SU(2), which is the
project's stated scope.

---

## Consequences for the critical path

1. C62's `lambda_col >= 60/m` is not a viable target (FWA-4): explicit counterexample in the massive
   Gaussian control, any physical window. The obstruction is double: flat spatial weights
   (FWA-4.2/4.4) and, independently, the fusion length `R -> infinity` (FWA-4.5). Column fusion gives no
   shortcut in the control; with the weight repaired and `R` bounded the gate is R13 in block form.
2. R13 is scale-consistent in the scalar control at windows of about 40 correlation lengths (FWA-3), but
   it is rescued from gauge-direction modes only by compactness (FWA-5). A proof of its window input must
   contain an orbit-layer lower bound; a Gaussian or one-loop argument cannot supply it.
   R13 should be restated with the trapezoid weight (FWA-7): same proof, ramp of about `1.76 xi`, and the
   certified margin rises from at most 7.5% of the local gap to `1 - 34/(mu b)`. Any numerical window
   certificate should use this weight; with the tent a true gap is under-reported by a factor 13 or more.
3. Both points support the audit's priority A: a gauge-invariant, exterior-averaged block statement
   (BP) at physical scale. That formulation has no orbit modes and no worst exterior. It is, however, a
   global inequality: the finite-window reduction of R13 is given up, and what remains to be proved is a
   spectral gap of the block dynamics itself.
4. Not addressed here: the truth of any window input for Wilson at weak coupling.
