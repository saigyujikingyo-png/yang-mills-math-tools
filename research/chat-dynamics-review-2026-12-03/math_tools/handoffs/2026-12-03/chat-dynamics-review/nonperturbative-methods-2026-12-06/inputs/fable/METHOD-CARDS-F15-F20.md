# Method cards F15–F20 (Fable, COL-87–98 cold audit, 2026-12-06)

Numbering continues the local `F` series (`METHOD-CARDS-F1-F5.md`, `PROPOSALS-F6-F9.md`,
`METHOD-CARDS-F10-F14.md`). Each card carries the four review fields of the repository. Sources and
proofs are in `AUDIT-COL87-98.md`; test ids refer to `col87_98_audit/`. **No mass gap is claimed.** F15,
F18, F19 and F20 are proved tools with stated scope. F16 contains proved identities, one `CONJECTURE`
(`OPEN`) and a measurement protocol. F17 is a review gate, in the sense of the shadow gates of F6.

## F15 — Window form of a boundary-tilt criterion; the balanced-event witness (Lemma W, Theorem W)

For a stationary reversible chain, tilting the slices at times `-m` and `m` by `f >= 0` changes the law
of a time window `[t1, t2]` inside `(-m, m)` by the density `(P^bL f)(X_t1) (P^bR f)(X_t2)/c`, where `bL`,
`bR` are the two buffers. Every observation of the window therefore has
`TV <= TV^W = (1/2) E|u(X_t1) v(X_t2)/c - 1|`, with equality up to `(e^(2D) - 1)/2` when it records the cells
of both end slices. With `x = e^(-gamma)` the norm of `P` on centred functions, in the class of COL-97
`TV^W <= (x^bL + x^bR)/2 + 2 x^(bL+bR)`, so `TV <= 1/8` as soon as `gamma min(bL, bR) >= 2.268`; conversely
`TV <= 1/8` for the class and the cells of one slice forces `m d_1(w) >= (1 - (32/49) e^(2D))/4` for every
centred normalised `w`, which is `17/196` for `D = 0`. For a balanced invariant event `A` (`pi(A) = 1/2`),
`TV^W >= P(X_t in A | X_-m in A, X_m in A) - 1/2`. Source: sections 2.2–2.5.

- 正向衔接: any hypothesis of the form "boundary data at distance `b` change a local label law by at
  most `eps`" is read off as a two-sided statement about the gap at the scale `b`, with no label
  structure. The last inequality is a Monte Carlo observable: the persistence of a balanced
  gauge-invariant event across a buffer, given the event at both ends (sign of a plane-averaged spatial
  Polyakov loop; sign of a centred smeared plaquette). It produced the two quantifiers that the
  criterion of COL-97 needs: a buffer of fixed physical length, and volumes above the confinement
  length.
- 怀疑派核查: Lemma W and Theorem W have one reader. Part (a) of the theorem uses the gap, which is the
  unknown; nothing is reduced. The constants `2.268` and `0.0953` are not sharp: exact examples put
  natural witnesses between `0.96` and `1.7` correlation times. For a balanced event the class condition
  `c = 1 - q_(2m) >= 1/2` has to be checked. Part (ii) of the lemma needs the ratio bound inside a cell,
  `D <= 2 beta N eta`, which is extensive in the number of links. The four-dimensional data are short
  runs on `L^3 x 40` with a periodic time direction.
- 反例或否证条件: a reversible chain, a window and an observation of it with `TV > TV^W`; a member of the
  class with `x^min(bL, bR) <= 0.10355` and `TV^W > 1/8`; a chain in which the criterion holds for the
  class and the cells of one slice while `m d_1(w) < 17/196` for some `w`; a four-dimensional box below
  the confinement length in which the centre-odd witness shows no persistence.
- 复算入口: `python3 -B col87_98_audit/check_col96_98.py` (W0–W9, Z1, Z2; about 30 seconds) and
  `python3 -B col87_98_audit/wilson_box.py` (B0–B2; about five minutes).

## F16 — Rate profile of a posterior clock: source-relative rate, jump index, barrier profile (Lemmas J1–J3)

Along the synchronous clock the rate per unit of precision is the source-relative posterior covariance,
`G(t) = -d log V/dt = E|Cov(U, S | Z_t)|^2 / E Var(U | Z_t)`; in terms of the noise `xi` of the marks,
`t G(t) = E|Cov(U, xi | Z_t)|^2 / E Var(U | Z_t)`. The integral `J = log(V(start)/V(end)) = log((2 - d)/d)`
is the same for every clock along which `V' = -R`: a clock redistributes the rate and cannot lower it. A
barrier certificate of the type (94.7) is feasible exactly when the barrier dominates
`lambda_max(R(u), b(u) V(u))`, the largest rate over the span, at every clock time; a constant barrier
therefore pays `beta sup G` and a barrier profile pays `int b lambda_max du`. Two numbers tell a seam
that moves by small steps from one that moves by jumps: the jump index
`T_w = beta G_sync(beta) = 2 beta R(beta)/d(w)` (of order one against of order `beta`) and
`V(beta/2)/V(beta)` (at most 2 to 3 against `e^(c beta)`). Source: sections 3.3–3.7, 5.5.

- 正向衔接: replaces the `u`-independent barrier of (94.7)–(94.9), which in the solvable model costs
  `1.9` to `17` times the true `J_s`, by a profile `A(u)`. Under the `CONJECTURE` `t G(t) <= C` for
  `t >= theta_0 = O(1)` (`OPEN` in four dimensions; stated for both clocks), Lemma J1 gives
  `J <= theta_0 sup_(t <= theta_0) G + C log(beta/theta_0)`, so the part of `J` that is linear in `beta`
  has to be earned at precision below `theta_0`. Measuring `T_w` and `V(beta/2)/V(beta)` for plaquette
  and smeared sources decides between the two pictures, whichever way it comes out. Lemma J3 gives the
  two end values that any barrier must dominate.
- 怀疑派核查: the lemmas have one reader. The conjecture rests on the two-dimensional Wilson circle,
  where the links are independent and there is no magnetic term, and on a heuristic; a log-concave
  hidden law satisfies it for a trivial reason and a single Ising link violates it, so it is a property
  of the model and not of the seam identities. The equivalence of the certificate with its conclusion
  means that neither (94.7) nor the profile form reduces the problem: they are ways of writing
  `G_U(u) <= A(u)`. No four-dimensional posterior was sampled.
- 反例或否证条件: a four-dimensional soft source with `T_w` of order `beta`, or with `V(beta/2)/V(beta)`
  growing exponentially in `beta` (then the seam is jump-like, a constant barrier is the right shape and
  the proposal is moot); a clock with `V' = -R` whose integral differs from `log(V(start)/V(end))`; a
  span and a constant above `sup_u lambda_max(R(u), b(u) V(u))` for which (94.7) has no locally bounded
  multiplier.
- 复算入口: `python3 -B col87_98_audit/check_col93_95.py` (L2, L3, L5, L7, L8, C1, C2; about five
  minutes) and `python3 -B col87_98_audit/check_col87_89.py` (H19f, H20 for the path independence).

## F17 — Positive-control gate: the Wilson circle (Proposition J4, section 2.4)

The ordinary Wilson model on a circle of `N` links (two dimensions) is solvable at the level the
packets need. The stationary pair is a product over links;
`P chi_j = (I_(2j+1)(beta)/I_1(beta))^N chi_j` on class functions of the holonomy, so
`gamma = -N log k -> 3N/(2 beta)`; and for the holonomy source at every precision vector
`V_s(tau) = (1 + k^(N s))/2 - k^(2 N r) prod_e mu(tau_e)`, with one function `mu` of one link. The model
has a gap and a continuum limit in the units of the two-dimensional theory. Gate: a hypothesis or a
certificate that is expected to hold in four dimensions because the model has a gap must hold here
with the same quantifiers, and its budget here must be of the order of the truth. Source: sections
2.4, 3.5.

- 正向衔接: the complement of the shadow gates of F6. A shadow (compact `U(1)`, Ising rows, the mixture
  of 95a) shows that an argument proves too much; the positive control shows that a hypothesis asks too
  much or that a budget loses too much. In this audit: the quantifier `m >= s + 2` of COL-97 fails the
  gate (`TV = 0.38`, `0.49` at `beta = 40`, `160`); the constant barrier passes it only with a budget
  `1.9` to `17` times the truth; the barrier profile passes it with a loss as small as one likes. The
  clock is available in closed form, so a new certificate shape can be evaluated on it in seconds.
- 怀疑派核查: the model is ultraviolet trivial: independent links, no magnetic term, and a gap that
  comes from compactness alone (the rotor gap). Passing the gate says nothing about four dimensions.
  Failing it is informative only for statements whose proof would not use the magnetic term or the
  dimension. Parts (ii) and (iii) of Proposition J4 are leading-order statements, and the one-link
  inequality `t mu'(t) + mu(t) <= (1 + k)/2` behind `t G(t) <= 1` is verified numerically, not proved.
- 反例或否证条件: a precision vector at which the product formula disagrees with a direct computation
  of the posterior variance of the holonomy source; a coupling at which `t G_sync(t) > 1`; a certificate
  that fails here and is nevertheless proved in four dimensions by an argument that does not use the
  magnetic term (then the gate is too strict and should be dropped).
- 复算入口: `python3 -B col87_98_audit/check_col96_98.py` (Z1, Z2: the boundary criterion) and
  `python3 -B col87_98_audit/check_col93_95.py` (C1, C2: the clock; C3: the product formula on a `Q8`
  circle against the joint posterior).

## F18 — Trace and harmonic identities for loop frames (Lemmas K′, HM; Proposition V)

For non-zero vectors `w_1, …, w_k` of `R^3`, not all parallel, with `M = (tr W) I - W`, `W = sum w_i w_i^T`
and `N_i = n_i^T M n_i` at the axes `n_i = w_i/|w_i|`: `tr(M^-1) + (k - 3)/tr W <= sum_i 1/N_i`, with
equality for `k = 2` and for orthogonal axes. For a loop `j` and an axis `n` that does not depend on the
loop, `X_j = g_j |(I - Ad H_j) n|^2 = 4 g_j |Pi_(E_e) z_e|^2/r_e^2` for every edge `e` of the loop, with
`Pi_(E_e)` a rank-two projection that depends on `n` and on the other three links only; hence
`1/X_j = (1/4) sum_e |Pi_(E_e) z_e|^-2`. Source: section 5.4.

- 正向衔接: removes both selections in 88a (the longest axis and the edge of smallest radius). The
  vertical forcing bound becomes `tr(L_v^-1) <= (1/4) sum_(48 choices) (|Pi_E z_e|^2 + |Pi_F z_f|^2)^-1`,
  with `1/4` sharp, and the constants of (88.4), (88.9), (88.10) drop from `288`, `34560`, `69120 C_*`
  to `8`, `784`, `1568 C_*`. The harmonic identity applies to any loop of any length and to any quantity
  that is a function of a holonomy through one fixed axis.
- 怀疑派核查: two readers and two independent codes (H2e, H10–H12; X1–X3). The improvement is a
  constant: (88.9)–(88.10) still pay an integrated local label-error term of order `beta C_*` in
  invariant units and do not bound `J_rand`. Lemma K′ does not replace Lemma K for tail bounds (it gives
  `lambda_v >= min_i (X_j + X_k)/3`, Lemma K gives `/2`). The factor in (88.10) rests on the label-loss
  constant `C_*`, whose application to the residual of `W_+` was not re-derived.
- 反例或否证条件: vectors with `tr(M^-1) + (k - 3)/tr W > sum_i 1/N_i`; a loop, an edge and an axis for
  which `X_j` differs from `4 g_j |Pi_(E_e) z_e|^2/r_e^2`, or for which the plane depends on `z_e`; a vertex
  frame with `tr(L_v^-1)` above the 48-term sum with the constant `1/4`.
- 复算入口: `python3 -B col87_98_audit/check_col87_89.py` (H2e, H10a–H10c, H11b, H12, H27; about 30
  seconds) and `python3 -B col87_98_audit/recheck_forks.py` (X1–X3).

## F19 — Cap ceiling with sampled anchors (Lemma G)

In a guarded scheme whose frames are functions of anchor and horizontal cells, the frame of a
non-anchor slot does not read the link of that slot. Given all other links that link is tilted Haar
with field at most `6 beta`, and the ball centred at the mode is extremal among balls of the same
radius, so each cap bit has conditional probability at most `p = cap(6 beta, r)`, with
`cap(kappa, r) <= F_3(r sqrt(kappa))/(1 - 3/(4 kappa))`. A free slot needs the bit at itself and at its
non-anchor neighbours: `E[1 - f_keep] <= (1 - a_B) p^3` for aligned anchors. Source: sections 4.3, 4.4.

- 正向衔接: extends the ceiling of F13 from fixed-centre guards (COL-86, COL-89) to the transported
  anchors of COL-91, where the packet had excluded it. One number per scheme, the cap radius in
  standard deviations `x = r sqrt(6 beta)`, says whether anything is deleted: for COL-91 the ceiling is
  below `5.3e-11` for `beta <= 10`, and deletion starts between `beta = 10^3` and `10^4` on a small
  lattice. It also dates the bounds: (91.3)–(91.4) bind for `beta > 2.3e9` and `beta > 5.9e11`.
- 怀疑派核查: an upper bound on the deleted fraction, not an estimate and not a statement about the
  transfer operator. Part (iv) is stated for aligned anchors; for an arbitrary division the exponent is
  at least 1. The heat-bath data behind the onset are four configurations per coupling on `6^3 x 12`
  with a cold start. The true onset (`B^3`?) is `OPEN`.
- 反例或否证条件: a guarded scheme with frames independent of the slot link whose free fraction exceeds
  `(1 - a_B) cap(6 beta, r)^(|G_v|)`; a ball of radius `r` with more mass than the ball at the mode; a
  frame rule of 91a that reads a non-anchor link.
- 复算入口: `python3 -B col87_98_audit/check_col90_92.py` (K27, K28, K30–K32; about 30 seconds) and
  `python3 -B col87_98_audit/recheck_forks.py` (X5, X7).

## F20 — Averaged posterior covariance by comparison with an explicit estimator (Lemma E, section 5.6)

For marks `Z_e = tau_e S_e + B_(tau_e)` and any joint law of the hidden variables, the observation
`Z_e/tau_e` is an estimator of `S_e` with mean square error `4/tau_e`, and the conditional mean is the
best one. Hence `E tr Cov(S_e | Z) <= min(E|S_e - E S_e|^2, 4/tau_e)` and, for every fixed direction, also
a collective one, `E Var(a.S | Z_t) <= 1/t`. In terms of the noise, `E Cov(xi | Z) <= I`. Source: sections
5.5, 5.6, 3.3.

- 正向衔接: the averaged form of the pointwise bound `Cov(S | z) <= (C/t) I` that 87b refutes, valid in
  every volume and for every model. It orders what is missing for the clock into three statements
  about one matrix, the posterior covariance of the noise: pointwise in `z` (false: `(beta/2) I` at
  `z = 0`, `t = beta`), source-weighted (`OPEN`; it is the hypothesis of Lemma J2 and implies
  Conjecture AD for `l = e`), and unweighted (this card). The same comparison gives a bound for any
  functional for which an explicit estimator is available.
- 怀疑派核查: the bound is trivial in its proof and it is not the one the clock needs: `c` and `C` are
  dependent, and the source may put its gradient on the observations at which the posterior is still
  spread out. The consequences of the source-weighted form (`t G(t) <= C`, Lemma J2) hold in the Wilson
  circle and fail for a single Ising link, so no argument of this generality can give it. Conjecture AD
  is weaker than the source-weighted form (the Ising link satisfies it with a coefficient of order
  `1/beta`) and its evidence is from one-link models only.
- 反例或否证条件: for Lemma E, a model and a precision with `tau_e E tr Cov(S_e | Z) > 4` (the proof is
  two lines, so this would be an error in the setting). For the source-weighted form: a soft
  four-dimensional source with `E[c^T C c]` of order `E|c|^2` at precision of order `beta` (a jump-like
  seam, F16). For Conjecture AD: a source whose gradient lives at precisions of order `beta` on
  configurations whose posterior covariance stays of order one.
- 复算入口: `python3 -B col87_98_audit/check_col87_89.py` (H7b, H7c, H19g, H20) and
  `python3 -B col87_98_audit/recheck_forks.py` (X4).
