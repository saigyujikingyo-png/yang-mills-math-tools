# Method cards F1–F5 (Fable window audit, 2026-12-05)

Numbering is local to this packet (`F`), to avoid collision with the Chat-side `M` series.
Each card carries the four review fields of the repository (`CARD_REVIEW` in `math_tools/library.py`;
`RESEARCH_CYCLE.md` on the research branches).

## F1 — Boundary-layer reduction of a weighted window gap ("lattice hydrogen")

When a finite-window weight vanishes linearly at the faces, the weighted Rayleigh quotient is controlled
by a one-dimensional problem with potential `1/y`; for a massive nearest-neighbour Gaussian field the sharp
half-line constant is `mu sqrt(4 + mu^2)` (ground state `y r^y`), and the free-end constant is
`e_N mu`, `e_N = 1.7590250020…` (root of a Kummer-function equation). Source: MATH.md FWA-2, FWA-3.

- 正向衔接: gives the exact size of the window input of PR #1 round 13 in its own control: minimal
  window `39.6/mu <= b_* <= 45.5/mu`, best certified fraction 7.5%; replaces the sufficient `16384/mu`.
- 怀疑派核查: the bracket is two-sided and checked against direct 4D eigenvalues, which lie 1–8% below
  the upper bound (edge and corner states). The closed form of `e_N` rests on a continuum
  Hellmann–Feynman argument; the lattice values converge to it (`e_N(0.01) = 1.75905`).
- 反例或否证条件: any 4D window eigenvalue outside the bracket of FWA-3, or a tridiagonal eigenvalue
  contradicting `E = mu sqrt(4+mu^2)`, falsifies the card. It says nothing about Wilson.
- 复算入口: `python3 -B calibrate.py --only=fwa2,fwa3`; tables `hydrogen_1d`, `hydrogen_free_end`,
  `window_threshold`, `window_4d`.

## F2 — Scale test of a finite-window gate in the massive Gaussian control

Before spending compute on a proposed sufficient window condition, evaluate it exactly on the massive
Gaussian field with `mu = a m_phys` and ask for which window sizes it can pass. A gate that needs windows
growing faster than `1/mu` is not a physical-scale gate. Source: MATH.md FWA-4.

- 正向衔接: applied to COL-61/62: the derived gate needs `b_s > 2.1e4/mu^4`, the directly certified
  variant `b_s > 35/mu^2`; `lambda_col >= 60/m` fails for every fixed physical window; and, for any
  spatial weight, blocks fused over `R` time steps need time extent `>= 30 R^2/nu` (FWA-4.5), so
  `R -> infinity` is excluded.
- 怀疑派核查: the control is direction-blind and Gaussian; failing it does not disprove the gate for
  Wilson, it shows the gate is stronger than a mass gap. The Wilson statement stays `OPEN` (conjectured
  bound `lambda_col <= C(1/b_s^2 + a^2)`). In FWA-4.5 the constant 30 is tabulated (exhaustive scan at
  `sigma = 0`, `R nu <= 1/8`), not proved for all parameters; items 1–3 of the proposition are proved.
- 反例或否证条件: a parameter set `(mu <= 1, b_s, m, R)` with `Gamma > 0` and `b_s < 2.1e4/mu^4` in the
  scalar control falsifies FWA-4.2; an exact column gap different from Lemma FWA-4.1 falsifies the lemma;
  a fused window with `m^2 lambda_t > 14` and `2mR < 30 R^2/nu` (`R nu <= 1/8`) falsifies the table.
- 复算入口: `calibrate.py --only=fwa4,fwa4t`; tables `col62_scale_balance`, `col61_first_pass`,
  `col61_direct_variant`, `fused_time_bound`, `fused_time_threshold`.

## F3 — Gauge-direction probe (link control)

Test a raw-link window criterion on a massive Gaussian *link* field with the Wilson interaction graph.
Pure-gauge vectors have no magnetic stiffness and can occupy the low-weight boundary layer. Source: FWA-5.

- 正向衔接: shows that round 13's criterion needs `b >~ 61/mu^2` (tent) or `b >~ 49/mu^2` (any trapezoid)
  when gauge directions are only as heavy as physical ones, and isolates the missing compactness input
  (orbit-layer lemma, `OPEN`).
- 怀疑派核查: the bound is a single explicit trial vector, checked against a dense matrix at `b = 5`;
  it is an upper bound only. Whether Wilson's orbit modes are heavy enough is not proved here.
- 反例或否证条件: a dense-matrix `lambda_min` above the stated trial quotient, or an interaction degree
  other than 14, falsifies the card. For Wilson, a frozen exterior on which orbit-coordinate functions
  relax slower than `35/(b+1)^2` at `b ~ C/mu_phys` would falsify the window input itself.
- 复算入口: `calibrate.py --only=fwa5,fwa7`; tables `link_control_threshold`, `link_control_trapezoid`.

## F4 — Weight admissibility rule for Knabe-type sums

`lambda(w) <= min w` in every model; a boundary jump `h` costs `h^2/(2b)` per axial neighbour; a ramp of
`l` layers costs `C_g/(b l)`. Hence product tents never pass, flat indicators need `b >~ xi^2`, and the
weight must be a function of the sup-norm depth with a ramp. Source: FWA-6.

- 正向衔接: gives the corrected (sup-norm, anisotropic) form of the COL-61 weight with penalties
  `(15/2)/(b_j+1)^2` per unit shift in direction `j`, and the design rule behind F5.
- 怀疑派核查: (i) is model independent; (ii) is checked exactly only for `b < 400` (asymptotics clear);
  the anisotropic constants are continuum limits, compared with exact sums on a few boxes only.
- 反例或否证条件: any model and window with `lambda(w) > min w`; a product tent with positive
  `(c_Sigma/c_0) min w - B`.
- 复算入口: `calibrate.py --only=fwa6,fwa4t`; table `sup_tent_anisotropic`.

## F5 — Critical-ramp trapezoid weight

Replace the tent by `w_{b,l} = min(depth, l)/l`. If `mu^2 <= Lambda(l)` (a tridiagonal eigenvalue,
`Lambda(l) l^2 -> x_c^2`, `x_c = e_N = 1.759…`) the boundary layer carries no state below the bulk gap:
`mu^2 <= lambda_min(W^{1/2} J W^{1/2}) <= mu^2 + 4 sigma_b` for every `b` and dimension. The Knabe penalty
is then `8 d_1/c_0 ~ 8/(b l)`. Source: MATH.md FWA-7.

- 正向衔接: R13 with this weight certifies `gamma kappa/mu^2 >= 1 - 34.0/(mu b) - …` in the scalar control
  (41% at `64 xi`, 71% at `128 xi`), against at most 7.5% for the tent, with no change in the proof.
  Any numerical Wilson window certificate should use a ramp of about 1.76 relaxation lengths.
- 怀疑派核查: Lemma FWA-7.1 is a proof (normal-line decomposition, exact identity). The thresholds
  `39.3/mu` (sufficient, exact geometry) and `34.3/mu` (necessary, Rayleigh upper bounds over every ramp
  length) are tabulated, the latter exhaustively only for `mu >= 0.1`. The gain is in the scalar control;
  gauge directions (F3) and Wilson are untouched.
- 反例或否证条件: a window `(b, l, mu)` with `mu^2 <= Lambda(l)` and 4D eigenvalue below `mu^2`; a ramp
  passing criterion (2) below `33/mu` in the scaling regime.
- 复算入口: `calibrate.py --only=fwa7`; tables `ramp_threshold`, `trapezoid_threshold`,
  `trapezoid_scaling`, `trapezoid_window_4d`.
