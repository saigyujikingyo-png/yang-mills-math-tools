# Integration review of concurrent NEON-FUSION work

2026-12-06. During this independent audit the shared research branch advanced
from `fbeed8abdbeffeca1d283eb0dbfeedc198a72821` through
`a785bbf1e1114f64a0f66fa4aae70da12fd12a28` to
`5859f7263eeb60b63a3e9a436ab2bbbc879a26d1`. These commits added
`../NEON-FUSION.md` and `scalar/neon_fusion_checks.py`. They were fetched,
read and integrated by fast-forward before the new audit packet was
published. No concurrent contribution was overwritten or attributed to an
external model run in this session.

## 1. Compatible deductions retained

The following statements in the concurrent draft agree with the independent
audit here, under their explicitly stated finite-volume or conditional scope:

- The two-direction positive-transfer trace comparison and the exact
  `psi_0=psi_m+2F_m(T)-F_m(2T)` identity.
- The sharp full-spectrum purity estimate, including correct vacuum
  normalization and the requirement to use the complete trace.
- The signed Perron energy identity and the failure of absolute suppression
  to imply a relative physical gap.
- The regular-stratum Lott identity and the exact adjoint path-variance
  identity.
- The generalized charged-boundary eigenproblem `T0 u=lambda G u`, with
  `G=W^-2`, and its retained-space Schur complement when the omitted block
  is strictly positive at the chosen threshold.
- The conditional error-stable ascent arithmetic. Its gluing inequality is
  an assumption about the connected Wilson model, not a consequence proved
  by the scalar induction.

The present packet adds exact reconstruction of the tetrahedral data,
explicit tree/loop constants for the adjoint coercivity bound, the discrete
twisted doublet obstruction, and the endpoint observation operator.

## 2. A valid way to connect magnetic twists with electric parity

The concurrent section V2 supplies the extra change of quantization that
is necessary before speaking of an electric-parity ratio. At each of the
two spatial trace comparisons, let A be the positive transfer in THAT
direction and background, and C its commuting center involution. Define

    Z_+(N)=Tr[(I+C)A^N/2],
    Z_-(N)=Tr[(I-C)A^N/2],
    p=Z_-/(Z_++Z_-).

Then the insertion ratio is exactly `1-2p`. The two spatial comparisons give

    F_m(T)=-log(1-2p_1)-log(1-2p_2).                    (UF.1)

The p_i belong to distinct slice geometries/backgrounds; they are not the
electric-flux weights in the original temporal quantization. This distinction
resolves the apparent conflict with section 5 of `H3-TWIST-PURITY-AUDIT.md`.

If ell_+ is the true top eigenvalue of A in the even sector and
`||A_-||<=q ell_+`, q<1, then for integers 1<=k<=N,

    Z_-(N)/Z_+(N)
      <=q^(N-k) Tr[(A_-/ell_+)^k].                     (UF.2)

The proof uses the spectral power inequality in the odd sector and the
ground-state contribution in the even-sector denominator. Equation (UF.2)
is a sound target for a repaired H1-to-H3 connection. It explicitly requires
relative suppression against the actual even vacuum AND a normalized
density-of-states bound. Neither factor has been established for the required
four-dimensional physical boxes.

The single-well oscillator benchmark used illustratively in concurrent V2
is not a full-trace ultraviolet input. The doublet correction in this packet
must be applied before that numerical budget is used for an actual claim.

## 3. The midpoint clock is a useful strengthening of the H4 formulation

Let the actual coarse lag be 2m, and take the stationary three-time law
`(X_0,Y=X_m,X_2m)` of P. Conditional on the true midpoint Y, reversibility
and the Markov property make the endpoints independent and identically
distributed with kernel P^m. Let g=P^m w and observe only a gauge-invariant
dictionary F(Y) through the Gaussian channel. Then exactly

    V_w(t)=d_w/2+E Var(g(Y)|Z_t),
    d_w=1-||P^m w||^2.                                  (UF.3)

For the mark conditional-expectation operator

    M_t f=E[f(Y)|Z_t],

the terminal error is the positive operator

    C_mid=P^m(I-M_t^* M_t)P^m >=0,
    E Var(g(Y)|Z_t)=<w,C_mid w>.                         (UF.4)

The same source-relative integral and the same strict endpoint margin in
`H4-COARSE-CLOCK.md` yield the contraction. This construction is preferable
when an actual midpoint is available: it identifies the residual as a
prediction error, instead of assuming that a sum of endpoint coarse fields
achieves conditional independence.

For deterministic coarse labels, let Pi be conditional expectation onto
their sigma algebra and Q=I-Pi. Since the Gaussian mark depends only on
the labels,

    E Var(g|Z)=||Qg||^2+E Var(Pi g|Z).                    (UF.5)

If a label-recovery estimate with error epsilon and a physical leakage
bound `||Q P^m||<=theta` are established on the required domains, then

    ||C_mid|| <= epsilon+(1-epsilon)theta^2

for 0<=epsilon<=1. The premise about label recovery needs careful scope;
finite precision is not a uniform relative recovery guarantee for arbitrary
rare or highly oscillatory label functions.

The new `MIDPOINT-OBSERVATION-LEMMA.md` proves this obstruction for every
bounded finite-dimensional Gaussian dictionary on an infinite-dimensional
label space and supplies a retained-space repair which pays its cross term.

## 4. Finite-geometry diagnostic and ascent scope

The concurrent free-mode calculation at fixed T and spatial doubling
changes rho=T/L from 3 to 1.5. Its single-well oscillator purity increases
by about 796.24, not by at most eight. This is a diagnostic of the specified
free quadratic family, not an interacting Wilson counterexample. It usefully
rules out treating a volume factor as an automatic bound on the change in
this low-temperature spectral quantity.

The independent preprint checks in `FINITE-BOX-SOURCES.md` likewise found
that an accessible earlier theorem requires a spatial shape window. No
chimney-to-window propagation theorem has been established in this packet.
The doublet obstruction appears before that propagation problem and must
be resolved first.

## 5. Executed controls and attribution

The preserved upstream command was actually rerun without optimized-away
assertions:

    python -I -B scalar/neon_fusion_checks.py

Its output is recorded as `UPSTREAM-FUSION-CHECKS.txt`; the accompanying
`UPSTREAM-FUSION-REPLAY.json` records the script hash, command and outcome.
It includes exact rational purity/ascent controls and floating signed,
dephasing, generalized-Schur, Bessel and Gaussian diagnostics.

This execution is a replay of the concurrent program, distinct from the
eleven independently implemented/checkable scripts summarized in
`ROOT-REPLAY.json`. Floating residuals remain floating diagnostics; no
interval certificate, large-volume Monte Carlo or Lean build is claimed.
