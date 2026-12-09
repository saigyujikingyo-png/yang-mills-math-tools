# Actual low-energy physical sources: five returned estimates

The source space in this packet is the **complete** spectral range
\(E_\theta=1_{[\theta,1]}(A/\lambda_0)\) of the original finite Wilson
transfer, with every electric sector retained. It is not a fixed list of
polynomials chosen before looking at the transfer. See [CONTRACT.md](CONTRACT.md).

All analytic claims are **PROVED-DRAFT**. The new estimates concern
conditional excess, coupled action barriers and source motion. They do
not control staple Gram mismatch or prove a physical mass gap.

| Return | Paid estimate | Remaining limitation |
|---|---|---|
| [L1](L1-LOW-ENERGY-CONDITIONAL-EXCESS.md) | All-source cap restriction norm from a true selected-link kinetic-range approximation; an exponential tail at excess \(\delta\beta\). | Conditional alignment does not imply mutual staple alignment. |
| [L2](L2-COUPLED-BLOCK-BARRIER.md) | All-source probability of a genuine coupled-block action deficit, with mixed original plaquettes and the growing-degree cost retained. | No theorem that every relevant curved or topological configuration has a bounded-size improving block. |
| [L3](L3-JOINT-COLOR-OCCUPATION.md) | Joint total-degree thermal bound \(4D+3b\), joint kinetic admission and specified-private-set occupation. | The private factorization is conditional on the actual exterior only; it gives no independent band sampling. |
| [L4](L4-PHYSICAL-SCORE-REGULARITY.md) | Weighted score norm \(4\sqrt{\beta}/(\sqrt e\,\theta)\) and specified-link magnetic torque bound. | Small torque can coexist with a nonzero magnetic deficit. |
| [L5](L5-ADAPTIVE-MAGNETIC-TRANSPORT.md) | Finite adaptive motions with an explicit magnetic source factor, and a modulus for fixed link sets. | Restoring a bare pullback requires paying its real magnetic action multiplier. |

## Why the source admission is different from the inherited moment bound

For \(f\in\operatorname{Ran}E_\theta\), use the actual positive kinetic
cutoff \(A_J\) and define \(f_J=A_J A^{-1}f=M g_J\).
The original norm error is bounded by the ETD36 Perron-relative tail,
while \(g_J\) is a genuine conditional polynomial section. The full
exterior-dependent source Gram is therefore retained before averaging.
This turns a finite-degree thermal estimate into a uniform statement
about every vector in the specified physical spectral subspace.

It does not turn a kinetic feature bound into a bound on bare Fourier
coefficients. It also does not identify a conditional one-link excess
with curvature. The exact identity
\[
\beta\sum_{p\ni e}(1-W_p)=4\beta-|H_e|+r_e
\]
keeps the unbounded-in-beta staple mismatch term visible.

## Evidence

[checks.py](checks.py) passed with empty stderr. Its seed is 27092026.
The program distinguishes exact finite algebra/incidence from floating
continuous-Haar and finite-graph calculations. The root performs a fresh
unchanged-script replay; see [REPLAY.json](../REPLAY.json).

- 55 exact Cauchy matrices, 220 inverse-diagonal identities, 2,560 joint
  label cases and six exact tail-constant cases.
- 1,200 original-face incidence checks and 1,200 original-link field
  checks on three spatial tori. The stationary central-field guard
  supplies no new event credit.
- 960 Haar reference quaternion samples, 960 derivative comparisons,
  2,880 finite-shift comparisons and 960 difference comparisons. These
  are reference integral/kernel diagnostics, not a Wilson Gibbs chain.
- 24 complete polynomial thermal/MGF matrix checks, including every
  interference term in the stated bases.
- Five actual continuous four-edge physical face models at beta
  1, 4, 16, 64 and 256, with full retained spectral-window Grams for
  three thresholds. Representation truncation and Haar quadrature here
  are floating diagnostics, not interval-certified complete spectra.

At moderate beta many analytic cap bounds clip at one. The program
records this rather than treating them as a nontrivial numerical
confinement result. Separate log-domain evaluations show when the
displayed asymptotic bound becomes nontrivial; they are evaluations of
the proved formula, not new physical data.

[EVENT-LEDGER.json](EVENT-LEDGER.json) records five executed linked returns
and four retained new events. L4's physical Sobolev mechanism overlaps
incoming ETD38 SD1; its direct kernel/constant supplements receive zero
new credit. The proofs and unchanged-script replay remain preserved.
[SOURCES.md](SOURCES.md) records primary proof reading scopes.
Internal reviews of L1/L3 and L2/L4/L5 are linked by the root
[REVIEW.md](../REVIEW.md); no outside model or Lean execution is claimed.
