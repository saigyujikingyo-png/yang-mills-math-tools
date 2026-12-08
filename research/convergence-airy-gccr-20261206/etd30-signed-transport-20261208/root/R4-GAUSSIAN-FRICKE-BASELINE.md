# R4 — Nonzero local Fricke geometry has an explicit Gaussian baseline

**Status:** continuous SU(2) local diagnostic and a fully specified
Gaussian field control. Neither is identified with the interacting
Wilson measure. This result calibrates what a proposed non-Abelian
diagnostic can establish; it is not a counterexample to confinement.

## 1. The diagnostic question

ETD28's exact identity

\[
 1-\operatorname{Re}[v_i^{-1}v_j,v_i^{-1}v_k]
 =2\det G_{ijk}
\]

distinguishes commuting from noncommuting relative staples. H1–H5 need
genuine relative angular motion, not a gauge rotation. But does a
positive Gram minor, even after its ultraviolet scale is removed,
diagnose nonlinear nonperturbative dynamics? Test it on explicitly
Gaussian colour fluctuations before making that inference.

## 2. Exact group variables and a dominated tangent limit

Take independent `X_i in R^3` with law `N(0,sigma^2 I_3)` and define
unit quaternions for every value of the Gaussian variables, without a
hard truncation,

\[
 v_i^{(\beta)}=\exp(X_i/\sqrt\beta)
 =\left(\cos\frac{|X_i|}{\sqrt\beta},
 \frac{X_i}{|X_i|}\sin\frac{|X_i|}{\sqrt\beta}\right).
\]

At zero use the continuous limit. Subtracting the first column in the
exterior product gives

\[
 \beta^2\det G_{ijk}^{(\beta)}
 \longrightarrow |(X_j-X_i)\times(X_k-X_i)|^2=:J_{ijk}.
\tag{R4.1}
\]

This convergence holds in every finite `L^p`, not only pointwise.
Indeed the exponential map from Euclidean `R^3` to the round unit
three-sphere has differential norm at most one, so

\[
 \beta^2\det G_{ijk}^{(\beta)}
 =\beta^2|v_i\wedge(v_j-v_i)\wedge(v_k-v_i)|^2
 \le |X_j-X_i|^2|X_k-X_i|^2.
\]

The majorant has every Gaussian moment. This also proves the analogous
`L^p` tangent limit for the total Gram deficit.

Set `A=X_j-X_i`, `B=X_k-X_i`. Their covariance blocks are
`E AA^T=E BB^T=2sigma^2 I`, `E AB^T=sigma^2 I`.
Wick pairing gives

\[
 E|A|^2|B|^2=42\sigma^4,\qquad
 E(A\cdot B)^2=24\sigma^4,
 \boxed{EJ_{ijk}=18\sigma^4.}                           \tag{R4.2}
\]

For six such staples, with the original definitions of `D` and
`N=sum_(i<j<k) det G_ijk`,

\[
 \boxed{\lim\beta ED=45\sigma^2,\qquad
        \lim\beta^2 EN=360\sigma^4.}                   \tag{R4.3}
\]

Common left and right SU(2) rotations of all six exact staples leave
these Gram quantities unchanged. Randomizing that common local frame
does not remove the effect. It is actual noncommutative group geometry
in a Gaussian reference, rather than a raw-link gauge-coordinate
distance; it still does not certify a nonlinear interacting law.

## 3. Exact connected spatial calibration

To test whether simply using a connected diagnostic repairs the
inference, let each component of each `X_i(x)` be an independent copy
of a centered stationary scalar Gaussian field with covariance

\[
 E X_i^a(x)X_j^b(y)=\delta_{ij}\delta_{ab}C(x-y),
 \qquad C(0)=\sigma^2.
\]

For one triple define independent three-component fields

\[
 Y=(X_j+X_k-2X_i)/\sqrt6,\qquad
 Z=(X_k-X_j)/\sqrt2.
\]

They each have covariance `C I_3`, and

\[
 J=3\{|Y|^2|Z|^2-(Y\cdot Z)^2\}.
\]

Write `A_Y=|Y|^2-3sigma^2`, `A_Z=|Z|^2-3sigma^2`, and use colons
for Gaussian normal ordering at the stated covariance. The exact
orthogonal chaos decomposition is

\[
 J=18\sigma^4+6\sigma^2(A_Y+A_Z)+H,
\quad
 H=3\left[A_Y A_Z-
    \sum_{a,b}:Y_aY_b::Z_aZ_b:\right].                  \tag{R4.4}
\]

The middle term belongs to second chaos and `H` to fourth chaos.
Pairing only between the two sites gives

\[
 \boxed{\operatorname{Cov}(J(x),J(y))
   =432\sigma^4 C(x-y)^2+324 C(x-y)^4,}
 \qquad
 \boxed{E[H(x)H(y)]=324 C(x-y)^4.}                     \tag{R4.5}
\]

For an independent check on the constants: at one site
`|Y cross Z|^2/sigma^4` is the product of independent chi-squared
variables with 3 and 2 degrees of freedom. Its mean is 6 and second
moment 120. Thus `Var J=9(120-36)sigma^8=756sigma^8`.
The second-chaos contribution is `432sigma^8`, leaving `324sigma^8`
in fourth chaos, as R4.5 requires. Wick pairings then give their
respective spatial powers `C^2` and `C^4`.

A concrete massless control is the four-dimensional lattice Gaussian
field with covariance

\[
 C(x)=\int_{[-\pi,\pi]^4}
 \frac{e^{ik\cdot x}}{4\sum_{\mu=1}^4\sin^2(k_\mu/2)}
 \frac{d^4k}{(2\pi)^4}.
\tag{R4.6}
\]

Its point variance is finite and its long-distance decay is proportional
to `|x|^-2` (the low-momentum denominator is `|k|^2`). R4.5 consequently
has a nonzero `|x|^-4` leading connected term. Even after the second
chaos is subtracted, the remaining `|x|^-8` correlation is summable
on the four-dimensional lattice and still has no positive exponential
decay rate. Summability of such a composite correlation is therefore
not a spectral-gap certificate.

This Gaussian field supplies compatible spatial Gaussian variables,
**not** a construction of lattice gauge links whose all plaquettes
realize these stars with the Wilson weight. No such embedding is
claimed or needed for the diagnostic calibration. It does not compare
the actual Wilson signed response to a Gaussian response for free.

## 4. Return to the current gate

A usable physical non-Abelian input must specify which conditional
relative angular law differs from its Gaussian baseline, how its
side/source weights are retained, and how its signed contribution
accumulates across actual bands. A positive local `N`, a nonzero
connected `N` correlation, or even summability of a Wick-subtracted
probe alone pays none of these obligations. The exact H5 anchored
chain theorem remains a meaningful sufficient mechanism, but its
original-law embedding and actual anchor occupation remain OPEN.

## 5. Sources and checks

Actual primary retrievals after the diagnostic trigger:

- Munthe-Kaas, Verdier and Vilmart,
  [*A short proof of Isserlis' theorem*](https://www.unige.ch/~vilmart/paper_isserlis.pdf),
  Theorem 1 and its invariant-tensor derivation. We use the explicit
  finite pairing formula, not an external claim about Yang–Mills.
- Sheffield,
  [*Gaussian free fields for mathematicians*, arXiv:math/0312099v3](https://arxiv.org/pdf/math/0312099),
  Sections 3.1–3.2 on moments/chaos and 4.1 on harmonic crystals and
  Green functions. The massless Gaussian reference and its different
  measure are kept explicit.

The proof above derives all new constants. Executable exact Gaussian
pairing checks cover R4.2–R4.5; continuous quaternion controls check the
Fricke/tangent limits. They are algebraic/quadrature diagnostics, not
interacting Wilson Gibbs sampling, and they add no separate ETD count.
