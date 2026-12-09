# EX2 — Complete physical replica posteriors can lock in a gapped model

**Final strict event credit: 0.** Incoming ETD38 R3 at
da43e85e6c456b289f5b06a260bd3ed579876578 contains the same complete
massive Gaussian matching-lock obstruction and exact affinity.
The additional worst-row and compact controls remain useful refinements
but do not restore event credit. See LATE-INTAKE-ETD38.md.

2026-12-09. Status **PROVED-DRAFT**. The Gaussian and compact product
models below are controls, not replacements for interacting four-dimensional
Wilson theory. Their role is to test a proposed implication about EX1's
physically matched posterior, under exactly that posterior's own positive law.

## Obstacle and primary mechanism

EX1 removes the neutral-spectrum mismatch, but a tempting next step is to
prove that `|ξ_N|` is bounded away from one on most actual row mass. The
Mehler/Hermite mechanism (Teuwen, arXiv:1509.05702v2, §1–2) permits a
complete gapped control, including every source mode. The calculation
below derives the association affinity and shows that this unsigned route
can fail without a slow physical mode or a gauge-coordinate discrepancy.

## 1. Dimension-independent physical gap, dimension-dependent association

Let `π=γ_d` be standard Gaussian probability on `R^d`. For fixed `0<ρ<1`
take the Ornstein–Uhlenbeck transfer

\[
P_\rho f(x)=\mathbb E f(\rho x+\sqrt{1-\rho^2}Z),\qquad
p_\rho(x,y)=(1-\rho^2)^{-d/2}
\exp\!\left[\frac{\rho x\cdot y-\rho^2(|x|^2+|y|^2)/2}{1-\rho^2}\right].
\tag{1}
\]

The complete Hermite basis has eigenvalues `ρ^|α|`; hence
`||Pρ|1⊥||=ρ` in every dimension. One can set `ρ=e^(−mτ)` with a fixed
positive physical mass `m` and time `τ`. This is a genuine full-spectrum
gapped control rather than a finite selection of Gaussian observables.

For completeness, the generating function
`exp(tx−t²/2)=Σ H_n(x)t^n/n!` proves the spectral assertion directly:
conditional Gaussian integration sends it to
`exp(ρtx−ρ²t²/2)`, so coefficient comparison gives `Pρ H_n=ρ^n H_n`.
Integrating two generating functions gives `exp(st)`, hence orthogonality
and squared norm `n!`. Tensor products give the displayed multivariate
eigenvalues. If an `L²(γ_d)` function is orthogonal to all these
polynomials, its Gaussian-weighted Laplace transform is entire (local
domination follows from Cauchy–Schwarz and Gaussian exponential moments)
and all its Taylor coefficients vanish. Evaluating on imaginary arguments
gives a zero Fourier transform for its finite signed density, so the
function vanishes almost everywhere. Thus no unlisted source modes evade
the claimed norm.

Under EX1's actual even pair law let `α` and `γ` denote the direct and
crossed association densities. Direct substitution gives

\[
\xi(x,y)=\tanh\!\left[
\frac{\rho}{2(1-\rho^2)}(x_1-x_2)\cdot(y_1-y_2)\right].
\tag{2}
\]

Since `ξ²` is invariant under exchanging `y1,y2`, its expectation under
the even mixture equals its expectation under the direct association.
For any two probability densities `α,γ`, elementary arithmetic gives

\[
\mathbb E_{(\alpha+\gamma)/2}(1-\xi^2)
=\int\frac{2\alpha\gamma}{\alpha+\gamma}
\leq\int\sqrt{\alpha\gamma}.
\tag{3}
\]

For the Gaussian pair, use normalized differences
`U=(x1−x2)/√2,V=(y1−y2)/√2`. The direct and crossed laws of `(U,V)`
have correlations `ρ` and `−ρ`; the sum coordinates have the same law
in both hypotheses. In one coordinate, the geometric mean of the two
joint densities integrates to `√(1−ρ²)`: its exponent is
`−(u²+v²)/(2(1−ρ²))`, with prefactor
`1/(2π√(1−ρ²))`. Products therefore give the exact affinity

\[
\int\sqrt{\alpha\gamma}=(1-\rho^2)^{d/2}.
\]

Combining with (3),

\[
\boxed{\quad
\mathbb E_{q^{\rm ev}}\xi^2\geq1-(1-\rho^2)^{d/2}
\longrightarrow1,
\qquad \|T\|=\rho<1.
\quad}
\tag{4}
\]

Also `E(1−|ξ|)≤(1−ρ²)^(d/2)`. The same inference holds in probability
by Markov's inequality. The replica association becomes almost perfectly
identifiable while the complete physical contraction stays fixed.

## 2. Even all finite posterior powers have a worst-row obstruction

Fix `x`. Conditional on the normalized difference `U`, the two hypotheses
for `V` are Gaussian with means `±ρU` and covariance `(1−ρ²)I`. Their
conditional affinity is

\[
\exp\!\left[-\frac{\rho^2|U|^2}{2(1-\rho^2)}\right].
\]

Thus the row posterior second moment obeys

\[
J_\rho(x)\geq
1-\exp\!\left[-\frac{\rho^2|x_1-x_2|^2}{4(1-\rho^2)}\right],
\qquad \operatorname{ess\,sup}J_\rho=1.
\tag{5}
\]

For the powered physical exchange channel in EX1, replace `ρ` by
`ρ^(2k)` in (5). Transporting by the actual even kernel still leaves
essential supremum one. Indeed that transition sends the difference to a
mixture of Gaussians centered at `±ρ^(2k)(x1−x2)` with a fixed covariance;
the expectation of `exp(−c|difference|²)` tends to zero as
`|x1−x2|→∞`. Consequently, for **every finite k**,

\[
\|Q_{2k}J_k\|_\infty=1,
\]

although the physically matched `||T_1||=ρ`. The inherited pointwise
posterior-power certificate can be vacuous on a model whose complete gap
is already known. This is a defect of that sufficient certificate, not a
counterexample to its inequality.

## 3. A strictly positive compact control

The large-dimensional saturation is not caused only by Gaussian tails.
On a single two-state probability space with uniform measure use
`pρ(x,y)=1+ρxy`, `x,y=±1`. It is strictly positive and has eigenvalues
`1,ρ`. For `d` independent coordinates the complete centered norm is
again `ρ`. In one coordinate the association affinity is exactly
`1−ρ²/2`: with probability `1/2` the two input states coincide and the
two hypotheses agree; otherwise their conditional affinity is `1−ρ²`.
Hence

\[
\mathbb E\xi^2\geq1-(1-\rho^2/2)^d,
\qquad \|T\|=\rho.
\tag{6}
\]

Atomic diagonal states are kept, as required in EX1.

There is also a continuous compact SU(2) control. With probability Haar on
`S³`, let `pβ(x,y)=exp(βx·y)/F0(β)`, at any fixed `β>0`. Its complete
Peter–Weyl spectrum is `I_(n+1)(β)/I1(β)` and its centered norm is
`I2(β)/I1(β)<1`. For `d` independent copies this norm is unchanged. The
one-coordinate association affinity is

\[
C_\beta=\mathbb E_{x_1,x_2}
\frac{F_0\!\left(\beta\sqrt{(1+x_1\cdot x_2)/2}\right)^2}{F_0(\beta)^2}<1.
\tag{7}
\]

To derive (7), integrate `y1,y2` independently in
`exp[(β/2)(x1+x2)·(y1+y2)]/F0(β)²`. Strict inequality follows from
the strict increase of `F0` and the null coincidence diagonal. Thus
`E ξ²≥1−Cβ^d` while the full contraction is fixed. The corresponding
U(1) rotor has the same conclusion, with its own circular Haar integral
and Bessel normalization. None of these product laws is substituted for
the actual interacting Wilson law.

## Consequence for the main attack

EX1's matching does not make unsigned whole-pair occupation a necessary
criterion. A source can lose norm through genuine coordinate evolution
even when the identity of its replica is retained. The next estimate must
keep the signed source variation or conditional bridge variance; it cannot
be justified merely by many replicas, many near-flat plaquettes, or a large
mean posterior confidence. The actual Wilson Gram remains **OPEN**.
