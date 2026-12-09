# L4 — local score and torque bounds on the complete physical spectral space

**Status: PROVED-DRAFT.** Contract: [CONTRACT.md](CONTRACT.md).
**Final new-event credit: zero.** Incoming ETD38 SD1 already pays the
same complete physical-source Sobolev mechanism. The direct positive
kernel derivative proof, sharper weighted-score constant and torque
consequence are retained as quantitative supplements, without another
event. See [final intake](../FINAL-INTAKE-ETD38.md).

## Obstacle and primary mechanism

An event-tail bound with a polynomial cutoff does not bound derivatives of
the actual source; differentiating the cutoff or the source can restore
large ultraviolet factors. The crude differentiated Wilson kernel gives
O(beta), whose squared cost is too large for a useful local torque bound.
We differentiate the exact normalized continuous kernel and pay its
derivative by a **broader** positive kinetic kernel. The latter has a
smaller actual operator in form order, so no inverse-vacuum/volume factor
enters.

F.-Y. Wang, *Integration by parts formula and shift Harnack inequality*,
arXiv1203.4023v4, Introduction(1.1)--(1.4) and Section2.1, was read for
the distinction between differentiating the propagated source and moving
the source itself. No diffusion curvature or Harnack hypothesis is
imported into Wilson theory. The kernel estimate below is proved directly.

## Exact one-link derivative estimate

Let the gradient be the unit-round-S3 gradient (so Delta u_0=-3u_0).
For `p_beta(g)=exp(beta t)/F0(beta)`, `t=Re g`,

\[
 |\nabla p_\beta(g)|=\beta\sqrt{1-t^2}\,p_\beta(g)
 \le {4\over\sqrt e}\sqrt\beta\,p_{\beta/2}(g).
 \tag{L4.1}
\]

Proof. Write `z(beta)=exp(-beta)F0(beta)`. The exact Haar integral and
the substitution x->2x give `z(beta/2)/z(beta)<=2^(3/2)` (the inherited
ETD36 normalization argument). With `x=beta(1-t)`,

\[
 {\beta\sqrt{1-t^2}p_\beta\over p_{\beta/2}}
 \le 2^{3/2}\sqrt{2\beta x}e^{-x/2}
 \le4\sqrt{\beta/e}.
\]

For a selected spatial link e, differentiate the true Gauss-averaged
product kinetic kernel. Gauge changes rotate the three gradient
components orthogonally; the triangle inequality followed by(L4.1) gives
the same pointwise **vector-kernel** bound by the full positive kinetic
kernel with beta replaced by beta/2 only on e.

Let `A^(e,beta/2)=M P_G K^(e,beta/2) M`. The Bessel-coefficient monotonicity
proved in ETD36 implies `0<=A^(e,beta/2)<=A` in quadratic-form order.
Therefore its norm is at most lambda0. We do not infer form order from
pointwise kernel order.

## Theorem L4.1

Define the magnetic weighted derivative

\[
 \mathcal D_e f=M\nabla_e(M^{-1}f)
 =\nabla_e f+{\beta\over2}(\nabla_e V)f.
\]

Then

\[
 \boxed{\|\mathcal D_e E_\theta\|_{L^2\to L^2(T_eS^3)}
 \le {4\sqrt\beta\over\sqrt e\,\theta}.}
 \tag{L4.2}
\]

Indeed `D_e A` has kernel `M(U) grad_e K_G(U,V) M(V)`. Its vector norm
is pointwise dominated by `4 sqrt(beta/e)` times the positive kernel of
`A^(e,beta/2)`. Applying that kernel to `|g|` bounds its operator norm by
`4 sqrt(beta/e)lambda0`. On the low spectral range write `f=A A^-1f`
and use `||A^-1 E_theta||<=1/(theta lambda0)`. All magnetic plaquettes,
static signs, Gauss averages and source interference remain. QED.

## Actual local torque consequence

For normalized `f=E_theta f`, integration by parts on the original compact
link group gives the exact identity

\[
 \|\mathcal D_e f\|^2=\|\nabla_e f\|^2
 +{\beta^2\over4}\int|\nabla_e V|^2|f|^2
 -{\beta\over2}\int(\Delta_e V)|f|^2.
\]

Each of the four spatial plaquette traces is linear in u_e, so
`Delta_e V=3 sum_(p incident e) W_p<=12`. Consequently

\[
 \boxed{\int|\nabla_e V|^2|f|^2
 \le {64/(e\theta^2)+24\over\beta}.}
 \tag{L4.3}
\]

This is a uniform all-physical-source statement for each specified edge,
not merely a translation-averaged source-free Ward identity. Since
`|grad_e V|^2=|W_e|^2-(u_e dot W_e)^2`, it controls the squared local
magnetic torque. It does not control the staple mismatch.

On the strong-field event `|W_e|>=c>0`, combine(L4.3) with L1. If
`u_e dot W_e>=0`, then
`r_e<=beta |grad_e V|^2/c`; if that dot product is negative, then
`r_e>=c beta` and `r_e<=8 beta`. Hence

\[
 \int r_e1_{\{|W_e|\ge c\}}|f|^2
 \le {64/(e\theta^2)+24\over c}
 +8\beta\|1_{\{r_e\ge c\beta\}}E_\theta\|^2.
 \tag{L4.4}
\]

This restores an O(1) conditional thermal budget on strong fields for the
entire physical low-energy space, without any source polynomial degree.
It is still not an estimate on how often those strong fields occur.

## Controls

The derivative bound is compatible with Abelian and massive Gaussian
models. Near a flat saddle it has the expected square-root-beta source
scale; it does not assert non-Abelian confinement. A center stationary
configuration has zero torque and can have nonzero magnetic action, so
an inference from(L4.3) to a curvature or spectral gap is invalid.
