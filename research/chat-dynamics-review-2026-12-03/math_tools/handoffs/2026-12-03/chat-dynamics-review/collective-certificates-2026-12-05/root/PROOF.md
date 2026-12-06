# Capping a paid physical-loss remainder before the terminal seam

2026-12-05. This sharpens the cumulative physical-loss estimate in the
[previous integration proof](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/1657ff6ed7930b481686f04544f68eac311197c8/research/chat-dynamics-review-2026-12-03/math_tools/handoffs/2026-12-03/chat-dynamics-review/dynamics-attack-2026-12-05/INTEGRATION.md).
It permits a time-dependent or cutoff-dependent multiplier of the actual physical loss. The improvement is logarithmic in its integrated size. The Wilson collective estimate itself remains an input.

## 1. The scalar certificate

Retain the same physical source and the same unaltered observation process:

\[
g=R/V_+\ge0,\qquad q=d/V_+>0,\qquad
q'=gq,\quad q(\beta)=2,\quad d=2/(1+e^J),\quad
J=\int_0^\beta g.
\]

Assume on a positive interval [s,β] that

\[
g'+g^2-\frac ptg\le A^2+c(t)q^\alpha,\qquad
p\ge0,\quad A>0,\quad \alpha>0,\quad c(t)\ge0.
\tag{1}
\]

Let h be any nonnegative comparison function such that

\[
h'+h^2-ph/t\ge A^2,\qquad
h\ge A+p/(2t),\qquad h(s)\ge g(s).
\]

Write

\[
B=\int_0^s g+\int_s^\beta h,\qquad
C=\int_s^\beta c(t)\,dt<\infty.
\]

For every 0<δ≤2,

\[
\boxed{
J\le B+\frac{C\delta^\alpha}{2A}+\log(2/\delta).
}
\tag{2}
\]

When C=0, the added cost is zero. For C>0 put

\[
x=\frac{\alpha 2^{\alpha-1}C}{A},\qquad
\Phi(x)=
\begin{cases}
x,&0\le x\le1,\\
1+\log x,&x\ge1.
\end{cases}
\]

Optimizing (2) yields

\[
\boxed{J\le B+\frac1\alpha\Phi(x).}
\tag{3}
\]

In particular, an additive numerator c(t)d costs

\[
\boxed{\Phi(C/A),\qquad C=\int_s^\beta c(t)\,dt,}
\tag{4}
\]

instead of requiring a common pointwise upper bound on c(t). For constant c=C₀ one may use C≤C₀β, and take the better of this bound and the previous C₀/A² bound. Polynomial growth of C₀ in β therefore costs only O(log β).

## 2. Proof, including the stopping cases

If q(s)≥δ then

\[
\int_s^\beta g=\log(2/q(s))\le\log(2/\delta),
\]

so (2) follows directly from h≥0.

Otherwise q is continuous and nondecreasing and reaches δ by β. Let τ be its first hitting time, permitting τ=β when δ=2. For e=(g−h)₊, subtraction of (1) and the comparison inequality gives almost everywhere before τ

\[
e'+2Ae\le c(t)q^\alpha{\bf1}_{g>h}\le c(t)\delta^\alpha .
\]

The factor 2A follows from g+h−p/t≥2A on g>h. Integrate with e(s)=0 and e(τ)≥0:

\[
\int_s^\tau e\le\frac{\delta^\alpha}{2A}\int_s^\tau c(t)\,dt
\le\frac{C\delta^\alpha}{2A}.
\]

After τ the exact identity q'=gq pays the entire remaining integral:

\[
\int_\tau^\beta g=\log(2/\delta).
\]

The comparison integral over [s,τ] is at most the full comparison integral because h≥0. This proves (2).

The objective in (2) has derivative

\[
\frac1\delta\left(\frac{\alpha C\delta^\alpha}{2A}-1\right).
\]

If x≤1 its minimum is attained at δ=2. Otherwise it is attained at δ=2x^{-1/\alpha}; both cases give (3). A plateau in q at the hitting level does not change any identity.

This stopping operation only partitions a deterministic proof along an already fixed source trajectory. It does not define a source-dependent sampling algorithm or alter the Wilson law. Neither a positive uniform physical gap nor a positive lower bound on g was assumed.

## 3. Connection to the available initial-value comparison

Suppose Vw(t₀)≥η, 0<t₀≤β and 0<η≤1. Put

\[
L=\log(2/\eta),\quad K=p/2+1,\quad U=2\beta/t_0 .
\]

The previous proof constructs s∈[t₀/2,t₀] and a comparison h as above, with

\[
\begin{aligned}
B\le B_0={}&L+A\beta+\frac p2\log U\\
&+K\log\left(1+\frac{U-1}{1+A\beta/K}\right)
+\log\left(1+\frac{2L}{p+1}\right).
\end{aligned}
\tag{5}
\]

Thus (3) applies with B₀ and C bounded by the integral of c on [t₀/2,β]. In particular a certified signed operator inequality of the form

\[
S_F-S_D\preceq A^2V_+ +\lambda(t)D_1
\]

on the required sources produces c(t)=λ(t), with the original true physical D₁=I−P. The multiplier may grow with cutoff; its growth must be recorded through (3).

For several powers, a directly valid joint cost is

\[
\inf_{0<\delta\le2}
\left\{\frac1{2A}\sum_jC_j\delta^{\alpha_j}+\log(2/\delta)\right\},
\quad C_j=\int_s^\beta c_j(t)\,dt.
\tag{6}
\]

For α=1/2 and α=1, let y=√δ. When C₁ multiplies √q and C₂ multiplies q, an unconstrained minimizer is

\[
y_*=\frac{8A}{C_1+\sqrt{C_1^2+32AC_2}},
\]

clipped above at √2; when both coefficients vanish choose δ=2. The denominator form avoids subtracting nearly equal terms.

## 4. What the logarithmic cost does and does not pay

For α=1 and A fixed, define

\[
\sigma=\limsup_{a\downarrow0}
\frac{\log_+(C(a)/A)}{\log(1/a)}.
\]

Using the previous notation χ,γ,θ for the slopes of β, log(2/η), and log₊(1/t₀),

\[
\limsup\frac{J}{\log(1/a)}
\le A\chi+\gamma+(p+1)\theta+\sigma .
\tag{7}
\]

For a single general power α the added slope is σ/α (constant factors inside x do not affect the slope). Thus polynomial-in-β multipliers have zero added slope when β=O(log(1/a)). A multiplier growing as a negative power of a consumes a definite part of the physical budget. A multiplier growing with spatial volume cannot be called volume-uniform merely because its price is logarithmic.

The critical distinction remains:

- A strict slope below one can exclude a specified candidate low-energy band, since it forces d/a→∞.
- A direct finite physical lower rate requires J−log(1/a) to have a common upper bound.

Equation (7) alone, at equality, does not supply that bounded excess. Nor does this theorem supply A, the original collective inequality, the early η/t₀, or the continuum/source matching.

## 5. The coefficient dependence cannot simply be erased

Here is a scalar control, not a claimed Wilson posterior. For integer k≥2, β=1, let

\[
g_k(t)=
\begin{cases}
k^2t,&0\le t\le1/k,\\
k,&1/k\le t\le1,
\end{cases}
\qquad J_k=k-\tfrac12 .
\]

Set qₖ(t)=2 exp(−∫ₜ¹gₖ), dₖ=2/(1+exp Jₖ), and
V₊=(1−dₖ/2) exp(−∫₀ᵗgₖ). Then q=d/V₊, q′=gq and the exact terminal relation hold. Also gₖ(0)=0 and gₖ is absolutely continuous.

For A=1, c(t)=k²eᵏ, and any p≥0,

\[
g_k'+g_k^2-(p/t)g_k\le2k^2
\le c(t)q_k(t)
\]

almost everywhere. At t₀=1/k,

\[
V_w(t_0)=V_+(t_0)+d_k/2\ge\tfrac12e^{-1/2}>\tfrac14.
\]

The unforced comparison budget (5) grows only O(log k) at fixed p, whereas Jₖ grows like k and log C=k+2log k. Thus a common constant price independent of C is impossible from these scalar hypotheses; logarithmic coefficient dependence has the correct possible order. This does not establish optimal constants for the Wilson problem.

## 6. Verification and provenance

The root derived (2)–(7) while integrating the actual-source finite-rank certificate with the previous physical-loss budget. The signed-source agent independently cold-checked the stopping cases, damping inequality and optimized α=1 cost. The accompanying exact rational checks exercise the minimizer, endpoint telescoping, mixed-power optimization and scale arithmetic. They do not establish the missing Wilson coefficients.

The methodological input is the physical-energy accounting and fixed observation organization already extracted from the public OpenAI 227 observation section, together with exact finite-margin extension from the public Anthropic operator construction. The new cap uses the project's own exact q identity; no external spectral-gap theorem supplies it.
