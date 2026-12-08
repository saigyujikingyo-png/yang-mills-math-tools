# MC5 — actual Wilson concentration capacity and the degree cost of completion

Status: PROVED-DRAFT. Fifth sequential obstacle/read/return of this packet. The local Wilson conditional and all its normalizing factors are exact; no Gaussian replacement defines the theorem.

## 1. The completion obstacle is an operator problem

Let `dμ_h(u)=exp(h u_0)du/F_0(h)` on `S^3`, and let `V_L` be the restrictions of quaternion polynomials of total degree at most `L`. This is the actual conditional of a flat frozen Wilson star with `h=6β`. Fix `0<δ<2`, set

\[
 A_\delta=\{u:1-u_0\geq\delta\},\qquad
 P_{h,L}:L^2(\mu_h)\longrightarrow V_L,
\]

and define the actual concentration capacity

\[
 \Lambda_{h,L}(\delta)=\|1_{A_\delta}P_{h,L}\|^2
 =\sup_{0\ne F\in V_L}
 \frac{\int_{A_\delta}|F|^2d\mu_h}{\int|F|^2d\mu_h}.
 \tag{5.1}
\]

If `G` is the complete actual Gram matrix of any basis of `V_L` and `G_A` its restriction to the cap, then this equals the largest eigenvalue of `G^{-1/2}G_A G^{-1/2}`. A Haar Gram matrix cannot be substituted for `G`.

The primary source inspected for this step is Simons–Dahlen–Wieczorek, *Spatiospectral Concentration on a Sphere*, SIAM Review **48** (2006), 504–536, DOI 10.1137/S0036144504445765, Sections 4.1–4.2, equations (4.1)–(4.17): https://geoweb.princeton.edu/people/simons/PDF/reprints/SIAM-2006.pdf . Its proof derives the concentration matrix from the norm quotient and identifies its dual restriction/projection problem. Here we reproduce that variational mechanism in the actual weighted `S^3` norm; its unweighted `S^2` spectrum and area-bandwidth formula are not imported.

Indeed, for `F=∑c_jφ_j` the quotient is `c*G_A c/(c*Gc)`. The actual density is strictly positive, so `G` is positive definite. The change of coordinates `a=G^{1/2}c` proves the matrix formula. The identity `||1_A P||=||P1_A||` gives the dual approximation statement below without a change of measure.

## 2. Quantitative exclusion at sublinear degree

Use the exact MC1 constant

\[
 C_L=\max_{0\leq\ell\leq L}z_{L-\ell+1,\ell+1/2}\leq4L+3,
\]

where `z_{n,α}` is the largest generalized Laguerre zero. The mean and exponential-moment inequalities of MC1 hold simultaneously for every coefficient vector of `V_L`; therefore

\[
 \boxed{\Lambda_{h,L}(\delta)\leq
 \min\left\{1,\frac{C_L}{h\delta}\right\}.}
 \tag{5.2}
\]

More strongly, if `x=hδ>C_L`, optimizing the exact exponential-moment bound gives

\[
 \boxed{\Lambda_{h,L}(\delta)\leq
 \exp[-x+C_L+C_L\log(x/C_L)].}
 \tag{5.3}
\]

To check the optimization, use `P_F(r≥x)≤e^{-θx}(1-θ)^{-C_L}` for every source, then choose `θ=1-C_L/x`. Thus if `L(h)=o(h)`,

\[
 \Lambda_{h,L(h)}(\delta)\leq
 \exp[-h\delta+o(h)]\longrightarrow0.
 \tag{5.4}
\]

Here `C_L=O(L+1)` and `C_L log(h/C_L)=o(h)` justify the stated remainder. In particular, no sublinear-degree frame can carry a fixed positive fraction of the cap mass under arbitrary normalized source insertion.

For the actual normalized cap source `g_h=1_{Aδ}/sqrt(μ_h(Aδ))`, self-adjointness gives

\[
 \|P_{h,L}g_h\|^2\leq\Lambda_{h,L}(\delta),\qquad
 \inf_{F\in V_L}\|g_h-F\|_{L^2(\mu_h)}^2
 \geq1-\Lambda_{h,L}(\delta).
 \tag{5.5}
\]

Hence a squared approximation error at most `ε²<1` requires

\[
 L\geq\frac{(1-\varepsilon^2)h\delta-3}{4}.
 \tag{5.6}
\]

This is an actual norm obstruction even though `μ_h(Aδ)` tends to zero exponentially. For each fixed `h` the polynomial union is dense. Equations (5.4)–(5.6) show why that qualitative density does not supply a uniform degree cutoff on the refining sequence.

Removing the actual constant mode does not remove this obstruction. Put `p=μ_h(Aδ)` and `g_h^0=(1_A-p)/sqrt(p(1-p))`. Since constants belong to `V_L`,
\[
 \inf_{F\in V_L}\|g_h^0-F\|^2
 =\frac{1-\|P_{h,L}g_h\|^2}{1-p}
 \geq\frac{1-\Lambda_{h,L}(\delta)}{1-p}.
\]
The best approximation is automatically centered, and the lower bound tends to1 for sublinear degree. This pays the distinction between a constant source and a centered rare mode; physical admissibility beyond this conditional gauge-invariant example remains a separate question.

## 3. Matching order for concentration capacity

The preceding lower requirement is not merely an artifact of a loose polynomial envelope. Fix `0<c<1`, put `L_h=ceil(ch)`, and take the explicit source

\[
 F_h(u)=(1-u_0)^{L_h}.
 \tag{5.7}
\]

With `x=1-u_0`, its actual normalized radial law has density proportional to

\[
 e^{-hx}x^{2L_h+1/2}(2-x)^{1/2},\qquad0<x<2.
 \tag{5.8}
\]

The logarithmic phase `f_c(x)=2c log x-x` has a unique interior maximum at `x=2c`, with negative second derivative. Consequently this law concentrates at `2c`. For every `0<δ<2c`,

\[
 \boxed{\Lambda_{h,\lceil ch\rceil}(\delta)
 \geq\mu_h^{F_h}(A_\delta)\longrightarrow1.}
 \tag{5.9}
\]

There is also an exact exponential rate for this construction:

\[
 \lim_{h\to\infty}-\frac1h\log\mu_h^{F_h}(x<\delta)
 =I_c(\delta)
 =\delta-2c-2c\log\frac{\delta}{2c}>0.
 \tag{5.10}
\]

For completeness, write `L_h=ch+ε_h`, `0≤ε_h<1`. On any compact subinterval of `(0,2)`, the prefactor `x^{2ε_h+1/2}(2-x)^{1/2}` is bounded above and below uniformly. An interval around the unique maximum gives the lower exponential bound on the denominator; compact separation from that interval gives its upper bound. Near `0`, the factor `x^{2ch}` makes the integral exponentially negligible once a sufficiently small fixed endpoint is chosen. Near `2` the phase remains strictly below its interior maximum. Thus the denominator logarithm divided by `h` converges to `f_c(2c)`. On `(0,δ)` the phase is increasing, and compact intervals approaching `δ` yield the matching numerator limit `f_c(δ)`. Their difference is (5.10).

Equations (5.4) and (5.9) identify the **order** `L=Θ(h)=Θ(β)` at which the actual bad-cap concentration capacity can change from zero to one. They do not identify a sharp transition coefficient. They also do not claim that the specific indicator `g_h` is approximated by (5.7): the matching construction concerns the operator concentration capacity, while (5.6) is a necessary approximation bound.

## 4. Interpretation for the signed-message gate

The cap and polynomial construction can be expressed through an ordinary untwisted plaquette trace whose other three links are frozen to the identity. They are gauge-invariant, common sources and do not insert a target-class label. The flat frozen star itself is realizable by original Wilson links. This conditional statement does not claim that such exteriors have positive limiting probability under the complete interacting law.

There is now a concrete distinction between two proposed completions:

* Fixed finite-degree sources have a field-uniform thermal budget and the MC2 conditional-color tail.
* Full `L²` completion includes normalized rare-cap sources which evade every sublinear-degree frame. Its admission requires an additional source-dependent remainder estimate or a physically justified smaller source contract.

The actual full-source signed kernel, its original class scalar, and its complete marginal denominators remain unchanged. Small Gram-star occupation from MC3 does not itself control signed-cycle phases or supply the missing physical message contraction.

The matching construction has a direct Abelian control. For the actual one-link `U(1)` density proportional to `exp(h cosθ)`, the source `(1-cosθ)^ceil(ch)` gives radial weight `exp(-hx)x^{2ceil(ch)-1/2}(2-x)^{-1/2}`. Its logarithmic phase is the same `f_c`, and the endpoint powers remain integrable, so (5.9)–(5.10) hold for this construction as well. No general `U(1)` version of MC1's Markov-zero comparison is asserted: its endpoint exponent would have the opposite sign. The concentration phenomenon therefore does not distinguish non-Abelian confinement. MC1's limiting Laguerre sector is a three-dimensional Gaussian radial polynomial control, not a physical Gaussian transfer-gap theorem.

## 5. Event accounting

The new return is the actual weighted concentration operator, its exponentially small sublinear-degree norm, the actual-norm approximation obstruction, and the matching-order continuous-Wilson polynomial construction. The single Markov inequality (5.2) alone would count zero as a direct corollary of MC1; the sequential fifth event includes the independent variational completion analysis and matching construction. No extra event is claimed for (5.3), (5.6), or (5.10).
