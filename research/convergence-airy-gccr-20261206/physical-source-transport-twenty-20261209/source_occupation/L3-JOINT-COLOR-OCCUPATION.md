# L3 — joint conditional-excess occupation under complete physical sources

**Status: PROVED-DRAFT.** Contract: [CONTRACT.md](CONTRACT.md).

## Why a new argument is needed

A volume union of L1 bounds can lose refinement uniformity. Applying a
separate per-link polynomial degree bound to a large source also overpays
its degree budget. We instead retain a joint kinetic-label ellipsoid and
prove a total-degree thermal theorem for a genuinely conditionally private
colour. The exterior is still integrated under the actual source law.

Primary mechanism: the Fischer angular decomposition (Dai--Xu,
*Spherical Harmonics*, arXiv1304.2585v1, Section1, reused from the pinned
APO20 proof), followed by the Markov orthogonal-zero comparison whose
complete proof was retrieved in Castillo--Costa--Rafaeli Section2. This
return uses a radial-simplex disintegration across many links, not a
claim that the interacting Wilson law is a product.

## Lemma L3.1: total-degree thermal budget

For any b fields H_i in R4, let the reference law be the product of the
exact tilted Haar measures `exp(H_i dot u_i)/F0(|H_i|)`. Set
`r_i=|H_i|-H_i dot u_i`. For every complex quaternion polynomial g of
**total** coordinate degree at most D on `(S3)^b`,

\[
 \boxed{E^g\sum_i r_i\le4D+3b,\qquad
 E^g e^{t\sum_i r_i}\le(1-t)^{-(4D+3b)},\quad0\le t<1.}
 \tag{L3.1}
\]

Proof. Rotate each field to its scalar axis. The product Fischer
decomposition is orthogonal for every radial multiplier. In a sector of
angular degrees `ell_i`, the remaining radial polynomial p has total
degree `n<=D-sum ell_i`. With `r_i=h_i(1-u_i0)`, its weight is

\[
 \prod_i r_i^{\alpha_i}e^{-r_i}
 (1-r_i/(2h_i))^{\alpha_i}1_{(0,2h_i)}(r_i),\qquad
 \alpha_i=\ell_i+1/2.
\]

Disintegrate `r_i=s omega_i` on the positive simplex `sum omega_i=1`.
For each fixed omega in its interior, p(s omega) has degree<=n in s.
The radial weight is

\[
 s^{\alpha_*}e^{-s}
 \prod_i(1-s\omega_i/(2h_i))^{\alpha_i}1_{(0,R_\omega)}(s),\quad
 \alpha_*=\sum_i\ell_i+3b/2-1,
\]

where `R_omega=min_i 2h_i/omega_i`. Interpolate the logarithm of the
product factor from zero to its full value. Its parameter derivative is
decreasing in s. Markov's differentiated-orthogonality proof moves all
zeros left. Increasing R to infinity moves the truncated Gamma zeros
right. Therefore the radial Rayleigh quotient is at most the largest
Laguerre zero in degree n+1, parameter alpha_*.
The Jacobi row-sum bound is `4n+2alpha_*+2`, at most `4D+3b`.
Integrating positive sector and simplex contributions proves the first
inequality. Fields of norm zero can be integrated out first, leaving
positive sums of polynomial squares of the same total-degree bound.

For the exponential statement scale **all** fields by v while keeping g
fixed, apply the first inequality to the logarithmic derivative of the
unnormalized squared-source integral, and integrate v from1-t to1.
All normalizers and all coefficients are retained. QED.

## Original spatial geometry and joint kinetic admission

Choose any b spatial links S such that each original spatial plaquette
contains at most one of them. Their true `M squared Haar` conditionals,
given all other original links, are exactly the product in Lemma L3.1.
On an even spatial torus, six such colours partition all links: choose
one of the three link directions, and the parity of the sum of the other
two coordinates. Each colour has `V_spatial/2` links. Any subset of a
colour is legal. No independent exterior sampling is involved.

Retain the joint original kinetic projector
`sum_(e in S) Phi_beta(n_e)<=u`. Let

\[
 D(u,b,\beta)=\left\lfloor u+\sqrt{u(4\beta+2)b}\right\rfloor,
 \qquad \varepsilon(u)={2^{3b/2-u}\over\theta}.
\]

Every retained label satisfies `sum n_e<=D`. To see this, write
`s=sum n_e`, `q=sum Phi(n_e)<=u`. Cauchy--Schwarz gives
`s^2<=q[(4 beta+2)b+s]`, hence
`s<=(u+sqrt(u^2+4u(4 beta+2)b))/2<=u+sqrt(u(4 beta+2)b)`.
Thus `f_keep=A_keep A^-1f=M g_keep` has total degree<=D in the entire
colour, and `||f-f_keep||<=epsilon(u)` by ETD36.

Let `C=4D+3b`, and set `q_C(x)=1` if x<=C and
`q_C(x)=exp[-x+C+C log(x/C)]` otherwise. Conditioning, applying(L3.1)
and integrating the same outer source measure now proves

\[
 \boxed{\left\|1_{\{\sum_{e\in S}r_e\ge x\}}E_\theta\right\|^2
 \le\min\{1,[\varepsilon(u)+(1+\varepsilon(u))\sqrt{q_C(x)}]^2\}.}
 \tag{L3.2}
\]

This is a complete source matrix inequality for an arbitrary-size colour.
The spectral approximation error has an extensive exponent, rather than
the prefactor b from a one-edge union.

## Explicit joint tail and occupation

For `0<delta<=8`, `beta>=max(12/delta,12288/delta^2)`, choose
`u=b beta delta^2/4096`, `x=b beta delta`. Then
`D<=b beta delta/16`, `C<=x/2`, and

\[
 \varepsilon\le\theta^{-1}e^{-(\log2)b\beta\delta^2/8192},\qquad
 q_C(x)\le e^{-(1-\log2)b\beta\delta/2}.
 \tag{L3.3}
\]

For theta>=1/2 a simple consequence is

\[
 \boxed{\left\|1_{\{\sum_{e\in S}r_e\ge b\beta\delta\}}
 E_\theta\right\|^2
 \le\min\{1,25e^{-(\log2)b\beta\delta^2/4096}\}.}
 \tag{L3.4}
\]

The constants are deliberately conservative. For M links in one colour,
the event that at least k have r_e>=beta delta is a union of k-witness
events. Therefore its concentration norm squared is at most
`min(1,25 binom(M,k) exp[-(log2)k beta delta^2/4096])`.
This uses a positive sum of multiplication operators; it asserts no
independence under any physical source.

## Direct physical-time adapter (zero extra event)

If `||1_B E_theta||^2<=eta`, orthogonality of the input spectral split gives

\[
 \|1_B P^N\|^2\le\eta+\theta^{2N}.\tag{L3.5}
\]

Indeed the two input components have squared norms summing to one, and
`sqrt(eta)||f_low||+theta^N||f_high||` is at most
`sqrt(eta+theta^(2N))`. For the two-copy physical exchange channel use
the symmetric bad event `B in either copy`; its propagated squared norm
is at most `2(eta+theta^(2N))`. The same argument gives an r factor for
r copies. These are true additive physical operator errors; no claim is
made about normalizing an arbitrary propagated vector with vanishing norm.

## Unpaid part

All r_e can be small while the staple norms remain mismatched or global
holonomy survives. Consequently even the extensive complete-source tail
does not supply the signed permutation/cycle loss needed for the gap.
The result removes a local source-occupation obstruction at its specified
observable; it is not a bound for arbitrary geometric bad events.
