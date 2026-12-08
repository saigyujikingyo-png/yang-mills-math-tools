# ETD28-SR — exact signed comparison after retaining the Gaussian Gram action

2026-12-08. Base: ETD27, 09a6e00cb4e0a00bf80f17fb86662e703b468a88.
Status: PROVED-DRAFT identities and conditional interfaces. The quantitative
physical inputs below remain OPEN. Root derivation; scoped separate task review
in [SIGNED-COMPARISON](../reviews/SIGNED-COMPARISON.md).

## SR1. A positive reference, with its scalar included

For a private star let nonnegative coefficients be gamma_j, L=sum gamma_j>0,
H=sum gamma_j v_j, h=|H| and

\[
\mathcal Q=\frac{L^2-h^2}{2L}
=\frac1L\sum_{i<j}\gamma_i\gamma_j(1-v_i\cdot v_j)
=\frac12\min_{x\in\mathbb R^4}\sum_j\gamma_j|v_j-x|^2.
\]

The last minimizer is H/L. In particular this quadratic chordal action has the
exact positive auxiliary Gaussian representation

\[
e^{-\mathcal Q}
=\left(\frac L{2\pi}\right)^2
\int_{\mathbb R^4}
\exp\left[-\frac L2|x|^2+H\cdot x-\frac L2\right]\,dx.
\]

Completing the square proves it, including the common scalar exp(-L/2).
The auxiliary x is not an SU(2) link or a physical-time degree of freedom.
All retained exterior links, labels, transports and sources remain in the
same reference integral. This representation does not assert a free or
independent Gaussian law for the retained lattice.

The exact normalized Haar action is

\[
\psi=\log F_0(L)-\log F_0(h),\qquad F_0(h)=2I_1(h)/h.
\]

[GAUSSIAN-GRAM, C](GAUSSIAN-GRAM.md) proves, on h>=L/2,

\[
-\frac{4\mathcal Q}{L}
\le\psi-\mathcal Q
\le\frac{8\mathcal Q^2}{9L}.
\tag{SR1}
\]

Thus the leading tangent Gaussian interaction is retained, not treated as a
small exchange activity. At isotropy gamma_j=beta, this reference is simply
mathcal Q=beta D/6. This is an exact algebraic identity, not a typical-field
estimate.

## SR2. Fixed-sign interpolation that pays every residual

At a fixed finite lattice and fixed couplings the checkerboard-integrated
actual law has

\[
d\mu_W=Z_W^{-1}\exp[-\sum_e\psi_e]\,d\nu.
\]

The measure nu contains every original unintegrated factor, all original
label priors, and the admitted common source. Deterministic products F_0(L_e)
have canceled only in normalized expectations. This factorization requires
the ETD27 source/private-link contract; a source depending on private links
must first be included in their actual conditional integral.

To avoid assuming the probability of the low-alignment set, define

\[
\widehat{\mathcal Q}_e=
\begin{cases}
\mathcal Q_e,&h_e\ge L_e/2,\\
\psi_e,&h_e<L_e/2,
\end{cases}
\quad
\mathcal E=\sum_e(\psi_e-\widehat{\mathcal Q}_e).
\]

At L_e=0 all three local functions are zero. The cutoff is fixed throughout
the following t-interpolation. No derivative with respect to a moving cutoff
or a moving coupling boundary is taken.

\[
d\mu_t=Z_t^{-1}
\exp[-\sum_e\widehat{\mathcal Q}_e-t\mathcal E]\,d\nu,\qquad 0\le t\le1.
\]

Every measure is positive and uses the same label/source space; all potentials
are bounded on each finite lattice. Differentiation of the actual normalized
integral gives, for the fixed sign s=(-1)^m,

\[
\boxed{
b_W=b_{\widehat{\mathcal Q}}
-\int_0^1\operatorname{Cov}_{\mu_t}(s,\mathcal E)\,dt.}
\tag{SR2}
\]

This has no rare-sector denominator. It is an exact relative-action
interface, not a bound on either term. In particular
b_Qhat is not the ETD26 weak-band bias: its reference law is different.
The unchanged low-alignment part can itself carry the entire infrared
obstruction.

For N private stars with bounded Q and L comparable to beta, SR1 gives only
a worst-case total error O(N/beta). With physical transverse size M~a^-2 and
w~log^2(1/a), even one band can have N~Mw. This crude estimate diverges.
An additional inverse-beta factor in a local expansion alone never defeats
the powers of a in an absolute volume sum. The useful unpaid object in SR2
is the actual signed covariance, or a rigorous connected relative estimate
for it.

## SR3. Keep the actual law when replacing the original response

Write q_e=partial_lambda Q_e and epsilon_e=R_e-q_e, reserving the capital
Q_i used in ETD27 for the weak-band kernel. Globally,

\[
q_e=\frac12\sum_{j=3}^6|v_j-H/L|^2\in[0,8],
\qquad \epsilon_e\in[-8,8].
\]

The upper bound follows from |H/L|<=1 and |v_j|=1; R_e is in [0,8].
On h>=L/2 and lambda>=t_0 beta>0, [GAUSSIAN-GRAM, D](GAUSSIAN-GRAM.md)
proves the much sharper

\[
-\frac{3Q_e/t_0+8Q_e^2/9}{\beta^2}
\le\epsilon_e
\le\frac{4Q_e+4Q_e^2/(3t_0)}{\beta^2}.
\tag{SR3}
\]

This is a derivative theorem proved separately, not differentiation of SR1.
Low-alignment stars may be charged by 8; their actual probability is unpaid.
The explicit lambda~beta^-1 antipodal control proves that SR3 cannot be
silently used in the weak defect layer.

For each band let q_X=sum q_e and E_X=sum epsilon_e, and similarly Y.
In any one fixed actual reduced measure,

\[
\begin{split}
&|\kappa(s,R_X,R_Y)-\kappa(s,q_X,q_Y)|\\
&\quad\le2\{\sigma(E_X)\sigma(q_Y)+
\sigma(q_X)\sigma(E_Y)+\sigma(E_X)\sigma(E_Y)\}.
\end{split}
\tag{SR4}
\]

Indeed a third cumulant equals the expectation of the product of the three
centered variables. Expand R_X=q_X+E_X and R_Y=q_Y+E_Y, use
|s-E s|<=2, and apply Cauchy-Schwarz to each error term. The same law must be
used for all variances. No independent-star or independent-band assumption
is introduced. Small local errors do not themselves bound the fluctuations
of their sums.

## SR4. Quotient pairing and its exact price

For the ETD27 fully integrated-band representation, put W=s product_i xi_i
and mu=mu_ev. Consider a measurable involution J preserving a chosen base
measure nu, with dmu=w dnu/Z. Define

\[
dq=\frac{w+w\circ J}{2Z}\,d\nu,\quad
\Delta=\log\frac{w}{w\circ J},\quad
W_{\rm e}=\frac{W+W\circ J}{2},\quad
W_{\rm o}=\frac{W-W\circ J}{2}.
\]

Change variables by J in a second copy of the numerator to obtain

\[
\boxed{\mathbb E_\mu W
=\mathbb E_q[W_{\rm e}+W_{\rm o}\tanh(\Delta/2)].}
\tag{SR5}
\]

If densities vanish, use (w-wJ)/(w+wJ), defined on its positive support,
instead of the logarithm. For |W|<=1,

\[
|\mathbb E_\mu W|
\le\mathbb E_q|W_{\rm e}|
+\mathbb E_q[|W_{\rm o}|\tanh(|\Delta|/2)].
\]

For exactly odd W this is at most TV(mu,J_*mu). This total-variation
sufficient condition is stronger than controlling this one signed scalar;
its difficulty must not be hidden.

Every existing ETD27 T_i flips both s and xi_i, so W is T_i-invariant.
No word in those flips has an odd W component. Repeating that orbit average
therefore cannot create additional signed cancellation. In contrast,
flipping m alone makes W odd but leaves the exact junction density ratio
Delta=2 beta s C(z), where C is the sum of bare corner traces corrected by
the other fixed labels. Its possible magnitude is 2 beta M. This only
reproduces the unpaid junction response.

The paired flat controls in [ORBIT-ERASURE, C](ORBIT-ERASURE.md) demonstrate
opposite W values with the same band kernels. They do not provide a global
involution J with a paid density distortion on the actual measure.

## SR5. Two composition guards

First, subtracting a nonconstant prediction F of E requires paying
Cov_t(s,F). In particular

\[
\operatorname{Cov}_t(s,\mathcal E)
=\mathbb E_t\operatorname{Cov}_t(s,\mathcal E\mid Y)
+\operatorname{Cov}_t(\mathbb E_t[s\mid Y],
                      \mathbb E_t[\mathcal E\mid Y]).
\]

The second term can contain all the class dependence. Only a deterministic
scalar can always be removed without a new hypothesis.

Second, if full bands are integrated separately at each t, the quotient
observable W_t=s product_i xi_i,t moves with t. Then

\[
\frac{d}{dt}\mathbb E_{\mu_{{\rm ev},t}}W_t
=\mathbb E_{\mu_{{\rm ev},t}}\partial_tW_t
+\operatorname{Cov}_{\mu_{{\rm ev},t}}
 (W_t,\partial_t\log\widetilde w_t).
\]

The first term is essential. SR2 avoids this problem by using fixed s before
orbit averaging. The finite exact regression contains an example whose
true derivative is -5/24 while the density-score term alone is zero.

## Remaining quantitative gate

P1-SIGNED-GRAM-QUOTIENT-REMAINDER remains OPEN:
control the original signed class scalar through either (i) actual quotient
sign balance with paid physical-geometry density change, or (ii) an actual
positive Gram reference scalar together with the signed remainder in SR2
or SR4, retaining weak defect layers, low-alignment sets, original sources,
all twist priors and the physical refinement order.

No unproved detector disappearance, strong-window extension, ferromagnetic
switching theorem, or independent reference law is part of this claim.
P2 source/neutral spectral coverage and P3 continuum/phase matching remain
separate OPEN dependencies.
