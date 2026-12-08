# G1 — two-sided boundary influence for the actual band remainder

Status: PROVED-DRAFT, finite positive-kernel theorem. This is a full-band integration statement. A useful Wilson mixing coefficient is an additional input, explicitly not proved here.

## 1. The failed estimate and the replacement

ETD28 CI1 writes `c(a,b)=log(K(a,b)/G(a,b))` on the same original internal variables and sources. A pointwise residual bound `|E|<=N epsilon` only yields `|c(a,b)-c(a,-b)|<=2N epsilon`. This loses the whole internal volume. The next attempt is to compare the two actual conditional bridge laws throughout a thermodynamic interpolation, paying only the influence that can propagate from the changed boundary.

Let `x_0=a,x_n=b`, with intermediate variables on compact standard Borel spaces carrying finite positive reference measures. Each space has a measure-preserving involution `x -> -x`. Let

\[
 K_t(a,b)=\int\prod_{i=1}^n H_{i,t}(x_{i-1},x_i)\,dx_1\cdots dx_{n-1},\qquad 0\le t\le1,
\]

where all kernels are strictly positive and have finite logarithmic cross-ratio diameters. Assume that the complete interpolation has action `V_0+t E`, with

\[
 E=\sum_\alpha e_\alpha(x_{l_\alpha},\ldots,x_{r_\alpha}),
 \qquad
 e_\alpha(-x_l,\ldots,-x_r)=e_\alpha(x_l,\ldots,x_r),
\]

and every kernel satisfies `H_i(-x,-y)=H_i(x,y)`. Bounded local residuals suffice for differentiation; the theorem extends whenever the displayed derivatives are integrably dominated. Common one-site weights can be included in the kernels. Any source that destroys this symmetry or Markov representation must be retained and separately paid; it cannot be discarded.

Set `c=log(K_1/K_0)`, `rho_alpha=osc(e_alpha)`, and

\[
 \Delta_i(t)=\sup_{x,x',y,y'}\log
 \frac{H_{i,t}(x,y)H_{i,t}(x',y')}
      {H_{i,t}(x,y')H_{i,t}(x',y)},
 \qquad \tau_i(t)=\tanh\frac{\Delta_i(t)}4.
\]

Then

\[
\boxed{
 |c(a,b)-c(a,-b)|\le
 \int_0^1\sum_\alpha\rho_\alpha
 \min\!\left\{
 \prod_{i=1}^{l_\alpha}\tau_i(t),
 \prod_{i=r_\alpha+1}^{n}\tau_i(t)
 \right\}\,dt .}
 \tag{G1.1}
\]

An empty product equals one. No conditional independence between local residuals is assumed.

## 2. Proof, including the bridge normalization

Differentiating the full positive integrals gives the exact identity

\[
 c(a,b)-c(a,-b)=
 -\int_0^1\sum_\alpha
 \left(\mathbb E_t^{a,b}e_\alpha-
       \mathbb E_t^{a,-b}e_\alpha\right)dt.
 \tag{G1.2}
\]

In the backward Markov description of the bridge, the conditional density of `x_(i-1)=x` given `x_i=y` is proportional to `f_(i-1)^a(x) H_i(x,y)`, where `f` is the exact left partition message. Ratios between two such rows have the same oscillation of the log likelihood ratio as ratios of the original `H_i` columns: `f` cancels. Their half-L1 total variation distance is therefore at most `tanh(Delta_i/4)`. This is the sharp Hilbert-distance/TV estimate; the factor convention matters. The primary statement is Cohen--Fausti, [2309.02413v2, Proposition 4.2 and Corollary 5.2.1](https://arxiv.org/html/2309.02413v2#S5). Its notation for TV is the full variation norm, twice the convention used here.

Couple the two backward chains starting at `b` and `-b`. At every step at which they disagree, maximal coupling makes the next disagreement probability at most `tau_i`; after agreement use the same randomness. By time `r_alpha`, the probability of disagreement is at most `prod_(i=r_alpha+1)^n tau_i`. On agreement, the whole earlier block can be sampled identically from its exact conditional law. A bounded observable of oscillation `rho_alpha` therefore changes in expectation by at most that probability times `rho_alpha`.

Global center symmetry changes the second bridge `(a,-b)` into `(-a,b)` without changing `e_alpha`. The forward version of the same argument bounds the expectation difference by `rho_alpha prod_(i=1)^(l_alpha) tau_i`. Take the smaller bound and insert it in G1.2. This proves G1.1.

This is the finite-chain specialization of the boundary-comparison mechanism studied in Rebeschini--van Handel, [Comparison Theorems for Gibbs Measures, arXiv:1308.4117](https://arxiv.org/pdf/1308.4117). The proof above supplies its own constants and bridge normalization; no uniqueness hypothesis from that literature is asserted for Wilson.

## 3. The finite gain and the actual Wilson obstruction

For one residual per interval `[j,j+r]`, `j=0,...,n-r`, with oscillation at most `rho` and `tau_i<=tau<1`, G1.1 implies

\[
 |c(a,b)-c(a,-b)|
 \le \frac{2\rho}{1-\tau}\tau^{(n-r)/2}.
 \tag{G1.3}
\]

The two-sided comparison is essential: a center-even residual near either end is compared by changing the *other* end. Any constant part of the residual cancels in G1.2 before an estimate. The displayed bound depends on a local oscillation and a propagation length, not an absolute normalization of every cell.

For the unintegrated actual X strip, at fixed exterior the longitudinal slice kernel has the form

\[
 H(u,v)=a(u)b(v)\exp\!\left(\beta\sum_{y=1}^M u_y^T O_yv_y\right),
\]

where `a,b` contain positive static and transverse weights and `O_y` are the same original orthogonal transports. Its cross-ratio diameter is exactly

\[
 \Delta=4\beta M,\qquad \tau=\tanh(\beta M).
 \tag{G1.4}
\]

The upper bound follows from unit norms. Equality is attained by `u'=-u`, `v'=-v`, and `O_yv_y=u_y`. The one-site weights cancel. Thus the bare pointwise criterion is ineffective in the physical refinement: `1-tau` is exponentially small in `beta M`.

After the checkerboard star integration, each local Gram residual has bounded longitudinal range. Grouping two adjacent slices permits a positive nearest-neighbor representation when the residual spans three successive original slices. The theorem then applies to that grouped representation **only after its actual kernels and source locality are checked**; G1.4 does not assert that every integrated representation has the same diameter. Establishing a useful typical or block coefficient remains open.

If the right side of G1.1 is bounded by `omega` uniformly over the intended exterior/endpoints, ETD28 CI1 becomes a proved sufficient criterion:

\[
 |\xi_K-\xi_G|\le2\tanh(\omega/4)\le\omega/2.
\]

The even density remains the actual `q_K`. This statement does not compare `q_K` and `q_G`, alter the outer law, or estimate the outer probability of a favorable coefficient.
