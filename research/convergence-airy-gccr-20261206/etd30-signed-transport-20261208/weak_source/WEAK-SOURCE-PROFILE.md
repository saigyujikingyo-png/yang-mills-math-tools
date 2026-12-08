# ETD30-W1 — amplitude-dependent weak reserve on the actual conditional chain

2026-12-08. Status: **PROVED-DRAFT conditional interface theorem**. The actual Wilson weak-Poincare profiles and mesoscopic signed reserve below are **OPEN**. No physical-time identification, uniform spectral gap, interacting Gibbs computation, or formal proof-kernel verification is supplied.

## 1. Inherited measure and source contract

Retain the entire contract of `ETD29-ACTUAL-ROUTE-SCALE-WEAK-SOURCE.md`, especially the original pooled target twist, other static labels, conditional exterior, original boundary caps, and the quotient `SU(2)^M / global +/-`. This is not the sitewise adjoint quotient. The actual conditional chain comes from ETD28 R2; it is not replaced by a stationary reference chain.

For each fixed outer conditioning value `omega`, write the consecutive actual marginal probability laws as `pi_i`. A projected adjacent-pair density `q_i(x,y)` satisfies both normalizations

\[
\int q_i(x,y)\,d\pi_{i+1}(y)=1,
\qquad
\int q_i(x,y)\,d\pi_i(x)=1.
\]

Let `|xi_i| <= 1`, and define operators from the later marginal to the earlier one by

\[
Q_if(x)=\int q_i(x,y)f(y)\,d\pi_{i+1}(y),
\qquad
T_if(x)=\int q_i(x,y)\xi_i(x,y)f(y)\,d\pi_{i+1}(y).
\]

The adjoint is taken in these two actual weighted Hilbert spaces. Put

\[
D_i=Q_i^*Q_i,\quad B_i=T_i^*T_i,\quad
d_i(y)=1-\int |B_i(y,y')|\,d\pi_{i+1}(y'),\quad
\delta_i=\int d_i\,d\pi_{i+1}.
\tag{1.1}
\]

Here `B_i(y,y')` is the density kernel with respect to `pi_{i+1}`, not a matrix entry with an omitted marginal weight. The pointwise inequality `|B_i| <= D_i` gives `0 <= d_i,delta_i <= 1`. Both `Q_i` and `T_i` are contractions between the appropriate `L^2` spaces, and `|T_if| <= Q_i|f|`. Thus a backwards propagated terminal cap of modulus at most one remains bounded by one. No independence of bands is used.

For real `0 <= g <= 1`, set

\[
\mathcal E_i(g,g)=\langle g,(I-D_i)g\rangle_{\pi_{i+1}}
=\frac12\iint (g(y)-g(y'))^2D_i(y,y')\,d\pi_{i+1}(y)d\pi_{i+1}(y').
\]

The only analytic input added to ETD29 is a **profile of actual bounded-function weak inequalities**, at specified remainders `r`:

\[
\operatorname{Var}_{\pi_{i+1}}(g)
\le s_i(r)\mathcal E_i(g,g)+r,
\qquad s_i(r)\ge1.
\tag{1.2}
\]

One may specify (1.2) only on a set `R_i` of remainders. An unavailable remainder has `s_i(r)=+infinity`. A full profile means finite `s_i(r)` for every positive `r` in the range required below. Taking the best available profile makes it nonincreasing in `r`. Proving one inequality with a fixed remainder does **not** prove a full profile.

## 2. Obstacle, retrieval, and reattack

**Obstacle.** The ETD29 condition `omega_i <= zeta delta_i` at fixed `zeta` produces the residual `4 zeta`. Increasing the number of bands does not remove it. Choosing a smaller `zeta` without proving the corresponding weak inequality merely hides a new assumption.

**Retrieved mechanism.** Andrieu–Lee–Power–Wang, [arXiv:2312.11689v1](https://arxiv.org/pdf/2312.11689v1), Definitions 1 and 3, Proposition 4, and Theorem 8, treat a full weak-Poincare profile and an amplitude-dependent dissipation function. Their theorem concerns a stationary Markov operator and its nonexpansive sieve. The following argument re-derives the required estimate for the actual inhomogeneous **signed** conditional operators above; it does not identify them with the Markov iteration in that paper.

### Theorem W1.1 — exact monotone profile majorant

For `|f| <= 1`, write `m=||f||_2^2` and `m'=||T_if||_2^2`. Under (1.2),

\[
m'\le F_i(m),
\qquad
F_i(x)=\min\left\{x,\ \inf_{r\in R_i}
\left[\left(1-\frac{\delta_i}{8s_i(r)}\right)x+
\frac{r}{2s_i(r)}\right]\right\}.
\tag{2.1}
\]

Every `F_i` is nondecreasing on `[0,1]` and maps that interval into itself. Equivalently,

\[
x-F_i(x)=
\sup_{r\in R_i}\frac{(\delta_i x-4r)_+}{8s_i(r)}.
\tag{2.2}
\]

Consequently one may iterate the **actual ordered** functions `F_i`, starting with the terminal squared cap norm at most one, to bound the entire product. There is no stationary-marginal or common-profile assumption.

**Proof.** ETD29 R4 gives, for every available `r`,

\[
m'\le \left(1-\frac{\delta_i}{8s_i(r)}\right)m+
\frac{r}{2s_i(r)}.
\tag{2.3}
\]

For completeness, let `g=|f|`, `v=Var(g)` and `L=m-m'`. Kernel domination gives `L >= E[d_i g^2]` and `L >= E_i(g,g)/2`. In fact the latter holds even without the factor `1/2`, by `||T_if|| <= ||Q_ig||`; we retain the inherited conservative constants. If `v >= delta_i m/4`, (1.2) gives the large-variance part of (2.3). Otherwise, with `a=E g=sqrt(m-v)`, the reverse triangle inequality in `L^2(d_i d pi_{i+1})` gives

\[
\sqrt{E[d_i g^2]}\ge \sqrt{\delta_i}\sqrt{m-v}-\sqrt v
\ge\frac{\sqrt3-1}{2}\sqrt{\delta_i m},
\]

so `L >= delta_i m/8`. This implies (2.3) since `s_i >= 1` and `r >= 0`. Also `m' <= m`. Taking the infimum proves (2.1). Its affine functions have nonnegative slopes, so their pointwise infimum is nondecreasing. Formula (2.2) follows directly. Monotonicity justifies substituting an upper bound for the current `m` at each step. `□`

The case `delta_i=0` has `F_i(x)=x`. A vanishing cap remains zero. These cases require no division by `delta_i` or by a source/category mass.

### Corollary W1.2 — a reserve at the desired accuracy

Fix `u in (0,1)`. For each selected actual block with `delta_i>0`, suppose (1.2) is available at

\[
r_i(u)=\delta_i u/8,
\qquad
c_i(u)=\frac{\delta_i}{16s_i(\delta_i u/8)}.
\tag{2.4}
\]

An unavailable block contributes zero. Then any product, in its actual order, satisfies

\[
\|T_1\cdots T_nf\|_2^2
\le \max\left\{u,\ \|f\|_2^2\prod_{i=1}^n(1-c_i(u))\right\}
\le \max\{u,e^{-A_u}\},
\quad A_u=\sum_i c_i(u),\quad |f|\le1.
\tag{2.5}
\]

**Proof.** While the current squared norm `m >= u`, insert `r=delta_i u/8` in (2.3). Then `delta_i m-4r >= delta_i m/2`, giving `m' <= (1-c_i(u))m`. If the norm ever crosses below `u`, subsequent contractions keep it below `u`. Otherwise multiply the actual consecutive contractions. `□`

This is an accuracy-dependent reserve. It removes the fixed **chosen** floor if the actual profile can be paid at progressively smaller `r_i(u)` and the resulting `A_u` is sufficiently large. It does not turn a fixed-remainder estimate into such a profile.

For the physical program, `u` may instead be a suitably small **fixed** target at a sufficiently large fixed physical size. Nothing here requires the class bias to vanish at every fixed finite physical volume. The limits below are conditional sufficient criteria when such a limit is actually sought.

The conditional bounded-cap certificate can be chosen as

\[
\mathcal B(\omega)=
\inf_{0<u<1}\max\{u,e^{-A_u(\omega)}\}\in[0,1],
\tag{2.6}
\]

or, often more sharply, by the ordered recursion (2.1). Infima can be taken over a countable certified set, avoiding measurability problems. The actual marker has its original initial and terminal caps; Cauchy–Schwarz yields `|b_cond(omega)|^2 <= B(omega)`. Hence

\[
\|b_{\rm cond}\|_{L^2(\rho)}^2\le E_\rho\mathcal B,
\qquad |b|\le E_\rho\sqrt{\mathcal B}.
\tag{2.7}
\]

If `A_u >= A` outside an outer event of actual probability `epsilon`, then, writing `a=sqrt(max{u,e^{-A}})`,

\[
|b|\le \epsilon+(1-\epsilon)a.
\tag{2.8}
\]

The probability in (2.8) is under the unweighted actual exterior law. Its transfer to a source-weighted law is paid in `SOURCE-LIFT.md`.

### Corollary W1.3 — optimized polynomial profiles

Suppose on the required remainder interval

\[
s_i(r)\le C_i r^{-\alpha},\qquad C_i>0,\quad \alpha>0.
\tag{2.9}
\]

The same exponent may be used with varying `C_i` and varying actual marginals. Blocks with `delta_i=0` contribute zero and are omitted from the choice below. At current norm `m>0`, choose

\[
r_i^*=\frac{\alpha\delta_i m}{4(1+\alpha)}.
\]

Optimizing (2.2) gives

\[
m-m'\ge a_i m^{1+\alpha},\qquad
a_i=\frac{\alpha^\alpha\delta_i^{1+\alpha}}
{8\,4^\alpha(1+\alpha)^{1+\alpha}C_i}.
\tag{2.10}
\]

Thus

\[
m_{\rm out}\le
\left(m_{\rm in}^{-\alpha}+\alpha\sum_i a_i\right)^{-1/\alpha}.
\tag{2.11}
\]

The zero-norm case is interpreted separately. To prove (2.10), set `r=theta delta_i m/4` and maximize `theta^alpha(1-theta)` at `theta=alpha/(1+alpha)`. The hypothesis `s_i>=1` ensures the coefficient used is consistent with nonnegative squared norms. For (2.11), if `m'>0`,

\[
(m')^{-\alpha}\ge m^{-\alpha}(1-a_i m^\alpha)^{-\alpha}
\ge m^{-\alpha}+\alpha a_i.
\]

Sum along the actual ordered chain. If one norm is zero, the bound is immediate. For `alpha=0`, availability of `s_i(r)<=C_i` down to `r=0+` instead gives the familiar exponential product with coefficient `delta_i/(8C_i)`; this limiting case is a substantially stronger input and is not assumed.

## 3. The rare-trap diagnostic: the input cannot be erased

Take a five-state probability law with one trap of mass `p` and four common states of mass `(1-p)/4`. Let `Q_0` preserve the trap and average the common block; let `Pi` average the whole law. For `0<epsilon<1`,

\[
Q_\epsilon=(1-\epsilon)Q_0+\epsilon\Pi,
\qquad
D=Q_\epsilon^*Q_\epsilon=(1-\epsilon)^2Q_0+(2\epsilon-\epsilon^2)\Pi.
\]

Choose the common-block Hadamard signs and trap sign as in ETD29, with any stated signs on cross entries and amplitude strictly below one. This is a strictly positive finite **even** joint law, not a Wilson model. It has the two rigorous weak estimates

\[
s_{\rm good}=(1-\epsilon)^{-2},\quad r=p;
\qquad
s_{\rm all}=(2\epsilon-\epsilon^2)^{-1},\quad r\downarrow0.
\tag{3.1}
\]

The first follows from the common-set minorization. The second follows from the exact two-block eigenvalue of `D`. Using both in (2.1) yields

\[
F(m)=\min\left\{m,\left(1-\frac{\delta}{8s_{\rm good}}\right)m+
\frac{p}{2s_{\rm good}},\left(1-\frac{\delta}{8s_{\rm all}}\right)m\right\}.
\tag{3.2}
\]

It first uses the good-set contraction and eventually the slow all-set estimate. The bound has no fixed floor, but its late rate degenerates as `epsilon -> 0`. If only the first estimate in (3.1) is available, its floor is real information loss in that proof. The new recursion does not remove it by algebra.

## 4. Remaining actual-law gate

The next gate is an actual mesoscopic profile/reserve statement at target accuracy, not an unconditional full `L^2` spectral gap:

\[
\rho\left\{\sum_i\frac{\delta_i}
{16s_i(\delta_i u/8)}<A\right\}\le\epsilon.
\tag{4.1}
\]

All quantities in (4.1) refer to the same original Wilson conditional laws. The ETD29 short-route obstruction remains in force on its proven scales. Longer chains or smaller remainders do not supply a new physical-time interpretation. The source cost of the exceptional event, actual moment/envelope bounds for normalized physical insertions, full source coverage, and physical spectrum matching remain to be proved.
