# ETD29 independent algebra audit and strengthened interfaces

Status: same-model parallel-agent mathematical review and PROVED-DRAFT derivations; not external peer review, formal verification, or Wilson Gibbs evidence. Baseline read: the pinned ETD27 manuscript at commit 09a6e00cb4e0a00bf80f17fb86662e703b468a88, specifically R1--R6. All statements below are finite-dimensional and conditional on the exact factorization and source/invariance contract of ETD27 R4.

## 1. Dimension-free weak-reference error (main strengthened interface)

Let each positive actual band kernel be `K_i`, its one-endpoint-flipped partner `K_i'`, and its weak reference kernel `Q_i`, with `Q_i'` the same endpoint flip. Define

\[
\xi_i=(K_i-K_i')/(K_i+K_i'),\quad
d_i=(K_i/Q_i-K_i'/Q_i')/(K_i/Q_i+K_i'/Q_i'),\quad
\rho_i=(Q_i-Q_i')/(Q_i+Q_i').
\]

Then all variables lie strictly between -1 and 1 and

\[
\xi_i=\tanh(\operatorname{arctanh} d_i+\operatorname{arctanh}\rho_i).
\]

**Theorem.** If `|rho_i| <= eta_i < 1` and `eta=max_i eta_i`, then, for any number of bands and pointwise in the retained configuration,

\[
\left|\operatorname{arctanh}\prod_i\xi_i-
\operatorname{arctanh}\prod_i d_i\right|
\leq\operatorname{arctanh}\eta,
\]

and therefore

\[
\left|\prod_i\xi_i-\prod_i d_i\right|
\leq\delta(\eta):=
\frac{2\eta}{1+\sqrt{1-\eta^2}}.
\]

Both constants are optimal as uniform estimates. In particular the ETD27 signed bias obeys

\[
\boxed{\left|b-\mathbb E_{\mu_{\rm ev}}
[s\prod_i d_i]\right|\leq\delta(\eta),}
\]

**with no factor depending on r**. The probability measure stays the exact symmetrized strong measure `mu_ev`. There is no replacement by a weak-reference or product measure.

**Proof.** Put `F(u)=atanh(prod_i tanh u_i)`. With `q_i=|tanh u_i|`,

\[
\sum_i|\partial_i F|
=\frac{\sum_i(1-q_i^2)\prod_{j\ne i}q_j}
{1-\prod_j q_j^2}\leq 1.
\]

For completeness the numerator inequality follows by induction. If `P=prod_{i<=n}q_i` and `S=sum_{i<=n}(1-q_i^2)prod_{j!=i}q_j <= 1-P^2`, appending `q` gives

\[
qS+P(1-q^2)\leq q(1-P^2)+P(1-q^2)
=(P+q)(1-Pq)\leq(1+Pq)(1-Pq).
\]

The last inequality is `(1-P)(1-q)>=0`. Thus `F` is 1-Lipschitz from the sup norm to the ordinary absolute value. Apply the mean value formula along the line from `u_i=atanh d_i` to `u_i+atanh rho_i`.

For two real arguments distance at most `c`, the largest difference of their tanh values is `2 tanh(c/2)`, attained at arguments `-c/2,+c/2`. Substitution `c=atanh eta` yields `delta(eta)`. The `r=1` case gives equality at `d=-tanh(c/2)`, `rho=eta`; for arbitrary fixed `r`, let all other `d_i` tend to +1 and set their `rho_i=0`. Limits give the same supremum. Positivity excludes infinite log odds but permits approaching the sharp bound.

As `eta->0`, `delta(eta)=eta+O(eta^3)`. Thus only `eta->0` is needed for this approximation, even if `r*eta` fails to tend to zero. This changes the normalization interface, not the open dynamics of `E_ev[s prod d_i]`.

## 2. Sharp six-staple Gram response estimate

Assume arbitrary `beta,lambda>=0`; the physical subdomain `0<=lambda<=beta` is included. Write

\[
U=v_1+v_2,\quad B=v_3+\cdots+v_6,
\quad H=\beta U+\lambda B,
\quad L=2\beta+4\lambda,\quad h=|H|.
\]

The normalized SU(2) radial response is

\[
R=4 A(L)-\frac{A(h)}h H\cdot B,
\qquad A(t)=I_2(t)/I_1(t),
\]

with analytic value `A(h)/h=1/4` at zero. Let

\[
D=\sum_{i<j}(1-v_i\cdot v_j)=18-\tfrac12|U+B|^2.
\]

**Theorem.**

\[
\boxed{0\leq R\leq\min(8,\tfrac45 D).}
\]

The coefficient `4/5` is sharp over these couplings and staples, even with `lambda` held at a fixed finite nonnegative value while `beta` tends to infinity.

**Radial facts.** `A` is nonnegative, increasing, and at most 1. Also `A(t)/t` is decreasing. The latter follows from sphere integration by parts:

\[
\frac{A(t)}t=\frac13\mathbb E_t(1-u_0^2).
\]

Under the tilted spherical law, the distribution of `|u_0|` has density proportional to its untilted density times `cosh(t|u_0|)`. For larger `t` this likelihood ratio increases with `|u_0|`, so `E_t u_0^2` increases. This supplies the stated monotonicity, including the continuous zero endpoint.

The lower bound and the bound 8 are the ETD27 argument: `h<=L`, `-4<=Hhat dot B<=4`, and `A(h)<=A(L)<=1`.

**Case 1: `H dot B >= 0`.** Let

\[
D_{AB}=\sum_{i\leq2,j\geq3}(1-v_i\cdot v_j),\qquad
D_{BB}=\sum_{3\leq i<j\leq6}(1-v_i\cdot v_j),
\]

and `C=beta D_AB+2 lambda D_BB`. Then `H dot B=4L-C`, and `C<=LD/2`, since `beta<=L/2` and `2lambda<=L/2`. Decreasing `A(t)/t` gives

\[
R\leq4A(L)-\frac{A(L)}L H\cdot B
=\frac{A(L)}L C\leq D/2.
\]

If `L=0`, `R=0`; if `h=0<L`, the same argument uses the continuous radial ratio.

**Case 2: `H dot B < 0`.** Necessarily `beta>0`, `a=|U|>0`. Let `b_0=|B|<=4` and `x=-U dot B/a`. Then `0<x<=b_0<=4`. Adding a nonnegative multiple of `B` to `U` increases its unit-direction projection onto `B`, because the derivative is a nonnegative Cauchy--Schwarz remainder. Consequently `Hhat dot B >= -x`, and `R<=4+x`. Moreover

\[
D=18-\tfrac12(a^2+b_0^2-2ax)
\geq18-\tfrac12(16+\max(0,4-4x))
=\min(10,8+2x).
\]

Here `a in [0,2]` and the convex quadratic `a^2-2ax` is at most the larger of its endpoint values. If `x<=1`, `R<=4+x<=D/2`; if `x>=1`, `R<=8<=(4/5)D`. This proves the global result.

**Sharpness and a counterexample to `R<=D/2`.** Choose orthogonal unit vectors `v,w`, set the four transverse staples to `v`, and set

\[
v_1=-\epsilon v/2+\sqrt{1-\epsilon^2/4}\,w,\quad
v_2=-\epsilon v/2-\sqrt{1-\epsilon^2/4}\,w.
\]

Then `U=-epsilon v`, `D=10+4epsilon-epsilon^2/2`. Hold `lambda` fixed and take `epsilon=beta^{-1/2}`, `beta->infinity`. Both `L` and `h=beta epsilon-4lambda` diverge, so `R->8`, `D->10`, and `R/D->4/5`. Thus the globally tempting coefficient `1/2` is false. The consequence `R<=8 sum_incident(1-W_p)` follows from the inherited `D<=10 sum_incident(1-W_p)`. A later concurrent packet at a7f40c598a07e87b6ae8cca5f1bada058b23df69 independently obtained the same sharp 4/5 coefficient and supplied the stronger exact identity, for the common incident private link u,

\[
D=6\sum_i(1-u\cdot v_i)-\frac12\left|\sum_i v_i-6u\right|^2
\leq6\sum_i(1-W_i).
\]

We credit and adopt that identity: `R <= (24/5) sum_incident(1-W_p)`. Expanding the displayed square proves it directly. This is a local constant improvement, not the missing cross-band dynamical estimate; the coincident 4/5 result is not claimed as exclusive to this packet.

## 3. Exact decoder criterion and overlap budget

Let `I` be the invariant sigma field of all endpoint flips, and retain the ETD27 distinction between original strong marginal `mu` and `mu_ev`. Define

\[
g=s\prod_i\xi_i,\quad a=|g|=\prod_i|\xi_i|.
\]

Then `g` and `a` are invariant, `E_mu[s|I]=g`, and `mu` and `mu_ev` agree on invariant observables. The minimum classification error of any `I`-measurable sign-valued detector is exactly

\[
\boxed{\epsilon_*={1-\mathbb E_{\mu_{ev}}a\over2}.}
\]

This is an equality, not merely the lower bound obtained from a particular decoder. It follows by minimizing `(1-fg)/2` pointwise over `f=+1,-1`.

In contrast `E_mu_ev[s|I]=0`, since `mu_ev` is flip invariant and `s` is odd. Confusing these two conditional laws would invalidate the criterion.

Choose `sigma=sign(g)`, with an invariant tie rule at zero. Then

\[
b=\mathbb E_{\mu_{ev}}[\sigma a],\qquad
|b-\mathbb E_{\mu_{ev}}\sigma|\leq2\epsilon_*.
\]

A highly successful invariant detector therefore forces the unsigned product near one but leaves genuine signed cancellation possible.

For conditional two-replica disagreement, two conditionally independent target signs at fixed `I` disagree with probability `(1-g^2)/2`. Its average lies between `epsilon_*` and `2 epsilon_*`.

### A quantitative overlap observable

Put

\[
\chi_i=1-\xi_i^2
={4K_iK_i'\over(K_i+K_i')^2},\qquad Q=\sum_i\chi_i.
\]

Each `chi_i` is an orbit invariant, so its joint law, and the law of `Q`, are the same under `mu` and `mu_ev`. There is no independence requirement. The following pointwise bounds are sharp at fixed `Q`:

\[
\sqrt{(1-Q)_+}\leq a
\leq(1-Q/r)^{r/2}\leq e^{-Q/2}.
\]

The lower bound follows from `prod(1-chi_i)>=1-sum chi_i`; the upper bound is AM--GM. If `P(Q>=K)>=1-epsilon`, this gives

\[
|b|\leq\epsilon+(1-\epsilon)(1-K/r)^{r/2}
\leq\epsilon+(1-\epsilon)e^{-K/2}.
\]

Hence divergence of `Q` in probability suffices for unsigned contraction. It is not necessary: one exactly vanishing `xi_i` already makes the product zero with `Q=1`. Conversely, `epsilon_*->0` is equivalent to `Q->0` in probability. In particular, for every `K>0`,

\[
\mathbb P(Q\geq K)\leq
\frac{2\epsilon_*}{1-e^{-K/2}}.
\]

### Reference transfer without additive error

The exact Möbius formula gives

\[
1-\xi_i^2
=(1-d_i^2){1-\rho_i^2\over(1+d_i\rho_i)^2}
\geq {1-\eta_i\over1+\eta_i}(1-d_i^2).
\]

Therefore

\[
\boxed{|b|\leq\mathbb E_{\mu_{ev}}
\exp\left[-\frac12\sum_i
{1-\eta_i\over1+\eta_i}(1-d_i^2)\right].}
\]

This remains entirely on the actual strong symmetrized law. It is a sufficient dynamical criterion, not a proof that the budget is large.

If at least `k` bands have `|log(A_i/A_i')|<=L_*`, outside a failure event of probability `epsilon`, and all their `eta_i<=eta<1`, a sharper occupation form is

\[
\boxed{|b|\leq\epsilon+(1-\epsilon)
\left[{\tanh(L_*/2)+\eta\over1+\eta\tanh(L_*/2)}\right]^k.}
\]

This has no additive reference error at all. It uses the exact upper bound on each actual `|xi_i|`; bands outside the good set contribute factors at most one.

## 4. Scope of the audit

R1 pooled derivative, R2 local conditional independence, R3 mixed-cumulant reduction, R4 orbit averaging, and R5 three-replica identity are consistent under their stated contracts. R3 requires nonnegative couplings; R2 requires the source to avoid private variables or otherwise preserve the actual factorization; R4 requires actual prior/source invariance under every `T_i`, not merely equal marginal probabilities of `m`. The detector is under the original law, as clarified above.

No new estimate here proves actual Wilson occupation, signed cancellation, the inherited ETD11 probability tail, physical running coupling, source completeness, spectral matching, or a continuum mass gap. The dimension-free theorem changes a genuine all-orders interface but does not solve those tasks.
