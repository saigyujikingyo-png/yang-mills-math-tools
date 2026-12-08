# ETD30-W2/W3 — pay exterior tilts and the tails of normalized sources

2026-12-08. Status: **PROVED-DRAFT source adapters**. The source assumptions are explicit; their uniform validity on a refining physical Wilson family is **OPEN**. These results do not replace the actual weak-profile/reserve input in `WEAK-SOURCE-PROFILE.md`.

## 1. Two distinct source operations

Let `rho` be the actual outer law in ETD29 and let `b_omega=E[s|omega]` denote the exact conditional marker. Its original endpoint caps and terminal label are retained. The notation includes the actual lower projective endpoint when the conditional chain requires it.

A **legal exterior weight** is a nonnegative integrable function of the links outside both original private seam strips, independent of the target label `m`. It may be considered as an outer-measurable function, but mere outer measurability is not the physical source contract. For a legal weight `g` with `E_rho g>0`,

\[
w=\frac{g}{E_\rho g},\quad E_\rho w=1,
\qquad b_g=E_\rho[w b_\omega].
\tag{1.1}
\]

Only this exterior reweighting leaves the conditional kernels from W1 unchanged. A source touching an integrated band generally changes its kernels or endpoint caps and must be derived again. A target-label-dependent function is not admitted by the source construction here.

A **terminal insertion** is instead a function in the later `L^2(pi_n)` acted on by the actual signed product `S=T_1...T_n`. The linear transport bound for such an insertion and the quadratic exterior-source bound (1.1) are different statements. Both are treated below; neither is substituted for the other.

## 2. W2: an unweighted exceptional probability is not source-uniform

**Obstacle.** An outer event may have probability `epsilon -> 0` under `rho` and still have order-one probability under a normalized positive source. Replacing `rho(E)` by its unweighted bound in every source-weighted theorem is invalid.

**Retrieved mechanism.** van Erven–Harremoës, [arXiv:1206.2459v2](https://arxiv.org/pdf/1206.2459v2), Theorem 9, apply data processing to a sub-sigma-field; their Example 1 computes the divergence of conditioning on an event. We apply this to the two-cell partition `{E,E^c}` of the actual exterior law and keep the normalization in (1.1).

### Theorem W2.1 — exceptional-set cost of a legal source

Assume `|b_omega| <= a` on `E^c`, `|b_omega| <= 1` everywhere, `rho(E)=epsilon`, and `0<=a<=1`. Then

\[
|b_g|\le a+(1-a)\rho_w(E).
\tag{2.1}
\]

For any `p>1`,

\[
\rho_w(E)\le \min\{1,\|w\|_{L^p(\rho)}\epsilon^{1-1/p}\}.
\tag{2.2}
\]

If `h=E_rho[w log w]` is finite and `0<epsilon<1`, then, writing `t=rho_w(E)`,

\[
\operatorname{kl}(t\Vert\epsilon)
=t\log\frac t\epsilon+(1-t)\log\frac{1-t}{1-\epsilon}
\le h.
\tag{2.3}
\]

Thus the largest `t` in `[epsilon,1]` satisfying (2.3) is a valid upper bound; when `h>=log(1/epsilon)` it is one. An elementary, looser form is

\[
\rho_w(E)\le
\min\left\{1,\frac{h+\log2}{\log(1/\epsilon)}\right\}.
\tag{2.4}
\]

**Proof.** Split the expectation of `w|b_omega|` between the event and its complement. Equation (2.2) is Holder's inequality with the original `rho`. For (2.3), convexity of `x log x` on each cell gives

\[
\int_E w\log w\,d\rho\ge t\log(t/\epsilon),
\quad
\int_{E^c}w\log w\,d\rho\ge(1-t)\log((1-t)/(1-\epsilon)).
\]

The entropy of a Bernoulli variable is at most `log 2`, and the term `-(1-t)log(1-epsilon)` is nonnegative, giving (2.4). `□`

For a physical square source `g=|f|^2`, the cost in (2.2) is exactly

\[
\|w\|_p=\frac{\|f\|_{2p}^2}{\|f\|_2^2}.
\tag{2.5}
\]

There is no omitted denominator. If `w=1_E/epsilon`, then `rho_w(E)=1` and `h=log(1/epsilon)`; replacing this weight by a strictly positive approximation changes nothing about the obstruction. This is an inference counterexample on a finite probability space. It does not assert that the physical class contains this event detector.

**Resulting new gate.** A weak-reserve failure probability is useful for a specified source family only with an `L^p`, entropy, event-mass, or equivalent tail budget for its normalized likelihoods. The actual Wilson source family must supply that budget.

## 3. W3: bounded caps, actual Orlicz contraction, and uniform integrability

**Obstacle.** A bounded bare observable can become large after centering and division by a vanishing variance. Individual bounded-cap estimates therefore do not cover a family of normalized physical states. The issue persists even if every lattice has a finite dimensional Hilbert space.

**Retrieved mechanism.** Andrieu–Lee–Power–Wang, [arXiv:2312.11689v1](https://arxiv.org/pdf/2312.11689v1), section 2.5, Definition 22 and Proposition 23, use truncation and an Orlicz tail to lift bounded-function convergence. The distinction between general `L^2` norm convergence and source-controlled convergence is explicit immediately after Proposition 23. Here the argument is re-derived for signed, inhomogeneous, actual-marginal transport, and separately for legal quadratic exterior sources.

### Theorem W3.1 — domination preserves actual source norms

For every convex nondecreasing `Phi:[0,infinity)->[0,infinity]` with `Phi(0)=0`,

\[
\int\Phi(|T_if|/K)\,d\pi_i
\le\int\Phi(|f|/K)\,d\pi_{i+1},\qquad K>0.
\tag{3.1}
\]

Indeed, `|T_if|<=Q_i|f|`, Jensen applies to the normalized conditional row, and integration uses the **actual second marginal normalization**. Thus all finite `L^p` norms and the corresponding Luxemburg Orlicz norm contract along the chain. The laws need not be equal from step to step.

Suppose a certified bounded-cap estimate is available for the product:

\[
\|Sh\|_2^2\le B,\qquad |h|\le1,
\quad 0\le B\le1.
\tag{3.2}
\]

Such a `B` follows from W1, including the direct-integral version over the actual exterior. For an arbitrary `f in L^2` and any `A>0`, phase-preserving clipping gives

\[
\|Sf\|_2\le A\sqrt B+
\left(\int |f|^2\mathbf1_{\{|f|>A\}}\,d\pi_n\right)^{1/2}.
\tag{3.3}
\]

Clipping commutes with the global sign on an odd lift. The clipped function need not remain in a chosen physical source span; this is harmless because (3.2) holds for all bounded terminal functions in the actual operator domain. If a separate estimate held only for a single marker, this use would not be allowed.

For `p>2`, taking `A=||f||_p B^{-1/p}` yields

\[
\|Sf\|_2\le2\|f\|_p B^{1/2-1/p}.
\tag{3.4}
\]

If `Phi(t)/t^2` is nondecreasing and tends to infinity, and `E Phi(|f|/K)<=1`, then

\[
\|Sf\|_2\le
\inf_{A>0}\left[A\sqrt B+
\frac{A}{\sqrt{\Phi(A/K)}}\right].
\tag{3.5}
\]

The two statements are direct applications of the tail bound. When a denominator vanishes, that choice of `A` is discarded. A source-dependent `K` is a cost, not a universal constant.

### Theorem W3.2 — the exact source-uniform inference criterion

Let `C` be a family of **legal exterior functions** normalized by `||f||_{L^2(rho)}=1`. Define its square-tail function

\[
\Theta_C(K)=\sup_{f\in C}\int |f|^2\mathbf1_{\{|f|^2>K\}}\,d\rho.
\tag{3.6}
\]

For every real conditional marker `|b_omega|<=1`,

\[
\sup_{f\in C}\left|E_\rho[b_\omega |f|^2]\right|
\le \inf_{K>0}\left[K\,E_\rho|b_\omega|+\Theta_C(K)\right]
\le \inf_{K>0}\left[K\|b_\omega\|_2+\Theta_C(K)\right].
\tag{3.7}
\]

In particular, if the squares of the class are uniformly integrable, meaning `Theta_C(K)->0`, any bounded conditional markers with `||b_n||_2->0` have source-uniform bias tending to zero.

Conversely, if this tail condition fails, there exist events `E_n` with `rho(E_n)->0`, sources `f_n in C`, and a constant `c>0` such that

\[
\|\mathbf1_{E_n}\|_2\longrightarrow0,
\qquad
E_\rho[\mathbf1_{E_n}|f_n|^2]\ge c.
\tag{3.8}
\]

Thus uniform integrability is necessary and sufficient for a source-uniform conclusion **based only on bounded-marker convergence**, for arbitrary possible bounded conditional markers. Necessity is not a no-go theorem for the specific signed Wilson marker: additional signed cancellation could still help that marker.

**Proof.** Split `|f|^2` at level `K` and use `|b|<=1`. If uniform integrability fails, choose `K_n->infinity` and `f_n` with tail mass at least `c`, and put `E_n={|f_n|^2>K_n}`. Markov gives `rho(E_n)<=1/K_n`. Equations (3.8) follow. The same proof works for varying probability spaces `rho_a`, with a uniform tail supremum over the stipulated source family and lattice parameters. `□`

A practical sufficient condition is, for some `p>2`, `sup_C ||f||_p <= C_p`, which gives

\[
\Theta_C(K)\le C_p^p K^{1-p/2}.
\tag{3.9}
\]

A superlinear Orlicz control of the normalized squares is another: if `Psi(t)/t -> infinity` and `sup_C E Psi(|f|^2)<=C_Psi`, then

\[
\Theta_C(K)\le C_\Psi\sup_{t>K}\frac{t}{\Psi(t)}.
\tag{3.10}
\]

These are conditions on the actual source laws. No Haar or independent-coordinate moment estimate is substituted.

There is a sharper direct `L^p` consequence when W1 supplies `||b_omega||_2<=tau`, `0<=tau<=1`. For `||f||_2=1`, Holder gives

\[
\left|E[b_\omega |f|^2]\right|
\le \|f\|_p^2\begin{cases}
\tau^{2(p-2)/p},&2<p\le4,\\
\tau,&p\ge4.
\end{cases}
\tag{3.11}
\]

For the first range use `q=p/(p-2)>=2` and `E|b|^q<=E|b|^2`. For the second, `q<=2` and `||b||_q<=||b||_2`. This is an **exterior quadratic-source** bound; its exponents are not those of the linear terminal bound (3.4).

### Normalization cannot be dismissed because bare Wilson traces are bounded

For a real bare observable `|O|<=1` with positive variance, the centered normalized insertion

\[
f=\frac{O-E O}{\sqrt{\operatorname{Var}(O)}}
\]

has `||f||_infinity<=2/sqrt(Var(O))`. A vanishing variance therefore matters. For the elementary probability example `O=1_E` with `rho(E)=p`,

\[
f=\frac{\mathbf1_E-p}{\sqrt{p(1-p)}},
\qquad
\|f\|_r^r=p\left(\frac{1-p}{p}\right)^{r/2}
+(1-p)\left(\frac p{1-p}\right)^{r/2}.
\tag{3.12}
\]

For `r>2`, this diverges as `p->0`. The example is a source-normalization diagnostic, not an assertion that a specific Wilson loop has this distribution. The actual loop variances and higher normalized moments are still to be estimated.

## 4. Exact location of the remaining physical work

These adapters establish a source-class route that does not assume an all-source `L^2` gap. To use it, one must prove the actual mesoscopic weak reserve, and then either an event-likelihood budget (W2), a uniform square-tail budget (W3), or the finite-source matrix/envelope budget in `FINITE-SOURCE-COVERAGE.md`. A source intersecting private integration variables needs a new exact conditional identity first. None of these analytic adapters proves physical source coverage, a mass gap, or the relation between auxiliary band count and physical time.
