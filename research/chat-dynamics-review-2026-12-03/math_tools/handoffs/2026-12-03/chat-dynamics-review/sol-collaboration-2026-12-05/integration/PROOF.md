# From early variance retention to the full-gauge Riccati estimate

2026-12-05. The early estimate enters through a lower bound at one positive observation strength. A scalar comparison then permits the large full-gauge Ward coefficient without a condition at the singular endpoint \(t=0\).

## 1. Hypotheses and bound

Use the actual stationary reversible physical pair \((X,Y)\), the signal \(S=X+Y\), and the observation \(Z_t=tS+B_t\) for \(0\le t\le\beta\), with Brownian motion independent of the pair. Let \(P=e^{-aH}\) be the original positive physical transfer after vacuum normalization. For a centered unit source \(w\), define
\[
\begin{gathered}
 d=\langle w,(I-P)w\rangle,\qquad
 V_w(t)=\mathbb E\operatorname{Var}(w(X)\mid Z_t),\qquad
 V_+(t)=V_w(t)-d/2,\\
 c_t=\operatorname{Cov}(w(X),S\mid Z_t),\qquad
 R(t)=\mathbb E\|c_t\|^2,\qquad g(t)=R(t)/V_+(t).
\end{gathered}
\]
For the bounded finite-volume Wilson signal the Gaussian seam and swap identities give \(V_w(0)=1\), \(V_w(\beta)=d>0\), \(-V_+'=R\), and
\[
 J=\int_0^\beta g(t)\,dt,\qquad d=\frac{2}{1+e^J}.
\]
The integrated filtering moments give \(g\ge0\), with \(g\) absolutely continuous on compact intervals away from zero. The scalar argument uses just this regularity, the swap identity, and the following two estimates.

- Choose \(0<t_0\le\beta\) and \(0<\eta\le1\) with \(V_w(t_0)\ge\eta\).
- For \(A\ge0\), \(p\ge0\), suppose \(g'+g^2-pg/t\le A^2\) almost everywhere on \([t_0/2,\beta]\).

Set
\[
 v_0=\eta/2,\qquad L=\log(1/v_0),\qquad
 B=\max\{p+1,2L\},\qquad K=B-p/2,\qquad U=2\beta/t_0.
\]
Then
\[
 \boxed{\displaystyle
 J\le L+A\beta+\frac p2\log U
       +K\log\!\left(1+\frac{U-1}{1+A\beta/K}\right).
 }\tag{1}
\]
Inserting its right side into \(2/(1+e^J)\) gives the physical \(I-P\) lower bound. For \(A=0\), (1) reads \(J\le L+B\log U\). For fixed \(A>0\), the final logarithm is bounded by \(\log(1+2K/(A t_0))\), so the coefficient of the late-time \(\log\beta\) term is \(p/2\).

## 2. Proof

The monotone variance satisfies \(d\le V_w(t_0)\). Thus \(V_+(t_0)\ge\eta/2\) and
\[
 \int_0^{t_0}g(t)\,dt=\log\big(V_+(0)/V_+(t_0)\big)\le L .
\]
An averaging argument supplies \(s\in[t_0/2,t_0]\) with \(g(s)\le 2L/t_0\). The argument can choose \(s\) separately for each source. Since \(s\le t_0\), \(s g(s)\le2L\).

On \([s,\beta]\) consider
\[
 h(t)=A+\frac{p}{2t}+\frac{K}{t(1+At/K)}.
\]
For \(x\ge0\), \(x+K/(1+x/K)=K+x^2/(K+x)\). Hence \(th(t)\ge p/2+K=B\) and \(h(s)\ge g(s)\). If \(A=0\), \(h=B/t\) and
\[
 h'+h^2-ph/t=B(B-p-1)/t^2\ge0.
\]
For \(A>0\), write \(x=At\), \(C_p=p(p+2)/4\), and \(f(x)=K/[x(1+x/K)]\). Substituting \(h(t)=p/(2t)+A(1+f(x))\) gives
\[
 h'+h^2-ph/t-A^2
     =A^2\left(f'+2f+f^2-C_p/x^2\right).
\]
Multiplying the bracket by \(x^2(1+x/K)^2\) gives
\[
 (K^2-K-C_p)+(2K-2-2C_p/K)x+(2-C_p/K^2)x^2.
\]
All coefficients are nonnegative because \(K\ge p/2+1\) and \(C_p=(p/2)(p/2+1)\). This proves the supersolution inequality. Subtracting it from the inequality for \(g\) gives
\[
 (g-h)'+(g+h-p/t)(g-h)\le0.
\]
The ordinary integrating factor on \([s,\beta]\) applies since \(s>0\). It gives \(g\le h\) on the whole interval. In particular the proof does not require a uniform small-\(t\) bound on \(g\) and allows \(p\) above one.

The initial integral through \(s\) is at most \(L\). The remaining integral is bounded by
\[
 \int_s^\beta h(t)\,dt
 =A(\beta-s)+\frac p2\log(\beta/s)
   +K\log\!\left(\frac{\beta}{s}\frac{1+As/K}{1+A\beta/K}\right).
\]
The last ratio is \(1+(\beta/s-1)/(1+A\beta/K)\). Use \(s\ge t_0/2\) to obtain (1). The formula also follows directly when \(s=\beta\), in which case the late integral vanishes.

## 3. Input from the actual full-gauge tensor

Let \(T\) be the Hessian of the posterior mean of \(w(X)\) with respect to \(Z_t=z\), and \(H_F\) the full-gauge horizontal projection. Let \(\Pi_N\) retain the ordered near-neighbor edge blocks of the full-gauge Ward estimate. In the same finite Wilson pair the audited full-gauge estimate gives
\[
 \mathbb E\|T\|_{\rm HS}^2
 \le \mathbb E\|T H_F\|_{\rm HS}^2+384\mathbb E\|\Pi_N T\|_{\rm HS}^2
      +4608 R/t.
\]
Let \(\mathcal C\) be the even-star orbit label of \(S\), and
\[
 \Delta_{\rm orb}(t)=\mathbb E\!\left[
 c_t^*\,\mathbb E[\operatorname{Cov}(S\mid\mathcal C,Z_t)\mid Z_t]\,c_t\right].
\]
Conditional total covariance, the Gram inequality after conditioning on \(\mathcal C\), and the PRE-02 negative drift give
\[
 g'+g^2
 \le \frac{\mathbb E\|T\|_{\rm HS}^2-2\Delta_{\rm orb}}{V_+}.
\]
Consequently the scalar hypothesis holds with \(p=4608\) if
\[
 \frac{\mathbb E\|T H_F\|_{\rm HS}^2
       +384\mathbb E\|\Pi_N T\|_{\rm HS}^2-2\Delta_{\rm orb}(t)}{V_+(t)}
 \le A^2
 \quad\text{for almost every }t\in[t_0/2,\beta].
 \tag{2}
\]
The estimate permits an early retention proof from the cycle representation or any other estimate on the same actual \(V_w\). A finite-volume early window that shrinks with spatial size does not supply a common \(t_0\). The large \(p\) remains costly. Even (1) gives a polynomial \(\beta^{2304}\) in the denominator at fixed \(A>0\), and a generally large constant depending on \(A,\eta,t_0\). For \(A=0\) the polynomial has exponent \(B\ge4609\).

The original COL-23 target concerns a weighted collective susceptibility \(K_w\) from a fixed-terminal augmentation. Inequality (2) is a different, source-aligned sufficient input using signed mixed tensor production for the actual observation clock. The argument proves neither a uniform upper for (2) nor the original \(K_w\) integral bound. It also leaves open the common early retention \((t_0,\eta)\) for normalized actual late states.

## 4. Positive spectral closure under a uniform physical price

For a family of actual transfers \(P_a=e^{-aH_a}\), let \(W_a v\) be a centered physical source and \(w\) the normalized \(P_a^{N_a}W_a v\) whenever this late vector is nonzero. Suppose the hypotheses above hold with common \(A,\eta,t_0,p\) over the required source family and cutoffs. Write \(J_{\rm bd}(a)\) for the right side of (1) at the independently matched \(\beta(a)\). If
\[
 J_{\rm bd}(a)\le\log(1/a)+C_*
\]
in fixed physical units, then \(d\ge\rho_a=2/(1+\exp(J_{\rm bd}(a)))\), and for \(0<a\le1\) this gives \(\rho_a\ge \kappa a\) with \(\kappa=2/(1+e^{C_*})\). For fixed \(A>0,\eta,t_0,p\), a strict margin \(A\limsup_{a\to0}\beta(a)/\log(1/a)<1\) with finite \(\limsup\) suffices for this budget. The \(A=0\) formula also suffices when \(\beta(a)=O(\log(1/a))\). These are conditions on a trajectory and uniform estimates, not estimates of that trajectory.

In quadratic forms the late price reads
\[
 W_a^*P_a^{N_a}(I-P_a)P_a^{N_a}W_a
 \succeq \rho_a W_a^*P_a^{2N_a}W_a .
\]
It directly fits the one-operator comparison because \(0\preceq I-P_a\preceq I-P_a^2\). It also gives an elementary spectral argument. For a fixed \(v\), set \(m_k=\langle W_av,P_a^kW_av\rangle\). This is the \(k\)-th moment of a positive measure on \([0,1]\), so \(m_{k+1}^2\le m_km_{k+2}\) by Cauchy–Schwarz. The adjacent moment ratios are nondecreasing wherever defined. From \(m_{2N_a+1}\le(1-\rho_a)m_{2N_a}\), all earlier ratios through that index are at most \(1-\rho_a\). The zero-moment case gives the desired bound directly for positive indices. Hence \(m_k\le(1-\rho_a)^k m_0\) for \(k\le 2N_a+1\).

If \(aN_a\to\infty\), the estimate includes \(k=\lfloor t/a\rfloor\) for every fixed \(t\ge0\) at sufficiently small \(a\). Under convergence of the corresponding normalized physical moments to \(\int e^{-tE}\,d\mu(E)\), it yields \(\int e^{-tE}\,d\mu(E)\le e^{-\kappa t}\) for every \(t\ge0\). A positive limiting spectral mass below \(\kappa\) would have positive mass in some \([0,\kappa-\varepsilon]\), contradicting this bound at large \(t\). Thus the conditional lower endpoint holds on the covered source measures. A physical spectral conclusion also requires that these sources cover the relevant nonvacuum subspace, plus the continuum and vacuum identification. The common \(A,\eta,t_0\), the matched \(a,\beta(a)\), the late scaling, and the full physical coverage are not supplied by this lemma.

## 5. Verification and pinned inputs

The accompanying exact arithmetic script checks 400 parameter tuples and makes 800 assertions for the supersolution inequality and initial dominance, including \(A=0\), \(p=4608\), and cases where either term sets \(B\). The comparison and the resulting spectral implication are analytic. No production chain or propagated-state measurement was run.

- [PRE-02 Riccati–Hermite](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/5481dd799e8ec0e9a4586f20ca04286618bba294/research/frontier-method-distillation-2026-12-03/localization-prep-1204/RICCATI-HERMITE.md)
- [COL-27 Full gauge cap](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/5481dd799e8ec0e9a4586f20ca04286618bba294/research/frontier-method-distillation-2026-12-03/full-gauge-cycles-1204/FULL-GAUGE-CAP.md) and [COL-29 Swap reserve](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/5481dd799e8ec0e9a4586f20ca04286618bba294/research/frontier-method-distillation-2026-12-03/full-gauge-cycles-1204/SWAP-RESERVE.md)
