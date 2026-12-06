# Swap reserve and the source-specific negative drift

2026-12-05. Audit and continuation of COL-29 in the ordinary finite-volume physical Perron transfer. The two-sided full fixed-sum bound and the antisymmetric reserve formula are correct. Conditioning on the observed gauge-star shape gives a computable negative term in the mixed tensor production. The resulting Ward–Hardy comparison has an exact scalar solution. A gauge-invariant SU(2) example identifies where a local-to-full fibre comparison requires Wilson-specific information.

## 1. Full sum and swap audit

Let \((X,Y)\) be the stationary reversible pair with transition \(P=e^{-aH}\). Write \(S=X+Y\) and \(Z_t=tS+B_t\) with independent Brownian motion. At \(t=\beta\) the Gaussian seam makes \(X,Y\) conditionally iid and gives \(P=\mathcal Q_Z^*\mathcal Q_Z\), where \(\mathcal Q_Z w=\mathbb E[w(X)\mid Z_\beta]\). Put \(\mathcal Q_S w=\mathbb E[w(X)\mid S]\), \(D_1=I-P\), \(L_S=I-\mathcal Q_S^*\mathcal Q_S\), and \(W_\pm=(w(X)\pm w(Y))/2\). Exchange symmetry and the conditional Markov factorization through \(S\) give the exact identities
\[
\begin{aligned}
\langle w,L_Sw\rangle&=\tfrac12\langle w,D_1w\rangle+\mathbb E\operatorname{Var}(W_+\mid S),\\
\langle w,(D_1-L_S)w\rangle&=\mathbb E\operatorname{Var}(\mathcal Q_Sw\mid Z_\beta).
\end{aligned}
\]
For the first, use \(\mathbb E[W_-\mid S]=0\), conditional orthogonality of the parities, and \(\mathbb E|W_-|^2=\langle w,D_1w\rangle/2\). The second is total variance with the observation conditionally independent of \(w(X)\) given \(S\). Thus \(D_1/2\preceq L_S\preceq D_1\), also on complex sources. Conditioning on exterior links can only lower the full fixed-sum variance.

For centered unit \(w\), write \(d=\langle w,D_1w\rangle\), \(\ell_S=\langle w,L_Sw\rangle\), and \(V_w(t)=\mathbb E\operatorname{Var}(w(X)\mid Z_t)\). Observations respect the exchange symmetry, so the response and tensor of \(w(X)\) are those of \(W_+\). With \(R=\mathbb E\|\operatorname{Cov}(w(X),S\mid Z_t)\|^2\), set \(V_+=V_w-d/2\). The filtering variance identity gives \(-V_+'=R\), while \(V_+(0)=1-d/2\) and \(V_+(\beta)=d/2\). Therefore
\[
 d=\frac{2}{1+\exp\!\left(\int_0^\beta R/V_+\,dt\right)}.
\]
The positive terminal posterior gives \(d>0\) for a nonconstant source at each finite box.

## 2. Signed production from the actual shape posterior

Let \(\mathcal C\) be the even-star Gram label of \(S\) from COL-24. Invariance gives \(u(\mathcal C)=\mathbb E[w(X)\mid\mathcal C]=\mathbb E[w(X)\mid S]\), so \(\ell_{\rm star}=\ell_S\). Given \((\mathcal C,Z_t=z)\), put \(b=\mathbb E[S\mid\mathcal C,z]\), \(A=\operatorname{Cov}(S\mid\mathcal C,z)\), and \(\bar A_t(z)=\mathbb E[A\mid Z_t=z]\). These are actual posterior averages using the correlated shape prior. In the even star with representative \(s\) and \(L_sa=(a s_e)_e\), let \(h=|L_s^*z_v|\), \(\omega=L_s^*z_v/h\), and \(u_4=Z_4'/Z_4\). The block of \(A\) is
\[
 L_s\left(u_4'(h)\omega\omega^*+\frac{u_4(h)}h(I-\omega\omega^*)\right)L_s^*.
\]
The middle factor is \(I/4\) at \(h=0\). This is the covariance of a tilted unit quaternion mapped by \(L_s\), independent of representative. \(A\) is block diagonal because the conditional orbit law factors over the even stars.

Write \(c=\operatorname{Cov}(u,b\mid Z_t)=\operatorname{Cov}(w(X),S\mid Z_t)\), \(\sigma=\operatorname{Var}(u\mid Z_t)\), \(B=\mathbb E\sigma=V_w-\ell_S\), and \(C_t=\operatorname{Cov}(S\mid Z_t)\). Unless \(u\) is constant, \(B>0\) by the positive Gaussian likelihood. If \(u\) is constant, \(d=1\) and \(R=0\). Since \(C_t=\bar A_t+\operatorname{Cov}(b\mid Z_t)\) and the conditional Gram inequality gives \(\operatorname{Cov}(b\mid Z_t)\succeq cc^*/\sigma\), the drift \(D_{\rm drift}=\mathbb E[c^*C_tc]\) satisfies
\[
\begin{aligned}
D_{\rm drift}&=R^2/B+\Delta,\\
\Delta&=\underbrace{\mathbb E[c^*\bar A_t c]}_{\Delta_{\rm orb}}
+\mathbb E\!\left[c^*\big(\operatorname{Cov}(b\mid Z_t)-cc^*/\sigma\big)c\right]
+\mathbb E\!\left[\sigma\big(\|c\|^2/\sigma-R/B\big)^2\right].
\end{aligned}
\]
Take zero for quotient expressions at \(\sigma=0\), which forces \(c=0\). All three terms are nonnegative. The last follows by expanding the square and using \(\mathbb E\|c\|^2=R\). The first uses only the posterior average of the explicit local covariance.

With \(T=\nabla_z^2\mathbb E[w(X)\mid Z_t=z]\), PRE-02 gives \(R'=\mathbb E\|T\|_{\rm HS}^2-2D_{\rm drift}\). The quotient \(g_S=R/B\) obeys \(g_S'+g_S^2=(\mathbb E\|T\|_{\rm HS}^2-2\Delta)/B\) exactly. For the stable \(g=R/V_+\) the exact equation is
\[
 g'+g^2=\frac{\mathbb E\|T\|_{\rm HS}^2-2\Delta}{V_+}
                    -2(V_+/B-1)g^2.
\]
Here \(B\le V_+\) by the full-sum lower price, and \(V_+\ge V_w/2\) even if \(B\) tends to zero. Thus signed production with only \(\Delta_{\rm orb}\) subtracted gives a sufficient bound with a stable denominator.

## 3. A sufficient quantity and the exact scalar comparison

Let \(H_E\) be the even-gauge horizontal projection. In COL-25's 24-dimensional star estimate \(22I_v\le 2\sqrt{I_vJ_v}+R_v/t\), apply \(2\sqrt{I_vJ_v}\le \theta I_v+J_v/\theta\). Summing the Ward identity \(3I_v\) and using the horizontal radial derivative bound gives
\[
 \mathbb E\|T\|_{\rm HS}^2\le
 (1+\lambda_\theta)\mathbb E\|T H_E\|_{\rm HS}^2+p_\theta R/t,\qquad
 \lambda_\theta=\frac{3}{\theta(22-\theta)},\quad
 p_\theta=\frac{3}{22-\theta},\quad 0<\theta<19.
\]
The usual \(\theta=11\) gives \(\lambda_\theta=3/121\), \(p_\theta=3/11\). With full-gauge horizontal projector \(H_F\) and COL-27 §7 neighbourhood block projection \(\Pi_N\), a single signed quantity can use both estimates:
\[
 \mathcal M_{w,\theta}(t)=
 \frac{\min\!\left\{
 (1+\lambda_\theta)\mathbb E\|T H_E\|_{\rm HS}^2,\
 \mathbb E\|T H_F\|_{\rm HS}^2+384\mathbb E\|\Pi_N T\|_{\rm HS}^2
                    +(4608-p_\theta)R/t
 \right\}-2\Delta_{\rm orb}(t)}{V_+(t)}.
\]
The even term alone gives a valid sufficient estimate. The full-gauge term can be used where cheaper, with the fixed-terminal sparse bound for its local matrix blocks where available. This minimum retains the even-regime time exponent at zero. The unresolved collective term in the sparse bound and the true horizontal energies still require control.

Suppose \(\mathcal M_{w,\theta}\le A^2\) almost everywhere with a common \(A\ge0\) for the actual unit source class. Then \(g'+g^2-p g/t\le A^2\), \(p=p_\theta\). Put
\[
 h_p(x)=\sum_{k\ge0}\frac{x^{2k}}{4^k k!((1-p)/2)_k}.
\]
The power series solves \((d^2/dt^2)h_p(At)-(p/t)(d/dt) h_p(At)=A^2h_p(At)\), so \(g_*=(d/dt)\log h_p(At)\) satisfies equality. At each finite box the gauge center gives \(c_0=0\), and bounded signal and the PRE-02 differential identity imply \(R(t)=O(t)\) from the bounded integrated tensor energy near zero. Also \(V_+(0)\ge1/2\), giving \(g(t)=O(t)\). The series gives \(g_*(t)=O(t)\). The difference \(g-g_*\) multiplied by
\[
 t^{-p}\exp\!\left(\int_0^t (g+g_*)\,ds\right)
\]
is nonincreasing with right limit zero at \(t=0\). This uses \(p<1\). The weaker boundary \(g(0)=0\) would admit a correction of order \(t^p\) in the Riccati solution from the linearized branch beginning at \(t^{1+p}\). No cutoff- or volume-uniform initial \(O(t)\) constant is needed. Thus \(g\le g_*\), yielding
\[
 \boxed{\displaystyle d\ge\frac{2}{1+h_p(A\beta)}.}
\]
This also gives \(d=1\) if \(A=0\). With \(b=(1-p)/2\), the series is \(h_p(x)=\Gamma(b)(x/2)^{1-b}I_{b-1}(x)\), and \(h_p(x)\sim[2^{b-1}\Gamma(b)/\sqrt{2\pi}]e^x x^{p/2}\) at fixed \(p\). The logarithmic coefficient \(p/2\) is attained by scalar equality. At \(\theta=11\) it is \(3/22\), instead of one in the earlier comparison. A common \(A\beta+(p/2)\log(1+A\beta)\le\log(1/a)+C\) suffices for \(d\gtrsim a\) at fixed \(p\). [NIST DLMF 10.25.2](https://dlmf.nist.gov/10.25.E2), [10.40.1](https://dlmf.nist.gov/10.40.E1).

For actual late vectors \(P^NWv\), a bound \(d\ge\rho\) on their centered unit normalizations yields \(W^*P^ND_1P^NW\succeq\rho W^*P^{2N}W\). The one-operator late-to-early comparison accepts \(D_1\) directly as \(0\preceq D_1\preceq I-P^2\). Any proven price for \(L_S\) also enters with its actual constant. The signed condition concerns the source-specific mixed tensor with negative drift. It does not provide the original COL-23 \(K_w\) integral estimate. Uniform control of this new sufficient quantity, actual source coverage and physical continuum matching remain open.

## 4. A strictly positive SU(2) obstruction to the local-to-full price

Fix an even periodic cubic spatial torus of side at least four, with \(V\) vertices and \(n=3V\) links. Fix any partition into nonempty conflict colours, each meeting every elementary plaquette in at most one edge. Use the same SU(2) link geometry and electric Gaussian seam and allow a general gauge-invariant spatial multiplication weight.

Each link belongs to four plaquettes, so \(|C|\le3V/4\) for any colour \(C\). The graph obtained by removing \(C\) has cycle rank at least \(5V/4+1\). Independent uniform edge signs \(\tau_e\in\{\pm1\}\) have all cycle products \(+1\) on that complement with probability \(2^{-\mathrm{rank}}\), by the independent linear constraints from a cycle basis. The union bound over colours is at most \(3V\,2^{-5V/4-1}<1\). Fix a sign field \(\tau\) outside that event and for each colour take a simple witness loop \(\gamma_C\) in the complement with \(\prod_{\gamma_C}\tau_e=-1\).

Let \(r_C(x)\) be the scalar part of the SU(2) Wilson loop on \(\gamma_C\). Take \(f_+(x)=\prod_C\eta(r_C(x))\) for a nonnegative smooth \(\eta\) that vanishes on \(r\le1/2\) and is positive near 1. Set \(f_-(x)=f_+(\tau x)\) and \(\phi_\epsilon=f_++f_-+\epsilon\) for \(0<\epsilon\le1\). The positive sets \(A_\pm=\{f_\pm>0\}\) are disjoint and gauge invariant, with positive Haar measure around \(x=1\) and \(x=\tau\), respectively. Simultaneous centre multiplication commutes with gauge transformations and preserves the electric factor \(K(x,y)=e^{\beta x\cdot y}\).

Let \(Z_\epsilon=\int \phi_\epsilon K\phi_\epsilon\,dx\), \(\psi_\epsilon=(\phi_\epsilon K\phi_\epsilon/Z_\epsilon)^{1/2}\), and \(M_\epsilon=\phi_\epsilon/\psi_\epsilon\). These are smooth, positive and gauge invariant. Directly \(M_\epsilon K M_\epsilon\psi_\epsilon=Z_\epsilon\psi_\epsilon\). Kernel strict positivity gives the simple Perron vector. The corresponding stationary pair has density \(\phi_\epsilon(x)\phi_\epsilon(y)K(x,y)/Z_\epsilon\), hence the same exact Gaussian seam and swap identities.

Take \(w(x)=\operatorname{sgn}r_{C_0}(x)\) for a fixed colour \(C_0\), with sign zero at zero. It is centered by the symmetry \(x\mapsto\tau x\), and \(\operatorname{sgn}r_C(X)\) reads only the exterior of \(C\) and agrees with \(w(X)\) on \(A_+\cup A_-\). The stationary mass of the complement is \(O(\epsilon)\) at the fixed box and coupling, using \(\phi_\epsilon=\epsilon\) there. The exterior-only predictor proves
\[
 \mathbb E\operatorname{Var}(w(X)\mid S,X_{C^c},Y_{C^c})
 \le\mathbb E|w(X)-\operatorname{sgn}r_C(X)|^2=O(\epsilon).
\]
Additional exterior data can only decrease the conditional loss. But the stationary mass of \(X\in A_+,Y\in A_-\) is bounded below uniformly in \(\epsilon\), using \(K\ge e^{-\beta n}\) and \(\int f_\pm>0\). On this event the pair squared difference is four, so the \(D_1\) form and hence the \(L_S\) form stay bounded away from zero. Also \(\|w\|_2\to1\). A fixed finite scan of these conditional projections barely moves \(w\) by the triangle inequality for the telescoping product of \(L^2\) contractions and the small individual projection residuals.

This rules out a universal local-to-full price based only on strict positivity, exact seam matching, gauge invariance and fixed-sum geometry. The tunable spatial multiplier is different from the Wilson plaquette weight. An actual Wilson comparison must use additional structure of the conditional law or a collective source test that survives freezing a colour exterior.

## 5. Checks and source scope

Run `python3 check.py` to reproduce `CHECKS.json` with 5,444 passing exact rational or finite graph assertions. They cover exchange and terminal identities, the drift decomposition, the regular and singular series recurrences, Young's bound, a positive binary-pair exterior obstruction, and centre-sign witnesses for \(4^3\), \(6^3\) and \(8^3\) incidence graphs. The continuous SU(2) example is proved analytically. The check suite uses no Wilson production chain, propagated-state measurement or Lean replay.

Audit baseline is commit `5481dd799e8ec0e9a4586f20ca04286618bba294`. The filtering argument uses the bounded-signal Gaussian identity rederived in PRE-02. External reading was limited to the Chen–Eldan abstract and the NIST formulas above. [Chen–Eldan, Localization Schemes](https://arxiv.org/abs/2203.04163).

- [COL-21 Gaussian seam](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/5481dd799e8ec0e9a4586f20ca04286618bba294/research/frontier-method-distillation-2026-12-03/gaussian-seam-1750/GAUSSIAN-SEAM.md)
- [PRE-01 Fixed terminal](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/5481dd799e8ec0e9a4586f20ca04286618bba294/research/frontier-method-distillation-2026-12-03/localization-prep-1204/FIXED-TERMINAL.md) and [PRE-02 Riccati–Hermite](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/5481dd799e8ec0e9a4586f20ca04286618bba294/research/frontier-method-distillation-2026-12-03/localization-prep-1204/RICCATI-HERMITE.md)
- [COL-24 Even-star orbit](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/5481dd799e8ec0e9a4586f20ca04286618bba294/research/frontier-method-distillation-2026-12-03/gauge-orbit-fibre-1204/GAUGE-STAR-ORBIT.md) and [COL-25 Ward–Hardy](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/5481dd799e8ec0e9a4586f20ca04286618bba294/research/frontier-method-distillation-2026-12-03/gauge-orbit-fibre-1204/WARD-HARDY.md)
- [COL-27 Full gauge cap](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/5481dd799e8ec0e9a4586f20ca04286618bba294/research/frontier-method-distillation-2026-12-03/full-gauge-cycles-1204/FULL-GAUGE-CAP.md) and [COL-29 Swap reserve](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/5481dd799e8ec0e9a4586f20ca04286618bba294/research/frontier-method-distillation-2026-12-03/full-gauge-cycles-1204/SWAP-RESERVE.md)
