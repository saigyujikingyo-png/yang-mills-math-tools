# GA3 — Exact prior, collar, and joint-overlap accounting

Status: **PROVED-DRAFT elementary measure identities** and **exact finite Wilson factorization under stated hypotheses**. These are scope repairs and useful interfaces; they do not prove the physical overlap gate.

## Trigger, retrieval, and new return

GA3 was triggered after GA2 because uniform normalized local Gaussian affinity still leaves prior and joint-conditionals unpaid. SciSpace first returned recent Rényi triangle-inequality papers which were not used. An exact-title query located van Erven–Harremoës, arXiv:1206.2459. The primary PDF, Theorem 1 / Example 2 / Theorem 9, establishes data processing, including a common Markov kernel. We also inspected Schröfl–Floerchinger's explicit block covariance discussion, Eqs. (50)–(51), rather than assuming that agreeing marginals fix joint fields. The following identities are directly proved here.

## 1. Local normalized agreement does not balance input classes

For finite positive input-class measures \(\nu_0,\nu_1\), let their masses be \(Z_0,Z_1>0\), their normalized laws \(P_0,P_1\), and \(r=Z_1/Z_0\). For any common observable \(Y\), set \(a_Y=A(P_0^Y,P_1^Y)\). The affinity in the actual two-class mixture is

\[
 \boxed{\mathcal A_Y=\frac{2\int\sqrt{d\nu_0^Yd\nu_1^Y}}{Z_0+Z_1}
 =\frac{2\sqrt r}{1+r}\,a_Y.} \tag{GA3.1}
\]

This is simply extraction of the normalization factors. Therefore even \(P_0^Y=P_1^Y\) leaves \(\mathcal A_Y\le2\sqrt r/(1+r)\to0\) if \(r\to0\). Rescaling the input classes to equal prior would change the problem. This applies to the actual source-preserving input labels; it is not permission to replace them with a reconstructed private label.

## 2. Exact conditional affinity chain

For normalized laws on \((Y,Z)\), disintegration gives

\[
 A(P_0,P_1)=\int\sqrt{p_0(y)p_1(y)}\,
 A(P_0(dz\mid y),P_1(dz\mid y))\,dy. \tag{GA3.2}
\]

Thus \(A(P_0,P_1)=a_Y\,\mathbb E_{\gamma_Y}a_{Z\mid Y}\), where \(\gamma_Y(dy)=\sqrt{p_0p_1}\,dy/a_Y\) when \(a_Y>0\). Every conditional remainder is visible. The claim “only Polyakov holonomies remain” would need, for an explicitly sufficient retained variable H, equality or a quantitative affinity lower bound for all conditional laws given H. Marginal closeness on one contractible ball does not supply that assertion.

A quantitative paid repair is possible: if \(\gamma_Y(G)\ge1-\delta\) and \(a_{Z\mid Y}(y)\ge c_*\) on G, then

\[
 A(P_0,P_1)\ge a_Y(1-\delta)c_*.
\]

The good-set probability here is under the Hellinger bridge, not an unrelated equilibrium law.

## 3. Small exact cross-window counterexample

Let \(P_\pm=N(0,\Sigma_\pm)\) with

\[
 \Sigma_\pm=\begin{pmatrix}1&\pm\rho\\\pm\rho&1\end{pmatrix},
 \qquad0<\rho<1.
\]

Both individual-coordinate marginals are exactly N(0,1). Yet Gaussian integration gives

\[
 A(P_+,P_-)=\sqrt{1-\rho^2}\longrightarrow0.
\]

For \(\rho=(n^2-1)/(n^2+1)\), the affinity is exactly \(2n/(n^2+1)\). One may place these two amplitudes in two smooth functions supported in disjoint contractible four-dimensional balls, append a class-independent field and a constant holonomy variable, and retain the same counterexample. This refutes a proposed *inference* from equal local marginals, not an actual Wilson theorem. Cross-window information must be controlled.

## 4. An exact Wilson collar-kernel localization lemma

Let I be a set of private interior links and Q the collar links needed by every plaquette meeting I. R denotes all other exterior links. Suppose two source-weighted finite Wilson measures have the form

\[
 d\nu_s=e^{-S_I(U_I,Q)}\,W_s(Q,R)\,dU_I\,dQ\,dR,
 \qquad s\in\{0,1\}, \tag{GA3.3}
\]

with the **same** internal action \(S_I\), and finite nonnegative exterior weights \(W_s\). This holds for ordinary Wilson measures when all modified twist plaquettes lie outside the plaquettes meeting I, and the source/label restriction depends only on exterior variables. A strict interior window can be chosen away from a fixed seam; any seam-moving change of variables must also carry the source and observable.

Put

\[
 z_I(Q)=\int e^{-S_I(U_I,Q)}dU_I>0,
 \quad K_Q(dU_I)=z_I(Q)^{-1}e^{-S_I(U_I,Q)}dU_I,
\]

\[
 \lambda_s(dQ)=Z_s^{-1}z_I(Q)\left[\int W_s(Q,R)dR\right]dQ.
\]

Then the normalized joint laws satisfy exactly

\[
 P_s(dQ,dU_I)=\lambda_s(dQ)K_Q(dU_I),
 \quad A(P_0^{Q,I},P_1^{Q,I})=A(\lambda_0,\lambda_1). \tag{GA3.4}
\]

For any common interior observable Y, including a gauge-invariant one,

\[
 P_s^Y=\lambda_sK_Y,\qquad
 A(P_0^Y,P_1^Y)\ge A(\lambda_0,\lambda_1). \tag{GA3.5}
\]

Proof: integrate R, then normalize the identical interior kernel. The equality integrates K to one in the affinity. The inequality is Cauchy–Schwarz/data processing for the common kernel. No weak-coupling, Gaussian, or SU(2)-specific approximation is used.

This isolates an exact boundary-interface task. It does **not** identify Q with two Polyakov loops: Q contains all collar modes that couple to the interior. It also holds in U(1), so it supplies no non-Abelian infrared suppression by itself. If a private decoded label, a class-dependent interior selector, or a source changes the interior factor, (GA3.3) fails and the conditional-affinity factor in (GA3.2) must be retained explicitly.

## Consequence for the new Neon route

The legitimate Gaussian local claim is conditional and may be useful as an interior error estimate. It is not yet a nonperturbative screening theorem, it does not rebalance classes, and it does not leave only global holonomies as a proved remainder. The precise next target is **source-weighted collar-law overlap plus conditional transport and prior control**, or an independently established RG output that makes those quantities small. This stays on the live P1-COARSE-FORCED-LABEL-OVERLAP gate without silently converting it to a normalized-marginal task.

Primary sources: https://arxiv.org/pdf/1206.2459 (data processing); https://arxiv.org/html/2307.15548v2 (explicit Gaussian cross-covariance and interior/boundary distinctions). Neither source is invoked as a Yang–Mills mass-gap result.
