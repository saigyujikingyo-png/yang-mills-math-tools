# SD2 — Logarithmic concentration budget for growing physical source marginals

Status: **PROVED-DRAFT**. Same-team draft; inherited inputs retain their own recorded status.

## Statement

Assume \(\beta\ge1\). Keep SD1's original-edge, unpinned physical Wilson transfer and full spectral window \(\mathcal H_\theta\). Set

\[
 B_{\beta,\theta}=\beta(6+16\sqrt2/\theta^2).
\]

For normalized \(\psi\in\mathcal H_\theta\) and any set \(S\) of original spatial edges, let \(\rho_S\) be the actual \(|\psi|^2dU\) marginal density relative to product probability Haar on \(S\). Then

\[
 \boxed{\operatorname{Ent}_{dU_S}(\rho_S)
 \le\frac32\sum_{e\in S}\log\left(1+\frac43\|\nabla_e\psi\|^2\right)
 \le D_S:=\frac32|S|\log\left(1+\frac43B_{\beta,\theta}\right).}
 \tag{SD2.1}
\]

Thus the paid source concentration cost grows as \(|S|\log\beta\), rather than the \(|S|\beta\) cost of a linear log-Sobolev estimate. This is a statement about actual physical state marginals; no finite polynomial degree is imposed.

For any event \(E\) on those edges, with Haar mass \(q\in(0,1)\),

\[
 \boxed{\int_E|\psi|^2dU\le
 \min\left\{1,\frac{D_S+\log2}{\log(1/q)}\right\}.}
 \tag{SD2.2}
\]

For any family \(\psi_1,\ldots,\psi_N\in\mathcal H_\theta\), define the **actual** Gram matrix \(G_{ij}=\langle\psi_i,\psi_j\rangle\) and event Gram \((G_E)_{ij}=\langle\psi_i,1_E\psi_j\rangle\). Since the assertion holds for every linear combination,

\[
 G_E\preceq\min\left\{1,\frac{D_S+\log2}{\log(1/q)}\right\}G.
 \tag{SD2.3}
\]

No lower bound on an unrelated coefficient Gram is asserted.

## Proof

On unit \(S^3\), with probability Haar, the sharp Sobolev inequality reads

\[
 \|f\|_6^2\le\|f\|_2^2+\frac43\|\nabla f\|_2^2.
 \tag{SD2.4}
\]

For \(\|f\|_2=1\), Jensen under the probability law \(|f|^2dU\) gives

\[
 \operatorname{Ent}(|f|^2)
 =\frac12\int|f|^2\log|f|^4
 \le\frac12\log\int|f|^6
 \le\frac32\log\left(1+\frac43\|\nabla f\|_2^2\right).
 \tag{SD2.5}
\]

The conditional form for a nonnegative density \(r(x,y)\), with \(t(y)=\int r(x,y)\,dx\), is

\[
 \operatorname{Ent}_{dx}r(\cdot,y)
 \le\frac32t(y)\log\left(1+\frac43
 \frac{\int|\nabla_x\sqrt r|^2dx}{t(y)}\right),
\]

with zero contribution where \(t=0\). Entropy tensorization for product Haar follows by induction from conditional entropy and convexity. Applying it to \(\rho_S\), then using Jensen in each other-coordinate marginal, gives

\[
 \operatorname{Ent}\rho_S\le\frac32\sum_{e\in S}
 \log\left(1+\frac43\int|\nabla_e\sqrt{\rho_S}|^2\right).
\]

Cauchy–Schwarz in the integrated-out variables gives the Fisher contraction

\[
 |\nabla_e\sqrt{\rho_S}|^2\le
 \int_{S^c}|\nabla_e\psi|^2dU_{S^c},
\]

interpreted by approximation where \(\rho_S=0\). This proves (SD2.1). Coarse-graining relative entropy to the partition \(E,E^c\) gives, with \(p=\int_E\rho_S\),

\[
 \operatorname{Ent}\rho_S\ge p\log\frac pq+(1-p)\log\frac{1-p}{1-q}
 \ge p\log(1/q)-\log2.
\]

This proves (SD2.2); applying it to normalized nonzero combinations of the \(\psi_i\) proves (SD2.3), including singular \(G\) by restriction to its range.

## Gauge and source qualifications

For a physical gauge-invariant state, a forest marginal is exactly product Haar: integrate leaf gauges successively. In particular, a one-edge marginal is uniform. The nontrivial application is a set containing cycles, or its joint conditional dependence; the displayed bound remains valid without gauge fixing. It is deliberately not advertised as a nonuniform single-link physical marginal estimate.

The reference in (SD2.1) is product Haar, not \(\pi=\Omega^2dU\). Although \(|\psi|^2dU=|\psi/\Omega|^2d\pi\), this identity does not turn Haar relative entropy into vacuum relative entropy or into a bound for derivatives of \(\psi/\Omega\). Nor does entropy control conditional maximal correlation: ETD34 physical-message JR5 remains an obstruction. U(1) analogues also have compact-group Sobolev concentration; this mechanism does not identify non-Abelian infrared physics.

## Primary proof retrieval

After the recorded SD2 trigger, retrieved the original Beckner paper's official Annals entry (bibliographic identification only), then read the primary proof in Dolbeault–Esteban–Kowalczyk–Loss, *Sharp interpolation inequalities on the sphere: new methods and consequences*, arXiv:1210.1853, §1 equation (1), Theorem 1, §3.1 and all of §3.2 (Proposition 7, integrations by parts (7)–(9), discriminant choice, and the critical-exponent limiting step), pp. 1–2 and 5–8:

https://arxiv.org/pdf/1210.1853

Only the unit-sphere inequality is imported. The conditioning, Fisher contraction, spectral-window application and actual Gram estimate are proved here.

## New obstruction leading to SD3

This entropy bound is too weak for many physically relevant bad-curvature events, whose Haar probability need not be small. It also does not use the magnetic action. To obtain a useful geometric occupation law for every physical low-energy source, the next event seeks a positive multiplication comparison in the actual transfer operator, preserving the original source normalization.
