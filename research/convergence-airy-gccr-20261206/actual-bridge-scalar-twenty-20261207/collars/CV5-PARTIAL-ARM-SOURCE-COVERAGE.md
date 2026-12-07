# CV5 — Partial-arm salvage under the exact source posterior

Status: **PROVED-DRAFT**. The all-spin estimate below is an actual normalized Wilson observable estimate with an explicitly represented prescribed source. Identification with the physical class scalar remains **OPEN** by CV3–CV4.

## Trigger and primary reading

The inherited NC3 rule charges an entire handle whenever any active factor touches it. For a long CV2 arm, that discards the very fresh links which made the actual Wilson contraction possible. The prelookup CV5 ticket also forbids replacing the source-tilted activation posterior by independent coins.

We read L. Chayes and J. Machta, *Graphical representations and cluster algorithms I. Discrete spin systems*, Physica A239 (1997), [author-hosted primary PDF](https://www.math.ucla.edu/~lchayes/lchayes_website_folder/old_publications_folder/graph_rep_1.pdf), §2.1, Eqs. (2.5)–(2.8), the multispin/boundary remarks, and Lemma 2.1's conditioning and domination proof. Only the positive expansion, preservation of boundary constraints, and distinction between a joint law and its dependent bond marginal are transplanted. No discrete-spin FKG theorem is assumed for the Wilson model. The continuous-factor statement is proved directly below.

## Frozen source and exact augmented law

Keep CV1's class \(m\), retained original links \(R\), and product conditional bulk law \(\nu_{m,R}=\bigotimes_{e\in B}\nu_e\). Let the prescribed source, or another explicitly retained positive factor, be
\[
 F(R,U_B)=F_0(R)W(R,U_B),\qquad
 W=\prod_{a\in\mathcal A}w_a(U_{S_a};R),\quad 0<a_a(R)\le w_a\le M_a(R).
\]
The supports \(S_a\subseteq B\) are declared before activation. A zero lower bound is allowed by making that factor always active; it gives no free deletion.

Set \(z_W(R,m)=\int W\,d\nu_{m,R}\). The normalized joint law is
\[
 d\widehat\nu_{m,R}(U,N)=\frac{d\nu_{m,R}(U)}{z_W(R,m)}
 \prod_a\left[a_a\mathbf1_{N_a=0}+(w_a(U)-a_a)\mathbf1_{N_a=1}\right].
\tag{CV5-joint}
\]
Summing \(N\) returns exactly \(W\nu/z_W\). The actual retained exterior weight becomes
\[
 F_0(R)C_m(R)\prod_{e\in B}Z_4(h_{e,m})\ z_W(R,m)\,dR.
\tag{CV5-exterior}
\]
Every original class scalar, source normalization and twist is present.

## CV5.1 — Link-level salvage instead of whole-handle deletion

For activation pattern \(N\), let \(D(N)=\bigcup_{a:N_a=1}S_a\). Condition on **\(R,m,N\), and all original link values in \(D(N)\)**. The links in \(B\setminus D(N)\) still have their original independent vMF laws: inactive factors are constants, and every active factor depends only on conditioned variables.

Let \(n_{A_i}(N),n_{B_i}(N)\) be the surviving fresh-link counts on the two arms of cross \(i\). Covered links remain fixed interspersed matrices in those arms; they are not deleted from the word. Define
\[
 E_\beta(n)=\sqrt{F(q_\beta^{2n})}\quad(n\ge1),\qquad
 r_{d,i}(N)=\min\{1,(1/d+E_\beta(n_{A_i}))(1/d+E_\beta(n_{B_i}))\},
\]
with \(r_{d,i}=1\) if either count is zero. Then, for the full ordered word \(G_0C_1G_1\cdots C_gG_g\),
\[
 \boxed{\left\|\mathbb E_{W\nu/z_W}D_d(G_0C_1G_1\cdots C_gG_g)\right\|
 \le\mathbb E_{\widehat\nu}\prod_{i=1}^g r_{d,i}(N).}
\tag{CV5-salvage}
\]
The \(G_i\) are retained transporters. This follows by applying CV2 under the displayed full conditioning, then convexity of operator norm. It does not use the invalid chronological conditional-matrix multiplication rule.

The product on the right is increasing in \(N\). Given **all** original links, the activations are independent with probabilities \(1-a_a/w_a(U)\le p_a^*=1-a_a/M_a\). Coupling these conditional coins to independent Bernoulli \(p_a^*\) coins proves an upper bound by the corresponding support-coverage expectation. This is domination of a statistic, not replacement of the Wilson/source law. If the bounds depend on \(R,m\), average the resulting bound under CV5-exterior.

## CV5.2 — Integrating private source supports removes a worst-case supremum

If the source supports \(S_a\) are disjoint, their integrated masses
\(\bar w_a(R,m)=\int w_a\,d\nu_{S_a}\)
give an exact factorization \(z_W=\prod_a\bar w_a\). In this case the actual activation **marginal** is independent with
\[
 \boxed{p_a^{\rm int}=1-a_a/\bar w_a,}
\tag{CV5-integrated}
\]
so the supremum \(M_a\) can be replaced by the actual conditional integral \(\bar w_a\). The new mass \(\bar w_a\) remains in CV5-exterior.

For example, a one-link source \(w(U)=e^{\kappa\operatorname{Re}(UV^{-1})}\), \(\kappa\ge0\), over a true conditional Wilson link centered at quaternion \(Q\) with concentration \(h\), has
\[
 \bar w=\frac{Z_4(|hQ+\kappa V|)}{Z_4(h)},\quad a=e^{-\kappa},\quad
 p^{\rm int}=1-e^{-\kappa}\frac{Z_4(h)}{Z_4(|hQ+\kappa V|)}.
\]
For an antialigned source \(V=-Q\) with \(h>\kappa\), this is small as \(h\) grows, although \(1-a/M=1-e^{-2\kappa}\) stays fixed. Exact series certificates below check \(p^{\rm int}<1/10\) at \((h,\kappa)=(24,1)\), and \(<1/50\) at \((96,1)\). This is a real conditional normalization improvement with retained noncentral orientation, not a claim that every physical source is antialigned.

Here \(V(R)\) is prescribed once and retained across classes. Anti-alignment is a condition on that direction and the actual class-dependent staple center, not permission to retune the source after choosing \(m\). A direction constructed from reference-class staples must still be used unchanged in the other class. Gauge-covariant retained directions give gauge-invariant link-source factors.

Overlapping supports generally destroy this integrated independence. Their exact activation odds contain the remaining joint partition integral; inserting isolated \(\bar w_a\)'s would change the law. The finite checker explicitly exhibits dependent activations for overlapping two-link factors.

## CV5.3 — A reproducible long-arm coverage certificate

At \(\beta=4\), CV2 certifies \(E_\beta(26)\le11/200\), hence \(\rho=(111/200)^2\) for a handle whose two arms each retain at least 26 links.

Example A: 100 fresh links on each arm, each with a single-link source factor of log-oscillation at most \(\log2\). Dominating activations have \(p=1/2\), so each surviving count is \(\mathrm{Bin}(100,1/2)\). If \(P\) is its exact probability of at least 26 survivors, one handle has all-spin bound
\(\gamma=1-(1-\rho)P^2\).

Example B: 256 fresh links per arm, with nearest-neighbor two-link source factors in a cyclic support graph, each of log-oscillation at most \(\log2\). A link survives iff its two incident factors are inactive. The exact survivor-count generating function is
\[
 \operatorname{tr}\begin{pmatrix}qz&p\\q&p\end{pmatrix}^{256},\quad p=q=1/2.
\]
Its coefficients, rather than independent-link approximations, give \(P=\Pr(n\ge26)\) and the same \(\gamma\). Different arms/handles use disjoint support-factor sets in these two examples; arbitrary support hypergraphs instead require their actual coverage expectation.

For 13 handles, the actual normalized matrix-word estimate is \(\gamma^{13}\). In an **additional closed heat-core reference interface**, if independently identified, the inherited complete heat-tail certificate \(H_{1/16}(I)<83\) gives \(b\le83\gamma^{13}/(1-83\gamma^{13})<1/40000\) in both examples. The checker verifies this rational inequality. This last heat-core statement remains conditional and is not an identification of CV5-exterior with a physical Wilson class ratio.

The old whole-handle rule in Example A has per-handle bound \(1-(1-\rho)2^{-200}\), almost one. Partial-arm salvage gives a fixed contraction instead. It tolerates total source log-oscillation proportional to the entire arm length while accounting for the true support geometry.

## Return and handoff

Five linked cycles now supply actual Wilson fresh links, all-spin normalized arm channels, the exact global-mark obstruction, the unnormalized six-staple bill, and a source-aware coverage improvement that salvages partially touched arms. The remaining physical input is an original-law representation or mark-changing comparison which connects this channel to the global class while paying CV5-exterior, especially the noncentral alignment and correlated retained law. The mass gap remains **OPEN**.
