# SC4 — conditional likelihood moments defeat unequal clock allocation

**PROVED-DRAFT.** This closes a genuine loophole in SC2: changing the middle fraction, and allowing unequal per-face splits, does not unlock the unsigned certificate while a residual fraction remains. No unconditional original-face independence is used.

## Chronology and retrieval

The original SC4 signed Rao–Blackwell attempt returned the inherited semigroup ratio and was explicitly rejected as a zero-count reformulation. Its search is recorded but not counted as the operative read. `SC4-TRIGGER.md` records the replacement obstacle **before** the new retrieval: the all-face union bound is inadequate near the full middle budget.

We then read van Erven–Harremoës, *Rényi Divergence and Kullback–Leibler Divergence*, [arXiv:1206.2459v2, 24 April 2014](https://arxiv.org/pdf/1206.2459), §I.B equation (5), and Theorem 28 with its finite-product proof, printed pp15–16, equation (42). The transplanted operation is the product of fractional likelihood moments. It is applied only to SC1's **conditional** product auxiliary law, never to the interacting original Wilson links.

## SC4.1 same denominator, fractional moment

Fix all original links, exterior/source variables and both endpoint center labels. For a selected face let \(q\) be its corrected original plaquette, \(0<s<t_0\), \(r=t_0-s\), and \(F_r=H_r*\rho_\beta\). Put

\[
 \ell_s(V)=\log\frac{H_s(V)}{H_s(-V)}.
\]

SC1 gives the exact conditional moment

\[
 E_q e^{-\ell_s(V)/2}
 =\frac{\int\sqrt{H_s(V)H_s(-V)}F_r(V^{-1}q)\,dV}
 {f_\beta^G(q)}
 \le \frac{e^{2\beta}H_r(I)}{1-\delta_\beta}\,\mathcal A_s,
\tag{SC4.1}
\]

where \(\mathcal A_s=\int\sqrt{H_s(V)H_s(-V)}dV\) is the heat affinity. This is the exact original denominator; it is not a separately normalized reflected posterior.

Split S³ into the two hemispheres. Cauchy–Schwarz on each half gives
\(\mathcal A_s\le2\sqrt{\Pr_{H_s}(\theta\ge\pi/2)}\). By SC2's paid image tail,

\[
 \mathcal A_s\le2\sqrt2(2/\pi)^{1/4}
 e^{s/4}s^{-1/4}e^{-\pi^2/(16s)}.
\tag{SC4.2}
\]

Let \(r_p\ge\eta t_0\) for every selected face, with \(0<\eta<1\). The function
\(s^{-1/4}e^{-\pi^2/(16s)}\) increases on \((0,t_0]\) for \(\beta\ge1\). Using \(r+s=t_0\), (SC2.2), and the exact rational guards gives

\[
 E_q e^{-\ell_{s_p}(V_p)/2}
 \le m_{\beta,\eta}:=
 512\eta^{-3/2}\beta^2e^{-7\beta}.
\tag{SC4.3}
\]

For clarity, the unsimplified factor is
\(2(2\pi)^{1/4}e^{t_0/2}r^{-3/2}s^{-1/4}
 e^{2\beta-\pi^2/(16s)}/(1-\delta_\beta)\).
Using \((2\pi)^{1/4}<7/4\), \(16^{7/4}=128\), \(e^{1/32}<17/16\), and \(\pi^2>9\) gives the advertised constant. Only a polynomial factor changes if the residual fraction \(\eta=\eta_\beta\) is bounded below by an inverse polynomial.

## SC4.2 collective stack estimate under the actual law

For stack j, define \(L_j=\sum_{p\in S_j}\ell_{s_p}(V_p)\). In the full lift,
\(r_j=\tanh(L_j/2)\). Under the displayed conditioning the auxiliary face bridges factor exactly, so

\[
 E[e^{-L_j/2}\mid U,\text{labels}]
 =\prod_{p\in S_j}E[e^{-\ell_{s_p}/2}\mid U,\text{labels}]
 \le m_{\beta,\eta}^{M_j}.
\tag{SC4.4}
\]

The original links remain correlated. Only the uniform conditional product upper bound is averaged over them afterwards. Since
\(1-|\tanh(L/2)|\le2e^{-L/2}\), and \(|r_j|\) is invariant under the section changes,

\[
 E_{\mathbb Q}(1-|r_j|)\le2m_{\beta,\eta}^{M_j},\qquad
 \boxed{Z_K\ge1-2\sum_jm_{\beta,\eta}^{M_j}.}
\tag{SC4.5}
\]

If \(R=2\sum_jm_{\beta,\eta}^{M_j}<1\), then every actual survival law obeys

\[
 \mathbb Q^{(j-1)}(|r_j|\le q)
 \le\frac{2m_{\beta,\eta}^{M_j}}{(1-q)(1-R)},\quad0\le q<1.
\tag{SC4.6}
\]

This follows by multiplying the event by the earlier survival factors, which are at most one, and using \(Z_{j-1}\ge1-R\). There is no independent-stack shortcut.

At fixed physical geometry \(M_j=N_0N_1=\Theta(a^{-2})\), \(K=O(a^{-2})\). For any fixed \(\eta>0\), or inverse-polynomial residual fraction, \(m_{\beta,\eta}\to0\) under the stated log tuning and \(R\to0\). Unequal allocation therefore leaves the unsigned estimate locked at one. This conclusion is substantially stronger than an all-face union bound: a collective likelihood moment controls the whole stack even when isolated bad faces are numerous.

## New obstruction passed to SC5

The residual diagonal \(H_{t_0-s}(I)\) diverges as \(s\uparrow t_0\). The truncated residual \(\rho_\beta\) need not have a bounded density at I: clocks can approach their truncation endpoint. We therefore cannot extend (SC4.3) by declaring that density bounded. SC5 must treat the residual as a measure and retain its actual positive mass while controlling the heat geometric mean pointwise.
