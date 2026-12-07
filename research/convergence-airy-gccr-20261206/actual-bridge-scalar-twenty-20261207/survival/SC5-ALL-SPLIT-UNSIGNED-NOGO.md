# SC5 — all deterministic prefix splits: the unsigned bridge stays locked

**PROVED-DRAFT.** This is the principal return of SC1–SC5. It strengthens SC2/SC4 to every deterministic per-face middle time \(0<s_p\le t_0\), including a singular residual endpoint. All actual source, original class denominator, stack topology, and infinite heat tails are retained. It rules out the **unsigned RC3 certificate built from these bare prefixes**; it does not rule out a small signed physical scalar.

## Trigger and primary read

`SC5-TRIGGER.md` was written before lookup. The obstacle is the divergent residual-density bound at \(t_0-s\downarrow0\); a positive clock mixture need not have a bounded residual density.

We read Coulhon–Sikora, *Gaussian heat kernel upper bounds via Phragmén–Lindelöf theorem*, [arXiv:math/0609429v1](https://arxiv.org/pdf/math/0609429), §4–4.1, printed pp13–15: the normalized L¹ test-function/pointwise-kernel passage, Claim 1, equations (4.1)–(4.3), and Theorem 4.1 with its proof. The transplanted operation is to control the **kernel pointwise before integrating a positive input**, paying its mass rather than an input L∞ norm. We do not import their global-in-time polynomial hypothesis onto a compact group. The explicit small-time bound needed here is proved directly from the already read S³ image formula and monotonicity.

## SC5.1 exact likelihood moment for residual measures, including r=0

For any \(0<s\le t_0\), set \(r=t_0-s\) and let
\(\eta_r=H_r*\rho_\beta\) be a positive finite **measure**, with \(H_0\) interpreted as the identity convolution. It has mass at most one. For fixed corrected original plaquette q define
\(\eta_{r,q}=(R\mapsto qR^{-1})_\#\eta_r\).

The conditional middle-increment law is

\[
 \Pr_q(dV)=\frac{H_s(V)\eta_{r,q}(dV)}{f_\beta^G(q)},
 \qquad f_\beta^G(q)=\int H_s(V)\eta_{r,q}(dV)>0.
\tag{SC5.1}
\]

For \(r>0\) this is SC1.2. At \(r=0\) it is a direct disintegration of the positive convolution, without a density assumption. The same construction applies to zero endpoint times: f or g may then be finite measures, while the middle heat kernel is positive and continuous. Finite center-orbit sums and Radon–Nikodym signed/positive factors still define the bridge and its quotient. No limit of a nonuniform residual bound is taken.

With \(\ell_s(V)=\log[H_s(V)/H_s(-V)]\), exactly

\[
 E_qe^{-\ell_s/2}
 =\frac{\int\sqrt{H_s(V)H_s(-V)}\,\eta_{r,q}(dV)}{f_\beta^G(q)}
 \le\frac{e^{2\beta}}{1-\delta_\beta}
 \sup_V\sqrt{H_s(V)H_s(-V)}.
\tag{SC5.2}
\]

This is where the singular residual cost disappears: its **mass**, not its maximum density, is used. The lower denominator is the actual retained prefix bound, \(f_\beta^G(q)\ge(1-\delta_\beta)e^{-2\beta}\). There is no division by an auxiliary reference partition function.

## SC5.2 pointwise heat geometric-mean bound with explicit tails

For every V, one of \(d(V,I)\) and \(d(-V,I)\) is at least \(\pi/2\). By radial monotonicity,

\[
 \sup_V\sqrt{H_s(V)H_s(-V)}
 \le\sqrt{H_s(I)H_s(\pi/2)}.
\]

SC2.2 bounds the diagonal. At \(\theta=\pi/2\), set \(c=\pi^2/(2s)\ge72\) for \(s\le1/16\). Relative to the leading image, images ±n have coefficients at most 5n and exponent gaps at least \(2cn\). Their absolute sum is bounded by
\(10z/(1-z)^2<1\), \(z=e^{-2c}\le e^{-144}<1/145\). Therefore

\[
 H_s(\pi/2)\le \pi\sqrt{\pi/2}\,e^{s/2}s^{-3/2}
 e^{-\pi^2/(8s)},
\]

and hence

\[
 \sup_V\sqrt{H_s(V)H_s(-V)}
 \le \frac\pi{\sqrt2}e^{s/2}s^{-3/2}
 e^{-\pi^2/(16s)}.
\tag{SC5.3}
\]

All nonleading images have been paid; no finite representation truncation appears.

For \(0<s\le t_0\le1/16\), the logarithmic derivative of the last s-dependent expression is

\[
 \frac12-\frac3{2s}+\frac{\pi^2}{16s^2}>0.
\]

Indeed, multiplication by \(s^2\) gives at least \(9/16-3/32>0\). Its maximum on the allowed interval is thus at \(s=t_0=1/(16\beta)\). Equations (SC5.2)–(SC5.3) give, **uniformly over q and every split**,

\[
 \boxed{
 E_qe^{-\ell_s/2}\le
 m_\beta:=200\beta^2e^{-7\beta}<\frac15,
 \qquad\beta\ge1.}
\tag{SC5.4}
\]

To audit the constant: \(\pi/\sqrt2<110/49\), \(e^{1/(32\beta)}<17/16\), \((1-\delta_\beta)^{-1}<10000/9999\), and
\(64(110/49)(17/16)(10000/9999)<200\).
Use \(\pi^2>9\), \(\beta^{3/2}\le\beta^2\), and \(e^7>1000\) for the final bound; \(\beta^2e^{-7\beta}\) decreases for \(\beta\ge1\). Rational guards are in the checker.

## SC5.3 actual conditional stack product and all survival laws

Freeze all original links/labels, original source/exterior variables, and both orbit labels. The auxiliary face increments are then independent, even for nonuniform deterministic times \(u_p+v_p+s_p=t_0\). This is the only productization used. For stack j, with \(M_j=|S_j|\),

\[
 E[e^{-L_j/2}\mid U,\text{labels}]
 =\prod_{p\in S_j}E[e^{-\ell_{s_p}/2}\mid U,\text{labels}]
 \le m_\beta^{M_j}.
\]

Average this uniform conditional inequality over the exact original augmented law. Since \(1-|\tanh(L/2)|\le2e^{-L/2}\) and \(|r_j|\) is quotient-invariant, the same pushforward as SC1 gives

\[
 E_{\mathbb Q}(1-|r_j|)\le2m_\beta^{M_j},
 \boxed{Z_K=E_{\mathbb Q}\prod_j|r_j|
 \ge1-R_\beta,\quad R_\beta:=2\sum_jm_\beta^{M_j}.}
\tag{SC5.5}
\]

Whenever \(R_\beta<1\), all survival-weighted good-event probabilities obey

\[
 \boxed{
 \mathbb Q^{(j-1)}(|r_j|\le q)
 \le\frac{2m_\beta^{M_j}}{(1-q)(1-R_\beta)},\quad0\le q<1.}
\tag{SC5.6}
\]

All dependence among original faces, across stacks, and on the exterior remains. The argument does not condition on a rare auxiliary good set, does not re-randomize the original background, and does not drop its normalization. Arbitrary original-link conditioning cannot evade (SC5.4), which is uniform in the full original q; an auxiliary-dependent source is a different law and is excluded.

## Finite and physical-refinement consequences

Already at \(\beta\ge1\), \(R_\beta<2\sum_j5^{-M_j}\). On a \(4^4\) torus using all16 homologous23 stacks, \(M_j=16\), so the old **unsigned bound** satisfies

\[
 Z_{16}>1-32/5^{16}>1-1/4{,}000{,}000{,}000.
\]

On \(4^3\times8\), with time direction0, there are16 stacks of32 faces and \(Z_{16}>1-32/5^{32}\). These are exact rational lower bounds on the estimator's upper bound, not measurements or lower bounds on b.

At fixed positive physical lengths, \(M_j=\Theta(a^{-2})\), \(K=O(a^{-2})\), so \(R_\beta\to0\) uniformly over all the above deterministic allocations whenever eventually \(\beta\ge1\). In particular this holds along the stipulated asymptotically free log tuning. The inherited prefix-to-original error remains
\(\epsilon_{\rm prefix}=\tfrac12[-P'\log(1-\delta_\beta)]\); it tends to zero along that tuning, but cannot make this unsigned bound small.

## What is closed, and what is still OPEN

The physical aim is **not closed**. What is closed is the proposed rescue of unsigned RC3 by optimizing deterministic prefix time splits, including the singular endpoint allocation. The exact signed formula
\[
 b^G=E_{\mathbb Q}[a(\bar X)b(\bar Y)\prod_jr_j]
\]
must now be used with its actual source-specific endpoint factors, or the construction must supply a different genuinely coarse law. We have not bounded that signed expectation. SC3 additionally shows why the generic odd bridge norm also fails for equal thirds. None of these results excludes positive-time physical contraction, an actual coarse nonabelian handle mechanism, or the Yang–Mills mass gap.

The conclusion is restricted to **deterministic** splits of the inherited finite prefix. A configuration-adaptive allocation would need a new exact source/normalizer derivation; it is not licensed by this theorem. All-split here refers to the displayed heat-prefix class, not all conceivable coarse dynamics.
