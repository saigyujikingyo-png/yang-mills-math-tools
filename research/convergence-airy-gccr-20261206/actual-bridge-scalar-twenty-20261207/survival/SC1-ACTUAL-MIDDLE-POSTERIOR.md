# SC1 — exact middle-noise posterior under the original positive source

**PROVED-DRAFT.** Frozen base `3a0d90b410aa1aaace9a0d27b4ded1c3bf09dc07`. This is a finite-lattice disintegration, not a claim that physical plaquettes are independent. It uses only the already paid truncated Wilson prefix.

## Retrieval and operation

The obstacle was recorded in `SC1-TRIGGER.md` before lookup. We read Christian Léonard, *A survey of the Schrödinger problem and some of its connections with optimal transport*, [arXiv:1308.0215v1](https://arxiv.org/pdf/1308.0215), §3, Definition 3.2, equations (3.1)–(3.4), and the complete proof of Theorem 3.4 (printed pp16–17). The operation is positive endpoint tilting followed by conditional factorization with its own denominator. The argument below is direct compact-group algebra; no optimal-transport or entropy-minimization theorem is invoked.

## SC1.1 the conditional density

Use probability Haar on SU(2), generator Δ/2, and the actual prefix

\[
 f_\beta^G=H_{t_0}*\rho_\beta,
 \quad t_0=(16\beta)^{-1},\quad
 (1-\delta_\beta)f_\beta\le f_\beta^G\le f_\beta,
 \quad \delta_\beta=4(17\beta)^3e^{-20\beta}.
\]

Here \(\rho_\beta\) is a positive central subprobability and
\(f_\beta(q)=e^{\beta\operatorname{Re}q}/Z_4(\beta)\).
Take a legal positive split \(u+s+v=t_0\). For a fixed corrected original plaquette \(q\), the auxiliary two-endpoint density is

\[
 \frac{H_u(x)H_s(xy^{-1})(H_v*\rho_\beta)(yq)}{f_\beta^G(q)}\,dx\,dy.
\tag{SC1.1}
\]

Define \(V=y^{-1}x\), so \(xy^{-1}\) is conjugate to \(V\). Changing variables \(y=xV^{-1}\), centrality of \(H_s\), inversion symmetry of \(H_u\), and the convolution semigroup give the **exact** marginal

\[
 p_q(V)=
 \frac{H_s(V)(H_{t_0-s}*\rho_\beta)(V^{-1}q)}{f_\beta^G(q)}.
\tag{SC1.2}
\]

It integrates to one. A source depending on original links/labels remains fixed during this disintegration. Conditional on **all original links and both endpoint orbit labels**, the auxiliary face densities factor, with their corresponding corrected plaquettes \(q_p\). No physical-link independence, independent stack law, or marginal reweighting is asserted.

## SC1.2 a uniform conditional upper envelope

For a central positive heat kernel, \(H_r(g)\le H_r(I)\). The residual mass is at most one, \(Z_4(\beta)\le e^\beta\), and \(\operatorname{Re}q\ge-1\). Thus, whenever \(\delta_\beta<1\),

\[
 p_q(V)\le
 \frac{H_{t_0-s}(I)e^{2\beta}}{1-\delta_\beta}\,H_s(V).
\tag{SC1.3}
\]

This is uniform in \(q\) and hence survives **any fixed nonnegative source on the original links and labels**, including internal original-link sources. The source must not depend on the newly introduced auxiliary variables; a new auxiliary restriction has its own normalization. Formula (SC1.3) does not replace the posterior by the heat prior.

## SC1.3 exact connection with RC3's quotient bridge

Keep the selective-stack source/relocation contract of ETD18 R10. Expand
\(f=H_uQ_+\delta_I\) and \(g=H_vQ_+\nu\) by their independent stack labels \(a,b\in\mathbb Z_2^K\). Expand \(\nu\) by the original links, untouched face factors, original source, and residuals. Conditional on these original variables and \(a,b\), shift both auxiliary endpoints by the same center label \(a\). Each face then has (SC1.1) with the original static signs and \(a+b\) included in \(q_p\). Integrating the auxiliary variables gives exactly \(\prod_{p\in S}f_\beta^G(q_p)\) with the retained original weights. Integrating everything gives the old denominator \(D=\langle f,H_sg\rangle\), unchanged.

Consequently the positive full bridge \(\pi\propto f(x)h_s(x,y)g(y)\) is precisely the \((x,y)\) marginal of that augmentation. RC3's \(\mathbb Q\) is its pushforward to the two independent center-orbit quotients. This is not a pushforward of an independently sampled original plaquette law.

The event \(d(V_p,I)\le r\) is defined on the full lift, not on a chosen quotient section. Under section changes a complete stack of relative increments may change sign. The quantities \(|r_j|\), \(\min\{d(V_p,I),d(V_p,-I)\}\), and “one common sign makes every increment in the stack close to I” are quotient-invariant. Any concentration inference below passes through these invariant quantities. The exact signed RC3 factors \(a(\bar X)b(\bar Y)\prod_jr_j\) remain in the original scalar.

## Return and next obstacle

The actual bridge reweighting has now been retained and bounded. Its cost is only \(e^{2\beta}\) times a heat diagonal, whereas reaching an equatorial/antipodal middle increment in time \(s=O(1/\beta)\) has an exponentially small heat probability. The next question is whether that smallness is strong enough after the **actual** number of selected faces grows in physical refinement. If so, the unsigned RC3 estimate itself is UV-locked; this would not be a lower bound on the physical bias.
