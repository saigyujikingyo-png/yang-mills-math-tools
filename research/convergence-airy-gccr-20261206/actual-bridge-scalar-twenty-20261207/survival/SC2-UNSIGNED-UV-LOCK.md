# SC2 — an actual-law UV lock for the unsigned RC3 certificate

**PROVED-DRAFT** finite inequality, conditional only on the inherited paid prefix and stated source/relocation contract. The continuum corollary uses the explicitly stipulated tuning, not a newly proved RG theorem. This is a failure of a particular unsigned bound, **not** a lower bound on the original physical center bias.

## Trigger and retrieved mechanisms

`SC2-TRIGGER.md` was written before searching. We read:

- Nowak–Sjögren–Szarek, *Sharp estimates of the spherical heat kernel*, [arXiv:1802.09385v2](https://arxiv.org/pdf/1802.09385), printed pp2–3, recurrence (1), circle periodization (2), and their differentiation explanation. Only this explicit representation is used, not an unspecified constant in their global estimate.
- Alonso-Orán–Chamizo–Martínez–Mas, *Pointwise monotonicity of heat kernels*, [arXiv:1807.11072v2](https://arxiv.org/pdf/1807.11072), Theorem 1.1 and §2, printed pp4–5: radial regularization, differentiated equation, and maximum-principle proof. It supplies monotonicity in spherical distance.

The source uses generator Δ and unnormalized area. Below time is doubled and Haar normalized, giving generator Δ/2 on the unit S³. All image/representation tails are retained.

## SC2.1 explicit heat estimates

Write \(\theta=d(g,I)\in[0,\pi]\). Circle periodization followed by the dimension recurrence gives

\[
 H_t(\theta)=\sqrt{\pi/2}\,e^{t/2}t^{-3/2}
 \frac{\sum_{k\in\mathbb Z}(\theta+2\pi k)
 e^{-(\theta+2\pi k)^2/(2t)}}{\sin\theta}.
\tag{SC2.1}
\]

The diagonal is the continuous limit. For \(0<t\le1\), all its nonzero image corrections have negative coefficients \(1-(2\pi k)^2/t\), so

\[
 H_t(I)\le\sqrt{\pi/2}\,e^{t/2}t^{-3/2}.
\tag{SC2.2}
\]

The radial Haar density is \((2/\pi)\sin^2\theta\,d\theta\). Taking absolute values of the image sum and using \(\sin\theta\le1\), the image intervals for \(\theta\in[\varepsilon,\pi]\) are disjoint and lie in \(|x|\ge\varepsilon\). Thus

\[
 \Pr_{H_t}(d(V,I)\ge\varepsilon)
 \le2\sqrt{2/\pi}\,e^{t/2}t^{-1/2}
 e^{-\varepsilon^2/(2t)}.
\tag{SC2.3}
\]

Take \(u=v=s=t_0/3=1/(48\beta)\), \(\beta\ge1\). Applying SC1.3 and (SC2.2)–(SC2.3) at \(\varepsilon=\pi/3\) yields the actual conditional bound

\[
 \Pr(d(V_p,I)>\pi/3\mid U,\text{endpoint labels})
 \le \frac{1152\sqrt2\,e^{1/(32\beta)}}{1-\delta_\beta}
 \beta^2e^{-(8\pi^2/3-2)\beta}
 \le p_\beta:=2000\beta^2e^{-22\beta}.
\tag{SC2.4}
\]

For the last inequality use \(\pi>3\), \(\sqrt2<3/2\), \(e^{1/32}<17/16\), and \(\delta_\beta<1/10000\). The latter follows from decreasing \(\beta^3e^{-20\beta}\) for \(\beta\ge1\) and the positive Taylor lower bound for \(e^{20}\). These rational guards are checked in the accompanying script. This is an upper envelope, not a claim that the posterior equals the heat prior.

For \(\theta\le\pi/3\), radial monotonicity implies

\[
 \frac{H_s(\pi-\theta)}{H_s(\theta)}
 \le\frac{H_s(2\pi/3)}{H_s(\pi/3)}
 \le 8e^{-\pi^2/(6s)}\le q_\beta:=8e^{-72\beta}.
\tag{SC2.5}
\]

Here is an explicit tail payment for the second inequality. Set \(c=\pi^2/(2s)\ge216\). At \(\theta=\pi/3\), the absolute nonzero-image sum divided by the leading image is bounded by
\(14z/(1-z)^2\), \(z=e^{-8c/3}\le e^{-576}<1/577\); this is less than 1/2. Indeed for images ±n the coefficient ratios are at most 7n and their exponent gaps at least \((8/3)cn\). At \(\theta=2\pi/3\), the corresponding bound is \(8z/(1-z)^2\), \(z=e^{-4c/3}\le e^{-288}<1/289\), less than one. Each coefficient ratio is at most 4n and each exponent gap at least \((4/3)cn\). The two leading-image ratio is \(2e^{-c/3}\), giving the displayed factor 8 after the denominator and numerator tail bounds. No spin cutoff is introduced.

## SC2.2 transfer to the actual quotient and every survival law

Let \(P'=|S|\), with K selected nonempty disjoint stacks. The full positive bridge \(\pi\) has, by conditional union bound and SC1,

\[
 \pi(\mathcal G^c)\le P'p_\beta,
 \qquad \mathcal G=\{d(y_p^{-1}x_p,I)\le\pi/3\ \forall p\in S\}.
\]

No independence is used in this union bound. On \(\mathcal G\), for a stack with \(M_j\ge1\) faces,

\[
 B_j/A_j\le q_\beta^{M_j},\qquad
 |r_j|\ge\frac{1-q_\beta^{M_j}}{1+q_\beta^{M_j}}
 \ge1-2q_\beta.
\]

Although \(\mathcal G\) depends on the full lift, \(\{|r_j|\ge1-2q_\beta\ \forall j\}\) does not. It contains the quotient image of \(\mathcal G\). Since \(\mathbb Q\) is exactly the pushforward of \(\pi\),

\[
 \boxed{\quad
 Z_K:=E_{\mathbb Q}\prod_{j=1}^K|r_j|
 \ge1-P'p_\beta-2Kq_\beta.
 \quad}
\tag{SC2.6}
\]

Use the sharper nonnegative form \((1-P'p_\beta)_+(1-2q_\beta)^K\) when the displayed linear lower bound is negative. Also \(Z_{j-1}\ge Z_K\), hence, if its denominator is positive,

\[
 \mathbb Q^{(j-1)}(|r_j|\le1/2)
 \le\frac{P'p_\beta}{1-P'p_\beta-2Kq_\beta},\qquad 1\le j\le K.
\tag{SC2.7}
\]

This explicitly handles rare-survival bias. It does not replace a survival law by an ordinary marginal.

## SC2.3 physical-refinement interpretation and exact scope

At fixed positive physical side lengths, each stack has \(N_0N_1=O(a^{-2})\) faces and \(K\le N_2N_3=O(a^{-2})\), so \(P'=O(a^{-4})\). Under the inherited **stipulated** tuning
\(\beta(a)=(11/(3\pi^2)+o(1))\log(1/a)\),

\[
 P'p_\beta\to0,\qquad Kq_\beta\to0,
 \qquad Z_K\to1,
 \qquad\sup_{j\le K}\mathbb Q^{(j-1)}(|r_j|\le1/2)\to0.
\tag{SC2.8}
\]

For the first exponent, \(22\cdot11/(3\pi^2)>4\); even \(\pi^2<10\) suffices. The inherited original-to-prefix error also tends to zero, but adding it does not rescue an upper bound already tending to one.

**Rejected inference:** the actual signed bias need not tend to one. The exact scalar is still
\(E_{\mathbb Q}[a(\bar X)b(\bar Y)\prod_jr_j]\), and the endpoint factors or signs may cancel. The result rejects the old equal-thirds **unsigned** occupation target under its real source contract. It does not address every legal anisotropic time split, arbitrary new coarse kernels, or positive physical-time transport. It is source-uniform within SC1's original-variable source class and needs no Wilson MC or independent physical plaquette assumption.

## Next return

Discarding endpoint signed information is now a proved loss in the intended UV scaling. The next cycle must integrate one endpoint with its sign intact and expose a genuinely useful source-relative observable. Merely tightening the old ordinary or survival good-event probability is no longer the appropriate task for these bare clocks.
