# OM3 — arbitrarily short coarse Fisher paths with unbalanced original Wilson masses

Date: 2026-12-07. Status: PROVED-DRAFT; finite arithmetic instances in `OM3-CHECKS.json`.
Named failed inference: small normalized coarse response after private integration, amplified across containers, supplies common-measure class balance without a scalar budget.

## Trigger and primary distillation

OM2 paid actual coarse response and revealed a large surviving scalar b. We tested replication rather than assume that short local Fisher paths amplify into balance. The primary source return is Rényi, *On some basic problems of statistics from the point of view of information theory* (1967), §§2–3, especially the explicit prior weights in (2.4)–(2.6) and the finite-product affinity identity (3.13). These formulas distinguish conditional product laws from the common mixture. Kakutani's 1948 original page was located but its proof text was not accessible; **no reading or use of the infinite-product theorem is claimed**. We need only finite Fubini products and derive everything below.

## Uniform one-container estimate, with the actual source

In OM1–2 let h(w) be any common, fixed-in-t, nonnegative integrable retained source with nonzero total mass. In particular h=exp(5 beta w) retains all eleven plaquettes of the full two-link Dirichlet conditional.

The positive coefficients show directly

\[
 0\le f'(q)\le f(q)/8,\qquad q\ge0,
\]

because the coefficient of q^j in f' divided by that in f is `1/[4(j+2)]<=1/8`. Since c(t)∈[3,5] and w∈[-1,1], OM1.1 gives

\[
 -3\beta^2\le m_t(w)\le0.
\]

The elementary bounded-variable variance estimate yields

\[
 I_Y(t)\le9\beta^4/4,\qquad
 \mathscr L_Y\le3\beta^2/4.                              \tag{OM3.1}
\]

This is the normalized observed Fisher length and it holds for arbitrary h in the displayed class. It says nothing yet about the prior masses.

For beta<=1/8, q<=36 beta^2<=9/16. Coefficient comparison gives `f(q)<=exp(q/8)<2`, while f'(q)>=1/8. Hence `(log f)'(q)>=1/16`. Between endpoints c=3 and5,

\[
 q_5(w)-q_3(w)=\beta^2(16+4w)\ge12\beta^2.
\]

Therefore pointwise, uniformly in the actual retained source,

\[
 \log\frac{f(q_5(w))}{f(q_3(w))}\ge\frac34\beta^2,
 \qquad
 \log\frac{Z_+}{Z_-}\ge\frac34\beta^2.                  \tag{OM3.2}
\]

No replacement of h by Haar was made in this scalar inequality.

## Exact conditional product construction

Take K disjoint copies of the same finite container, separated by fixed Dirichlet links, all with the same insertion sign s and a product of their specified retained sources. All remaining Wilson factors are fixed constants and cancel. The law **conditional on s** factorizes by construction. This is a disconnected/Dirichlet finite Wilson countercontrol, not a factorization assertion about a connected physical torus.

Let Y retain all K boundary variables. Additivity of normalized product Fisher information gives

\[
 \mathscr L_Y^{(K)}=\sqrt K\,\mathscr L_Y^{(1)}
 \le\frac34\sqrt K\,\beta^2.
\]

The actual sector scalar instead obeys

\[
 b_K=\tanh\left(\frac K2\log\frac{Z_+}{Z_-}\right)
 \ge\tanh(3K\beta^2/8)\ge\tanh(K\beta^2/3).              \tag{OM3.3}
\]

The common-mixture affinity has the exact finite-product form

\[
 \mathcal A_K
 =\operatorname{sech}\left(\frac K2\log\frac{Z_+}{Z_-}\right)
      (H_Y^{(1)})^K
 \le\sqrt{1-b_K^2}.                                     \tag{OM3.4}
\]

Choose K=2^(8m), beta=2^(-3m), m>=1. Then

\[
 \mathscr L_Y^{(K)}\le(3/4)2^{-2m}\to0,\qquad
 b_K\ge\tanh(2^{2m}/3)\to1,\qquad\mathcal A_K\to0.
\]

Thus even **arbitrarily short normalized Fisher length** can coexist with vanishing common-measure affinity in actual positive Wilson finite containers. The conclusion is a normalization obstruction, not a no-go for Yang–Mills confinement or a physical counterexample to its mass gap.

## Exact finite controls

The checker uses a positive exponential Taylor partial sum for the lower bound on tanh and an integer-square-root upper bound on sqrt(1-b²). It yields:

| K | beta | normalized half-length upper | b lower | common affinity upper |
|---:|---:|---:|---:|---:|
| 256 | 1/8 | 0.1875 | 0.8700616617 | 0.4929429022 |
| 65536 | 1/64 | 0.046875 | 0.9999533828 | 0.0096556750 |

The bounds are intentionally coarse and wholly rational. The analytical estimates also apply to the actual eleven-face source exp(5 beta w), not merely h=1. This result permanently rejects the inference “short local normalized Fisher path plus more containers pays the scalar.” It leaves a constructive requirement: use global admissible twist allocation, preserve all sector scalars, and prove actual balance/CMH2 parity reserve under the genuine coarse common law.
