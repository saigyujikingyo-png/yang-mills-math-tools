# DS4 — Relative Poisson residual certificate for the actual class anchor

Status: PROVED-DRAFT; finite-dimensional statement, with no imported physical mixing rate.

## Return after the rare-overlap obstruction

Let mu_m=w_m dH/Z_m be the *original* smooth positive sector measure. On the compact link manifold use

\[
L_m f=\sum_a\{X_a^2 f+(X_a\log w_m)X_a f\}.
\]

The X_a are Haar-divergence-free orthonormal invariant link fields. Thus `E_mu_m L_m f=0` for every smooth f. The source contributes `X_a log W_m` and is not omitted. This is an auxiliary integration operator, not the Euclidean physical transfer Hamiltonian.

Let h_m be DS2's positive bounded anchor (or DS3's genuine marginal anchor with the corresponding marginal score). Suppose c_m>0 and a smooth trial f_m satisfy the *pointwise* certificate

\[
|h_m-c_m-L_m f_m|\le\delta_m h_m,
\qquad 0\le\delta_m<1.
\]

Then

\[
\boxed{\frac{c_m}{1+\delta_m}\le a_m=\mathbb E_{\mu_m}h_m
\le\frac{c_m}{1-\delta_m}.}
\]

Proof: integrate the two-sided residual inequality against the same mu_m and use the zero-mean generator identity. Apply DS2's monotone interval map to obtain a certified interval for `b=(a_1-a_0)/(a_1+a_0)`. The comparison uses original unnormalised w_0,w_1 inside h; continuous score equations are not being asked to determine an unspecified prior.

## Why the residual is relative

An absolute bound `|h-c-Lf|<=epsilon` gives only `a in [c-epsilon,c+epsilon]`; it becomes useless when a is much smaller than epsilon. A relative certificate scales with h and remains informative for small overlap. Constructing such f with a useful delta is a genuine additional task, not implied by the zero-variance principle. Even solving the Poisson equation formally does not constitute an effective certificate.

Constant multiplication `w_1 -> lambda w_1` leaves the individual generators unchanged but changes h_0,h_1. Therefore the anchor retains exactly the normalization information DS1 showed to be absent from label-separated continuous identities.

## Boundary and source restrictions

The compact SU(2) link manifold has no geometric boundary. A coordinate chart may have degenerate radial endpoints; the invariant-volume divergence computation must still be checked there. Hard source indicators require a boundary-flux or weak-generator treatment and are not covered by the displayed smooth formula. Marginalization changes the score; one cannot silently reuse a bare generator after integrating private links.

## Primary-source distillation

Read Assaraf–Caffarel, *Zero-variance principle for Monte Carlo algorithms*, arXiv:cond-mat/9911396v1, Eqs. (5)–(11), including the zero-mean modified observable and its constant-observable equation:
https://arxiv.org/pdf/cond-mat/9911396

Borrowed mechanism: an invariant-measure zero-mean correction. New application here: deterministic relative residual inequalities for an original two-sector Wilson anchor, with DS2's class-ratio interval and DS1's normalization audit. The paper's Monte Carlo variance reduction is not a rigorous uniform residual bound and is not cited as one.

## Next obstruction / DS5

A floating-point Poisson fit can look excellent on sampled points and fail between them or at x=+-1. DS5 must materialize the certificate for an actual six-staple SU(2) conditional Wilson law, including a genuine nontrivial exterior source, using exact rational polynomial enclosure. Its adversarial target is a coherent boundary that should remain strongly class-biased, not a manufactured small-b example.
