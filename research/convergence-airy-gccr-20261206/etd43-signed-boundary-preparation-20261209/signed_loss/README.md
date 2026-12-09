# ETD43 signed loss: complete sources, local frames and collective infrared cost

2026-12-09. Baseline09b434494a4fb1aa8c26fca410f9e54113dd3ead.
All analytic claims are **PROVED-DRAFT**. The actual4D signed-loss gate
and physical mass gap remain **OPEN**.

## Three source-triggered returns

| Card | New content | Exact limitation |
|---|---|---|
| [SL1](SL1-COMPLETE-WINDOW-VARIANCE.md) | Complete actual physical spectral-window diagonal and conditional-source-variance form bound on the filled cactus | Uses the inherited cactus gap and its special actual Perron/bridge structure; fixed-depth matching constants |
| [SL2](SL2-GOOD-RELATIVE-FRAME-SOFT-SOURCE.md) | Actual soft physical eigenmode has arbitrarily high source-weighted good four-anchor relative-frame occupation, allowing alignment after observation | Full planar magnetic Wilson graph; fixed-L cold limit first |
| [SL3](SL3-ALL-FACE-FRAME-CONCENTRATION.md) | Repair using all original faces still fails: an extensive frame concentrates above a fixed thermal threshold while that same actual source stays soft | Same ordered-cold actual planar scope; no beta~log L rate or target torus comparison |

SL3 is not inferred directly from the four-anchor result: dividing its
four-face contribution by the full face count would lose a factor L^2.
The new all-face argument uses the complete correlated covariance and
three small retained matrices to handle every post-observation alignment
simultaneously. Its polynomial and exponential concentration estimates
constitute one return, not two.

Three completed trigger/source/return processes retain three events after
parent intake. The provisional five-event aim for this lane has shortfall2.
No check, parameter case, review, inherited proof, or direct corollary adds
a count. The root round owns the overall20-event accounting.

## Concrete conclusions

The complete cactus spectral window has an actual projector diagonal

\[
 K_{\theta,M}\le\theta^{-2}\sum_{j=1}^{d}\binom Mj
                   (e^{4\beta}-1)^j,\qquad
 d=\max\{j:q_\beta^j\ge\theta\}.
\]

This pays every coherent physical source in that window, rather than a
chosen determinant family. It does not establish an unexplained
all-source gap: the underlying cactus spectral contraction is inherited.

On the fully filled L by L planar original Wilson graph, the genuine
normalized first physical source has, after the complete fixed-graph
cold limit,

\[
 L_N(J_2f)+E_N(J_2f)=1-e^{-4N\omega_L}
 \le4\sqrt2\pi N/(L+1).
\]

For its all-face relative frame, in the same actual source law,

\[
 \limsup_{\beta\to\infty}\!
 \int_{\{\beta\Gamma_{\rm all}\le8/\sqrt6\}}
 |J_2f_{\beta,L}|^2d\pi_{\beta,L}^2
 \le\min\{1,\sqrt{5040}/L,6\sqrt{10}e^{-L^2/8192}\}.
\]

Thus even a frame seeing every original face can be strongly conditioned
while the complete signed infrared source loss tends to zero. The missing
input must price collective dynamics, not just relative-frame occupation.

## Reproduce

From this directory, run:

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python check_signed_loss.py

The self-contained program uses Python, NumPy and SciPy. See
[RESULTS.json](RESULTS.json), [EXECUTION.log](EXECUTION.log),
[check record](CHECK-RECORD.md) and [author run](AUTHOR-RUN.json).

The exact finite spectral-algebra controls are explicitly not SU2 models.
The continuous quadrature and full sine-covariance diagnostics concern the
proved cold Gaussian limit. They are not actual4D Wilson Gibbs sampling,
interval physical-spectrum certification, Lean, or external-model audit.
No empirical zero frequency is used as a mathematical probability bound.

## Audit map

- [Triggers](TRIGGERS.md), [event ledger](EVENT-LEDGER.json).
- [Original source reading and hashes](SOURCES.md), [intake hashes](INTAKE.json).
- [Same-team review and corrections](REVIEW.md).
- [Remaining inputs](OPEN-INPUTS.md), [checksums](SHA256SUMS).

Original PDFs and old repository drafts are reading caches outside this
packet. The new code and proofs do not import those caches at runtime.

