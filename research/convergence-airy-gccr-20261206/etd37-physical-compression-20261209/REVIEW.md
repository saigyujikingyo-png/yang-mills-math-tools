# Scoped review and corrections

2026-12-09. All reviews are **same-team, same-model mathematical cold reads**.
They are not external-model review, independent human peer review, Lean
verification, or an exhaustive literature novelty audit. New theorem status
remains PROVED-DRAFT. Reviews and repairs contribute zero ETD events.

## Completed crossed reads

| Reviewer | Actual read scope | Record |
|---|---|---|
| source_dynamics37 | Complete root R1, R4, R5: quotient normalization, cap marginal, all-sector exterior spectrum, partial-swap factor, magnetic commutator | [REVIEW-ROOT](source_dynamics/REVIEW-ROOT.md) |
| signed_neutral37 | Complete root R2, R3: actual continuous U(1) convolution and negative triangle; ordered Gaussian matching law, affinity and typical lock | [REVIEW-ROOT-R2-R3](signed_neutral/REVIEW-ROOT-R2-R3.md) |
| source_dynamics37 | SN3–SN4 with the stated upstream Gram inverse contract: true Perron mixture, all-source reversibility, mixed-weight split | [REVIEW-SN](source_dynamics/REVIEW-SN.md) |
| spatial_compression37 | SN3–SN5 and inherited TG geometry: source-dependent private links, mixed derivatives, ridge flow, actual vacuum density | [REVIEW-SN](spatial_compression/REVIEW-SN.md) |
| source_dynamics37 | SC2–SC3, with SC1 definitions: actual 14-edge magnetic witness, compatible Casimirs, ancestor complement identity, simultaneous cut ranks | [REVIEW-SC](source_dynamics/REVIEW-SC.md) |
| signed_neutral37 | Complete SC5–SC6 and relevant SC1/SC4 definitions: global Hilbert–Schmidt limit, Haar normalization, singlet spectrum, true-Perron cutoff obstruction | [REVIEW-SC5-SC6](signed_neutral/REVIEW-SC5-SC6.md) |

Root read all SD1–SD5, the full SN report, and SC1–SC6 before acceptance, checked
their actual law/source/normalization contracts, and read the two incoming main
reports before deduplication. Root independently recomputed SC6's cap constants,
its retained-transfer projection bound, the shared-increment covariance and
complete singlet spectrum. Root checked SC4's positive-form cross-error bound
directly. These are integration reads, not independent certification of every
inherited lemma or of every upstream paper.

## Applied corrections and restrictions

1. R4's exact inverse cost is the largest **present** matched-sector dimension.
   The product of cutoff dimensions is an upper bound, and is attained only if
   the maximizing sector occurs. Unmatched sectors still have no inverse.
2. R3 now distinguishes individually normalized **ordered** matching densities
   from arbitrary unordered representatives, for which only their half-sum is
   necessarily normalized. The computations already used the ordered law.
3. SD1/SD2/SD4/SD5 explicitly retain beta>=1 where their constants require it.
   SD4 identifies the selected-face upper-bound domain at beta/2 and the
   inherited PROVED-DRAFT status of the periodic closing-tree theorem.
4. Incoming TC1 mean-energy admission and four-staple geometry are credited;
   SC1 is zero-credit; SC4/SC5 new scope is narrowed to avoid late duplication.
5. SC6 excludes **normalized** limiting spectral thresholds in its eventual
   eigenvalue-count statement. Large beta is the weak bare-coupling regime.
6. The fixed tolerance in SC5's charge-tail limit is explicit. It supplies no
   uniform estimate for an error tolerance shrinking with a later physical-time
   step count. Normal-coordinate angular charge is not the raw theta cut label.
7. Numerical vacuum-null PSD margins near zero remain floating roundoff
   diagnostics. They were not relabeled as exact positive-matrix certificates.

No blocking mathematical issue was found within these displayed scopes. This
does not close the missing actual signed source/phase reserve, physical-time
uniformity, growing-volume compression, or continuum mass gap. All finite
dimensional and numerical controls retain their stated limitations.
