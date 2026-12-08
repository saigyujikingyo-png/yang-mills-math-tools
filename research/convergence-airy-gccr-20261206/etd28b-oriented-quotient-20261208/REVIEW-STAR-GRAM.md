# Scoped internal review of ETD28 STAR-GRAM-REPAIR

Reviewer task: `/root/topology_detector`, 2026-12-08. Same-model parallel
derivation and adversarial reading; not an outside model/human review.
Baseline ETD27: `09a6e00cb4e0a00bf80f17fb86662e703b468a88`.
Reviewed root files in `etd28-signed-quotient-20261208/`:
`STAR-GRAM-REPAIR.md`, `star_gram_checks.py`.

## Verdict

No mathematical error found in SG1--SG3 within their stated finite-factor and
conditional-flat scope. The proof correctly keeps the Wilson probability and
physical-scale occupation estimates open. The rerun of `star_gram_checks.py`
completed with `ALL STAR-GRAM CHECKS PASS`; actual output is separately retained
as `star_gram_cross_review.log`. This review and rerun add zero ETD cycles.

## SG1: legal swap and asymptotic

On a hypercubic torus with periods at least four, the six three-link outer paths
around one link have pairwise disjoint outer edges. Each contains no other
ETD27 private link, by the established at-most-one-private-link per plaquette
property. Swapping the stored positive links along a whole path also swaps
their inverses in the required orientations. It replaces exactly one staple
in this star, without requiring arbitrary staple values to be treated as
independent model variables.

Such a permutation can alter other effective factors. The document retains
those factors and uses this assignment only as an upper bound on this one
factor's local minimum; that is legitimate in the minimum-factor augmentation.
The construction is realizable by two pure-gauge exteriors, so all six staples
in each original replica really can be the same quaternion.

The source lengths are `beta sqrt(26+10x)` and the squared F0 ratio is correct.
The elementary estimate uses `A(h)>=1/12` for `h>=1`, yielding exponent
`-(5/36) beta (1-x)` after the factor of two from the two changed replicas.
The exact Haar average of this envelope is `exp(-t) F0(t)` with `t=5 beta/36`.

Near theta=0, `sqrt(26+10 cos(theta))=6-5 theta^2/12+O(theta^4)`. Thus the
squared exponential ratio is `exp[-(5/6) beta theta^2+O(beta theta^4)]`.
Together with the S3 angle density this gives precisely
`(6/5)^(3/2)/(2 sqrt(pi)) beta^(-3/2)`. The stated U1 coefficient follows from
the circle density and is also correct. Dominated convergence is justified by
the already established finite-beta envelope. The flat-gauge control does not
claim a typical-exterior Wilson estimate.

## SG2: derivative and activation direction

At fixed coefficients, `h^2=L^2-2Q`, so `d psi/dQ=A(h)/h`, with the continuous
limit `1/4` at zero. Termwise comparison of I2 and `(h/4) I1` gives the stated
upper bound, including equality of the leading small-h coefficients. The
minimum endpoint h bounds every intermediate h along the Q interval; the
relative Lipschitz estimate therefore has the correct direction.

For product factor `exp(-Psi_tau)`, its minimum is `exp(-max Psi_tau)`.
Consequently the inactivity ratio is `exp[-(max Psi_tau-Psi_id)]`, exactly as
written. The gamma-based absolute envelope is a sufficient upper bound and
does not discard the cancellation in the sharper Delta expression. The
document correctly leaves global labels, shared outer variables and sources
inside the actual effective law.

## SG3: orientation and quotient scope

The quaternion four-path identity has the correct minus sign in front of the
ordered determinant for basis `(1,i,j,k)`: the witness has Wilson word `-1`,
and common quaternion conjugation changes that to `+1` while preserving the
Gram matrix. The four-path word is a genuine closed gauge-invariant path word
on the actual star boundary. Its support need not be a simple loop.

The equal-Gram real isometry argument and its rank-four orientation repair are
correct. At smaller rank an orientation reversal can indeed be corrected on
the unused orthogonal complement. The distinction between the single star
insertion being Gram-measurable and the full retained/source law being
Gram-complete is preserved; no claim of confinement is extracted.

One small clarity improvement is suggested, not required to repair a theorem:
in the six-staple extension of the four-path witness, explicitly choose the
fifth and sixth vectors equal to `1` in both configurations (or reflect all six).
The phrase 'assign the other path variables equally' is otherwise ambiguous,
because arbitrary equal extra vectors need not preserve the full six-vector
Gram matrix under reflection of only the first four.

## Test scope

The exact rational tests check quaternion identities and endpoint gauge
invariance. The continuous quadratures and random path-color cases are
floating diagnostics. The code's independent per-path permutations have
legal retained-link realizations because the six outer paths are edge-disjoint.
Neither the rerun nor the symbolic checks certify a Wilson distribution of
hybrid oscillations. No new source retrieval was needed for this review.
