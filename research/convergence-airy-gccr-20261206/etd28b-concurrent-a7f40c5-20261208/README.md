# Second concurrent ETD28 intake — preservation and scoped mathematical review

2026-12-08. During publication of ETD28B, the shared branch advanced from `81ca4851a5bf88ea1d340314e6699fdade6c9683` to **a7f40c598a07e87b6ae8cca5f1bada058b23df69**. Our proof packet was already safely published at **34ba90ce7261dc8df2830ec680eb6e3ddeb9eb6d**, with its navigation commit **e7c00dd670573f7b278ccf721131d4d4ea46a930**, on the distinct `research/etd28b-oriented-quotient-20261208` branch.

This integration preserves both histories and both proof packets byte for byte. The shared `RESEARCH-STATE.json` was merged by stable gate/result IDs, retaining both formulations of the common odd-parity gate and adding the incoming quotient/holonomy gate. The incoming author also changed the historical research README and `CAPABILITY-CHAINS.md`; those versions are preserved, not silently reverted. The released `main` branch and old release manifests are not updated by this integration.

## Exact provenance

- [Incoming main proof](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/a7f40c598a07e87b6ae8cca5f1bada058b23df69/research/convergence-airy-gccr-20261206/ETD28-QUOTIENT-DETECTOR-COMMUTATOR-CHANNEL.md).
- [Incoming packet](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/a7f40c598a07e87b6ae8cca5f1bada058b23df69/research/convergence-airy-gccr-20261206/etd28-signed-quotient-20261208/README.md).
- [Our fixed ETD28B packet](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/34ba90ce7261dc8df2830ec680eb6e3ddeb9eb6d/research/convergence-airy-gccr-20261206/etd28b-oriented-quotient-20261208/README.md).
- [Internal commutator-channel review](SECOND-CONCURRENT-COMMUTATOR-REVIEW.md).
- [Internal topology and toron review](SECOND-CONCURRENT-TOPOLOGY-REVIEW.md).
- [Byte-preservation and integration record](PRESERVATION.json).

These are separate contributions, not a renaming of one author's work as another's. Our five genuine ETD events and the incoming author's five remain separately reported. The intake, review, reconciliation and publication add **zero** events and do not fill the inherited twenty-cycle quota. No outside model or independent expert validation is claimed.

## What agrees, what strengthens, and what remains unpaid

| Incoming result | Review and relation to ETD28B |
|---|---|
| Full-X erasure removes the ambient23 component of retained plaquette H2; proper pure-X erasure leaves a five-dimensional ambient image | Sound scoped cochain statement; overlaps and generalizes the mechanism in our T1. The ambient image is not the entire H2 or the full invariant sigma-field. |
| Exactly flat retained holonomy detector and arbitrarily small-local-curvature opposite-twist completions | These distinguish exact-flat detection from deterministic robustness and actual statistical detection. They do not decide the Wilson Bayes error. |
| Same-tree-gauge flat toron hybrid obstruction | Strengthens our pure-gauge SG1 control: original six-staple tuples can agree exactly, while swapping one constituent link exposes gauge-inequivalent torus holonomy. Global compatibility must be retained. |
| Sharp local response coefficient4/5 and sharp single-band Möbius error | Incoming algebraic results are preserved; the single-band error overlaps our audit. This intake does not claim a separate fresh proof/replay of every local-response case. No dynamical occupation estimate follows from a better coefficient. |
| Independent-Haar two-commutator channel | The finite group-integral calculation passes the scoped review below. It is a genuinely non-Abelian reference mechanism, not an established Wilson transition. |
| Shared-exterior replica normalization | Compatible with our posterior/source contract: the original exterior law is weighted once; naive squared unnormalized exterior mass is a different measure. |

## Reviewed non-Abelian reference channel

For four independent probability-Haar SU(2) inputs, the product of two commutators has central density

\[
 p_2(U)=\sum_{n\ge1}n^{-3}\chi_n(U)
 =\frac{\theta(\pi-\theta)(2\pi-\theta)}{12\sin\theta},
 \qquad 0\le\theta\le\pi.
\]

Endpoint values are continuous limits. Consequently

\[
 \frac{p_2(U)-p_2(-U)}{p_2(U)+p_2(-U)}
 =\frac{\pi-2\theta}{3\pi},\qquad |\cdot|\le1/3.
\]

Any common nonnegative terminal weight therefore preserves the `1/3` class-bias bound. Grouping `2k` independent commutators gives `3^-k` through center-parity convolution. Root reopened Magee–Puder, [arXiv1902.04873v2](https://arxiv.org/pdf/1902.04873), introduction and Theorem1.1: the compact-group character moment is classical and requires distinct independent Haar inputs. The explicit SU(2) ratio is the incoming author's specialization, not a newly claimed Frobenius theorem.

The authors' correlated example `[P,Q][Q,P]=I` correctly shows why correct separate Haar-pair marginals are insufficient. U(1) commutators are identically the identity. To use this channel in the original Wilson law, a genuine variable realization must yield the stated common-weight representation with actual residuals `r_m` and a controlled relative log ratio. Only then does

\[
 |b|\le\tanh\!\left(\operatorname{atanh}(3^{-k})+\Delta/2\right)
\]

follow from `|log(r_0/r_1)|<=Delta`. An exceptional set must be measurable on the common comparison coordinates `(z,U)` and charged using their **actual pooled pushforward mass**. A reference probability or separate class probability is insufficient. The residuals retain all class-dependent scalar normalizations; separate class normalization cannot remove them. The original-law realization and physical-scale residual remain open.

## Verification scope

Root read the incoming top-level paper and integration contract. Two internal agents independently checked the commutator formulas and the toron/cochain results, with reports preserved here. The incoming check scripts are available in its packet but were **not rerun in this intake**. Their counts are not added to our six-program [replay](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/34ba90ce7261dc8df2830ec680eb6e3ddeb9eb6d/research/convergence-airy-gccr-20261206/etd28b-oriented-quotient-20261208/REPLAY.json). No interacting Wilson Gibbs sampling, interval proof or Lean kernel run occurred.

Publication through the connected GitHub application followed the CLI's missing-credential failure. The app-created proof and navigation tree hashes exactly matched the verified local trees. A stale shared-branch update did not replace the newly arrived commit; this integration was prepared after reading it. Branch updates must continue to use the inspected expected head and `force=false`.

Actual statistical detection, source-compatible signed contraction, full physical spectrum and continuum mass gap remain **OPEN**. The current routing retains P1-ACTUAL-ODD-PARITY-FRUSTRATION, P1-ORIENTED-QUOTIENT-SIGNED-SOURCE and the incoming P1-SIGNED-QUOTIENT-HOLONOMY-RESPONSE without substituting any independent-Haar reference for the actual Wilson law.

## Subsequent preserved snapshot

The branch later advanced through ca02345c to67af884 while this merge was being prepared. [Late intake](LATE-CONCURRENT-INTAKE.md) records the signed-Gram remainder and ETD29 bounded-marker interfaces with their limited review scope. Their files, evidence and cycle counts remain separate.
