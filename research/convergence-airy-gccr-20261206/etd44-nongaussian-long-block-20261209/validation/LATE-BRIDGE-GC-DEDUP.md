# Late BP43 intake: strict de-duplication against GC1 and CG1

Date: 2026-12-09. Reviewer: growing_cold_bounds agent, same model and current collaborative session. **Proof-text intake only; no incoming code was executed. This read receives zero research-event credit.**

## 1. Exact source and reading scope

Read the complete newly arrived document:

[BP43 — finite-order cold vacua have a paid joint beta/volume failure](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/8cc63fe8f74c416ea820a79a4489cdd03b5d3a5b/research/convergence-airy-gccr-20261206/etd43-signed-boundary-preparation-20261209/boundary_prepare/REPORT.md).

- Proof commit: 8cc63fe8f74c416ea820a79a4489cdd03b5d3a5b.
- Fetched file blob: 4dca920b261725b8c4a72cd7f634d5bbf8508dc7.
- The incoming document states baseline 09b434494a4fb1aa8c26fca410f9e54113dd3ead.
- Navigation commit e008ecb38153443593d16f9566e94eccdf619335 was supplied by the parent; this review did not independently fetch that navigation commit.
- Only boundary_prepare/REPORT.md was newly fetched for this task. Other incoming workstreams and their code were not inspected here.

The incoming label remains PROVED-DRAFT. Its exact polynomial checks and numerical results are author-reported in the text; they are not promoted to replayed or independently certified evidence by this intake.

## 2. Decision

**Withdraw GC1's additional event credit in the final integrated root ledger. Preserve its frozen proof, code, output and child ledger unchanged as an independently recomputed configuration-space input.**

BP43-1 already contains the same outer obstacle and return: actual finite-\(\beta\) non-Gaussian vacuum error, a weighted full-representation remainder, a quartic component that a width adjustment cannot remove, and its exact simultaneous amplification on the original connected Wilson cactus. Different \(A/G\) representations, different coefficients, and optimizing the Gaussian width more globally do not by themselves define another independent outer ETD cycle.

**CG1 remains a distinct return.** BP43 does not prove an obstruction uniform over arbitrary centered Gaussian covariances with global cross-cell correlations. CG1's candidate-adapted Wick witness, covariance-independent small-ball branch and supremum over every covariance matrix are absent from the incoming document.

This is a conservative integration decision about duplicate credit, not a finding that the frozen GC proof is mathematically false.

## 3. Explicit overlap map

| Issue | Incoming BP43 | Frozen GC1 / root CG1 | Integration decision |
|---|---|---|---|
| Fixed-graph convergence leaves the joint \(\beta\)/volume budget unpaid | §1 explicitly opens this obstacle from BCV, CBDV and IR5. | GC1 opens the same gap from SK, CBDV and IR. | Same outer trigger. |
| Actual continuous operator, full representation tail | §§2–3 give the exact \(G\) character matrix, a weighted all-order integer-Fourier remainder and same-grid Hilbert–Schmidt control. | GC1 gives a first-order \(A\) configuration kernel with weighted \(O(\beta^{-2})\) remainder, exact Haar scaling and periodic-image control. | Independently executed representation-specific proofs; no additional event merely for changing representation. |
| Non-Gaussian first correction | §4 computes the quartic correction to the true \(G\) vacuum. | GC1 computes the quartic correction to the true \(A\) vacuum. | Substantial overlap in mechanism. Retain both actual coefficients with their correct representation. |
| Retuning a Gaussian width does not remove the quartic channel | §4.6 gives positive first-order width-retuned loss. | GC1 optimizes over all positive widths and identifies the residual degree-five Hermite component. | A refinement inside the same return, not another outer cycle. |
| Positive local loss becomes a joint growing-geometry obstruction | §6 retains the actual bridge/Gauss channel and proves \(M/\beta^{2k+2}\) loss. | GC1 retains the same channel and proves \(M/\beta^2\) loss. | Direct overlap; BP43 proves more correction orders for its specified family. |
| Actual complete graph can remain gapped while the trial fails | §6 proves a uniform raw/physical contraction and failed deflation. | GC1 and CG1 use the same inherited complete rooted gap and exact bridge contraction. | Shared control, no extra credit. |
| First-order polynomial repair gives an \(M/\beta^4\) sufficient budget | §§4–6 construct a charge-polynomial correction and compute its next loss. | GC1 §8 gives a positive configuration-space polynomial correction and a sufficient budget. | Keep both constructions; neither is a separate event. |
| Arbitrary fixed correction order fails on \(\beta=\kappa\log M\) | §5 proves a nonzero leading coefficient at every fixed order; §6 tensorizes the specified trial family. | GC1 expressly did not prove an all-orders obstruction. | Preserve and attribute this stronger incoming result. Do not retroactively claim it was proved by GC1. |
| Compact U(1) control | §7 computes an actual U(1) correction and the same fixed-order obstruction. | GC1 computes its configuration-space counterpart. | Shared adversarial control, zero separate credit. |
| Arbitrary globally correlated Gaussian covariance | Not proved. The family is a specified heat/charge-polynomial preparation and first-order width retuning. | CG1 permits every positive \(3M\times3M\) covariance and quadratic phase, in a specified exact global Haar coordinate. | Distinct root event remains. |
| Positive configuration fourth cumulant and global Haar completion | No such \(A\)-coordinate cumulant or global coordinate witness is stated. | GC1 supplies the actual \(A\)-state coefficient and tail; CG1 uses them for the candidate-adapted witness. | Preserve as independently computed inputs to CG1, without a second overlapping outer-event credit. |

## 4. The coefficients are different because the states and variables are different

BP43 uses the kinetic-Gram operator

\[
G_\beta=K_\beta^2M_\beta^2K_\beta^2
\]

and the thermal character-grid coordinate \(x=(n+1)/\sqrt\beta\). Its cold radial width is \(s=2\sqrt2\), its quartic correction coefficient is

\[
[x^4]h_{1,G}=\frac{7\sqrt2}{96},
\]

and its first-order heat-width-retuned fidelity coefficient is
\[
C_{\mathrm{width},G}=\frac{245}{196608}.
\]

GC1 uses

\[
A_\beta=M_\beta K_\beta^4M_\beta
\]

and the exact configuration Haar coordinate \(x=\sqrt\beta\,\theta\). Its cold width is \(\omega=1/\sqrt2\), its quartic correction coefficient is

\[
[x^4]h_{1,A}=\frac{23\sqrt2}{1536},
\]

and its optimized Gaussian fidelity coefficient is
\[
C_{\mathrm{width},A}=\frac{2645}{196608}.
\]

These are not inconsistent values for the same state. The actual normalized Perron vectors obey

\[
\Omega_G=\lambda_\beta^{-1/2}K_\beta^2M_\beta\Omega_A,
\qquad
\Omega_A=\lambda_\beta^{-1/2}M_\beta K_\beta^2\Omega_G.
\]

This intertwining is not a finite-\(\beta\) identity between the two Gaussian trial families. No \(G\)-space coefficient may simply be substituted for the \(A\)-space cumulant used in CG1.

The first relative eigenvalue coefficient does coincide in both calculations:

\[
\ell_1=\frac{153}{64}-\frac{3\sqrt2}{8}.
\]

That equality is a useful consistency check of the actual common nonzero spectrum, not an extra research event.

In particular, the incoming report does **not** already contain the configuration-space positive invariant

\[
E_A|X|^4-\frac53(E_A|X|^2)^2
=\frac{115\sqrt2}{128\beta}+O(\beta^{-2})
\]

in the exact global Haar coordinate. GC1's separate derivation of that input remains necessary for the currently written CG1 proof.

## 5. The precise new scope retained for CG1

BP43 proves failure of its explicitly recursively constructed finite-order family. Even the all-fixed-orders theorem is not an impossibility theorem for all preparation algorithms or all non-Gaussian ansätze. Its width-retuning paragraph expressly restricts that claim to first-order tuning.

CG1 instead takes the actual configuration-vacuum probability law on the original connected graph and compares it to every centered Gaussian \(N(0,\Sigma)\), including all cross-cell covariance blocks and arbitrarily large or small covariance eigenvalues. Its additional mechanisms are:

1. A candidate-dependent radial quartic whose actual expectation is the positive cumulant plus a nonnegative variance-mismatch term.
2. A complete covariance variance bound without assuming independent Gaussian cells.
3. A separate one-dimensional small-ball estimate when \(\|\Sigma\|\) is large.
4. A resulting supremum bound \(F\le C(\beta^2/M)^{1/7}\), in the specifically defined exact global Haar coordinate.

Those mechanisms are absent from the incoming BP43 report and are not obtained by its product formula alone. They support retaining CG1's independent root event.

The restrictions of CG1 remain unchanged: centered Gaussian position laws; arbitrary quadratic phase; specified exact Haar coordinate; and the original cactus control rather than the filled three-dimensional box. Gauss-projecting a general noninvariant Gaussian can create a non-Gaussian state and is not silently covered.

## 6. Accounting and publication instructions

- Keep the frozen growing_cold_bounds child packet and its original one-event ledger as historical records of work executed before this late intake.
- In the final root integration ledger, record GC1 as an independently recomputed input with **new credit withdrawn to zero because of BP43-1 overlap**.
- Retain the exact \(A\)-space coefficients, weighted moment estimates, global Haar tail and positive polynomial repair for reproducibility and for the CG1 dependency chain.
- Attribute the incoming all-fixed-order charge-preparation statement to BP43-1; do not merge its numerical claims into local replay counts.
- Retain CG1 as its own event after the root's review and verification gates.
- Count this source read, de-duplication report, coefficient comparison and integration decision as zero.
- No frozen child proof, code, output, manifest or ledger was modified during this intake.

No incoming code replay, interval audit, external-model review, Lean execution or target four-dimensional calculation was performed in this task.
