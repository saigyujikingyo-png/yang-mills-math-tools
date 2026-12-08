# CD source and provenance ledger

All retrievals were made in the active 2026-12-08 research turn.
The three-laboratory methodology refresh is supplied by the root packet
and has zero event credit here. No public source theorem is treated as
an actual Wilson physical-gap estimate.

| ID | Primary source and exact reading scope | Mechanism used | Limit |
| --- | --- | --- | --- |
| LH | Moslehian–Najafi, *An extension of the Löwner–Heinz inequality*, [arXiv:1207.2864v1](https://arxiv.org/pdf/1207.2864), Introduction equations (1.2)–(1.3) and inverse-order step around Lemma 2.1 | Positive fractional operator powers preserve order; CD1 reproduces the needed integral proof | Their stronger strict-order theorem is not needed; the actual signed row kernel is our construction |
| BB | Baudoin–Bonnefont, [arXiv:0802.3320v2](https://arxiv.org/pdf/0802.3320), Section 3.2 equation (3.2), Lemma 3.3 and its Haar-normalization proof | Complete S3/Riemannian SU(2) character expansion and trace weight | The paper's subelliptic operator is not the Wilson transfer; only the explicitly identified Riemannian series is used as a normalization check |
| D32 | [DLMF 10.32.2](https://dlmf.nist.gov/10.32.E2), integral representation read | Exact F0 Haar integral and cap normalization | Our cap inequality is proved directly |
| D40 | [DLMF 10.40.1](https://dlmf.nist.gov/10.40.E1), fixed-order asymptotic scope read | Fixed-order check of the rotor scale | Never used as a uniform infinite-spin bound |
| LW | Lüscher–Weisz, [hep-lat/0108014v1](https://arxiv.org/pdf/hep-lat/0108014), Section 3.2 and Section 3.3 equations (3.6)–(3.9) | Full affected action, actual normalized sublattice law, nested conditional integration | Their SU(3) numerical confinement discussion is not an input |
| SC | Chatterjee, [arXiv:1602.01222v6](https://arxiv.org/pdf/1602.01222), Section 9 Propositions 9.1–9.2, Lemma 9.3 and Corollary 9.4 with proofs | Gauge covariance, rooted tree integration, Haar preservation | We prove the weighted forest independence extension directly; no U(N) asymptotic theorem is imported |
| KS | Splittorff, [hep-lat/0305013v1](https://arxiv.org/pdf/hep-lat/0305013), Introduction/positive-measure scope and local orbit discussion | Preserve positive measure when passing pointwise estimates to expectations; distinguish finite orbit averaging from a spontaneous-limit claim | No sign-problem or infinite-volume result is used as a theorem |

## Exact repository inputs read

- Base AGENTS.md, actual state outline and both incoming top-level reports.
- APO20 phase_geometry/REPORT.md, especially PG1 full 5w+6-face
  geometry, PG3–PG4 exact B/D/J formula and all-spin Riccati bound.
  Read at base afbccabc; proof/data provenance is
  [258468b8](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/258468b8b26108fbc62546e775164deda46e52c3/research/convergence-airy-gccr-20261206/actual-phase-occupation-twenty-20261208/phase_geometry/REPORT.md).
- ETD31B row_reserve/README.md, RR1 spectral-Jensen/absolute C^k
  mechanism and its stated limitations. This is credited and not
  recounted; CD1 composes B with signs before taking the absolute value
  and proves an actual multiplication-order root bound.
- ETD33 fisher_completion/REPORT.md and
  wilson_high_modes/REPORT.md, actual Hilbert-space/source contract
  and full-source completion. These remain available conditional
  adapters, not new CD events.
- ETD30B R1
  [periodic-tree energy proof](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/225e6dd21bf81c0ffccbd47c58b6a7dac0b55e47/research/convergence-airy-gccr-20261206/etd30-signed-transport-20261208/root/R1-PERIODIC-TREE-ENERGY.md),
  entire file read, including original source-free isotropic prior,
  orientation-safe denominator V, actual translation/cohomology
  argument and explicit constants. CD4's mean energy is inherited.

## Discovery versus proof

SciSpace was queried for SU(2) heat-kernel/Plancherel primary work. Its
Baudoin–Bonnefont result was followed to the actual arXiv text. The other
returned survey/dissertation/book/2026-compendium records were not used
as proof. Creutz's 1980 paper and Elitzur's 1975 paper were discovered as
metadata; neither full proof was imported from metadata. Splittorff's
primary article and Chatterjee's tree proofs were actually opened.
No literature table is required for this internal research subtask.

Useful web references for the root's own reopen if cited in chat:
LH turn974993202view0; D32 turn401336436view0;
D40 turn401336436view1; BB turn294233526view1;
LW turn113120412view0; SC turn294233526view0;
KS turn777814679view3.

## Novelty and exclusions

CD1's first valid, weaker D^k J_k derivation and the later stronger
signed-Schur-root proof are ONE return. Exploratory failed searches
for a counterexample to the stronger J_k row bound led to its proof;
they add no events. CD2's exact rotor spectrum is inherited, but its
complete bridge collision/Parseval certificate is the new return.
CD3 is a full original conditional obstruction; CD4 solves the distinct
ordinary-outer-law admission obstacle; CD5 resolves the resulting
conditioning/gauge-erasure interpretation with the original class
scalar still present. Root decides final deduplication and counts.

