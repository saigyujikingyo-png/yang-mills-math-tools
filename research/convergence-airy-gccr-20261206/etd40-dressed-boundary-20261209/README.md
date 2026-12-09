# ETD40 — coherent boundary, actual dressed vacuum and preparation depth

2026-12-09. Full identifier: **ETD40-COHERENT-BOUNDARY-DRESSED-VACUUM**.
This additive packet continues **P1-ACTUAL-THERMAL-BOUNDARY-DRESSED-GLUING**.
The complete four-dimensional physical continuum mass gap is **OPEN**.

[完整中文报告](../ETD40-COHERENT-BOUNDARY-DRESSED-VACUUM.md) · [最终账本](EVENT-LEDGER.json) · [并发去重](CONCURRENT-INTEGRATION.md) · [未支付输入](OPEN-INPUTS.md) · [原文范围](SOURCES.md) · [审读](REVIEW.md) · [重放](REPLAY.json) · [SHA256](SHA256SUMS)

**Final count: 11 executed obstacle/source/return processes, 8 retained new
returns, shortfall 12 against the inherited 20-event quota.** Late incoming
ETD40-BDR overlaps BA2 and DV1; later ETD41-BCV overlaps root R1. All three now count zero. Their frozen child
ledgers record pre-intake author counts; this root ledger and integration
record explicitly supersede those novelty counts. All proof and check files
are retained. No audit, replay, source refresh or corollary fills the shortfall.

## Proof map

| ID | Actual return | Final event count |
|---|---|---:|
| [R1](R1-ACTUAL-SAME-MARGINAL-PHASE-OBSTRUCTION.md) | Original Wilson states with exactly equal two regional density matrices and vanishing true physical-time Rayleigh under the inherited full-window input; center-phase core overlaps BCV-IR1/IR2. | 0 |
| [R2](R2-LOW-CURVATURE-ORTHOGONAL-GLUING.md) | Actual vacuum charge polygon yields an exactly orthogonal physical state, equal full regional states and all original spatial face deficits O(1/beta). No physical low-energy admission claimed. | 1 |
| [BA1](boundary_audit/BA1-JOINT-ORBIT-CAPACITY.md) | Integrable inverse-deficit uncertainty sharpens the one-switch exponent and gives joint orbit capacity; distinct from BDR's two-plane forest/rank result. | 1 |
| [BA2](boundary_audit/BA2-ACTUAL-BOUNDARY-ENTANGLEMENT.md) | Explicit actual boundary representation entropy/Schmidt budget; primary mechanism overlaps BDR-R1 and is weaker than BDR-R2's growing two-plane exponent. | 0 |
| [BA3](boundary_audit/BA3-ACTUAL-CHARGE-COHERENCE.md) | Sharp full partial-charge magnetic blocks; actual amplitude/alignment loss, all-charge anti-concentration and sparse-charge Rayleigh obstruction. | 1 |
| [DV1](dressed_vacuum/DV1-ACTUAL-COUPLED-VACUUM.md) | Actual correlated shared-edge SU2 trial, A/G reserve, full deflation and simpler G1 control. Main correlated construction overlaps BDR-R3; refinements not split. | 0 |
| [DV2](dressed_vacuum/DV2-CONNECTED-WILSON-DRESSING-DEPTH.md) | Actual connected compact Wilson G^n1 preparation; subdiameter failure and uniform <0.13 cold-first deflation at diameter depth. Not a joint refinement theorem. | 1 |
| [IG1](infrared_gaussian/IG1-COHERENT-FULL-MODE-VACUUM.md) | All-mode noncommuting Gaussian covariance/Rayleigh cost and constructive spatial coherent-pair repair. | 1 |
| [IG2](infrared_gaussian/IG2-INTEGRATED-SLAB-DEPTH.md) | Exact local Gaussian slab integration, finite physical-depth reserve and sharp shrinking-depth cost. | 1 |
| [IG3](infrared_gaussian/IG3-LOCALITY-PRICE.md) | Separate fixed-range precision and centered fixed-depth Gaussian-unitary circuit failures in a massive field. | 1 |
| [IG4](infrared_gaussian/IG4-COMPLETE-MAXWELL-SECTORS.md) | Complete free compact Maxwell torons, all fluxes and photons; actual rotor preparation and volume limitations. | 1 |

## Main scope distinctions

- R1 and the full-window BA applications are conditional on ETD39/SD5's
  displayed original untwisted, unpinned geometry and actual occupation
  assumptions. Their local algebra does not establish those inherited inputs.
- R2 needs only the weaker actual vacuum deficit input, but deliberately does
  not identify small spatial curvature with finite physical energy.
- DV1/DV2 use full fixed-graph operator convergence, not just low-spin matrices.
  DV2 takes beta to infinity at each fixed L before growing L. The absent
  beta0(L) bound is the decisive limitation.
- IG results are exactly specified Gaussian/free-Maxwell controls. No paid
  comparison to the four-dimensional Wilson vacuum is asserted.
- Analytic status remains PROVED-DRAFT. Rational finite identities and
  floating diagnostics have their own explicit scope. No outside model,
  human peer review, Lean, four-dimensional Gibbs or target interval spectrum.

## Reproduce

```bash
python research/convergence-airy-gccr-20261206/etd40-dressed-boundary-20261209/run_frozen_checks.py
```

The runner copies all four author scripts byte-for-byte to fresh subdirectories,
runs them with recorded BLAS/thread settings, captures stdout/stderr, and compares
their JSON results. It does not rewrite authors' source or output files.
All four actual runs passed. Three author results are byte-identical; the dressed
result records elapsed seconds, excluded from the stated numeric comparison.
This is same-team reproducibility, not an external proof audit.

## Preserved concurrent work

Starting live checkpoint: e1a424c19cc205fcf4473c560eec08178b52f046.
BDR integration parent: d40e0478e61623c76158b1da538c68f610002103.
Final integration baseline: aa3c6a90c331fc85ab675ece0ff6a176d6e5e7ea.
ETD41-BCV proof: b240c08e5058f83be01b110d23629f8db59e35bf.
ETD40-PKR proof: 379d88ab860c9cfe90062f938a9e54e7a975316b.
ETD40-BDR proof: d40e0478e61623c76158b1da538c68f610002103.
Incoming fixed-graph full spectra, actual source/Ward inputs and all historical
event counts remain intact. The released certificate is not modified.
