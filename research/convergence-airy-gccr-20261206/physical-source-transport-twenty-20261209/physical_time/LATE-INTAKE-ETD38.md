# Final late intake: T4 and T5 withdrawn as concurrent duplicates

2026-12-09. This bounded audit adds **zero events** and supersedes
the earlier five-candidate decision in `LATE-INTAKE.md`, which was
correctly limited to the then-available ETD36-LER/ETD37 files.

## Read snapshot

Read with `git show origin/research/convergence-airy-gccr-20261206:path`
at remote head `da43e85e6c456b289f5b06a260bd3ed579876578`:

| Incoming file | Git blob | Scope |
|---|---|---|
| `ETD38-PHYSICAL-COMPRESSION-SIGNED-TRANSPORT.md` | `50d86a00057eda9a7c0518766704887247013ad1` | Full entry |
| `etd37-physical-compression-20261209/README.md` | `e4ba3196965fdf6a0fda2aa3abd41d9d54a0419c` | Entire file |
| `spatial_compression/SC5-FULL-WILSON-MAGNETIC-CONTROL.md` in that packet | `af0d5ca062446dd9982773d6951a36a59810c38f` | Entire proof; separately reread after initial display truncation |
| `spatial_compression/SC6-CROSSED-THETA-CUTOFF-OBSTRUCTION.md` in that packet | `b8aa68e99b471662420522287ec7f93a55ea4945` | Entire proof |

The root is separately auditing the incoming source-dynamics chain.
This file does not claim that its underlying source papers or code
were independently reread or rerun in this bounded review.

## Strict event decision

| Our return | Decision | Reason |
|---|---|---|
| T1: all-spin kinetic logarithmic envelope | **Retain 1 candidate** | The read incoming files do not supply the explicit Bessel-ratio logarithmic envelope against the round-S3 Casimir or its complete high-order generator obstruction. |
| T2: dimension-free complete kinetic-power norm comparison | **Retain 1 candidate** | They do not prove the uniform-in-link-count norm comparison of original compact-group kinetic powers with `exp[-N D/(2 beta)]`, including all joint labels. |
| T3: full magnetic anisotropic temporal comparison | **Retain 1 candidate** | They do not prove the quantitative whole-run insertion and commutator comparison with `kappa D+V` at the actual anisotropic couplings, followed by its true Perron normalization. |
| T4: isotropic square all-spin HS limit | **Withdraw, credit 0** | SC5 section2 equations(5.2)--(5.8) proves the same unitary Haar-chart limit of `m_beta K_beta^L m_beta` for every fixed L, including L=4. Section3 gives its full angular/radial spectrum. Restricting to ell=0 gives T4 and its exact ratio `17-12 sqrt2`. The two-loop presentation does not make this underlying single-loop theorem different. |
| T5: adjacent-square all-spin HS limit | **Withdraw, credit 0** | SC6 section5 derives the same common-rotor kernel limit, covariance `[[4,1],[1,4]] tensor I_3`, complete HS domination, SO(3) singlet spectrum and ratio `(23-5 sqrt21)/2`. The original graph and normalization agree. This is an actual theorem duplicate. |

The retained stream count is therefore **3**, from five completed
historical returns. T4/T5's derivations, exact algebra and numerical
diagnostics are preserved as independently constructed same-team
cross-checks, not new counted returns. Differences in proof exposition,
intermediate heat-kernel bounds, matrix implementation or numerical
cutoffs do not rescue their event credit.

No extra cycle or replacement theorem is created to restore the
original quota. `EVENT-LEDGER.json`, the entry and theorem headers
record the two withdrawals. This does not invalidate their mathematics
or claim an outside independent review. It changes novelty accounting
after the new shared evidence arrived.

The original physical gap remains open. T1--T3 still provide a kinetic
clock and a fixed-spatial-lattice anisotropic comparison; none pays
the required volume-uniform isotropic physical-time contraction.
