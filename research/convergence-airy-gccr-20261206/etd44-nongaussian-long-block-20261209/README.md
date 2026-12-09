# ETD44 — Non-Gaussian actual vacuum and long-block return compression

Date: 2026-12-09. Gate: **P1-ACTUAL-THERMAL-BOUNDARY-DRESSED-GLUING**.
Read [the full Chinese report](REPORT.md), [open inputs](OPEN-INPUTS.md),
[event ledger](EVENT-LEDGER.json), [source scope](SOURCES.md),
[parallel integration](CONCURRENT-INTEGRATION.md), and [cold replay](REPLAY.json).

Four source-return chains were executed; the packet retains three new returns:
WA1, CG1 and LC1. GC1 overlaps late ETD43-PBSD BP43-1 and its new-event credit is
withdrawn while its independently computed A-coordinate input is preserved. It
does not complete the inherited 20-event quota: 3 retained, shortfall 17. Direct corollaries,
controls, numerical cases, source refreshes, reviews, replays and incoming work
add no events. All mathematical proofs remain PROVED-DRAFT. Physical mass gap OPEN.

| Stream | Proof and checks | Actual scope |
|---|---|---|
| WA1 | [closed cubes](window_audit/CLOSED-CUBE-LOCALIZATION.md), [audit](window_audit/AUDIT.md), [kinetic transport](window_audit/KINETIC-TRANSPORT.md) | Complete original low-window curvature on all even spatial tori of periods at least four, under the displayed unpinned untwisted Wilson contract |
| GC1 (overlap, credit 0) | [weighted kernel and vacuum expansion](growing_cold_bounds/REPORT.md), [code](growing_cold_bounds/check_gc.py) | Actual continuous four-link cell, exact connected cactus growth, SU(2)/U(1) controls |
| CG1 | [arbitrary covariance obstruction](root/CG1-CORRELATED-GAUSSIAN-OBSTRUCTION.md), [positive repair](root/REPAIR-AND-CONTROLS.md), [code](root/check_cg.py) | Exact global Haar representation, all centered Gaussian covariances, actual uniformly gapped connected cactus |
| LC1 | [long-block theorem](long_block_compression/LC1-ACTUAL-LONG-BLOCK-RETURN-COMPRESSION.md), [memory countercontrol](long_block_compression/LC1-CONTROL-FIXED-MEMORY-FAILURE.md) | Full actual normalized positive Wilson operator; short true moments and all sectors; spatial integration and precision still charged |

Five principal programs plus the separately recorded incoming-geometric adapter
are replayed from frozen bytes as listed in REPLAY.json. The scripts require Python,
NumPy, SciPy, SymPy and threadpoolctl; the producing versions are recorded in their
outputs. No internet access is needed to run the algebra/numerical programs.

The child packets preserve their original ETD43 work labels and source manifests.
Public ETD43 was occupied during this work by the parallel conditional-variance
proof at 66aee058; this packet is ETD44. Do not relabel prior commits or their quotas.
The source copies under child incoming/references directories are pinned reading
inputs, not new results. There is no Lean proof, external-model audit, full 4D Gibbs
sample or target 4D spectrum in this packet.

Latest preserved publication baseline: `f6254eb43d5822c4df12efa8440e7f49f1d15de7` (ETD43-JS). Use full ID ETD44-NONGAUSSIAN-VACUUM-LONG-BLOCK to distinguish the separately linked tunnel companion. See CONCURRENT-INTEGRATION.md for exact intake scope; incoming events and execution are not pooled.

Final proof intake: TCJS `616bbf400df6f59fccba7cfd1f06e285e5be27b6`; its newly imported phase/tunnel companion files and histories are preserved. Their code was not run in this packet. Actual publication parent is recorded by Git and the receipt.
