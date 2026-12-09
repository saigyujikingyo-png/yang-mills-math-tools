# ETD43-PBSD packet consistency review

**Final result: PASS for the file-consistency scope below. No unresolved file error was found after the two recorded metadata/formatting corrections.**

Reviewer: same-team agent `/root/boundary_prepare43`.
Snapshot checked: **2026-12-09 17:00:15 UTC**.
Event credit: **0**.

This review inspected the packet's counts, path records, Markdown file links, JSON syntax, frozen artifact hashes, replay receipts and subpacket manifests. It did not execute any mathematical program, repeat a numerical test, re-prove the seven results, or read additional inherited mathematical files. Source-reading statements below are checked as provenance records and paths, not promoted to new primary-proof audits by this consistency review.

## 1. Event arithmetic and per-event paths

The root `EVENT-LEDGER.json` contains exactly seven event rows. Their `new_count` values sum to seven. The chain allocation is PK=1, BP=1, SL=3, PC=2, agreeing with the subpacket ledgers. The recorded request, retained total and shortfall satisfy \(20=7+13\). The late separately authored PCVC contribution is explicitly allocated zero additional events in this packet.

Each listed proof, trigger record and source-reading record below exists. The root's canonical `proof` paths and lane-ledger paths resolve. The BP auxiliary `files` and SL auxiliary `card` paths were also checked after prefix correction.

| Event | Proof path | Trigger record | Source-reading record |
|---|---|---|---|
| PK43-1 | `root/PK43-1-POSITIVE-FRACTIONAL-WILSON-BRIDGE.md` | `root/TRIGGERS.md` | `root/SOURCES.json` |
| BP43-1 | `boundary_prepare/REPORT.md` | `boundary_prepare/TRIGGERS.md` | `boundary_prepare/SOURCES.md` |
| SL1 | `signed_loss/SL1-COMPLETE-WINDOW-VARIANCE.md` | `signed_loss/TRIGGERS.md`, SL1 | `signed_loss/SOURCES.md`, SL1 |
| SL2 | `signed_loss/SL2-GOOD-RELATIVE-FRAME-SOFT-SOURCE.md` | `signed_loss/TRIGGERS.md`, SL2 | `signed_loss/SOURCES.md`, SL2 |
| SL3 | `signed_loss/SL3-ALL-FACE-FRAME-CONCENTRATION.md` | `signed_loss/TRIGGERS.md`, SL3 | `signed_loss/SOURCES.md`, SL3 |
| PC1-MAGNETIC-HOLE-SECTOR | `physical_certificate/REPORT.md` | `physical_certificate/OBSTACLES.md`, PC1 | `physical_certificate/ACTUAL-PROOFREAD.md`, PC1 |
| PC2-COMPLETE-WINDING-WINDOW | `physical_certificate/PC2-COMPLETE-WINDING-WINDOW.md` | `physical_certificate/OBSTACLES.md`, PC2 | `physical_certificate/ACTUAL-PROOFREAD.md`, PC2 |

The subpacket rows comprise one BP event, three SL events and two PC events, all present under the same IDs in the root ledger. The PC2 canonical timestamp is consistently 16:35:17 UTC in its current obstacle, proof footer, event ledger and provenance record.

## 2. JSON and local file links

All **21 JSON files** present in the packet parsed successfully, including the root/lane ledgers, source/intake records, four author results, four published replay-result copies, replay receipts and figure data.

The Chinese main report `../ETD43-POSITIVE-BRIDGE-SIGNED-DYNAMICS.md` exists. All **13 local file links** in that report resolve. Across the packet Markdown files plus that main report, all **74 local file-link occurrences**, excluding literal code spans/blocks and external URLs, resolve after the correction described below.

This is a local file-link check. It does not certify external websites, historical Git objects, or the mathematical content of linked inherited papers.

The late `validation/LATE-PCVC-INTAKE-REVIEW.md` exists in the final checked snapshot. Its content is not independently reviewed by this consistency check.

## 3. Four frozen programs and results versus replay receipts

The current program hash equals all three root replay fields `source_sha256_before`, `copied_sha256`, and `source_sha256_after` for each program. The current author-result hash equals both root replay result-hash fields. The corresponding result copies in `replay/` are byte-identical.

The fresh execution directories recorded in root `REPLAY.json` still existed at inspection. Their actual copied programs and result files were independently hashed and matched those same receipts. All four published stderr files contain zero bytes. Each recorded exit code is zero and each recorded pass flag is true. These are checks of preserved execution evidence, not new executions.

| Program | Current program SHA256 | Current result SHA256 |
|---|---|---|
| `root/check_positive_bridge.py` | `d0c8b19377d8425402980668eb11f5286023b404e4d57b1b56848685c2f3dd4e` | `74a8b27da667a6f2c6ecc732c02c95ba850f9b22db74741ac56f5a2f3143a293` |
| `boundary_prepare/checks.py` | `f0d7fb7821e036485bdc140d36eb4854e00c851617a7d78cb3fbb214dbeed3a8` | `afa1b6369ed574042c93eee2e8f852de4492c929982e223b8bb0107820514528` |
| `signed_loss/check_signed_loss.py` | `6b19e19e91a0c21325ed239ce3026bacddd53933d6f4ae208636347798f0e41c` | `71840895601b601f17d7c2f8c221fad95882f5fd4624560772c68533d2e1a9ed` |
| `physical_certificate/checks.py` | `921ee2f7d7fe049e18b7955b7bc77f7a1d00b0ceaf02562024374408bcdb1cca` | `bcfcff2880f425135c0f97ddd1b7974ccfee3f2cba26f8db2b323e12ef226694` |

The additional author receipts `boundary_prepare/REPLAY.json`, `signed_loss/AUTHOR-RUN.json`, and `physical_certificate/REPLAY.json` also match their current program and result hashes.

## 4. Subpacket manifests

All **45 listed file hashes** in the three existing subpacket manifests match:

| Manifest | Entries | Hash failures | Unlisted non-manifest files |
|---|---:|---:|---:|
| `boundary_prepare/SHA256SUMS` | 15 | 0 | 0 |
| `signed_loss/SHA256SUMS` | 16 | 0 | 0 |
| `physical_certificate/HASHES.sha256` | 14 | 0 | 0 |

Every listed target is a real file. Each manifest's own bytes were stable across its final verification pass. The reviewer did not edit any frozen subpacket.

Final checked manifest hashes:

- BP: `f7c6b703484bc1d8a6e0fa957ac7373fe3ca2d092965a1cbc72fa7297a0f65d6`.
- SL: `68b33533ae97da4dd4c15a21864f5a49a14896a5490971c5176d22ad6e48aa90`.
- PC: `e6a66bb5703d58115d1723e4bc61cb8de31a0e9e7fd0274fecdb09752b0bb423`.

The root master `SHA256SUMS` had not yet been generated and is intentionally outside this review's pass claim. Its later construction must include the final root/report/validation bytes and the agreed publication exclusions.

## 5. Actual issues found and resolved

Two file-level issues were reported to the root and corrected by their responsible authors:

1. The root event ledger initially carried BP `files` and SL `card` values copied from the lane ledgers without their lane prefix. The root added `boundary_prepare/` or `signed_loss/`; all six auxiliary paths now resolve from the packet root. The canonical proof paths were already correct.
2. The PC2 prose initially contained the spectral projector expression `1_[rho,1](L_N)` outside a code or math span, so Markdown interpreted it as a link to nonexistent file `L_N`. The PC author enclosed the expression in an inline code span, recorded the formatting correction and refreshed `HASHES.sha256`. The final PC2 hash is `7553fde7e4115cd05cc142792e6a648af7a701f87d76b5a50a83e587e00bc048`. The program and result hashes did not change.

These are metadata and rendering corrections. They add no event, change no mathematical assertion, and required no mathematical rerun.

For snapshot identification, the final checked root event-ledger hash was `653b59422826cac4d1afebbc11a129ebf3d76ed54585349aae05ca809c859523`; the Chinese main-report hash was `85fca817bbb8866085cd60a2d104140878f98d439effba91fb4169103241f1e8`. Later authorized editorial or publication changes should be governed by the final master manifest rather than retroactively attributed to this snapshot.

**No unresolved error remains within the checked file-consistency scope.** Mathematical status, inherited assumptions, external review, Lean, target four-dimensional Gibbs sampling and continuum mass-gap status are unchanged by this review.
