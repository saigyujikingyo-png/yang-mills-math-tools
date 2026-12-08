# Publication corrections: cycle deduplication and replay output contract

Date: 2026-12-08. Only the assigned original working packet was edited. The
parent's staged repository directory was read but not modified by this task.

## 1. QT3 is inherited from ETD28B, with zero new cycle count

Read from exact commit `34ba90ce7261dc8df2830ec680eb6e3ddeb9eb6d` through the
GitHub read connector: the main entry, package README, event ledger, and complete
`STAR-GRAM-REPAIR.md`. Its SG3 contains:

| QT3 content | Already proved in ETD28B |
|---|---|
| Oriented quaternion four-word identity | SG3.1, with exactly the same determinant sign |
| Equal Gram and opposite Wilson traces | SG3.2, the identical `(1,i,j,k)` and conjugated tuple |
| Endpoint action lies in SO(4), conjugation reflection in O(4) minus SO(4) | SG3 "A four-path Wilson witness" |
| Rank four requires orientation, rank below four admits complement reflection repair | SG3 "Minimal real quotient repair" |
| Finite verification of these statements | 240 exact rational quadruples and exact basis witness already recorded |

QT3 remains useful as an inherited transport guard and reproduction check, but
its first classification as a new cycle was incorrect. The corrected local new
cycle count is **four: QT1, QT2, QT4, QT5**. The global-center covering degree is
direct bookkeeping, not a replacement research cycle. The optional finite-beta
positive-density corollary of QT4 is part of the same density obstruction,
not a separate cycle. No genuinely separate completed return has been found to
replace QT3. No quota is filled by splitting existing arguments.

## 2. The integration failure was a stdout framing error

The staged `run_checks.py` attempts `json.loads(process.stdout)` on the whole
stdout. The old quotient checker emitted five progress lines first:

```
check_qt1: PASS
check_qt2: PASS
check_qt3: PASS
check_qt4: PASS
check_qt5: PASS
```

followed by a complete JSON report with `"status": "PASS"`. Therefore whole-
stdout parsing raised `JSONDecodeError: Expecting value: line 1 column 1
(char 0)`. The runner set `parsed=None` and assigned `reported_status=FAILED`
despite `returncode=0`. This was **not** a mismatch between `all_passed` and
`status`, and it was not a numerical assertion failure. The JSON suffix was
parsed separately during diagnosis and exactly equaled the staged result file.

The original working `checks.py` now emits only its single final JSON object.
No mathematical assertion or tolerance was changed. Its report also explicitly
marks `local_new_cycles=4` and `inherited_reproduction_sections=["QT3"]`.
The original logs/results are preserved under `initial-*`; complete post-fix
stdout now parses directly and equals `results.json`. The initial interrupted
post-fix tool return and the final observed replay are distinguished in the
event ledger. The parent can synchronize the corrected source and repeat its
existing integration runner without loosening that runner's JSON contract.

## 3. QT2 shares its collective proposal with concurrent WG5

Read the new ETD30-WORD-FIBER main entry at `907ed433` section 4.1, then
`GEOMETRY-CONTINUATION.md` C5, equations C17–C19. Its map left-multiplies all
2-seam variables by i and all 3-seam variables by j, while keeping its private
0-seam variables unchanged. The basic collective twist-eater proposal is the
same as QT2 on coherent exterior with identity common frame. It already proves
the coherent raw worst price `2 beta F_4`, supplies the zero-price flat control,
and gives a generic retained-exterior incident-face bound.

This overlap is credited explicitly in README, the integration review, source
record and event ledger. QT2's retained contribution is the concrete
retained-tree/common-frame gauge-covariant augmented involution at arbitrary
exterior, exact transverse-tensor/corner action compression, and actual
source-compatible signed rejection identity. It does not establish a better
worst-case price or an actual acceptance lower bound. The shared collective
idea is not separately claimed new, and this comparison adds no cycle.
