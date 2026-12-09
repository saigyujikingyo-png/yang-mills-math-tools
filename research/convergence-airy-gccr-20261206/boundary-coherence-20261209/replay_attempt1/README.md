# First wrapper attempt: result-label mismatch, not a failed mathematical check

The five frozen source programs executed in isolated directories. The wrapper
had checked every process exit code and empty stderr, but then rejected SV's
descriptive status string `PASS if all assertions return; PROVED-DRAFT math,
numerical diagnostics only` because it required the literal string `PASS`.
The four other result comparisons had completed. The raw wrapper traceback
and their generated logs/results are retained here. This attempt is not
reported as a successful aggregate replay.

The wrapper was repaired to require exact equality with the frozen result's
status string AND its `PASS` prefix. No scientific program, acceptance
inequality, expected data or numerical tolerance was changed. A new complete
isolated replay verifies the repaired orchestration; its record is the parent
REPLAY.json. Neither attempt contributes any research event.
