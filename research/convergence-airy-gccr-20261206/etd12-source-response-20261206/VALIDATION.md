# Validation and preservation record

All commands below were executed in the shared repository during this round. Checks are scoped; no source-paper proof package or continuum Yang–Mills theorem was certified by these runs.

## New finite checkers

Root ran:

```sh
OPENBLAS_NUM_THREADS=1 python research/convergence-airy-gccr-20261206/etd12-source-response-20261206/replay_checks.py
```

The driver copies each checker to a separate temporary directory, executes it, reads its generated JSON (or stdout for TC1) and compares the full parsed object with the archived result. All four passed exactly; [REPLAY.json](REPLAY.json) stores code hashes and equality results.

| Checker | Exact scope | Diagnostic scope |
| --- | --- | --- |
| `chiral_repair_checks.py` | Finite-center Fourier cone; moving-selector rational mass ratios 27/729; 65,536 GF2 repair cases; finite Gibbs rational moment payments | The actual SU(2) Haar-cap geometry/source statement is proved analytically, not inferred from surrogate cases |
| `pm_checks.py` | Common-function ratio 10/9; conditional centering identities and UV geometric-series constants | Six dependent 256-leaf moment calculations and 35 Haar/Bessel tests at 60 digits; not interval certificates |
| `sweep_checks.py` | Bessel coefficient intervals, positive character polynomial, rational Poisson-tail budgets and their finite cutoff acceptance | Displayed decimal summaries only; the tail acceptance itself uses Fraction inequalities |
| `tc1_checks.py` | 15 set partitions, sum 26; exact Haar cumulants; 36 original-Wilson face contractions and noncommuting staples | Forty finite-difference bounds and four small-mark limits at 80 digits |

PM's checker was additionally copied and run by the independent sweep agent. Mathematical cross-reviews are indexed in the README and ROOT-SCOPED-REVIEW. Review/replay contributed **zero** to the count of ten ETD returns.

## Historical preservation

At integration parent `878b54e80e34a20d5bf975c711c00e1281f808c2`, root checked:

- All **41** entries of `release-manifest.json`: zero hash changes.
- All **12** historical research `SHA256SUMS` files, **467** entries in total: zero hash changes. Resolution accepts their original manifest-relative or repository-relative path convention.
- The old research-level `README.md` is itself covered by a historical manifest and remains unchanged. New navigation is in this additive packet and the root governance layer.
- `git diff --check`: passed before publication; JSON parse and the ten trigger/return path checks also passed.

[PRESERVATION.json](PRESERVATION.json) records these counts. Root governance changes are published separately from this proof packet. The newly arrived `CAPABILITY-CHAINS.md` and AGENTS entry from the other head were fast-forwarded and read; this packet adds typed outputs without rewriting that history.

## Limitations that affect interpretation

There was no new Monte Carlo run, no claim to reproduce Neon's missing MC artifacts, no new Lean/Comparator execution, and no independent external human/Fable/Neon validation. The manuscript source statements were inspected to their explicitly recorded scope; not every theorem dependency in those large projects was validated. New finite analytic deductions have separate scoped same-team review. The main physical class-balance, physical spectrum and continuum gates remain OPEN.

After the recorded replay/preservation checks at 878b54e, the other head added only `CAPABILITY-CHAINS-P1.md` in 8305787. Root read it and fast-forwarded. No proof/checker input changed; that parent was preserved. This navigation synchronization is not a new cycle.

Before publication, concurrent commits dbd5da3/d44f796/e53a4c7 added the other head's separate ETD12 proof and root navigation. Root read the full proof, preserved it by fast-forward, and requested a separate-agent analytical review of C7–C9. The joined CR3/C7/SW3 inequality is proved in CONCURRENT-ETD12-INTEGRATION.md. Its supplied chat ZIP was not available and was not replayed. Concurrent integration is not another ETD cycle; the four new checker inputs above are unchanged.
