# ETD43 window audit: actual Wilson curvature admission

Date: 2026-12-09. Baseline: `09b434494a4fb1aa8c26fca410f9e54113dd3ead`.
Repository: `saigyujikingyo-png/yang-mills-math-tools`.

## Conclusion

The inspected chain ETD30 closing-tree → ETD38 SD3–SD5 → ETD36 kinetic-image tail → ETD39 R1 is consistent on its stated original, untwisted, unpinned Wilson geometry. In particular, the original full-window assertion does control coherent superpositions and is volume uniform. We found no counterexample or fatal logical gap in that chain. This is an independent reasoning pass within the same model team, not an external-model audit, formal verification, or a 4D Gibbs calculation.

The previous BA0 audit explicitly left the closing-tree partition estimate unchecked. `AUDIT.md` supplies the omitted combinatorial check and follows every scalar and window factor through to the kinetic-Gram statement.

`CLOSED-CUBE-LOCALIZATION.md` gives a modest actual-model extension: allow all three spatial periods to be even and at least four, use closed unit cubes with all six original faces, and pay their exact multiplicity two by a beta/4 tilt. This removes the dyadic restriction and the shifted-interior cover. Its local free-energy price is `exp(K0 q)` for q selected cubes. It has no implication of a positive physical mass gap.

`KINETIC-TRANSPORT.md` sharpens the commutator envelope to use only a second kinetic representation moment. The full Gram-window result and the existing charge no-go then have the enlarged even-period domain, subject to the same physical and source restrictions.

All historical rechecks, code checks, constants, and direct corollaries count zero new ETD events. The closed-cube adaptation is one linked source-triggered return; no claim of four or five separate cycles, twenty cycles, or three new laboratories is made. `EVENTS.md` records this conservatively.

## Files

- `AUDIT.md`: substantive dependency audit and source/domain boundaries.
- `CLOSED-CUBE-LOCALIZATION.md`: exact overlap geometry, chessboard proof, full-window and mean-energy corollaries.
- `KINETIC-TRANSPORT.md`: second-moment commutator proof and explicit uniform constants.
- `checks.py`, `checks.log`, `results.json`: independently written finite checks, categorized honestly.
- `SOURCES.md`, `EVENTS.md`, `SHA256SUMS.txt`: source-read scope, event accounting, reproducibility manifest.

No remote write is performed by this agent. The report leaves the actual coherent boundary trial, its Perron-relative Rayleigh reserve, and complete fixed-physical-time residual contraction OPEN.
