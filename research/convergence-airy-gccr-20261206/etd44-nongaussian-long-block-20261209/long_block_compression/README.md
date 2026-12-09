# ETD43 long-block return compression

Baseline `09b434494a4fb1aa8c26fca410f9e54113dd3ead`, 2026-12-09. **One** proposed new source-to-return event; all associated repairs and corollaries remain in that event. No remote changes by this child agent.

## Main return

For the complete actual normalized Gram transfer \(T=G/\lambda_0\), ETD36 supplies a charge projection with \(QTQ\preceq\delta Q\). Let \(B=QTP\), \(D=QTQ\), and retain the whole high-charge return space

\[
 \mathcal K_m=\overline{\operatorname{span}}\{D^jB\mathcal H:0\le j<m\}.
\]

Its positive compression \(S_m\) satisfies

\[
 \boxed{\|T^N-PS_m^NP\|\le\sqrt\delta+\delta+
 \frac{8N^2\delta^{2m+1}}{1-\delta}.}
\]

The first \(2m+1\) complete endpoint moments are exact. At fixed target tolerance the charge cutoff is independent of \(N\), while \(m=O(\log N)\). Only actual moments \(PG^rP\) through \(r=2m+1\) are needed to realize the compression. Their continuous integrations, multiplicity spaces, phases, Gram conditioning, and original Perron scale are still paid. With a boundary-only charge cutoff the bulk remains infinite-dimensional.

The separate direct corollary of BW2 filters the actual whole \(T^N\) by a Jackson band with error \(C\beta/w^2\), independent of \(N\); it receives **zero** credit. It does not evaluate the long block.

## Files

- `LC1-ACTUAL-LONG-BLOCK-RETURN-COMPRESSION.md`: complete proof, actual-law inputs, short-moment realization, explicit integration-error/Gram budget, full-source and all-sector scope.
- `LC0-TIME-UNIFORM-JACKSON.md`: useful inherited time-uniform endpoint corollary, count 0.
- `LC1-CONTROL-FIXED-MEMORY-FAILURE.md`: uniformly gapped exact positive family requiring logarithmic return depth; a two-sector failure of unbudgeted self-normalization.
- `check_long_block.py`, `long_block_results.json`, `check_long_block.log`: 7 rational cases, 52 exact identities, 14 exact norm inequalities, and 24 actual continuous SU(2) cases at five times each.
- `check_memory_control.py`, `memory_control_results.json`, `check_memory_control.log`: 36 exact rational controls and 12 floating time/sector illustrations.
- `SOURCES.md`, `TRIGGERS.md`, `EVENT-LEDGER.json`, `CHECK-RECORD.md`, `MANIFEST.json`: provenance, count, limitations, and frozen bytes.

## Remaining dynamical gap

This is a complete norm approximation of the actual propagator, not a proof that its non-vacuum norm is bounded away from one. The new temporal-memory reduction still leaves actual short-block matrix elements and spatially large charge/multiplicity spaces to control. It is group-blind at the abstract level; no non-Abelian mass mechanism has been supplied. A finite continuous single-face diagnostic is not the target four-dimensional spectrum. The physical mass gap remains **OPEN**.
