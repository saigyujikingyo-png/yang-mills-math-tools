# Initial reporting diagnostic

The first full checker run exited0 and all assertions passed. Inspection
then found that the displayed omitted-character diagonal bound in the
single-plaquette controls had underflowed to floating-point zero. The
mathematical bound is positive. Its calculation and serialization were
changed to high precision, with an explicit positivity assertion; no
acceptance threshold was relaxed. The initial JSON/stdout/stderr and
its embedded script hash are preserved here. They are superseded by
the final top-level CHECK-RESULTS.json. This reporting repair, rerun and
all numerical cases add zero ETD events.
