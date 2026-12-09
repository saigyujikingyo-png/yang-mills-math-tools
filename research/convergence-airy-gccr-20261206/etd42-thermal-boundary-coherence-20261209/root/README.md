# ETD41 root chain: charge-coherence width and its actual spectral price

The four linked returns are BW1 (subthermal coherence obstruction), BW2
(paid positive full-operator band), BW3 (actual one-face sharpness including
normalized-spectrum distortion), and BW4 (complete rooted angular comparison
and collective cost on the actual connected cactus). Their precise scope and
different inherited hypotheses are stated separately in each proof file.

BW1's lower theorem depends on the ETD39 complete-window occupation draft.
BW2's upper construction uses the actual ETD36 kinetic tilt and does not
need that reflection-positivity input. BW3/BW4 concern explicit continuous
finite graphs and successive cold/size limits. None proves a target4D gap.

The phase averages are positive as Hilbert-space operators. A positive
coordinate kernel or a new probability sampling law is not asserted.

## Reproduce

From this directory, with Python 3, NumPy, SciPy, SymPy and mpmath:

```bash
OPENBLAS_NUM_THREADS=1 python check_coherence_band.py
OPENBLAS_NUM_THREADS=1 python check_band_cold.py
OPENBLAS_NUM_THREADS=1 python check_cactus_band.py
```

The programs write, respectively, `coherence_band_results.json`,
`band_cold_results.json`, and `cactus_band_results.json`. All acceptance
scopes are explicit. Exact coefficient identities are separated from
floating continuous-Haar or Gaussian-kernel diagnostics. There is no
interval certificate in this root stream; the actual shared-face interval
certificates belong to the separate boundary_dressed stream.

Complete internal review, frozen replay and late concurrent deduplication
are recorded at the parent level. They add zero research events.
