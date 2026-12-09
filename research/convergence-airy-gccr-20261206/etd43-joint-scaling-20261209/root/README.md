# KT1–KT2: complete kinetic comparison and its actual magnetic price

Status: **PROVED-DRAFT**. These two returns concern the existing gate
`P1-ACTUAL-THERMAL-BOUNDARY-DRESSED-GLUING`; they introduce no replacement
target and prove no physical mass gap.

- [KT1](KT1-COMPLETE-KINETIC-COMPARISON.md): the actual normalized Wilson
  kinetic operator and the explicitly defined heat comparator differ by at
  most `min(1,2/beta)` in complete operator norm, uniformly in the finite
  graph and real powers `t>=1`. All representation labels and physical
  reducing spaces are retained. This is an absolute kinetic estimate.
- [KT2](KT2-MAGNETIC-PERRON-PRICE.md): on a connected original filled cactus,
  with the identical Wilson magnetic multiplier on both sides, the relative
  Perron ratio costs `exp[(a0+o(1))M/beta]`, `a0<0`. Exact finite-beta
  factorization makes this a genuine joint-growth statement, including
  `beta~log M`, rather than a cold-first conclusion. A scalar normalization
  or one heat-clock correction does not match the complete class excitation.

Proof inputs and reading limits are in [SOURCES.md](SOURCES.md); source-to-
return events are in [EVENTS.json](EVENTS.json). The stream aimed at five
returns and retained two; its missing three are not supplied by corollaries
or numerical parameter values.

Run `python check_kinetic.py` from this directory. The checked algebra is
exact; Bessel and continuous-character spectra are floating diagnostics.
The round [REPLAY.json](../REPLAY.json) preserves both the initial output and
a frozen-code replay. Its three last-bit differences, at most
`2.16e-12` in reported floating quantities, are disclosed rather than
described as byte-identical. See the separate same-team
[cold review](../propagator_band/REVIEW-KT1-KT2.md).

No quantitative target-torus Perron comparison, four-dimensional Gibbs run,
outward-rounded target spectrum, external-model audit or Lean run occurred.
