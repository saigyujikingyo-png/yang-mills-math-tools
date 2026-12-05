# Audit scope and reproducibility

## What was read

The frozen 17:55 report covers twelve incremental releases, with substantive proof reading of eight. The 18:21 supplement adds `buffered-face` and `buffer-residual`. Their fixed commits and selected primary literature are recorded in `inputs.json`; each review identifies its source links and assumptions.

The five selected papers were read for the specific mechanisms described in `literature/targeted_dynamics_sources.md`. This is a targeted search, not an exhaustive literature review or priority assessment. No claim is made about unpublished internal model reasoning.

## What was independently checked

- Symbolic Chebyshev identities at six odd orders; rational Jacobi/Schur controls and finite-core arithmetic.
- A buffered massless scalar filter control, retaining a separate same-edge concentration condition.
- Independent-replica fourth-moment identities in finite distributions, including a sharp rare-event example.
- A three-atom gapped model with added-word response fractions `3/28`, `0`, `7/57` at successive buffer values.
- Published `buffer-residual` endpoint arithmetic, including the conservative `0.1898501049%` residual fraction, a finite interpolation identity and a three-point dual control.

The exact endpoint payload is copied without alteration into `buffer_residual/measure.json`; its upstream URL and SHA-256 are in `inputs.json`. `check.py` runs the five scripts in a temporary copy. It does not generate Wilson configurations, contact the network, run Lean or change archived outputs.

## What was not independently established

No full production-chain replay, equilibrium-bias certificate, strict statistical coverage proof, complete Lean formalization, new isotropic Wilson dynamical inequality, or uniform continuum mass gap was obtained in this review. Upstream reports of such limited checks retain their original scopes.

The Schur, replica and filter additions are conditional mathematical interfaces. The finite-budget approximation bracket combines the upstream truncation lemma with standard Hilbert-space projection. Model-specific constants, source/phase matching and infinite-family uniformity remain explicit inputs.

## Publication conventions

The default branch contribution instructions welcome independent comparisons through issues and pull requests. The older research-cycle document asks for forward linkage, skeptical checks, counterexamples/falsifiers and a reproduction entry point; this packet supplies those four parts.

Checked public trees did not contain an active shared controller queue or applicable AGENTS.md. `RESEARCH_HANDOFFS.md` is a newly added public index, not a claim that an existing local controller record was updated. No formal stage number is assigned. Publication uses an independent research branch and a PR; no production run or controller command is issued.

The publication readback verifies the committed tree and file blob hashes. A public fixed link establishes availability, not that another thread has already read or accepted the mathematics.

## References for contribution format

- [Main contribution instructions](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/930c434a1ea313c1067c5296d7ee076a83f9df9b/README.md#contribute)
- [Research-cycle standard](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/6edbfaf6e470e3a4bb131c70123b75760d32a808/research/math_tools/RESEARCH_CYCLE.md)
