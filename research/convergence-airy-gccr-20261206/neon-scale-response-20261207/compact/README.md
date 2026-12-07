# Scale / zero-mode / compactification return: SC1–SC3

Date 2026-12-07. Read-only baseline: `f9e888ab0687965b25f1b01fd4976a2c72aab90d`.

Three linked ETD cycles were completed. Every cycle has a saved pre-retrieval trigger, targeted SciSpace discovery and original-source reading, a new derived return, hostile scope checks and a precise next obstruction. Integration, checks and sibling review are not counted as additional cycles.

## Main results

| Cycle | New return | What it does not establish |
|---|---|---|
| SC1 | Explicit quartic commuting tube; exact one-vertex Wilson bound `Z_tw/Z_per <= C beta^(-3/2)/log beta`; thermal quartic dilation guard | An exact fixed-physical-volume refining Wilson asymptotic or a universal corrected ratio |
| SC2 | Twisted compact quadratic gap `m_a^2 >= 4/L_max^2`; per-noncompact-area heat density `K_a(s)<=4 s^(-1)exp(-4s/L_max^2)` for `s>=L_max^2` | An interacting all-sector mass gap, determinant UV renormalization or vortex fugacity |
| SC3 | Fixed magnetic slice is4 rank2+4 rank4 labels; exact parity resummation; a concrete repulsive-gas condition `zeta B<=log(2)/2` implies parity imbalance `<=exp(-8 zeta A/3)` | A Yang–Mills gas representation, interaction stability, determinant lower bound or adiabatic widening of the compact T2 |

The common takeaway is a scale-correct division of work: singular periodic zero modes require real normalization analysis; flat twisted compactification pays a Gaussian reference; parity balance needs all multiplicities and a connected-activity remainder under the actual measure.

## Important adjudications for the Neon response

- The asserted universal finite nonzero `g^3` prefactor is not justified by regular toron dimension counting. Original SU2 D4 zero-mode literature identifies a marginal logarithm, and SC1 proves an exact finite Wilson counter-control. This does not supply a full continuum asymptotic formula.
- A ground-state width `g^(2/3)` is not automatically a fixed-aspect thermal concentration law. The corresponding thermal parameter tends to0 at fixed aspect, unless the aspect is scaled with the energy gap.
- Total12/4 twist bookkeeping cannot be carried unchanged into a fixed `m23=1` slice, which has only8 backgrounds. Rank4 gives charge in `Z+1/2`, not exclusively the two minimal saddles.
- The original center-vortex paper explicitly uses a dilute-gas approximation and leaves a determinant prefactor to analysis. A fixed vortex radius helps with one infrared size problem but does not verify a uniform cluster theorem.
- Mere positivity of a finite-box ratio has no non-Abelian content by itself. The `7/9` value discussed in the user report is a ceiling on how strong one displayed estimate can become at `r=1`; it is not a physical lower floor for the true imbalance.

## Reproduction and evidence

Run:

```bash
OPENBLAS_NUM_THREADS=1 python compact_checks.py
```

The run completed with12 passing groups, saved in `SC-CHECKS.json`:

- Exact rational quaternion commutator identities and single-twist representatives.
- Exact rational tube sample controls and exact normal Hessian ranks, accompanying analytic full-domain proofs.
- Exact twist-label Gaussian elimination and finite three-state gas enumeration.
- Separately marked70-digit compact heat/spectrum diagnostics; these are not interval certificates for a continuum model.

Script SHA-256: `fb564e53f5d622db1b800e31bde7411053be77850c5fc7904712e619e3b8f4f3`.

SC1 received a separate same-session sibling-agent analytical review at `../scale-gaussian-work/SC1-SCOPED-REVIEW.md`; its PASS is limited to the finite one-vertex result. `FR3-SCOPED-REVIEW.md` reviews another sibling's original-score envelope comparison and confirms its constants. Neither is an external Fable or Lean review.

## Source and publication handling

`SOURCE-RETURN-LEDGER.json` records exact read scopes, public URLs, retrieved-PDF hashes, reused public three-lab cards and new source-to-return mappings. Raw PDFs/text in this working directory are retrieval copies and should not be copied into a publication package. Publish the curated Markdown, triggers, checker, check log and source ledger listed in `HANDOFF-MANIFEST.json`.

The physical continuum SU2 mass gap and actual common-measure overlap gate remain OPEN.
