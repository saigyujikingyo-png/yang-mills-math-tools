# ETD42 — Thermal boundary coherence and actual dressed gluing

2026-12-09. Main report:
[ETD42-THERMAL-BOUNDARY-COHERENCE.md](../ETD42-THERMAL-BOUNDARY-COHERENCE.md).
This package continues ETD39 and preserves parallel ETD40-PKR, ETD40-BDR,
the late ETD41-BCV and ETD40-CBDV. The working directory used ETD40 and the frozen
programs/substreams used ETD41. The final public name is ETD42-TBC; historical
labels and source hashes are kept unchanged, with central provenance.

**Concrete positive result:** three complete continuous shared-face SU(2)
Wilson spectral acceptances, at beta=4,8,16, including all omitted spin modes,
give lambda1/lambda0 below 0.062762388, 0.059440290, 0.058242877 respectively.
These are finite-geometry interval certificates, not the target4D mass gap.

**Concrete obstacles:** both exact local marginals can hide a wrong original
Wilson vacuum phase; positive subthermal charge bands lose Perron weight;
even actual magnetic propagation with Rayleigh fraction tending to one can
fail complete vacuum deflation on growing planar cold controls.

## Read in this order

1. [OPEN-INPUTS.md](OPEN-INPUTS.md): exact target still unpaid.
2. [boundary_dressed/REPORT.md](boundary_dressed/REPORT.md): explicit positive
   trial, full relative-angle basis, integer interval acceptance and tails.
3. [boundary_coherence/BC3-SAME-MARGINAL-WRONG-PHASE.md](boundary_coherence/BC3-SAME-MARGINAL-WRONG-PHASE.md)
   and [BC4-PARITY-PINCHING-LOSS.md](boundary_coherence/BC4-PARITY-PINCHING-LOSS.md):
   conditional actual full-Wilson coherence obstructions.
4. [root/README.md](root/README.md): necessary/sufficient coherence bands,
   true spectral price and connected many-cell cost.
5. [infrared_dynamics/REPORT.md](infrared_dynamics/REPORT.md): exact slab
   preparation, distinct Rayleigh/fidelity scales and two constructive repairs.

Governance and verification:
[EVENT-LEDGER.json](EVENT-LEDGER.json), [CONCURRENT-INTEGRATION.md](CONCURRENT-INTEGRATION.md),
[SOURCES.md](SOURCES.md), [REVIEW.md](REVIEW.md),
[CHECK-RECORD.md](CHECK-RECORD.md), [REPLAY.json](REPLAY.json),
[PROVENANCE.json](PROVENANCE.json), [SHA256SUMS](SHA256SUMS).

## Reproduction

The individual stream README files give ordinary commands. To replay every
frozen acceptance/diagnostic script in isolated directories, from this packet:

```bash
python validation/replay_frozen.py --source . --output /tmp/etd41-replay --group boundary_dressed --group boundary_coherence --group infrared_dynamics --group root --workers 3
```

Use a new output directory. The driver copies source bytes unchanged and
compares output hashes with the frozen results; it does not rewrite failed
outputs or numerical tolerances. The exact certificate script requires
standard Python and SymPy only. Diagnostics additionally use NumPy, SciPy,
mpmath. Floating-byte identity was obtained in the recorded environment;
different numerical libraries may legitimately alter floating diagnostics,
so inspect such differences rather than treating them as interval failures.

The final accepted set is **nine distinct frozen programs / twelve command
invocations**. A superseded BC replay was repeated after its explicit
right-marginal convention correction and is not the final accepted version.
All final invocations exit zero, have empty stderr and byte-identical JSON.

## Count and scope

Sixteen recorded obstacle/proof/return units, strict late-concurrent
deduplication to **7 new returns**, shortfall **13** against the inherited
20-event quota. BC1/BC2 and BD1 overlap incoming BDR; BC3/BC4 overlap late BCV;
BW1 and IR1/IR3/IR4 overlap late CBDV. Only BW2/BW3/BW4, BD2/BD3 and
IR2/IR5 retain new credit. Their derivations and
checks are retained with zero new credit. Stream-local ledgers record their
historical proposals; the central ledger is authoritative for final counting.

Analytic proofs remain PROVED-DRAFT; actual-window results inherit the
explicit ETD39/SD5 conditions; finite acceptance and floating diagnostics are
separate. Internal same-model cold reviews are documented, not called an
external audit. No Lean, full4D Gibbs, target4D spectrum or continuum gap is
claimed. Released certificate content is outside this additive research work.
