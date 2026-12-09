# ETD41-IR — thermal charges still need collective vacuum coherence

This additive packet belongs to the root's ETD41 continuation of ETD39.
Its historical work directory is `etd40-work-20261209/infrared_dynamics/`.
Nothing in this packet has been remotely published by this agent.

## Main result

On a genuine continuous SU(2) filled planar L by L Wilson graph, retain
all original faces, all representations and exact Gauss projection. For
the actual magnetically dressed trial `A_beta^N M_beta`, first take the
fixed-graph cold limit. Its normalized vacuum overlap O and Rayleigh
fraction R satisfy, for `1 << N << L`,

`-log O ~ [3 zeta(3)/(64 pi)] L^2/N^2`,

`-log R ~ [3 zeta(3)/(64 pi)] L^2/N^3`.

Consequently `N=L^alpha`, `2/3<alpha<1`, gives `R->1` but `O->0`.
The full physical deflation quotient obeys `Q >= (1-O)/R > 1`
eventually. This refutes the specific proposed repair of accepting a
dressed vacuum merely because its Perron Rayleigh denominator looks good.

Two explicit constructive repairs are supplied at this stated scope:

- Actual full-transfer depth `2(L+1)` gives `Q <= 1-1/(L+1)` in the
  cold model, with a genuine finite-beta fixed-graph lift.
- A positive rational precision using `O(log^2 L)` **global** shifted
  solves gives the same complete cold physical certificate with the
  whole-state relative approximation error paid.

A uniformly ultraviolet-bounded polynomial precision of range
`o(sqrt(L))` cannot retain nonzero vacuum overlap. This no-go concerns
that explicit ansatz class, not all local circuits or tensor networks.

## What this does and does not settle

These are original continuous-group Wilson control results through a
proved fixed-graph operator limit. They do not replace the target
three-dimensional spatial torus by a Gaussian model along the physical
refinement path. No rate uniform in L for the cold approximation is
claimed. The constructive certificates preserve the inherited massless
`1/L` scale; they do not generate a Yang–Mills mass. Massive Gaussian
and U(1)/Maxwell controls are included explicitly.

## Packet contents

| File | Purpose |
| --- | --- |
| `REPORT.md` | Complete new draft proofs IR1–IR5 and exact scope |
| `TRIGGERS.md` | Five linked obstacle/source/return attempts; no padded subevents |
| `SOURCES.md` | Primary links, sections actually read and excluded imports |
| `EVENTS.json` | Machine-readable event provenance and counting caveat |
| `OPEN-INPUTS.md` | Exact unpaid transfer to the target four-dimensional problem |
| `checks.py` | Reproducible exact finite algebra and floating diagnostics |
| `checks.json` | Full executed data, counts, versions and script hash |
| `checks.log`, `checks.stderr` | Frozen final execution output |
| `CHECKS.md` | Verification scope, limitations and development corrections |
| `BW3-COLD-REVIEW.md` | Same-model cross-review of the root's actual charge-band control |
| `review_bw3.py`, `review_bw3.json` | Independent symbolic review checks |
| `review_bw3.log`, `review_bw3.stderr` | Frozen final cross-review replay |
| `SHA256SUMS` | Byte-level file integrity manifest |

Replay the main checks with:

```bash
OPENBLAS_NUM_THREADS=1 python checks.py
```

The file reports 316 exact rational assertions. Floating quadratures,
Gaussian spectral products and sampled rational approximation errors
are diagnostics, not interval certificates, Gibbs sampling or Lean.
There is no new external human or different-model review in this packet.

The root may reduce the five proposed event count after concurrent
deduplication. Inherited SK1/SK2, controls, numeric checks, PKR intake,
fixed-beta lifting corollaries and this cross-review receive zero extra
event credit.
