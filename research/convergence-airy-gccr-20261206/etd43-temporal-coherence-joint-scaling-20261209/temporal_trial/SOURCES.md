# Primary sources, inherited inputs and actual reading scope

Date: 2026-12-09. Baseline
`09b434494a4fb1aa8c26fca410f9e54113dd3ead`.
The source mechanisms below do not establish a Wilson mass gap. Their
uses, and the proofs supplied by this packet, are distinguished explicitly.

## Primary retrieval after the temporal obstacle tickets

SciSpace discovery query, executed with limit 8:

`How do ground-state transformations of the radial harmonic oscillator and Mehler kernels give reversible Bessel or radial Ornstein Uhlenbeck transition laws and exact Laguerre eigenfunction expansions?`

The useful discovery pointer was
[Free Oscillator Realization of the Laguerre Polynomial](https://scispace.com/papers/free-oscillator-realization-of-the-laguerre-polynomial-1elha8yvsv).
The subsequent proof input was the original author PDF, not its generated
summary or the other discovery results.

1. Satoru Odake, *Free Oscillator Realization of the Laguerre Polynomial*,
   [arXiv:2008.10756v2, 20 January 2021](https://arxiv.org/pdf/2008.10756v2).
   Read the relevant full construction in section 2, equations (8)–(17),
   the radial setup and normalization in section 3.1, equations (18)–(24),
   and section 3.2's eigenfunction derivation (25)–(33). The remaining
   later norm proof and whole paper were not claimed as fully read.
   Mechanism: the three-color invariant radial excitation is a normalized
   alpha=1/2 Laguerre polynomial times the Gaussian ground state. TT2's
   mixed Gaussian bridge, original-edge incidence and actual compact-group
   observable passage are independently derived in this packet. Odake
   is not cited as a source of a lattice Wilson theorem.

2. NIST DLMF,
   [10.35.2, Fourier–Bessel expansion](https://dlmf.nist.gov/10.35.E2),
   [10.29.1, modified-Bessel recurrences](https://dlmf.nist.gov/10.29.E1),
   and [18.18.28, Mehler formula](https://dlmf.nist.gov/18.18.E28).
   The displayed formulas and their nearby scope/notes were read.
   These are formula checks, not a claimed audit of all proofs in the
   referenced books. The exact square sine-product integral, recurrence
   telescoping, positive bridge and phase convergence are supplied in TT1.
   Mehler's complete odd expansion is already an inherited BW3 input.

Retrieval evidence included the arXiv PDF sections returned under
`turn965582526view0`, `turn235396210view0`, `turn235396210view1`; the
Bessel entries under `turn376259114view1`, `turn376259114view2`; and the
actual Mehler formula at source lines 646–670 under `turn986019207view0`.
These identifiers are retrieval records, not portable mathematical citations;
use the stable URLs above.

## Complete inherited proofs read and used

- ETD38 spatial_kinetic [REPORT.md, SK1–SK2](../../etd38-physical-gram-quartic-spectrum-20261209/spatial_kinetic/REPORT.md):
  complete fixed-graph compact Haar transfer convergence, its global
  Gaussian majorant, full SO(3)-invariant spectrum and connected planar
  incidence geometry. These are inherited draft theorems, not newly
  certified by numerical tests in this packet.
- ETD40-CBDV [R2](../../etd40-dressed-boundary-20261209/R2-LOW-CURVATURE-ORTHOGONAL-GLUING.md):
  the exact closed-polygon charge phase, complete vacuum orthogonality
  and its spatial deficit comparison. Pure original-link kinetic
  invariance is a direct commuting-operator corollary and counts zero.
- ETD40-CBDV [DV2](../../etd40-dressed-boundary-20261209/dressed_vacuum/DV2-CONNECTED-WILSON-DRESSING-DEPTH.md):
  complete connected cold dressing calculation and its explicit
  beta-first order of limits. Its old depth result is not recounted.
- ETD42 [BW3](../../etd42-thermal-boundary-coherence-20261209/root/BW3-ACTUAL-BAND-LOSS-SHARPNESS.md):
  complete exact character-kernel scaling, step embedding, dominated
  Hilbert–Schmidt convergence and odd Mehler spectrum. TT1 only
  completes the earlier R2 calculation through this already proved
  kernel; it counts zero after deduplication.
- ETD42 infrared_dynamics IR2/IR5 and the ETD40-PKR positive-residual
  interface were consulted to avoid reopening the existing moment,
  source-coverage and ordered-cold-limit interfaces. No new scalar
  moment criterion or complete spectral certificate is claimed here.

All these relative paths are inherited repository files already present at
the stated baseline. Their scope remains visible in TT1 and TT2.

## Shared public three-lab refresh and same-team review

Root reported actual public-document reads of OpenAI
`math/lean/docs/119.md` at `231fff3d84657fd4e36282e32c099d048bbe6b68`,
Anthropic formal-math README at `6bb031d7ecd6f25331359cd20e5d4333f389da9b`,
and DeepMind Aletheia README at `cec5818b73529a492d37c2cdc09e45d21dd368a0`.
The parent packet records the exact public URLs and root's read scopes.
This stream does not claim to have independently repeated those reads.
They are methodological/provenance inputs, not new mathematical events,
external model calls or a Lean verification.

Root fully read TT2 and requested explicit fixed-L embedding and
compact-parameter convergence clarifications, which were added to
section 6. Our separate [REVIEW-NI.md](REVIEW-NI.md) records the same-team
review of NI1–NI2 and NI4's late depth consequence. These reviews add
zero events and do not promote the drafts to an outside-audited status.
