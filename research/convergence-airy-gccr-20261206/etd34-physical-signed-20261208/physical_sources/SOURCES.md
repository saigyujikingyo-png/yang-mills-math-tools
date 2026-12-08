# Physical-source public-primary source ledger

Retrieval session: 2026-12-08. Baseline read was
`afbccabc773be13c5164844eda5b67dc888bc015`. The coordinator later preserved
the independently arriving `5f0f9b7` packet; none of its results is counted
as an event here. Every new source return is tied to a pre-recorded trigger
in [TRIGGERS.md](TRIGGERS.md), with the PS4 novelty correction explicit.

## Primary mathematical and field-theory mechanisms

| Return | Primary text actually retrieved | Reading scope | Extracted mechanism and restricted use |
|---|---|---|---|
| PS1 | [Lüscher, DESY76/54, CMP54 (1977)](https://bib-pubdb1.desy.de/record/396349/files/7611148.pdf) | §II B Proposition1 and its character positivity argument; §II C equations (25)–(30), Proposition2 and vacuum reconstruction | Positive physical transfer and the order of the finite-volume vacuum limit; no uniform interacting gap imported |
| PS2 | [Blossier, Della Morte, von Hippel, Mendes, Sommer, 0902.1265v2](https://arxiv.org/pdf/0902.1265v2) | Introduction (1.1)–(1.2), §2 equations (2.1)–(2.17) | Euclidean-filtered physical states and their correlation Gram; no assumed overlap constant or asymptotic convergence theorem transferred |
| PS3 | [Varadarajan, gr-qc/0001050v1](https://arxiv.org/pdf/gr-qc/0001050v1) | §§3–4, especially (35)–(38), the smeared Fock loop functional and transverse time-slice field | Gaussian holonomy source in Maxwell Fock space; the perimeter coefficient and time tails are computed directly here |
| PS3, context | [Lohmayer–Neuberger, 1110.3522v1](https://arxiv.org/pdf/1110.3522v1) | §3 smooth-loop perimeter/width expansion | Explicit ultraviolet source-renormalization motivation; their four-dimensional smear coefficient is not used for our spatial-only smearing |
| PS3, inherited flow context | [Lüscher, 1006.4518v3](https://arxiv.org/pdf/1006.4518v3) | (1.4), (2.11)–(2.12), linear heat-flow formula | Flow time is a smoothing coordinate, distinct from physical time; no perturbative SU(3) remainder is assumed in SU(2) |
| PS4 inherited regression | [Eller–Moore, 1802.04562v1](https://arxiv.org/pdf/1802.04562v1) | §2 (2.1)–(2.6), flowed propagator and coordinate transform | Time support of four-dimensional flow; the old ETD16 reflection obstruction is credited and counts zero |
| PS4 new return | [Raz–Sims, 0902.0025v1](https://arxiv.org/pdf/0902.0025v1) | §3 (3.23)–(3.30), §5 Lemma16 (5.19)–(5.28), including differentiated-flow integral inequality and its iteration | Nonnegative interaction-matrix domination and factorial interaction paths; Hamiltonian-oscillator assumptions are not declared to hold for Wilson gradient flow; the SU(2) estimate is proved anew |
| PS5 | [Lüscher, 0907.5491v3](https://arxiv.org/pdf/0907.5491v3) | §§2.1–2.3 (2.5)–(2.8), §§3.1–3.2 (3.2)–(3.9) | Complete finite compact-group flow and exact Jacobian; the SU(2) constants 12/16 are not copied from the SU(3) normalization |
| PS4/PS5 construction | [Keita Sakai–Shoichi Sasaki, 2211.15176v2](https://arxiv.org/pdf/2211.15176v2) | §II A–B (1)–(4); abstract metadata reopened to verify authors/version | Spatial-only flow as a source operation; measured glueball spectra are not mathematical gap input |

These are reading scopes, not declarations that every result in every paper
has been verified. No source is represented as a proof of the continuum
Yang–Mills gap. Older arXiv PDFs sometimes have later typesetting dates;
the displayed arXiv version is retained separately from those dates.

## Discovery, accessibility, and public laboratory methodology

SciSpace was used for mechanism discovery at the source-admission stage;
primary PDFs were then read through public retrieval. Several search results
advertised unverified recent mass-gap proofs; none was used as a theorem.
A Simon–Yaffe perimeter-law abstract was found, but its proof PDF was not
successfully retrieved, so no result from that proof is assumed.

The root coordinator's [public-laboratory refresh](../root/SOURCES.md)
records actual reopens of OpenAI's public math scope file, Anthropic's
public final Lean-check file, and Google DeepMind's released Aletheia
catalogue, with pinned commits and explicit scope. This stream reuses that
shared methodological audit for every event. It does not claim to have
separately invoked those models, executed their Lean projects, or obtained
private reasoning. Discovery and methodology refresh add zero events.

## Inherited repository work and the novelty repair

- ETD31/32 continuous conditional link integration, complete Peter–Weyl
  Haar envelopes and static all-L2 maximal-correlation bounds are reused.
  PS1's new conclusion is the actual physical vacuum-limit source exclusion.
- ETD33-GAUSS supplies the actual projected physical transfer and separate
  Gauss/electric/neutral definitions. ETD33-SOURCE and APO20 source-price /
  signed-admission notes prevent replacing actual source Grams by Haar.
- ETD16 `joint-circuit-source-20261207/physical/PS1-FLOW-INFORMATION.md`
  already proves finite flow information preservation and spatial unitary
  transfer conjugacy. Those parts of PS5 count zero; its new quantitative
  return is the spatial SU(2) Jacobian/Hessian/source-derivative bound.
- ETD16 `physical/PS2-TIME-FLOW-RP.md` already proves the temporally flowed
  Maxwell reflection obstruction, including an even composite. Our matching
  regression is retained at zero count. New PS4 instead proves original-law
  finite-flow influence, positive-half conditional source projection, and
  the explicit physical-Gram/refinement price.
- ETD16 `physical/PS3-NEUTRAL-FLOWED-SPECTRUM.md` treats the magnetic energy
  composite. PS3 here uses a different source: a spatially smeared closed
  holonomy, with its perimeter divergence and normalized real/complex loop
  correlations. The loop calculations are not a recount of that energy
  susceptibility calculation.

Same-team cold reviews are recorded separately and add zero events. The
physical mass gap, actual typical signed-loss occupation and source coverage
remain OPEN.
