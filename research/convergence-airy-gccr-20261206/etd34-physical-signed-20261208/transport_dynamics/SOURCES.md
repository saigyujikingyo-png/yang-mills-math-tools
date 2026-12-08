# Primary-source and inherited-input ledger

Date: 2026-12-08. Live baseline: `afbccabc773be13c5164844eda5b67dc888bc015`.
Triggers were recorded in `TRIGGERS.md` before the respective lookups. An
abstract hit, a repeated search, or an algebra checker adds no ETD credit.

| ID | Retrieved primary item and exact material read | Distilled mechanism | Scope kept out |
|---|---|---|---|
| S1 | Benamou–Brenier, *A computational fluid mechanics solution to the Monge–Kantorovich mass transfer problem* (2000), [author-hosted PDF](https://www.ceremade.dauphine.fr/~carlier/brenierbenamou.pdf), introduction and Proposition 1.1, web ref `turn820640958view0` | Coupling cost versus a continuous path's kinetic action; TD2 supplies the compact-product elementary proof | No Euclidean density theorem is transplanted to lattice gauge orbit space, and deformation time is not Euclidean physical time |
| S2 | Karp–Mansouri–Rno, *Product Integral Representations of Wilson Lines and Wilson Loops, and Non-Abelian Stokes Theorem*, [hep-th/9903221](https://arxiv.org/pdf/hep-th/9903221), introduction and product-integral setup, ref `turn820640958view1` | Ordered products must retain their conjugating prefixes | The full continuum Stokes proof was not independently audited; TD3 instead proves its finite rectangle identity by explicit path swaps |
| S3 | Sandier–Serfaty, *Improved Lower Bounds for Ginzburg–Landau Energies via Mass Displacement*, [1011.4616v1](https://arxiv.org/pdf/1011.4616v1), §3.3.1 and the circle Cauchy–Schwarz calculation in the proof of Proposition 5.1, refs `turn198490872view0`, `turn935907078view1`, `turn935907078view2` | Add disjoint annular boundary costs before averaging; the inverse-perimeter sum is logarithmic | No Ginzburg–Landau minimizer, continuum degree estimate or Γ-limit is an original-Wilson input |
| S4 | Atar–Chowdhary–Dupuis, *Robust bounds on risk-sensitive functionals via Rényi divergence*, [1310.6391v1](https://arxiv.org/pdf/1310.6391v1), introduction equation (1.1), ref `turn494489559view0` | KL / log-exponential variational inequality charges a source once for a whole patch | None of the later Rényi divergence normalizations or dynamical rate results is imported |
| S5 | Alexandru–Haymaker, *Center vortices on SU(2) lattices*, [hep-lat/0108004v1](https://arxiv.org/pdf/hep-lat/0108004v1), §2 and change of link representative, refs `turn987505661view0`, `turn375822260view0` | A link lift change modifies the six incident central faces by a coboundary | The paper's displayed local cube constraints are not adopted as a complete all-twist finite-torus partition theorem |
| S6 | Dennis–Kitaev–Landahl–Preskill, *Topological quantum memory*, [quant-ph/0110143v1](https://arxiv.org/pdf/quant-ph/0110143v1), §V, equations (54)–(56), refs `turn987505661view1`, `turn375822260view1`, `turn375822260view2` | A nontrivial closed support witnesses a minimum-size obstruction; count connected supports | The Wilson defects are correlated. TD5 uses the already-paid R2 joint MGF and proves its own degree-20 count; no independent-noise threshold is used |
| S7 | Migdal, *Recursion equations in gauge field theories*, Sov. Phys. JETP 42 (1975), 413–418, [journal PDF](https://jetp.ras.ru/cgi-bin/dn/e_042_03_0413.pdf), equations (9), (19)–(22), refs `turn662170438view0`, `turn426092752view0` | Exact two-dimensional character sewing multiplies Fourier coefficients | Its later higher-dimensional recursion is approximate and supplies no 4D bound; TD6 derives the torus handle and class scalar itself |
| S8 | Baricz–Ponnusamy, *On Turán type inequalities for modified Bessel functions*, [1010.3346v1](https://arxiv.org/pdf/1010.3346v1), equation (2), ref `turn710589435view0` | Positive Turán inequality makes successive integer-order Bessel ratios decrease | No later conjecture about products of modified Bessel functions, or an asymptotic-only bound, enters TD6 |

## SciSpace discovery and rejected search routes

SciSpace was actually queried during discovery. It returned Sandier–Serfaty
under paper ID `improved-lower-bounds-for-ginzburg-landau-energies-via-mass-3a2kxa7uzy`;
the proof-bearing text was then read in the primary arXiv PDF. For TD6 it
returned Wipf's 2013 chapter [Two-Dimensional Lattice Gauge Theories and Group
Integrals](https://scispace.com/papers/two-dimensional-lattice-gauge-theories-and-group-integrals-bpdqig1odo)
and a later Migdal reprint record
`recursion-equations-in-gauge-field-theories-1o7x8t2j2n`. Those records are
discovery metadata only. The 1975 journal primary was opened and read before
the TD6 return. The Wipf chapter's full proof was not retrieved and is not
used as a theorem source.

Some broad SciSpace/web queries also returned recent proposed mass-gap or
Lee–Yang programmes and synthetic summaries. None was used. One combined
web call was truncated before its contents could be read; the primary
Migdal/Bessel items were fetched again and the equations actually read are
listed above. No claim is made that a search hit was full-text verification.

## Inherited originals actually used

All paths below are relative to `research/convergence-airy-gccr-20261206/`.

- `ETD11-LOCAL-REPAIR-TOPOLOGY.md`, R10: already covers adaptive sparse maps.
  This discovery invalidated the proposed novelty of TD1; it is counted zero.
- `etd30-signed-transport-20261208/root/R1-PERIODIC-TREE-ENERGY.md`, §§1–4:
  source-free original SU(2) Wilson common law, periods at least four,
  fixed prior with positive untwisted mass, exact epsilon and refinement
  conditions. No reflection positivity needed.
- `etd30-signed-transport-20261208/root/R2-COCHAIN-REFLECTION-MOMENTS.md`,
  actual multi-face MGF: `K=1536`, `t=1/32`, dyadic periods, uniform
  coordinate-subgroup prior. TD4/TD5 do not remove these restrictions.
- `actual-phase-occupation-twenty-20261208/source_price/SP5-GAUGE-CYCLE-PRICE.md`:
  finite scalar gauge-invariant source, full unpinned law, explicit
  cycle-rank/degree density price. Only this admitted family is extended.
- ETD31B `quotient_transport/` and `relative_capacity/`, ETD32 pinned-boundary
  documents, ETD33 `seam_response/`, and APO20 `boundary_transport/` were read
  for the actual label, coupling, boundary, source and proposal-budget
  constraints. They are context and dependencies, not new events here.

All new statements are proof drafts. This is same-model parallel work,
not external-model review, Lean verification or interacting Gibbs sampling.
