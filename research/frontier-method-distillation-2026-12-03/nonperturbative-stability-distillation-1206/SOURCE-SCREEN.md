# Targeted nonperturbative literature screen and evidence ledger

2026-12-06. This is a *targeted preparation*, not a claim of a complete systematic literature review.

## Search and reading scope

- Public OpenAI math release pinned 231fff3d84657fd4e36282e32c099d048bbe6b68: https://github.com/openai/math/tree/231fff3d84657fd4e36282e32c099d048bbe6b68. README, history and complete CONTENTS.md were read. README reports 736 manuscripts in 376 families; 376 headings parsed. The latest observed public update is the Dec 4 six-manuscript Family 381 release (UTC repository commit Dec 5). A deliberately narrow keyword screen yielded 18 candidate IDs: 093,139,215,216,218,221,227,232,234,265,267,268,269,271,282,305,315,381. This is a shortlist, not a claim all relevant families have been found. Family 381 methods already treated in prior packets.
- Five SciSpace queries returned 15+15+15+15+12=72 records/record IDs on (1) constructive Wilson RG and weak coupling, (2) boundary influence / Gibbs stability, (3) localization and functional inequalities, (4) non-Abelian gauge mass/loop identities, (5) countermodels and scale. Different versions can refer to the same paper. Not 72 full papers read. The returned metadata/excerpts include recent claims of full solutions; such unreviewed claims are quarantined and not theorem inputs. Additional web searches checked targeted references below.
- Actual focused proof excerpts: 15 source windows across six public model-produced manuscripts, fixed 231fff3d84657fd4e36282e32c099d048bbe6b68; precise files/lines and blob hashes below. Not full proof verification. Haldane manuscript selected for future reading; the build/sections path query failed and its actual proof not read in this pass. No private model weights, unpublished reasoning or direct invocation.

## Actual read source windows (public model-produced manuscripts)

All under https://github.com/openai/math/blob/231fff3d84657fd4e36282e32c099d048bbe6b68/preprints/<folder>/build/sections/<file> .

1. Sharp-mass-bounds-for-the-two-dimensional-O4-model-September-23-2026
   - comparison.tex 1–95,96–205, blob 5a413483d8a228b4f368360d461cc21dd9f2c7bc
   - assembly.tex 1–135,136–245, blob 9413d4edbee0241aebdfa7fe92b21b78862bc2e6
   - physical.tex 1–100, blob 7d1819d9f743f68d05a4e86bcc7621dd4228a264
   Extraction: exact mandatory covering, activity bounds with absence flags in support, relative comparison and exceptional sets for both actual laws; matching with fixed terminal parameter; log partition scalar cancellation; dense vector spectral identification. All premises must be separately proved for Wilson.
2. Exact-mass-asymptotics-for-the-two-dimensional-O4-lattice-model-October-5-2026
   - 07-matching.tex 1–90, blob c48130ff3cc42e31f14d44aac9bc0778dff17dcf
   Extraction: helicity matching requires response derivatives, not differentiating an uncontrolled partition-ratio error.
3. A-spectral-gap-throughout-the-high-temperature-Sherrington-Kirkpatrick-phase-September-24-2026
   - stability.tex 1–100,101–190, blob bf1a400dba38a3a0d8cacaabcde3f1ef9238e255
   - residuals.tex 1–85, blob c90f0abdb2e6af1bb20b66cbd8f1671eb78a4d92
   - entropy.tex 1–100, blob 559d6f5a678b2c819355bd8ba23f71877a7aad78
   - consequences.tex 1–100, blob 04626a1ac579b1a13bec38a333faea6ee2ae2767
   Extraction: approximate-root stability with perturbed Hessian/diagonal variance, fixed-depth residual selection and squared-source weights, strict entropy comparison and covariance estimate. Requires particular high-temperature random SK inputs. No such stability event assumed in Wilson.
4. Uniform-Stability-of-the-Spherical-Laughlin-Gap-October-5-2026
   - 08-stability.tex 1–90,91–175, blob 3a275d3dc0472589c204713c6864a00207866178
   Extraction: local commutator closure and energy descent to obtain best-constant bound K<=C+C sqrt K; ground-space transport. Starts from known gap and special energy descent, not a mechanism that proves an arbitrary gap.
5. Essential-Singularity-of-the-Correlation-Length-in-the-Planar-XY-Model-October-5-2026
   - trajectory.tex 1–100, blob 463ec52f15aae961f87493157177523bb3d7ee7f
   Extraction: derivative of genuine temperature trajectory along relevant direction, separate torus initialization, absolute scale and remainder. No Wilson identification of BKT flow.
6. The-Mezard-Parisi-formula-for-diluted-spin-glasses-September-23-2026
   - decorrelation.tex 1–95, blob 453c0d45f4d34ecbd3012c2ab4d4de217cc8b8ea
   Extraction: finite overlap identity plus average over well-separated branching depths, explicit error order. Requires actual overlap identities; not an independence theorem for gauge blocks.

## External anchors and triage

**P0: directly aligned with COL-96/97 or exact matching.**

- Yang–Mills group, public review repo https://github.com/yang-mills-group/YM/tree/319ecd5274241200b27bb5b143a59133fd670ea6. Read README, submissions/openai-20261028/docs/checks.md, submission README and rerun.md, docs/examples/README.md. Nov 10 assessment (as summarized by group): October submission constructs a Wightman QFT scaling limit of 4D Wilson lattice gauge theory for any compact simple group; does NOT establish unique infinite-volume limit or mass gap. Nov 4 submission has Nov 25 summary and initial AI-generated draft reports; Alpöge–Sussman Nov 15 work in progress. Do not claim an independent audit of all submissions. The group’s formal interface binds lattice family, extracted limit and witness, but scalar OS check, selected registered operator space, calibration and positive lattice probe do not themselves supply intrinsic continuum mass. Need exact phase/scale/full dense physical source comparison. This round did not run Lean/Comparator.
- Misumi arXiv:2612.00849v1 (Dec 1): https://arxiv.org/abs/2612.00849 . Actual fixed-N twisted geometry and limits examined via HTML; author reports rigorous weak-coupling gap and neutral binding. Prioritize large-field proof and its N constants. Not accepted here as an ordinary 4D gap.
- Bałaban 4D lattice gauge RG small/large-field and polymer analysis, CMP 109 (1987), 116 (1988), 122 (1989); source search and metadata, selected summaries only. Candidate for actual bulk/boundary relative comparison at matched scales. No import of ultraviolet stability as infrared mass.
- Caputo–Parisi, Block factorization of relative entropy via spatial mixing (2021), DOI 10.1007/s00220-021-04237-1; Blanca–Caputo–Sinclair–Vigoda, Spatial Mixing and Non-local Markov Chains, https://arxiv.org/abs/1708.01513. Candidate auxiliary factorization from proved mixing premises; need true compact gauge law and physical transfer, not an auxiliary scan rate.

**P1: actual comparison methods, conditional or alternate geometry.**
- Shen–Zhu–Zhu, strong coupling LGT (https://arxiv.org/abs/2204.12737): strong-coupling functional estimates only.
- Chatterjee, confinement and center symmetry (https://arxiv.org/abs/2006.16229): conditional relation; not a full gap at weak coupling.
- Chatterjee, SU(2) Yang–Mills–Higgs scaling (https://arxiv.org/abs/2401.10507): uses Higgs and specified trajectories, not pure Wilson.
- Bauerschmidt–Bodineau multiscale Bakry–Emery/SG, Bauerschmidt–Dagallier phi^4 (https://arxiv.org/abs/2202.02295): actual RG-dependent covariance or susceptibility, no arbitrary nonabelian effective-action transfer. Chen–Eldan localization (https://arxiv.org/abs/2203.04163): localization schemes, cannot omit genuine collective hypothesis.
- Tomboulis/Yaffe center-flux inequality and Kanazawa's discussion: reflection positivity and flux vs boundary effects. Confinement/area-law statements not equivalent to the entire vacuum-subtracted spectrum.
- Kazakov–Zheng finite-N lattice gauge bootstrap, JHEP 03 (2025) 099: loop equation and positivity, finite moment bounds; need certified full physical-source coverage and uniform time decay.
- Guth 1980 Villain U(1) nonconfining phase; use F6 shadows and massless comparison with correct action. Nonconfinement alone not proof of every sector's gaplessness; high-dimensional mean-field/simulation papers not rigorous universal 5D masslessness.

**Quarantine:** contemporary purported full proofs from abstract searches, incomplete hypotheses, and phase-specific/strong-coupling results without uniform refinement. Do not substitute publication status or AI manuscript provenance for a verified theorem. No universal absence-of-proof claim follows from this screen. Candidate F6 controls remain mandatory; Clay's public problem listing still unsolved at time checked.