# Frontier capability cards M23–M29 (2026-12-04)

Scope: distillation from public mathematical papers, their disclosed research workflows and formalization repositories. No access to internal weights, unreleased attention maps, hidden chain-of-thought or model runtime. Model names below are author-reported provenance, not a claim that such models were invoked in this Chat session. Each mechanism is separated from the missing Wilson hypothesis.

## M23 — Certificate scheduling and preserving failed milestones

Source: Khanna–Putterman–Song, [A Deterministic Linear Time Algorithm for Minimum Spanning Tree, v1](https://arxiv.org/html/2611.31187v1), Nov 23, especially §§1.2,1.4,3.3–3.6. Public artifact repository [DLMST](https://github.com/Louiealbp/DLMST/tree/0072335716b145032b418760883daed2a89809db). Authors report extensive Astra 6.2 assistance, independently checked and simplified. Read final technical overview, scheduling and provenance; enumerated all ten IntermediateMSTs and seven OptimalMSTs PDF artifacts; raw PDFs unavailable through the retrieval route, NOT individually read.

Mechanism: replace a large graph by contracted representatives/portals, but attach an exact certificate of which original edges are supported. Split into blocks and rounds; a single edge acts once per level. Count the admissible compressed histories rather than all inputs, then choose a universal schedule by a probabilistic existence bound over those histories and a small discriminating set. Early near-linear bounds successively improved through several iterated inverse functions. The final solution reuses the historical results rather than throwing them away.

Transfer: design multi-scale innovation comparisons where a conditional move has a defined support, overlap budget and original-action witness. Keep each weak-stage constant and attempt recursion instead of optimizing one isolated local price. Need a real Wilson compression bound on admissible histories and source-weighted covariance; a graph certificate count is not such a bound. Failure control: a finite net without a stable extension to all physical states may miss a slow direction. No deterministic linear-time sampler claim.

## M24 — Rigidity by amplified local crossings and sparse-exception annihilation

Source: Bou-Rabee, [Stationary harmonic functions on lattices are constant](https://arxiv.org/abs/2611.39828), announced Dec 1; [Lean companion at 0d774cb8](https://github.com/nitromannitol/stationary-harmonic-lean/tree/0d774cb8afb717358436b49bfb8ded0356a3f3db). Repository README explicitly describes the main argument and the formalization scope; no independent Lean build here. Author reports Gemini 4 Carbon idea proposals, GPT-6.2 Astra completion/checking loop.

Mechanism: deterministic growth from a positive density of sign-changing edges, using low-degree polynomial approximation to harmonic functions. If large values are confined to too few exceptional sites, multiply by a polynomial vanishing on them and force too many sign crossings for the available degree. The resulting large values occupy positive density, so stationarity can contradict the tail without moment assumptions.

Transfer: seek a deterministic multiscale estimate that prevents all physical innovation from hiding in a sparse bad-column set. A successful Wilson analogue must supply a substitute for large-scale analyticity and a degree/exception budget on the actual normalized physical state. The paper itself gives nonconstant stationary solutions for uniformly elliptic random conductance models in dimensions >=3. Thus stationarity and local uniform prices alone cannot prove the desired rigidity. Do not transplant the lattice harmonic theorem to non-Abelian transfer eigenstates.

## M25 — Intrinsic metric adapted to the observation

Source: Aiger et al., [Hadwiger's Covering Conjecture in Three Dimensions, v3](https://arxiv.org/abs/2611.32334v3), Nov 27 revision. Read geometric proof outline and short-curve lemma; author-reported Gemini 4 Carbon contribution and Lean companion, not rebuilt.

Mechanism: choose an affine-normalized half-difference body, measure boundary curves in its own Minkowski metric, and divide a controlled-length curve into short arcs for illumination/covering. The auxiliary metric makes the actual geometric cost additive, rather than imposing a Euclidean distance unrelated to the covering task.

Transfer: use conditional Dirichlet/score metrics for collective gauge-coordinate moves; only use an intrinsic length if its relation to the original physical inverse price is proved. No direct covering number bound for Wilson states follows. In particular the normalized product-fibre variance need not be controlled by coordinate diameter.

## M26 — Freeze the dual witnesses; account for cross terms by positivity

Source: [Quantum Negativity Is Monogamous, v1](https://arxiv.org/html/2611.40361v1), Nov 30. Read proof and AI acknowledgment. The paper reports the squared-negativity inequality for finite-dimensional pure tripartite states. The disclosed roles are Gemini copositive reduction and Claude row-based domination.

Mechanism: freeze negative eigenspace witnesses and scalar weights before estimating cross terms; use projector inequalities to pay off-diagonal contributions by available diagonal budget. The cone in the proof is not automatically the Hermitian PSD cone of our full Gram table.

Transfer: for a positive contraction L and orthogonal blocks Π_i with sum I, exact identity sum_(j≠i) L_ij L_ji <= L_ii-L_ii² follows from L²<=L. Use it to certify the *entire* quadratic innovation form, not favorable marginal signs. Small cross terms and strong diagonal do not give a gap without an actual uniform diagonal/coercivity estimate. No quantum entanglement theorem is invoked in the Wilson proof.

## M27 — Positive rational moment integration

Source: [positive rational quadrature note by Darij Grinberg / Astra-assisted research](https://darijgrinberg.gitlab.io/algebra/quadrature-gpt.pdf), Nov 25; read the note's subdivision mechanism. The interval integration-preserving subdivision A_N reduces the leading monomial by N^-d. A corrected polynomial lowers degree; aligning the old support with subdivision nodes absorbs signed correction weights, retaining positive rational quadrature.

Transfer: COL-19 uses a DIFFERENT convex-moment existence argument for S³ and exact orbit weights. Local positivity and rational moments are retained. Executed rules degree 7,13,19. Not an extrapolation of the interval recursion to spheres, not an efficient high-degree tensor contraction, not an actual continuum seed.

## M28 — Joint fibre/coarse variance accounting

Source: Bhattacharjee et al., [One Cube Estimate Implies the Yang–Mills Mass Gap, v7](https://hexagonmath.org/2610.00341v7), 385 pages, [PDF](https://hexagonmath.org/pdf/2610.00341v7). Read selected split, coarse smoothing and concluding sections; not full proof audit. Version metadata on the landing page and PDF dates are not identical; pin v7 rather than assuming a publication day. Authors report multiple AI systems and Lean certificates for parts; no independently replayed formalization here. Their beta normalization differs from ours.

Mechanism: control the true fibre fluctuation and coarse conditional mean jointly by one fine energy budget. Separate bounds may pay the same energy twice; the split has the schematic form E Var(f|C)/C_A + E_coarse(E[f|C])/C_B <= E_fine(f). The authors state the required estimate along the whole tuning remains open, as does nontrivial continuum existence for their construction. They report coarse-path Haar smoothing and a finite torus scale range, not a uniform infinite-volume weak-coupling bound.

Transfer: combine our previously derived private-path low-band exclusion with product-preserving Wilson conditional moves. COL-18 obtains a near-full fibre variance lower at the chosen physical scales and an explicit priced fibre operator. Need the actual relative fibre response gamma_a/a>0 on the physical low band; no proof obtained. This is an alternative target to a full coarse Poincare estimate, not the One Cube theorem with its hypothesis removed.

## M29 — Trace proof digestion and all-spectrum accounting

Source: Sirui Lu, [Bridging Gaps with Tensor Networks: From the Haldane Gap and Beyond](https://arxiv.org/abs/2611.11049), selected introduction/technical setup. Reports improvements and broader examples of the positive trace bootstrap; no independent verification of all model claims.

Mechanism: extract positivity and trace identities underlying a model-specific bootstrap rather than retain unnecessary microscopic complexity. Prior Haldane Q4/CORNER-PURITY and flux selector remain conditional on actual physical seed. 

Transfer: COL-20 uses a late excited-trace ratio and an explicit microscopic entropy budget. The trace gives every excited finite-box eigenvalue weight one. Unlike a finite source dictionary, this route does not lose a tiny source overlap. But the actual normalized trace contraction and thermodynamic/continuum control remain unproved; explicit entropy budget can be prohibitively large.

## Additional GRH follow-up

Baiying Liu [written Dirichlet GRH proof v2](https://arxiv.org/abs/2611.38136v2), Dec 1, 698 pages. Read outline and selected common-main-term sections, not all pages. The earlier A/B/C and dimension-budget method remains relevant: combine the two covolume estimates in compatible dimensions so a common nonnegative term cancels with the correct sign. The written v2 expands the scope of the prose reconstruction; this is not a new independent verification of every theorem. Public [Lean GRH](https://github.com/lsernau/grh-lean/tree/72fead102f663d5c7a407964a13dc0cf9d977207) and [Sutherland's verification page](https://math.mit.edu/~drew/grh/) remain fixed references. Keep machine checking, authors' claims, and broad peer review separate.

MST and stationary harmonic work particularly support a research protocol of: candidate construction → exact witness → independent counterexample or validation → retain all useful partial improvements → new iteration. We can apply the protocol without pretending to run private internal models or know their internal attention.
