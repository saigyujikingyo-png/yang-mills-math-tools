# ETD41-IR — primary sources and actual reading scope

Date: 2026-12-09. These are source cards for the five linked returns in
`TRIGGERS.md`. A primary source supplying a mechanism is not an independent
verification of this report, and a source's Gaussian or linear-algebra
theorem is not automatically a theorem about the interacting Wilson model.
The new adapted arguments and all normalization/scale changes are written
in `REPORT.md`. Analytic status remains **PROVED-DRAFT**.

## Inherited repository material — zero new event credit

- Original `AGENTS.md` and `RESEARCH-WORKFLOW.md` were read. The exact
  initial root-supplied baseline is
  `e1a424c19cc205fcf4473c560eec08178b52f046`.
- ETD39's full thermal-charge and neutral-product obstruction was supplied
  and read. The present results do not use its full-window reflection
  positivity claim: they use the actual finite planar graph and the
  separately proved fixed-graph cold limit.
- ETD38 `spatial_kinetic/REPORT.md`, complete SK1 and SK2 proof sections,
  and its `SOURCES.md` were read. SK1's fixed-graph norm convergence, SK2's
  planar sine spectrum, their SO(3) physical spectral restriction and
  earlier SC5/SC6 provenance receive **count zero**. The new question is
  actual trial-state alignment, its preparation scale and a concrete repair.
- ETD36 `ETD36-KINETIC-TILT-SPATIAL-CUT.md` R1 was reread for the separate
  BW3 cross-review. Its Bessel derivative inequality is inherited, not a
  new result here.
- Later concurrent ETD40-PKR main report and OPEN-INPUTS were read in full,
  at proof `379d88ab` / live `877e75fc` supplied by the root. Its positive
  native residual, energy admission and fixed off-well node obstruction
  are preserved. This stream did not audit the PKR subproof files or
  programs. Intake receives **count zero**.

## IR1 — exact Gaussian gluing is an entire-boundary integration

**N. Reshetikhin and B. Vertman**, *Combinatorial Quantum Field Theory and
Gluing Formula for Determinants*, arXiv:1403.6170v2.

- Primary full text: <https://arxiv.org/pdf/1403.6170>
- Published DOI: <https://doi.org/10.1007/s11005-015-0744-3>
- Actually read: the complete Theorem 6.1 gluing proof in section 6
  (printed page 21), including its boundary integration, and the following
  explicit Gaussian boundary integral. The proof uses the full common
  boundary variable, Fubini and the correct quadratic normalization.
- Trigger: a fixed number of actual transfer layers might restore local
  magnetic correlations but still lose a volume-dependent determinant.
- Return: IR1 integrates the full matrix Schur complement and keeps the
  normalization, producing exact overlap and Rayleigh products. The
  finite-dimensional Gaussian calculation is shown independently in the
  report and checked with non-diagonal rational covariance matrices.
- Scope: no continuum determinant gluing theorem or Yang–Mills gap is
  imported. The source is methodological, not an audit of our adaptation.

## IR2 — energy quality and vacuum alignment require separate tests

**C. Mora and X. Waintal**, *Variational wave functions, ground state and
their overlap*, arXiv:cond-mat/0703004v2.

- Primary full text: <https://arxiv.org/pdf/cond-mat/0703004>
- Actually read: equations (3)–(5), the complete imaginary-time partition
  function proof of equation (4), and the adjacent gap/overlap discussion
  including equation (7). Later model applications were not fully audited.
- Trigger: IR1's Rayleigh fraction appears to recover at a smaller slab
  depth than its vacuum overlap. A good energy estimate cannot be used as
  vacuum-direction certification without a gap scale.
- Return: IR2 supplies the two asymptotic exponents with their common
  exact coefficient, and compares overlap with the actual Rayleigh
  deficit to prove failure of the complete deflation quotient. It does
  not infer failure solely from a small overlap.
- Scope: the general warning about overlap versus energy is prior art;
  the specific actual-Wilson cold-family products, rates and certificate
  obstruction are the adapted result. No source claim of a Yang–Mills
  infrared mass is used.

## IR3 — the spectral lower endpoint controls the preparation scale

**M. Cramer and J. Eisert**, *Correlations, spectral gap, and entanglement
in harmonic quantum systems on generic lattices*, arXiv:quant-ph/0509167v3.

- Primary full text: <https://arxiv.org/pdf/quant-ph/0509167>
- Actually read: the complete Lemma 1 proof on range of matrix powers,
  and the complete section 3.1 proof of Theorem 1 (printed pages 12–14).
  Theorem 2's proof was also read as context. The dependence on the
  spectral endpoint and analytic matrix functions was inspected directly.
- Trigger: IR2 needs an actual depth with a paid complete-space margin,
  and a control showing why the same depth is unnecessary at fixed
  positive lattice mass.
- Return: explicit depth 2(L+1) gives a full physical deflation quotient
  at most 1−1/(L+1); a massive Gaussian comparison needs logarithmic
  preparation depth at fixed lattice mass. The massive control is part
  of this return, not a separate event.
- Scope: the source's harmonic locality theorem is not transplanted as
  a Wilson mass-gap assertion. The original planar gap is inherited
  SK2 and receives no new credit. Physical versus lattice mass units are
  kept explicit in the report.

## IR4 — fixed polynomial range cannot reproduce the infrared square root

**M. Benzi and N. Razouk**, *Decay bounds and linear scaling algorithms for
approximating functions of band matrices*, author technical report
TR2007-003; later ETNA publication has the title *Decay bounds and O(n)
algorithms for approximating functions of sparse matrices*.

- Primary author report:
  <https://www.cs.emory.edu/technical-reports/techrep-00021.pdf>
- Actually read: complete Theorem 4.1 proof and the immediately preceding
  matrix-power/range induction, plus the cited polynomial approximation
  statement. The original proof of Bernstein approximation itself was
  not read and is not claimed as an independently audited input here.
- Mechanism retained: polynomial degree controls graph range; analytic
  approximation constants depend on the spectral domain.

**A. Shadrin**, *Twelve Proofs of the Markov Inequality*, author manuscript.

- Primary author manuscript:
  <https://www.damtp.cam.ac.uk/user/na/people/Alexei/papers/markov.pdf>
- Actually read: complete section 4.1 first-derivative Theorem 4.1 proof,
  printed pages 35–36, and Comment 4.2. Its earlier Zolotarev extremal
  classification was not fully re-audited in this stream. The classical
  Markov inequality itself is standard prior mathematical input.
- Trigger: replacing the thick slab by a bounded-range quadratic
  precision silently replaces a square-root low-frequency behavior by
  a polynomial that vanishes at zero.
- Return: an explicit overlap obstruction whenever the degree is
  o(sqrt(L)) under the stated uniform ultraviolet cap, plus extensive
  Rayleigh loss for fixed degree. Every ansatz restriction is stated;
  this is not a no-go for arbitrary tensor networks or local circuits.

## IR5 — positive rational construction with a whole-state relative budget

**A. Bonito and J. E. Pasciak**, *Numerical Approximation of Fractional
Powers of Elliptic Operators*, arXiv:1307.0888v2.

- Primary full text: <https://arxiv.org/pdf/1307.0888>
- Actually read: complete section 3.3, including the analytic strip,
  infinite trapezoidal estimate, both truncated tails, Lemma 3.4 and
  Remark 3.1; complete finite-dimensional functional-calculus proof of
  Theorem 3.5; Theorem 2.1's integral proof was also read.
- Trigger: IR4 leaves a genuinely nonlocal square root, so a finite-range
  replacement cannot be assumed. We need a concrete coherent precision
  and an error small enough for the entire state and the physical gap.
- Return: IR5 proves its own p=1/2 relative scalar estimate by the
  Fourier transform of sech and Poisson summation; chooses a relative
  precision tolerance of order L^(−3/2); and pays the resulting whole
  Gaussian overlap, Rayleigh and complete physical deflation errors.
  The O(log^2 L) shifted solves are positive and global. They are not
  independent local blocks and no solve/runtime cost is concealed.
- Scope: no finite-element convergence theorem or source uniform
  absolute error is imported and divided by a vanishing spectral
  endpoint. The report gives the needed relative proof directly.

## Discovery-only and unsuccessful routes — no proof credit

- SciSpace was queried for Gaussian vacuum, Dirichlet-to-Neumann and
  square-root boundary kernels. It returned, among others, the
  Reshetikhin–Vertman primary paper. This was discovery, not verification.
- Stinga–Torrea, arXiv:0910.2569v2: the introduction, Theorem 1.1 and
  displayed fractional-power formulas were read. The full proof was not
  read, and no theorem from that paper is used.
- Lin–Tong, arXiv:2002.12508v3: introductory assumptions were read; no
  complete proof read and no imported result.
- A PMC rendering of an exponential-node-clustering article was blocked
  by a verification page. Its proof was not read. Bonito–Pasciak's
  accessible original full text supplied the successful alternative.
- This stream does not claim a new complete three-laboratory or community
  proof intake, Lean validation, interval arithmetic, external human
  review or independently run different-model review. Those statuses
  must be reported separately by the integrator.
