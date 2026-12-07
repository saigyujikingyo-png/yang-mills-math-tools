# CARD-OAI381-GLUING-SWEEP — audited scope and paid Wilson return

## Provenance and evidence status

Repository `openai/math`, full commit `14ea6cac63e09eabec378c78c21b8c106640cc33`; Git commit timestamp 2026-12-05T00:56:16Z. Manuscript folder: `preprints/Gluing-sweep-operators-and-skein-width-in-dimension-four-December-4-2026/`. `paper.pdf` blob: `2dab3133877991780e3b116c027013fd14532d73`; build tree: `13db6be3c784cc67c9ef34bc8cfa0936f838f410`. The source was read from public LaTeX files because the raw-PDF web retrieval failed. No missing abstract was silently substituted for a proof.

Primary files read: `build/F-integrate.tex`, `build/F-sweep.tex`, `build/F-pack.tex`; supporting `F-intro.tex`, `F-weight.tex`; `lean/docs/381.md` and the comparator challenge. No independent kernel replay was performed, and this audit does not validate the full topology manuscript.

## Exact source structures needed by this project

**Integration (`thm:integration`).** In characteristic zero, signed framed gl_2 disk/tangle categories and their derived coends implement cutting and pasting, with grading shifts, product collars, compatible lifts when retained, and reflected backgrounds. Ordinary transverse fillings enter at bar length zero. The source does not supply a positive Haar measure or a bounded Hilbert-space operator.

**Sweeps (`eval:sweeps`).** Let Q be a compact oriented connected surface, with finite primary colors and weights z_i, D(u)=product_i(u-z_i), and 2 invertible. On a page with boundary, T_g lies in the D-adic meromorphic completion of cohomological endomorphisms. Coefficients commute. The trace relation is

    T_1=2,
    T_g T_h T_j - T_g T_hj - T_h T_jg - T_j T_gh
                 + T_ghj + T_gjh = 0.

The paired operator P_g=T_g T_{g^-1} preserves lifts and also exists for closed Q. Total residues are compatible with collisions of weights; left and right residue actions on Hom cohomology differ locally nilpotently. For a simple loop and balanced plain wires at separated weights, the paired pole at color i has order at most m_i; its leading coefficient is an isomorphism **in the Verdier quotient by smaller-width factorizations**, with the specified grading shift. That quotient is not an orthogonal projection with a quantitative norm remainder.

**Width (`F:width`).** The exact estimate and quantifiers are in SW1-RESULT.md. Its bound is exp[C n^2 log(2+n)]-1 for global total width n, with triangulation-dependent C. The proof counts matchings, crossing resolutions and positive-degree bar arrows; it is not a numerical rank theorem for a Wilson transfer kernel.

## Lean boundary

`lean/docs/381.md` identifies a different torus-filling/monopole-count route to the advertised smooth-Poincare statement and expressly separates it from companion arguments. It does not identify a Lean theorem implementing `F:width` or `eval:sweeps`. The comparator file is a target-statement stub. Neither the stub nor the index establishes a replayed Wilson theorem.

## Assessment

**PARTIAL / ADOPTABLE-AS-METHOD:** retain the separation of global width, local generators, interface gluing, and explicit degree/length accounting. It suggests demanding a concrete discarded-mass budget rather than calling an interface finite-dimensional.

**REFUTED-FOR-TARGET, for the proposed direct inference:** bounded local spin/skein width cannot by itself yield a lattice-spacing-uniform finite-rank neutral Wilson interface. SW1 proves an actual Wilson 2^M rank lower bound already at local spin 1/2. SW2 quantifies the retained spectral mass and the missing magnetic/source comparison price. This does not refute the topology theorem or a genuine physical coarse compression obtained by further dynamical input.

**New constructive return:** SW3 supplies a source-uniform positive polynomial approximation with an explicit all-spin remainder, common-normalization affinity comparison, and (under symmetric-kernel hypotheses) a GCCR norm error. It is not attributed to Family 381. It turns a finite computation into a correctly priced certificate; it does not manufacture the missing class overlap.

## U(1) guard

Raw neutral loop-rank growth and the positive exponential approximation also hold for U(1). Accordingly they are safeguards and numerical certification tools, not the nonabelian mechanism. A lower bound on the true coarse SU(2) class overlap must still identify its U(1) failure point.

## Reproduction

Run `python sweep_checks.py` in this directory. `SW-CHECKS.json` records exact rational tail bounds, character-fusion identities, and Bessel interval checks. Finite exact arithmetic, manuscript arguments, source retrieval, separate-agent review and Lean replay remain distinct statuses.

## Primary URLs

- https://github.com/openai/math/blob/14ea6cac63e09eabec378c78c21b8c106640cc33/preprints/Gluing-sweep-operators-and-skein-width-in-dimension-four-December-4-2026/build/F-integrate.tex
- https://github.com/openai/math/blob/14ea6cac63e09eabec378c78c21b8c106640cc33/preprints/Gluing-sweep-operators-and-skein-width-in-dimension-four-December-4-2026/build/F-sweep.tex
- https://github.com/openai/math/blob/14ea6cac63e09eabec378c78c21b8c106640cc33/preprints/Gluing-sweep-operators-and-skein-width-in-dimension-four-December-4-2026/build/F-pack.tex
- https://github.com/openai/math/blob/14ea6cac63e09eabec378c78c21b8c106640cc33/lean/docs/381.md
