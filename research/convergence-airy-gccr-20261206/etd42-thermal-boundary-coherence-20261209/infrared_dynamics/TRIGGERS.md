# IR attack sequence — coherent dressing must resolve long spatial modes

Date: 2026-12-09. Root-supplied live baseline: `e1a424c19cc205fcf4473c560eec08178b52f046`.
Gate: `P1-ACTUAL-THERMAL-BOUNDARY-DRESSED-GLUING`.

This stream first read ETD39 and the complete existing SK1/SK2 proof. The
fixed-graph cold spectrum and its planar soft mode are inherited, **count zero**.
No target four-dimensional joint weak-coupling/refinement result is assumed.

1. **IR1 — actual slab dressing.** Initial attempt: use the actual magnetic
   seed and repeatedly apply the actual Wilson transfer, retaining every
   crossing face. Obstacle: a locally plausible positive seed and a fixed
   number of exact layers do not supply a volume-uniform Perron denominator.
   Read Reshetikhin–Vertman's complete §6 Theorem 6.1 gluing proof and following
   Gaussian boundary integral. Return: solve the entire cold slab Schur
   recursion, including its determinants; obtain exact full-vacuum overlap
   and Rayleigh products, and prove fixed-depth extensive loss. This is a
   trial-state result, not a re-count of SK1's spectral limit.

2. **IR2 — excellent energy can still deflate the wrong direction.** The IR1
   products suggested that a growing but sublinear slab might already restore
   the Perron Rayleigh fraction. Obstacle: that quantity need not measure
   alignment with the actual vacuum on a graph with soft collective modes.
   Read Mora–Waintal's complete proof of their imaginary-time overlap formula,
   equations (3)–(5), and the associated gap/overlap discussion. Return:
   prove two distinct mesoscopic asymptotics and a specific family with
   Rayleigh fraction tending to one but a deflated certificate strictly
   greater than one. The source's general energy/fidelity distinction is
   credited; the Wilson cold-family rates and the failed certificate are
   the adapted result.

3. **IR3 — pay the actual preparation scale.** IR2 rules out a shallow
   preparation even after its Rayleigh denominator looks excellent.
   Obstacle: determine a concrete depth that really repairs the complete
   physical deflation, and distinguish its scale from a massive control.
   Read Cramer–Eisert's complete Lemma 1 and Theorem 1 proof, including the
   role of the spectral lower endpoint in matrix-function localization.
   Return: an explicit linear-depth whole-physical-space certificate, an
   actual finite-beta fixed-graph lift, and a massive Gaussian control with
   logarithmic preparation depth. The old planar spectral gap itself and
   the massive-control specialization add no separate events.

4. **IR4 — finite spatial range is not a replacement for that depth.**
   Attempt: bypass a thick slab by a bounded-range quadratic Wilson cold
   dressing. Obstacle: its gauge-compatible polynomial precision has the
   wrong infrared order. Read Benzi–Razouk Theorem 4.1 and its complete
   polynomial/range proof, and Shadrin §4.1's first-derivative Markov proof.
   Return: a quantitative range/overlap obstruction for the explicitly
   stated uniformly ultraviolet-bounded polynomial ansatz, plus fixed-degree
   extensive Rayleigh loss. This does not exclude arbitrary tensor networks,
   rational kernels, or all local circuits.

5. **IR5 — constructive multiscale repair.** IR4 leaves a nonlocal square-root
   precision, whose dense eigendecomposition would not give a useful
   concrete boundary construction. Read Bonito–Pasciak §3.3 in full,
   Lemma 3.4 including its preceding analytic-strip and tail proof, and
   Theorem 3.5's finite-dimensional functional-calculus proof. Return:
   a positive shifted-resolvent approximation with an explicit relative
   error bound, paid whole-wavefunction normalization and complete physical
   deflation. It uses O(log^2 L) *global* shifted solves. The nonlocal solves
   carry the long-distance coherence and do not generate a non-Abelian mass.

All five are linked returns to the same dressing problem. They are not five
independent models or outside reviews. Formula checks, asymptotic numerical
checks, source reopening, fixed-beta lifting corollaries, the Maxwell/massive
controls, and publication each count zero. Root integration may reduce the
count if a genuinely overlapping concurrent proof is found.

The sources, exact reading scopes and limitations are in `SOURCES.md`.
