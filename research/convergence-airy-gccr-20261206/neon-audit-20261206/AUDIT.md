# Execution, proof review and provenance

2026-12-06. This packet audits the two user-supplied Neon reports and advances
their finite mathematical interfaces. It does not certify a four-dimensional
mass gap, an interacting Monte Carlo threshold, or an external analytic
preprint in full.

## Repository and collaboration provenance

- Initial inspected repository head:
  `fbeed8abdbeffeca1d283eb0dbfeedc198a72821`.
- Concurrent contributions discovered during work:
  `a785bbf1e1114f64a0f66fa4aae70da12fd12a28` and
  `5859f7263eeb60b63a3e9a436ab2bbbc879a26d1`, then
  `0ceaf690e7ee59db4f92aeab4e5673ad281f459b` and
  `8cf679728bd31876bb729901c3f55a09fbf61bbe`.
- The local research checkout was fast-forwarded to the latter before
  integration. The concurrent NEON-FUSION document and scalar program were
  read and retained; its program was rerun. An additive follow-up notice
  records the doublet correction and the newly reproduced tetrahedral data.
- Before publication another fast-forward retained NEON-DC01-DC02 and its
  scalar controls. Root and an internal independent H3 reviewer checked the
  coordinate-subgroup seam-pairing proof. The replay passed, and the new
  projected comparison is integrated in UPSTREAM-DC01-INTEGRATION.md.
- Three internal work streams independently handled H1, H2 and H3. Root
  derived the coarse-clock endpoint operator and midpoint compactness
  lemma, read the supplied proofs, and reran all local programs. A separate
  internal mathematical review checked the H4 formulas and the compactness
  argument. These are internal reviews, not external Fable/Gemini sessions.
- The latest user steering was incorporated into DC-01 projection checks,
  the periodic odd-flux construction, Casimir/scale calculations and the
  revised handoff. No message was sent to an external collaborator.

## Actual execution

Runtime: Python 3.12.16, SymPy 1.14.0, NumPy 2.3.5, SciPy 1.17.0,
mpmath 1.3.0. All recorded scripts ran without `-O` and without bytecode
writes. The root replay completed successfully for **11 programs** and
compared **994 output leaf values** with their independently recorded data.

| Program | Evidence actually checked | Scope |
|---|---|---|
| `tetrahedral_fusion_audit.py` | Normalized 3j/CG contractions, Hermitian entries, negative cycle products and counts | Exact symbolic local algebra |
| `tetrahedral_single_face_diagnostic.py` | Negative entries of exponentials and the recovered 9.25%/three beta top-root ratios | Double-precision finite-cutoff diagnostics |
| `tetrahedral_full_spectrum_diagnostic.py` | All four K4 faces and all six representation labels, 47/570 dimensions | Exact entry symmetry followed by floating finite spectra; no infinite tail |
| `signed_shadow_controls.py` | Signed four-cycle, balance/antibalance, weighted identity and perturbations | Exact symbolic countermodels plus labelled floating diagnostics |
| `h2_exact_checks.py` | Cube anchor, 24-dimensional Fraction LDL, path-dephasing identity | Exact rational finite-graph checks |
| `twist_purity_diagnostic.py` | Two flat orbits, 13,056 twisted plaquettes, adjoint signs; oscillator sums | Exact integral-quaternion algebra; floating free sums separately labelled |
| `coarse_clock_controls.py` | Gaussian clock normalization, hidden-bit residual and Schur budget | Exact Fraction controls |
| `odd_flux_and_cutoff_checks.py` | Center action on every plaquette for L=2,3,4,5; winding character; singlet and K4 counts | Exact integers and Fractions; no magnetic invariance claim |
| `dc02_minimal_local_sector.py` | Simple `(1/2,1/2,0)` spoke sector, 12 states, 5 positive/0 negative four-cycles | Exact symbolic local calibration |
| `h3_casimir_scale_check.py` | Ewald expression, analytical tail budget, coupling normalization and measurement arithmetic | Exact rational coarse tail gate; 60-digit arithmetic, no outward rounding |
| `dc01_projection_checks.py` | Same-space strictly positive kernels, exact sector spectra, projectors and trace identities | Exact Fraction counterexample; logarithmic/threshold decimals labelled floating |

The three-dimensional/twisted finite examples are controls of specific
inferences. They are not substituted for the original isotropic four-dimensional
Wilson family.

### What root replay verifies

`replay_neon_checks.py` launches fresh `python -I -B` processes. Exact scalar,
string and rational outputs must agree exactly. Outputs explicitly marked
as floating diagnostics use relative replay tolerance `1e-11`, absolute
`1e-13`; runtime fields are ignored. This tolerance is only a reproduction
test, not an error enclosure for a spectrum or infinite sum. Nonfinite
floating values are rejected.

The high-precision Casimir program now emits JSON to stdout instead of
overwriting its recorded output. Root added an explicit Fraction check of
the analytic N=4 tail gate

    432/20^25 + 96/20^20 < 10^-24.

Its recorded result remained unchanged. This checks an analytic truncation
bound; it does not make the mpmath finite-sum evaluation an interval proof.

### Preserved concurrent program

The separate command

    python -I -B scalar/neon_fusion_checks.py

also completed successfully. Its actual output and source hash are in
`UPSTREAM-FUSION-CHECKS.txt` and `UPSTREAM-FUSION-REPLAY.json`.
It includes 1,250 exact rational purity comparisons, conditional-ascent
arithmetic, signed-matrix controls, 240 quaternion/dephasing diagnostics,
240 generalized-Schur diagnostics, 80 Bessel quadratures and Gaussian
observation controls. These counts are not independent interval certificates.

The later command `python -I -B scalar/neon_dc01_controls.py` also passed.
Its 2,048 Fraction paired-trace controls, ordering and nonmonotonicity
counterexamples, and labelled floating threshold/Casimir/scale diagnostics
are recorded in `UPSTREAM-DC01-CHECKS.txt` and
`UPSTREAM-DC01-REPLAY.json`. It is preserved without source changes.

## Analytic review of the new results

The finite-lattice H3 proof explicitly changes spatial transfer direction
twice. Residual spatial magnetic twists remain in a positive multiplication
operator; the center insertions are commuting unitaries. The comparison
uses positive trace-class transfer and positive path integrals. It does not
assert reflection positivity of an arbitrary projected twisted action.

The new projection note distinguishes exact identities from an unproved
projected ordering. Its countermodel has strictly positive transfer kernels
and positive full spectra, and its full-spectrum coordinatewise domination
proves the unprojected trace ordering for every positive integer power.
Checks through power 32 supplement that general argument rather than
replace it. The projected reversal already occurs at times 2 and 4.

For the different coordinate-even projection Pi_S, the concurrent Wilson
argument does supply the new sign: fixing the other temporal twists after
rotating the transfer direction permits k_i=0/1 pairing. Static twisted
plaquettes remain invariant under transverse center cuts. The resulting
positive A^N P commutes with the remaining involution D, so its trace
with D is bounded by the trace without D. Root and the independent H3
reviewer checked this distinction. The result includes the full neutral
projection but does not remove its full-trace restoration cost.

The H1 note distinguishes a diagonal-rephasing obstruction from an
arbitrary-unitary basis obstruction, the positive shadow from U(1), and
absolute from physical-vacuum-relative suppression. The negative-walk bound
includes the shadow Perron weights and edge congestion explicitly. The
periodic winding-loop control concerns labels and kinematics; its magnetic
evolution and physical energy remain uncomputed.

The H2 note retains the ambient Wilson Hessian, states the regular-layer
and stabilizer hypotheses, and does not identify auxiliary diffusion time
with physical Euclidean transfer time. The deterministic anchor bound
includes volume-dependent graph constants. Its adjoint diagnostic is
explicitly center blind.

The H4 note derives the all-source endpoint operator for the actual Perron
pair and retains the required same-source integral budget. The midpoint
extension proves a separate compactness obstruction and a valid retained/
omitted repair. A bounded observed covariance is not treated as a mass gap.

## Work explicitly not performed or not established

- No new 4^3x12 or 6^3x18 interacting Wilson Monte Carlo production.
- No reproduction of the incoming cubic curvature or high-beta magnetic
  clock Monte Carlo tables; original scripts/raw samples were not supplied.
- No j_max=4--6 full K4 eigensolve. Dimensions and memory requirements were
  counted exactly; actual full spectra were computed only at j_max=1,2.
- No infinite-spin enclosure of those new K4 magnetic exponentials.
- No proof of an interacting fractional-instanton lower bound uniform in
  lattice refinement; no automatic passage from the perturbative doublet
  to the full Wilson spectrum.
- No proof of a chimney finite-size threshold epsilon(3), connected-box
  gluing, volume propagation, or automatic continuum-family matching.
- No build or complete analytic audit of the external one-box or Wightman
  projects. Accessible versions and pinned source scopes are recorded.
- No numerical platform or monotonicity conclusion for the full F_V from
  the free Casimir sum or from a few reported slope values.

## Reproduction and file integrity

From the repository root:

```sh
python -I -B research/convergence-airy-gccr-20261206/neon-audit-20261206/replay_neon_checks.py
python -I -B scalar/neon_fusion_checks.py
python -I -B scalar/neon_dc01_controls.py
sha256sum -c research/convergence-airy-gccr-20261206/neon-audit-20261206/SHA256SUMS
```

The new manifest records the packet, the parent integration notices and the
preserved upstream documents and programs. Older packet manifests are refreshed only
because their parent README link changed; their mathematical programs and
certificate data were not modified by this work. Publication is restricted
to the existing research branch, with an expected-head guard; main is not
merged or rewritten.
