# Scoped internal cross-review of ETD28 topology and orbit packets

2026-12-08. Reviewer: parallel `literature_signed` agent, same model family as
the authors. This is an actually executed internal analytical review and finite
replay. It is not an outside expert/model review, a Lean run, a Wilson Gibbs
sample, or another ETD source/reattack cycle.

## 1. Topology packet reviewed

Files read in full:

- `topology_detector/TOPOLOGY-ERASURE.md`
- `topology_detector/topology_checks.py`
- `topology_detector/topology_checks.json`

### Verdict

**PASS within the displayed deterministic scope.** No mathematical repair is
required for the hidden-cochain construction, the continuous SU(2) pair, the
local minimax threshold, or the distinction between local deficit and actual
conditional mass. Actual statistical Wilson decoding remains open.

### Independently reconstructed argument

1. A direction-2 seam sign change `sigma=1` for `z>=b` has two coboundary
   jumps, at `z=b-1` and the periodic wrap. The twist representative `t23`
   precisely cancels the wrap jump. The remaining stack at `b-1` is closed,
   has odd pairing with each coordinate 23 torus, and touches the erased link
   at `b-1`. No retained-only plaquette sees this representative. This is a
   statement about restriction of two-cochains, not a claim that plaquette
   records generate every retained observable.
2. In the continuous construction the sole nontrivial seam field is `g(z)`.
   Transverse faces telescope because `g` is constant in `y`. Longitudinal
   faces along the band have half-trace `cos(pi/w)`. At the periodic wrap the
   raw product is `-I`, and the explicit `m=1` correction restores `I`.
   Hence exactly `Mw` faces have nonzero corrected deficit.
3. The retained fields are not asserted equal as raw configurations: the second
   is exactly `T_i z0`, **including the toggle of m**. This distinction is
   essential. It is precisely enough for equality of all retained
   orbit-invariant observations. All other labels can remain zero, as required
   by the counterexample's scope.
4. Central sign flips commute with common local gauge transformations.
   Applying the same gauge field to both completions preserves their retained
   orbit relationship. This is a gauge-covariant ambiguity, not the raw
   independent-frame pathology of ETD27-R6.
5. The selected band's retained endpoints remain `I,-I` in the chosen
   representative, and its longitudinal transport links are retained `I`.
   Any hidden completion is therefore an S3 path of w steps spanning distance
   pi. One step has angle at least pi/w, while the displayed geodesic achieves
   that maximum simultaneously in each transverse column. The sharp local
   threshold is valid. The proof does not claim an exact total-action minimum.
6. For `w` of order `beta log M`, the constructed local deficit vanishes while
   the action difference grows like `M/log M`. This is correctly retained.
   No probability lower bound, comparable conditional band masses, or typical
   Wilson exterior is inferred from the coherent measure-zero example.
7. The optional tensor identity is correct: for the normalized projective
   embedding, the squared tensor difference is `(8/3)(1-W^2)`. The stated
   connection-Laplacian estimate is an L2 projection diagnostic only. A
   spectral anchor or local stochastic decoding theorem is not supplied, and
   the coherent example's nine-dimensional constant kernel is correctly noted.

### Additional targeted code check

The author's six geometries all use lower endpoint `l=1`. To test a concrete
remaining off-by-one risk, the reviewer imported the author's implementation
without executing its file-writing main and ran

`run_case((4,4,7,11), 2, 5, seed=284017)`.

Result: **PASS**. The additional case checks 7,392 exact face cochain identities,
4,928 exact cube identities, 237 exact coordinate-plane periods, 4,864 retained
orbit comparisons before and after the common gauge transform, and 22,176
floating corrected-face evaluations. Maximum quaternion-face discrepancy:
`1.2212453270876722e-15`.

The implementation was the author's, not an independently written checker;
the derivation above is the independent part. The tested script SHA256 is
`8c169ccf943f8b5426701726ed14c8d576a7d63946fb58f9eadcb5a465635d2b`.
Machine record: `review_topology_check.json`.

### Minor wording correction sent to the author

In the verification prose, “independent deterministic random gauge changes”
should mean “one common gauge transformation applied to both paired fields,
with independently generated gauges at vertices.” The code already uses the
correct common `G` for both fields. Independent gauges for the two fields would
not preserve the literal `T_i` relation without also quotienting gauge frames.

## 2. Orbit audit reviewed

Files read in full:

- `orbit_audit/ORBIT-AUDIT.md`
- `orbit_audit/check_orbit.py`

### Verdict

**PASS under the stated invariant-reference/full-weight hypotheses.** The
source-factorization guard is material and should be kept in the integrated
report. No new actual-law occupation or statistical detector estimate follows.

Checks reconstructed analytically:

- Expanding `prod(1+xi_i)` into group characters gives orbit average one;
  in `s prod(1+xi_i)` only the full character survives. The proof does not
  require a free group action and normalizes `mu` and `mu_ev` by the same Z.
- The Bayes error formula uses subprobability sector measures and actual
  posterior priors. The Hellinger lower bound follows from
  `sqrt(1-P^2)>=1-P`; the upper bound follows from concavity and `E P=1-2eps`.
- `Pr(N_q>=k)(1-q^k)<=E(1-P)<=2eps` has the correct direction and measure.
  The finite-response event is invariant. Decoder error belongs to `mu`,
  whereas occupancy belongs to the invariant marginal shared with `mu_ev`.
- `|b-E_ev D|<=2eps` follows by replacing `E_ev D` with `E_mu D`. Thus
  accurate decoding obstructs unsigned occupation but not signed balance.
- The private-source counterexample expands exactly to
  `1+c a1 a2 t1 t2`. It establishes the abstract logical necessity of full
  private factorization; it does not by itself exhibit an allowed source on
  the actual Wilson lattice. The full-kernel character projection repairs
  the algebra without restoring a product unless factorization is proved.
- The Hilbert-density oscillation is `2 sum |atanh rho_i|`. With the standard
  half-L1 TV convention, `TV<=tanh(osc/4)` and a bounded parity observable
  costs twice TV. This yields precisely the reported factor 2 and half in
  the hyperbolic product error. The single-band extremizer is correct.
- The unequal-prior formulas retain both posterior and quotient-law changes;
  they do not silently preserve the equal-prior law.
- The quotient-involution bound has the correct factor:
  `|E F| <= (1/2)E|F+F o C| + TV(mu,C_*mu)`.

### Executed replay

Command:

`python /workspace/scratch/2685124fbaa8/orbit_audit/check_orbit.py > review_orbit_replay.json`

All **10,393 exact rational assertions pass**, covering 128 factorized models,
72 nonfactorized kernels, 19 sharp one-band saturators, 8 private-source
controls and 1,152 unequal-prior checks. Decimal values are presentation only.
This is a replay of the author's finite implementation, not a Wilson
Monte Carlo chain or a certified continuum calculation.

## 3. Publication scope

These findings support marking the named finite algebraic/deterministic claims
as internally reviewed with this artifact attached. They do not promote any
of the following OPEN items: true Wilson decoder error, typical finite-response
occupation, signed quotient mass balance, allowed physical source-space norm,
full spectral coverage, or continuum/volume limit matching.

The additional review and replay add **zero genuine ETD cycles**.
