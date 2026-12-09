# Checks, repairs and remaining scope

Executed 2026-12-09 with Python3.12.16, NumPy2.3.5, SciPy1.17.0:

```bash
OPENBLAS_NUM_THREADS=1 python research/convergence-airy-gccr-20261206/etd40-dressed-boundary-20261209/infrared_gaussian/checks.py > research/convergence-airy-gccr-20261206/etd40-dressed-boundary-20261209/infrared_gaussian/checks.log 2>&1
```

Exit status0, `PASS`. This is an executable floating diagnostic, not an interval certificate. No sampled Gibbs law was used.

| Object checked | Executed scope | Result |
| --- | --- | --- |
| Noncommuting actual Gaussian Rayleigh | 48 independent positive matrix examples, dimensions1,2,4,7; squeeze formula compared to independent block Mehler integral determinant | Maximum log discrepancy1.732e-14 |
| Complete Gaussian heat-budget inequality | Same48 examples, all modes | No violation beyond floating tolerance |
| Actual scalar heat kernel | 3 independent two-coordinate improper quadratures, not the determinant formula | Maximum absolute discrepancy4.865e-13 |
| Spatial coherent repair | Complete periodic chains of16,32,64,128 sites, mass1, physical length8; both interfaces and zero momentum; keep different complete correlated pairs | Determinant and exact Schmidt-product overlaps agree |
| Integrated slabs | 16 distinct complete cubic lattices/preparation-depth rows, up to64^3=262144 oscillators; integer physical times; tanh and coth independently substituted into the scalar Rayleigh formula | Both preparations agree with the exact product |
| Scalar local magnetic dressing | 6 complete cubic lattices, optimizing one positive scalar per cutoff | Full Rayleigh loss grows; no modes discarded |
| Nonlocal continuum kernels | 18 Schwinger integrals at9 mass/distance pairs, checked against the two Bessel formulas | Maximum absolute discrepancy1.159e-10 |
| Complete Maxwell harmonic sector | 5 volumes; exact gap formulas; theta-sum floating diagnostic over -120..120 for each rotor | Correct volume trend; finite numerical sum is not an interval-certified infinite tail |

The mathematical proofs retain complete mode sums/towers. Only the last diagnostic evaluates a truncated theta series numerically, with that truncation explicitly marked; none of the exact Maxwell conclusions relies on it. The proof does not discard magnetic bundles or harmonic modes.

## Adversarial checks and repairs

1. The nearest-time transfer vacuum width `Gamma` differs from physical energy `E`. Both are used separately in every mode calculation; replacing one by the other would be a normalization error.
2. The two Euclidean seeds are not themselves normalizable oscillator vectors. Their finite integrated columns/rows are computed first and normalized only afterwards. The source of the slab formula is that convergent integral.
3. A full oscillator product obtained by integrating an invariant Gaussian trial is not automatically the thermal trace of a Gauss-invariant subspace. The separate DV2 application retains that distinction.
4. In IG3, finite-range precision, finite-range covariance, and a local Euclidean integral are different operations. The first theorem assumes translation invariance; the second does not, but assumes centered Gaussian states and exact finite covariance range.
5. Root cold-read IG1–IG3. The determinant, integrated-slab and covariance-error calculations were checked at draft scope; root requested explicit exclusion of the zero limiting polynomial in IG3's compactness argument. That sentence was added. This is same-team/same-model review, not external independent certification.
6. Inline math delimiter transcription errors were repaired mechanically, with balanced opening/closing delimiter counts then verified. Duplicate diagnostic rows caused by coincident choices of preparation depth/retained pairs were removed; they never affected event counts.
7. The noncompact Maxwell zero oscillator has no normalized vacuum. IG4 explicitly changes the comparator to free **compact** Maxwell and derives its rotor/flux sectors; it makes no compact-Wilson comparison claim.
8. A Rayleigh reserve alone cannot replace vacuum overlap when the physical-volume heat budget grows. IG4's toron heat state has positive limiting Rayleigh but vanishing vacuum fidelity. This does not contradict the paid fixed-box comparison in IG1.

## What has not been checked or proved

No external model execution, human peer audit, Lean kernel run, interval arithmetic for an original4D physical spectrum, full interacting Wilson Gibbs simulation, or Gaussian-to-Wilson measure comparison. The fixed-range constant `c_R` is proved positive analytically but not numerically optimized or interval-certified. The finite-depth circuit rate is a deliberately weak analytic upper bound, not an optimal depth lower bound. Four retained candidate ETD returns do not satisfy a five-return local target or the parent20 quota by themselves.

The original SU(2) construction still needs actual coherent boundary amplitudes and a full physical-time nonvacuum contraction, uniformly in the required refinement/spatial limit. That remaining input is not supplied by these Gaussian or Maxwell controls.
