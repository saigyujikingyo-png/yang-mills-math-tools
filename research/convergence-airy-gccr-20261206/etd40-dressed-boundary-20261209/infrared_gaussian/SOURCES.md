# Actual source retrieval and inherited controls

All readings occurred 2026-12-09 after the corresponding timestamps in `TRIGGERS.json`. SciSpace was used for discovery of the Gaussian modewise entanglement literature; original arXiv PDFs were then read. Discovery snippets were not treated as proofs. Public three-lab/community methodological refresh belongs to the parent round; this child does not claim separate searches it did not perform.

## IG1

Alonso Botero and Benni Reznik, *Modewise Entanglement of Gaussian States*, arXiv:quant-ph/0209026v4, 16 January2003 header; Physical Review A67,052311. [Original PDF](https://arxiv.org/pdf/quant-ph/0209026). Actual read: sectionII, pp.2–3, theorem1, Williamson/Schmidt calculation (2)–(12), including proof. The PDF's internal typesetting date is distinct from its version header. We pin the version, not that typesetting date.

Transplant: use separate side transformations to expose correlated oscillator pairs. Missing Wilson input: there is no known Gaussian covariance law for its true vacuum. Our real-wavefunction whitening, omitted-pair fidelity, noncommuting Mehler formula and full-time heat-budget comparison are given explicitly, with no source theorem assumed to establish a Wilson comparison. The parent marginal/phase countercontrol is separate and not counted here.

Retrieval web reference for root reopening: `turn944873270view0`.

## IG2

Luis Caffarelli and Luis Silvestre, *An extension problem related to the fractional Laplacian*, arXiv:math/0608640v2, 13 February2007 header. [Original PDF](https://arxiv.org/pdf/math/0608640). Actual read: section1 square-root/DtN positivity argument and section3.2 complete Fourier/energy minimizer proof, pp.5–6, especially (3.7)–(3.8). We do not use its later nonlinear estimates.

Transplant: local extension action generates a nonlocal boundary square root. Adaptation: include mass, finite Euclidean thickness, both remote boundary conditions, true nearest-time lattice dispersion, and exact preparation normalization. The actual finite-slab tanh/coth formulas are derived in IG2. Euclidean slab depth is not silently identified with every spatial collar or circuit depth.

Retrieval reference: `turn949053986view0`.

## IG3

M. Cramer and J. Eisert, *Correlations, spectral gap, and entanglement in harmonic quantum systems on generic lattices*, arXiv:quant-ph/0509167v3,23 May2006. [Original PDF](https://arxiv.org/pdf/quant-ph/0509167). Actual read: covariance diagonalization (12)–(20); range-of-matrix-powers lemma, inverse-square-root series and theorem1 proof, section3.1; theorem6's complete polynomial approximation proof, section3.4, pp.15–17.

Transplant: track the spectral interval in local matrix-function approximation instead of declaring its decay length cutoff-uniform. Return: exact continuum nonlocal kernels, fixed-range precision extensive cost, and the distinct strict finite-covariance-range Gaussian-circuit obstruction. We directly prove the latter compactness and Hilbert–Schmidt estimates rather than attributing them to that paper.

Retrieval references: `turn459734219view0`, `turn825958028view0`, `turn977628728view1`.

## IG4

Louise Dolan and Yang Sun, *Electric-magnetic Duality of Abelian Gauge Theory on the Four-torus, from the Fivebrane on T2 x T4, via their Partition Functions*, arXiv:1411.2563v2,19 June2015. [Original PDF](https://arxiv.org/pdf/1411.2563). Actual read: the entire U(1) six-integer zero-mode quantization (3.5)–(3.9), pp.6–7; transverse oscillator commutators, Hamiltonian and Fock product (4.23)–(4.31), pp.12–13. No six-dimensional duality, modular invariance proof or regularized vacuum-energy claim was used.

Transplant: keep harmonic compact Wilson loops, electric flux, magnetic bundles and radiation as separate exact physical factors. We derive cubic-torus coefficients from the displayed action `S=(4e^2)^-1 integral F^2`; the paper uses another coupling convention, so its coefficients are not copied blindly. The normalized rotor preparation and volume comparison are computed explicitly.

Retrieval references: `turn704454080view0`, `turn977628728view0`.

## Inherited at zero event credit

- `etd36-low-energy-residual-20261208/thermal_compression/TC5-RADIATIVE-HEAT-BUDGET-CONTROL.md`: exact Gaussian nearest-time dispersion and radiative fixed-box heat budget, with its original zero-mode limitation. Read the complete file.
- `etd37-physical-compression-20261209/root/MATCHING-LOCK-MASSIVE.md`: massive global posterior locking. Our covariance preparation is not a re-count of matching-lock saturation.
- `ETD39-BOUNDARY-THERMAL-WINDOW-NONNEUTRAL.md`, pinned `8a5d803433479bc1efd0893db475fa0bc1575880`: read R1–R5 complete, with its conditional full-window dependencies.
- `ETD38-PHYSICAL-GRAM-QUARTIC-SPECTRUM.md` and packet README: read the current finite-cell neutral quartic/electric splitting scopes and original-law Ward limitations. No one-site theorem is promoted to an original4D growing-volume estimate.
- `PST20-PHYSICAL-REPLICA-SOURCE-TRANSPORT.md` and `physical-source-transport-twenty-20261209/interface_compression/README.md`: read source-variance and common-cut/charged-sector intake; its final14/20 accounting is preserved.
- The separate DV2 actual compact-Wilson planar return reuses IG2's Gaussian coordinate formulas while paying its own original-group convergence, Gauss and sequential-limit costs. The generic formulas are not counted twice as novelty.

No priority claim is made for standard Gaussian overlap, Mehler, Schmidt or free-Maxwell calculations. The research return is the explicit full normalization, refinement/depth failure or construction, and original gate consequence under its stated law.
