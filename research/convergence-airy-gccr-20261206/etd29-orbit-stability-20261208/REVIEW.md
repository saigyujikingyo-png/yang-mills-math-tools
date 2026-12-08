# ETD29 review, failure controls and executed evidence

2026-12-08. This is a same-model internal research review and root reconciliation. It is not an external-model session, independent peer review, formal proof verification, or production Wilson Monte Carlo.

## Review division and promotion status

- The algebra task read the actual pinned ETD27 manuscript, rederived the parity and Gram bounds, then cross-reviewed the conditional replicas, detector scope, nonstationary operator transfer and new coercivity proof.
- The detector task read the actual geometry and inherited source contracts, proved the erasure and holonomy estimates, then cross-reviewed the algebra, concurrent ETD28 R2–R4 and AUX5. It independently implemented the finite weighted-operator diagnostics.
- The literature task used the selected SciSpace connector and primary sources to check attribution, applicability and bibliographic metadata. Its paper search is not mathematical verification by citation.
- Root read the resulting derivations, checked the decisive identities, repaired notation and source/observation scope, integrated the independently arriving ETD28 without overwriting it, and executed all four final checker files together.

The finite identities and inequalities remain **PROVED-DRAFT**. Exact finite tests are **EXACT-FINITE-CERTIFICATE** only for their enumerated algebra/geometry instances. Continuous Bessel, quaternion and finite real-matrix computations are **NUMERICAL-DIAGNOSTIC**. The actual isotropic Wilson occupation, conditional gap/reserve, physical spectral and continuum inputs remain **OPEN**.

## Concrete challenges, repairs and retained limits

| Challenged inference | Resolution and durable guard |
|---|---|
| Multiplying many binary response factors necessarily costs a sum of reference errors. | Analyze the whole parity log-odds map. Its sup-norm Lipschitz constant is 1, giving the sharp dimension-free Delta(eta). Retain the actual even law. |
| The improved local response might satisfy R <= D/2 globally. | False when the combined longitudinal staple points against the transverse sum. An explicit beta-dependent family has R/D -> 4/5. The proven global coefficient is 4/5. |
| Erasing the target retained cohomology class removes every detector. | False. The rank-five theorem applies to retained plaquette-sign cohomology. A retained non-Abelian holonomy commutator is another orbit invariant. |
| Every small face deficit guarantees accurate holonomy decoding. | The ordered Stokes estimate pays the full spanning area. A coherent broad collar has arbitrarily small individual deficits and opposite target with the same retained orbit. |
| A fixed-lattice beta -> infinity decoder rules out physical-path occupation. | The actual bound contains K^2; it is useless for K of order a^-2 and logarithmic beta. Keep the limits distinct. The fixed-lattice result also has no simultaneous growing-width reference promise. |
| A fixed-geometry Laplace ratio can be used with growing M,w. | No uniform Laplace estimate was proved. The exact coherent energy cost is valid, but its asymptotic ratio is stated only at fixed geometry. |
| E[s|I] under the even orbit law is the signed product. | It is zero under mu_ev. The signed product is E_mu[s|I]; only the invariant marginals of the two laws agree. |
| Full orbit observations can silently be replaced by arbitrary gauge quotients. | I is the full finite-T-orbit invariant field on retained SU(2) coordinates. A coarser observation needs its own conditional expectation. Independent gauge randomization of replicas can destroy same-I conditioning. |
| Positive channel magnitudes can be written as actual positive xi everywhere on the orbit. | The rare-environment example was repaired to distinguish representative amplitude alpha_i from actual xi_i(epsilon)=epsilon_i alpha_i. Its invariant g is prod alpha_i. |
| A large mean overlap proves product contraction. | A strictly positive finite model has E Q -> infinity but b -> 1. The second moment or actual high-probability occupation is required. |
| Equal target marginal prior and a center-even source suffice for every transfer decomposition. | Require pi(0,k)=pi(1,k) at fixed other labels. The current Markov application uses a source outside both private seams; a center-even source spanning private slices may create nonlocal factors. |
| Entrywise absolute value C=|B| is a PSD operator. | This need not hold and is never used. The improved gamma delta/(2+delta) proof uses C >= 0 entrywise, C <= D and a nonnegative square integrated against D-C. |
| The four-cycle reference error is a probability-normalized Delta. | Its positive loop weight has mass L4=Tr D^2, so the comparison costs Delta L4. |
| Mean frustration can replace the actual even gap. | A finite rare trap has delta_fr about .7425 and norm(T)^2 approaching 1 while gamma tends to 0. The checker explicitly rejects setting gamma=1. |
| AUX5 trace is ordinary probability of a low-loss set. | It contains the actual diagonal return kernel. Rare slow modes retain spectral weight. The compression/trace premise still requires proof. |
| A balanced sign is a physical mass gap. | A two-state transfer with zero mean sign has a centered eigenvalue tending to 1. All-source physical matching remains a separate gate. |

The smooth collar construction overlaps independently with concurrent ETD28 R1. It is credited and not counted twice. The concurrent original operator packet and separate AUX manuscript were read, but their unavailable original check archives were not byte-replayed. This packet provides fresh local checkers for the newly derived statements; it does not retrospectively certify their reported experiments.

## Root replay of the integrated files

Command, from this directory:

```bash
python run_checks.py
```

The runner uses its own Python executable to invoke the four scripts, saves exact stdout/stderr bytes, parses their JSON payloads, checks that source bytes did not change while running, and records environment and SHA-256 hashes in [REPLAY.json](REPLAY.json). All four final scripts returned exit code 0. The runner does not treat numerical evidence as a proof of a continuum statement.

Environment of the recorded run: CPython 3.12.16, NumPy 2.3.5, SciPy 1.17.0, float64 numerical diagnostics. The exact parts use integer bit operations or Python Fraction arithmetic.

| Checker | Executed scope | Result |
|---|---|---|
| algebra_checks.py | 4,827 exact reference/overlap cases; 36 correlated orbit families with 2,268 direct states; 10,123 continuous six-staple cases; 24 independent psi finite differences; five sharp reference controls | PASS. Largest floating Gram-bound excess 4.44e-16; largest finite-difference error 1.01e-10. Sharp-family R/D reached .79990799958. |
| geometry_checks.py | Seven original 4D geometries comprising 20,736 original plaquettes; ten explicit cochain certificates; all six twist columns; eight coherent widths; eight flat twist-eater controls; 400 perturbed Stokes/gauge/lift checks | PASS. Exact F2 ranks are 5 for complete bands and 6 in retained-column/no-erasure controls. Quaternion/trigonometric parts are floating diagnostics. |
| replica_checks.py | Twenty actual-orbit finite models; 5,456 conditional pair states; 17,472 conditional quadruple states; nine rational moment controls; rare-environment, same-I/source and slow-mode controls | PASS, exact Fraction identities. No actual Wilson moments estimated. |
| operator_checks.py | 96 nonuniform positive joint laws; 100 reference comparisons; 236 weighted operator evaluations; 60 nonstationary paths of lengths 1–10; ten near-sharp paths; pure phase, amplitude and rare-trap controls; 512 bounded-source vectors on 28 paid WPI models and 400 propagated path steps | PASS. Largest identity error 1.34e-15; near-sharp product comparison reaches the analytical constant to floating precision. |

Counts in a row describe overlapping checks, not additive independent experiments. In particular, 208 weighted evaluations are not 208 Wilson samples. The source proofs establish arbitrary-r bounds; finite enumeration does not do so by itself.

## Reproduction and integrity

The four source scripts, runner, parsed results and raw logs are included beside this file. [SHA256SUMS](SHA256SUMS) records the packet files other than that checksum file itself. Regenerating REPLAY.json changes run durations and therefore its checksum; the mathematical outputs use fixed seeds. A replay should first verify the supplied archive hashes, then run the code and compare the diagnostic payloads, not expect new execution durations to match byte-for-byte.

Input provenance is recorded in [PROVENANCE.json](PROVENANCE.json). Published Git blobs are compared with the exact local bytes during synchronization. Git object hashes and SHA-256 checksums are integrity checks, not a review of the mathematics.

## Accounting and next acceptance test

Five substantive obstacle/source/return records are listed in EVENT-LEDGER.json. The inherited twenty-cycle request is not fulfilled. Internal review, literature bookkeeping, constant tuning, overlapping concurrent constructions, replay and publication add zero cycles.

Late publication review also read and scoped-checked the separately authored 67af8842 short-route R1/R2 and bounded-source R4. Root and the algebra task checked the new bounded-source coefficient delta/[s(2+delta)] and3zeta floor; the final operator replay includes good-set WPI premises and rejects misuse with a normalized unbounded rare source. No new cycle was counted.

The next accepted advancement must pay an actual physical-law premise: cutoff-uniform overlap occupation or moments, or conditional odd-channel spectral reserve, for the required sources and physical dimensions. Merely renaming the unknown expectation, testing a synthetic positive matrix, or improving a reference constant does not discharge that premise. Physical spatial extension, source completeness, transfer-time identification and continuum existence remain open.
