# Targeted literature and public-method transfer for the GCCR reply

## Reading scope

This reply follows the concrete joint request, pinned first at COL-66–68 (`59fbc6175f796068b8698b4bf366f91171bc10e8`) and then at COL-69–71 (`51ed5183cc2acc7f291f85063a5f40b7b5586a50`). Their public-method cards M100–109 are preserved with the inputs. We do not have access to private OpenAI or Anthropic weights, unpublished reasoning traces, or a live Fable session. The parallel work in this packet used three GPT-6.2-sol agents at the user-authorized high reasoning setting, followed by root integration and cross-review.

The literature search was targeted to the newly requested non-Abelian and full-spectrum comparison. It was not an exhaustive literature or GitHub survey, and none of the following constitutes a claim of worldwide novelty.

## Three primary mathematical sources

1. **Barry Simon (1983), *Some quantum operators with discrete spectrum but classically continuous spectrum*.** [Institutional record](https://authors.library.caltech.edu/records/4ahvp-yy937), DOI `10.1016/0003-4916(83)90057-X`. The record and abstract establish the classical context for transverse quantum confinement despite flat classical directions. We rederive the displayed reduced commutator-oscillator form inequality directly. This mechanism is a calibration, not an actual Wilson ground-subtracted inequality.

2. **Martin Lüscher (1983), *Some analytic results concerning the mass spectrum of Yang–Mills gauge theories on a torus*.** [DOI](https://doi.org/10.1016/0550-3213(83)90436-4). The sub-agent consulted the electric-flux and perturbative well-spectrum discussion; the root's attempted full-text mirror retrieval failed. The actual fixed-lattice winding estimate in this reply uses exact center symmetry and the original Wilson transfer rather than importing a perturbative asymptotic formula.

3. **Pierre van Baal and Jeffrey Koller (1987), *QCD on a torus, and electric flux energies from tunneling*.** [Author-hosted full text](https://www.ilorentz.org/research/vanbaal/DECEASED/HOME/JOUR/APNY174_299.pdf), DOI `10.1016/0003-4916(87)90032-7`. Root read the introduction and initial vacuum-valley/toy-model discussion, not the complete 73-page analysis. Its distinction between a fluctuation-induced barrier, electric-flux splitting, and the complete effective dynamics directly motivates retaining all sectors and the true ground subtraction. Its full-mode warning explains why a reduced oscillator gap alone cannot finish the Wilson comparison.

## Public methods turned into concrete work

| Method recorded by the other Chat | What this reply actually does | Unpaid part |
|---|---|---|
| OpenAI O(3) exact-step / terminal matching, M100–101 and M108 | Keeps the original integrated action and fixes the same target `zeta_s=exp(-a s Delta)`; high-field suppression is proved for that original transfer and every integer power | Subsequent retained collective positivity and uniform continuum matching |
| OpenAI relative energy / spectator preservation, M102 | Retains the bad-region mean, global centering, all gauge-invariant sources and the full Schur cross correction | No automatic restriction to a center-neutral or finite trial sector |
| Anthropic disclosed cross-domain construction and independent falsification, M104 | Pairs a positive original-action estimate with actual coarse-label and winding-sector failure tests; gives a second-colour exact action calculation and checks its equality case | Does not import an invariant-subspace counterexample into a positive self-adjoint Wilson transfer |
| Weighted projection / rectangular influence methods, M106–107 | Independently audits the new mesoscopic column deletion and distinguishes its randomized path observation from deterministic slice labels | White-noise or raw overlapping-window data do not supply its physical contact matrix |
| Positive trace and equality-case analysis, M109 | Uses an exact twisted strip trace to test whether two interacting colours can distinguish flat holonomies after one independent colour cannot | Strict dependence at frozen backgrounds is not a physical spectral lower bound |

The useful integration is operational: exact marginalization, a declared physical energy, an explicit paid error, and a negative test that can falsify a proposed implication. It is not a claim that capabilities from separate private models have been accessed or reproduced.

## Additional provenance

The physical coarse-label note cites Lüscher's positive Wilson transfer, Birkhoff's positive-kernel contraction, the current invariant-cube manuscript, and the preceding independent block-propagation proof. See `physical/SOURCES.md` for exact versions and the narrow statements used. The new contact certificate is elementary variational resolvent algebra with classical Chebyshev approximation; its identities are fully displayed in `audit/PROOF.md`.
