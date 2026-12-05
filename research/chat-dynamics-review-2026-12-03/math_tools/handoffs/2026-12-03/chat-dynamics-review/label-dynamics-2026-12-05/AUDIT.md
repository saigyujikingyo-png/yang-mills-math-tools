# Round 14 audit and verification boundary

## Baselines and permitted actions

The parent research commit is 869f594c00bec34a475744507a4e9d99c687fa96. The main branch read during the round remains 930c434a1ea313c1067c5296d7ee076a83f9df9b. The Sol frontier branch remains ee18eb92830e295ea9f9a25190a1da08c7e5d9f8; mathematical dependencies were pinned to 5481dd799e8ec0e9a4586f20ca04286618bba294. The latest release observed was zero-mode-strip-2026-12-04.

The user authorized direct research-branch writes and high-effort 6.2 Sol collaboration. Three Sol collaborators worked on disjoint proof notes and performed cross-reviews. This is internal independent checking, not external peer review. The controller was not awakened, no production Wilson chain was started, no Lean command was executed, and no merge to main was requested.

## Analytical cross-review

| Note | Independent review | Outcome and changes |
|---|---|---|
| root §§1–3,5 | Physical-block collaborator; signed collaborator | Spectral sandwich, noncompact spectral top, physical-limit test, gauge-projected independent replicas and terminal shape remainder checked. Complex covariance now explicitly conjugates the first mean. No full-rank assumption added. |
| signed §§1–3 | Physical-block collaborator and root | Mixed plaquette influence, support propagation, relative central density comparison, exterior mixture and C*=3789/2 checked. No conditional stationarity inside a label cylinder is used. |
| signed §4 | Root; terminal augmentation locality checked by signed collaborator against COL-22/PRE-01 | Dense quadratic variance, center-shift cross terms and sparse local marks retained. Full-orbit covariance uses 4N. Labels must also satisfy Nη²≤1 for the stated uniform full-response error. |
| orbit §§1–2 | Signed collaborator and root | Actual shape score, first-order Ward identity, conditional symmetry, source-weighted Hardy integrability, cutoff terms and horizontal divergence checked. Common-conjugation estimate is not a full-gauge closure. |
| orbit §§3–4 | Root | Exact projection split, weighted tree inverse and block-forest derivative support inspected. Remaining tree-cut and cross costs explicitly left open. |
| blocks §§1–3 | Root; orbit collaborator for §§2–3 | Charged raw conditional obstruction; invariant averaged BP; sparse geometry; physical Perron order; rooted forest and Haar-star control checked. Rectangular family, divisibility, embedded cubes and order of limits made explicit. |

The physical block criterion assumes BP on gauge-invariant functions of the unfixed full four-dimensional measure. It is not applied to the generic fixed-exterior temporal representative by silently changing its symmetry group. The full local finite criterion requires embedded cubes and the stated rooted-forest condition.

## What is analytically proved here

1. The finite-label source-loss inequality on the stationary raw Wilson Perron path of each admissible finite spatial torus, for every centered physical source and finite bare coupling, with explicitly adjusted mesh and buffer.
2. The abstract spectral sandwich and the exact gauge-projected finite replica-table certificate.
3. The signed within-label response error estimates for the actual fixed terminal augmentation and the specified sparse mask.
4. The actual-source common-conjugation form estimate and the exact remaining tree decomposition.
5. The clipped raw-source obstruction, and the conditional averaged-invariant block-to-physical-spectrum theorem.

These are proof manuscripts with internal review. Their analysis has not been formalized in a proof assistant.

## What is not supplied

- A strict collective label-table norm below one on the production isotropic Wilson trajectory.
- A rigorous enclosure of rare-label masses or a feasible bound on the exponentially large full label count.
- A uniform weak-coupling signed shape/forest margin, or BP for the required rectangular family.
- A common continuum-limit phase, spectral coverage, or a proof of the Yang–Mills mass gap.
- Any empirical sampling claim based on the analytical beta=8 example.

The source-price constant is uniform; the observation is not fixed. In particular the label mesh depends on coupling and possibly volume, while the buffer grows logarithmically with the volume factor. Both the matrix norm and physical lag must be controlled along the same target sequence. A large source-error constant is tolerable asymptotically only because its physical cost is aC; it is not negligible at an arbitrary fixed cutoff.

## Reproduction

The root suite has 1,194 exact rational checks; the signed suite has 7,929. They check finite instances, identities and scalar comparisons, not the universally quantified analytical arguments. The block suite checks exact incidences, raw cancellation, rational negative-margin examples, sparse covers, gauge-star algebra and a rooted-forest coordinate change.

The orbit suite checks a horizontal divergence by finite differences, a 4³ tree/projector calculation and tilted-sphere score identities. It uses NumPy floating point and is not an interval certificate. Its finite-difference divergence error is approximately 1.39e-6; the projector split error is approximately 1.49e-14. These values diagnose the implementation of formulas; they are not mass-gap error bars.

The aggregate runner executes fresh copies in a temporary directory, compares the first three reports exactly as parsed JSON, and uses relative tolerance 1e-10 / absolute tolerance 1e-8 for the deterministic orbit report. Each child script also enforces its own mathematical assertions. It never overwrites the frozen child reports. The aggregate records the hashes of the scripts and reports; the outer project SHA256SUMS includes every new file.

## Literature boundary

The literature pass was targeted to conditional comparison, spectral coarse graining, projection propagation, invariant block dynamics and source-weighted orbit calculus. It is not a claim to have exhausted the literature or GitHub. The v7 one-cube manuscript was read at the specified sections; its weak-coupling closure was not accepted as an external result. The Markov-state-model record was read at abstract/bibliography level. Public OpenAI and Anthropic source files are method antecedents, not access to private reasoning or Wilson dynamical estimates.
