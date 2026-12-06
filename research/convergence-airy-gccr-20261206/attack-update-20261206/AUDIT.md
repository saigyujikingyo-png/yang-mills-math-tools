# Provenance and verification

Date: 2026-12-06. This update was prepared against a fixed convergence head.

## Repository inputs actually read

| Input | Commit | Files / scope |
|---|---|---|
| Convergence | `4b24ff1b1b0a60cd77f7351bb813c4e09370d898` | convergence README; AIRY draft, local-response proof; scalar clock script |
| Main verified baseline | `930c434a1ea313c1067c5296d7ee076a83f9df9b` | README, METHODS, tree inventory; existing toolkit not re-certified |
| Existing Fable audit | `48393aafdebbae4129d10977f346071c5cd41b6d` | AUDIT-COL87-98, sections 2 and 3 in detail; CODEX-HANDOFF overview |
| COL96–98 | `2cf0bc228cd628e93e958390f31fe7f0933288a5` | nonperturbative-stability-distillation-1206/MATH.md |
| PR #1 | `0bed1c553d39fa5b66d764e31580aa66e088c587` | nonperturbative-methods-2026-12-06/README.md; common-good-region boundary budget and remaining epsilon |

Repository owner/name: `saigyujikingyo-png/yang-mills-math-tools`. Tree inventories
were obtained with the GitHub connector; the small convergence branch was
checked out locally. No AGENTS.md was present in its recursive tree. No
private model traces or credentials were used as mathematical evidence.

## Independent work and review

Three parallel workers handled (i) the full clock, (ii) magnetic transfer and
counterexamples, and (iii) primary literature plus independent proof/code audit.
The root independently checked the latent-field constants, the FC Bochner/IBP
identity, the cap comparison constants, the exact character reduction, and
the Rayleigh/trace certificate. A separate worker reviewed the beta<=2 proof
and rational checker. A nondefault-threshold output-label issue found in that
review was corrected before publication; all accepted gates used 1/16.

The existing repository Fable review is an input. No new Fable invocation or
external-person message occurred. This update does not represent acceptance
by another research thread or a request to resume a production controller.

## Computation actually performed

- Five infinite-character spectral ratio certificates at beta=lambda=1,2,4,8,16
  passed using Python Fraction arithmetic. Positive Bessel/exponential series
  remainders and the full trace tail are included. Floating eigensolvers were
  used only to propose finite rational trial vectors, not as certification inputs.
- Two negative controls failed the 1/16 gate as intended: beta=16 with no
  magnetic term, and beta=lambda=16 with the inadequate trial vector (1).
- The numerical spectrum script checked 20 original Haar integrals against
  character/Bessel matrix entries (maximum difference 2.64e-16), and four
  no-magnetic controls against the exact diagonal spectrum. Ten further
  magnetic-coupling rows are exploratory floating-point outputs.
- The magnetic worker's direct character quadrature checks were replayed by
  the root: 320 comparisons, maximum discrepancy 4.67e-16. The exact rational
  cap-counterexample margin is `3647051/205062500000>0`. The Ising endpoint
  diagnostic is a separate one-dimensional quadrature, not a cap simulation.
- The inherited endpoint first-crossing algebra was rerun with SymPy. Four
  small no-magnetic clock cases agreed with the new beta<=2 analytic bound;
  their total-variance identity residuals were below 2.3e-16.
- The FC identity was evaluated from conditional central moments through
  fourth order, at eight parameter pairs and two integration orders (100 and
  160). The recorded identity error is at most 1.81e-15, and the defect changes
  by at most 2.23e-16 across orders. The root independently replayed this suite.
- An exploratory static DIL/INT scan was performed by the clock worker at
  eleven alpha values and 80 radii. It is explicitly not a proof or an
  interval certificate, and is not needed for any stated theorem.

Only the rational spectral acceptance comparisons and cap-margin arithmetic
are exact executable certificates. Analytic proofs still rely on the
mathematical arguments in the linked notes. There is no Lean-kernel claim.
The numerical FC integral truncates the mark radius at `2t+12sqrt(t)` without
a rigorous tail enclosure; its purpose is normalization/identity diagnostics.

## Scope checks retained

The all-source finite-square TV result applies to the actual Perron-normalized
gauge-invariant transfer and its full class-function sector. Four links stay
fixed as beta changes. It is not a four-dimensional fixed-physical-volume
limit or a bound under arbitrary embedded-block boundary conditions.

The cap counterexample uses a center-even conjugation-invariant F, but a
center-odd source. It rules out a universal arbitrary-F statement, not a
center-even-source theorem or the ordinary Wilson magnetic/Perron class.

DIL and INT are sufficient conjectures, not proven or necessary conditions.
The beta<=2 proof also applies to compact-spin/Abelian controls, so it cannot
alone distinguish four-dimensional non-Abelian confinement.

Literature claims were checked in primary sources as recorded in LITERATURE.md.
SciSpace search summaries and unverified 'proof' titles were not used to close
any missing estimate. The four-manifold source's stated claim and acceptance
status have no logical role in this update's proofs.
