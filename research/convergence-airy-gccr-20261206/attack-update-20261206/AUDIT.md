# Provenance and verification

Date: 2026-12-06. The first update was prepared against a fixed convergence head; the subsequent additive review below integrates two newer upstream commits.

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
external-person message occurred. The initial packet did not presume acceptance by another research thread or request resumption of a production controller. Subsequent upstream commits were observed and reviewed explicitly as recorded below.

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
The beta<=2 argument has a corresponding compact-spin dimension-dependent version, and the later full E3 proof extends to integer sphere dimensions d>=4. Neither proof alone distinguishes four-dimensional non-Abelian confinement. The full E3 proof makes DIL/INT unnecessary for the no-magnetic clock.

Literature claims were checked in primary sources as recorded in LITERATURE.md.
SciSpace search summaries and unverified 'proof' titles were not used to close
any missing estimate. The four-manifold source's stated claim and acceptance
status have no logical role in this update's proofs.


## Additive integration after publication of the first packet

The first packet was published as `3805e0ebd74d4671b34e7d04f3fa1b27e135b661`.
Verification then observed the descendant commit
`1c30b19f3ad780dea0f8858028061ccce63177d8`, whose parent is exactly that packet,
adding `FULL-CLOCK-MAGNETIC.md`. The next descendant
`591c53139993b0832a4325d3f6b356c181bc1e96` added `scalar/clock_proof_checks.py`.
No first-packet work was lost; the local checkout was fast-forwarded after
verifying the local index tree matched the published packet tree.

The root and two independent mathematical reviewers checked E3. The negative
root flow, multiple-root limit, coefficient-monotone semigroup convergence,
Hadamard factorization, covariance signs and radial boundary terms were
rederived. The full theorem for all beta>0 and 0<t<=beta is accepted within
this research packet as an analytic theorem with independent mathematical
review. It is not Lean formalized and is not a novelty determination.
The simpler beta<=2 theorem remains valid; DIL/INT remain open stronger
conjectures but are no longer a gap in the full no-magnetic proof.

The literature reviewer used SciSpace to find the exact Laguerre semigroup
paper, and the root opened its primary PDF, Theorems 1.3 and 1.4(i), and the
DLMF initial product. The parameter mapping uses input exponential type zero,
not a restriction to small residual coupling. Details are in the independent
review and LITERATURE.md.

The root replayed the new upstream clock-check script: symbolic identities
passed, all 459 numerical cases passed, and the maximum printed integrated
identity residual was 1.6e-14. This is finite non-interval validation, not the
proof of the universal inequality. The d>=4 extension was checked analytically
and by the independent clock reviewer; no claim was made for d=2,3.

The magnetic reviewer and root separately checked E4's hidden measure,
representation channels, endpoint formulas, orientation and Perron factor.
No displayed algebraic error was found. The upstream five-dimensional
numerical table was NOT independently replayed here; no certification is
asserted for it. The beta=16 negative numerical denominator remains a stated
failure of that approximation, not a physical probability claim.

## New shared-edge analysis and executable checks

`TWO-PLAQUETTE-CHANNELS.md` derives the exact missing outer-holonomy channel
for the seven-edge, two-square graph, the normalized shared spin-0/spin-1
basis, and its nonzero magnetic mixing. A second reviewer independently
checked the graph count, all electric multipliers, the Haar normalization,
the three magnetic matrix entries and the positive Gram determinant.
The root rederived these identities and distinguished the M^2 Gram block
from the K^(1/2)M^2K^(1/2) spectral compression.

The root ran `python -I -B scalar/two_plaquette_channels.py`. Its output is
stored in `TWO-PLAQUETTE-CHECKS.json`. It includes a symbolic shared-edge
projection identity for arbitrary quaternion components, 36 rational
quaternion examples, exact Haar moments for the basis and small-lambda
mixing coefficient, and seven direct magnetic Haar integrations. The maximum
direct-formula discrepancy is 1.67e-15 and the maximum refinement change is
2.23e-16. The symbolic polynomial check uses a quadratic-exact spherical
cubature; the separate finite examples are not the universal proof.

No two-square full-space spectral gap is claimed. These sources are centered
and normalized in reference Haar measure; the stationary physical source
space requires the actual Perron transformation. Magnetic multiplication
couples the displayed block to constants and higher spin networks. The
complement, all-source norm control and fixed-physical-scale bounds remain
unpaid. No messages were sent to external people or model controllers, and
no main-branch merge was performed.


The root also derived the complete two-square electric-cutoff bridge S6--S10,
which the clock reviewer independently checked. It gives a positive operator
remainder and an explicit factorial tail, then a min-max ratio bound in
terms of rigorous finite magnetic matrix eigenvalue enclosures. The latter
have not been supplied; the lemma defines an actionable acceptance gate
without claiming a two-square certificate. The earlier statement that the
complement is unpaid refers to the full magnetic/source-relative estimate,
not to this now explicit absolute electric-tail bound.
