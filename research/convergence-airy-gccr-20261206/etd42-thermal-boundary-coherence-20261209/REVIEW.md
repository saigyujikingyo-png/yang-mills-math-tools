# Internal cold review and exact scope

All reviewers below are same-model sibling or parent agents in the current
research task. They independently recomputed the listed points but are not
external independent-model or human auditors. No Lean kernel was run.

| Reviewed unit | Reviewer and actual artifact | Outcome |
|---|---|---|
| BW1/BW2 | Boundary-coherence stream, [BW-COLD-REVIEW.md](boundary_coherence/BW-COLD-REVIEW.md) | Recomputed full kinetic constants, arbitrary bins, polar charge moments, bounded commutators, Jackson normalization and norm error. No blocking error; integral/domain clarification added. |
| BW3 | Infrared stream, [BW3-COLD-REVIEW.md](infrared_dynamics/BW3-COLD-REVIEW.md) | Independently checked spin kernel, domination, odd Mehler spectrum, f1 moments and perturbation; 12 symbolic identities and two high-precision polar integrals reproduced. beta>=1 and modulus-eigenvector clarifications added. |
| BW4 | Boundary-dressed stream, [BW4-COLD-REVIEW.md](validation/BW4-COLD-REVIEW.md) | Full rooted angular comparison and actual retained bridge/Gauss factor reviewed. Self-adjointness and dense-range positivity of RPi made explicit. No independence substitution or limit-order error found. |
| BD analytic/interval certificate | Root, section below | Actual basis/normalization, A/G polar relation, true positive tail, full-space deflation and integer interval implementation checked. All original programs subsequently cold-replayed unchanged. |
| IR1-IR5 | Root full report; boundary-coherence [IR-COLD-REVIEW.md](boundary_coherence/IR-COLD-REVIEW.md) concentrating on IR3/IR5 | Separate R/O asymptotics and full physical margin checked. One truncated numerical upper-bound label corrected with its tail; explicit face-coordinate resolvent formula added. |
| BC1-BC4 | Root full proofs and contract | Original partial center action, complete marginals, electric-sector preservation, spectral split and parity-block averaging checked. Actual-law dependence kept conditional. Complex test convention fixed before final replay. |
| Incoming BDR R2 | Boundary-coherence [BDR-DEDUP-REVIEW.md](boundary_coherence/BDR-DEDUP-REVIEW.md) | Auxiliary orbit-Haar independence, joint Peter-Weyl budget, adaptive sector selection, 5epsilon and two-root exponent independently checked; no claim to replay author's unpublished archive. |

## Root review of the shared-face all-mode certificate

Reviewed final REPORT.md SHA256:
`3ce954147648b9987877e098b2229094749f7f1a0b08387553d02bb2e88d563e`.
Reviewed final theta_certificate.py SHA256:
`3e0b5d4e161f712bee8f396f3bb38ecbe98c40ecc2f075ea5c0d3e7576b2b380`.

1. The G-space Gaussian precision is the polar image of the A Perron vector,
   not the A covariance relabeled. The signs in the positive outer-loop trial
   give the two required eigenprecisions. Its normalization and complete
   physical cold projection use the stated inherited operator limit.
2. The radial normalization includes probability Haar. The separate exact
   Euler-beta checker does not reuse the certificate's factorial-moment
   implementation. The shared Casimir has independent symbolic and 6j checks.
3. P_R retains every relative angular j for n,m<=R. The omitted kinetic
   eigenvalue is at most c_(R+1)^3. Multiplication M is a contraction, giving
   the positive original infinite-operator tail. No high magnetic modes are
   removed by first truncating x and exponentiating a finite matrix.
4. With B=MK^(1/2)P_R and G_R=B*B, u=Bw/sqrt(m1) is an actual full-space
   vector. Direct cyclic trace expansion gives exactly
   `||P_u_perp A_R P_u_perp||_HS^2=Tr G_R^2-2m3/m1+(m2/m1)^2`.
   The true root is at least m2/m1 and the omitted norm enters the numerator
   additively, proving the displayed nonvacuum ratio bound by min-max.
5. Read the complete certificate code: positive Bessel tails and exponential
   Taylor remainders, exact radial moments, 6j signs and square roots, dyadic
   outward rounding, matrix moments and final rational target. Squaring
   intervals crossing zero uses a safe lower endpoint, and square root uses
   integer arithmetic. No floating norm/eigenvector is accepted as evidence.
6. All three rational seeds were fixed before final interval acceptance.
   Frozen reruns of every final acceptance and diagnostic script produced
   identical result bytes. That verifies the executed packet, not all inherited
   analytic theorems or absence of every software/compiler error.

## Status discipline

No review upgrades the inherited SD5/RP or continuum inputs to a completed
proof. The three finite graph outputs certify their exact accepting
inequalities within the stated analytic reduction. Floating refinements,
even with extremely small residuals, are not interval spectra. A complete
fixed-cell physical complement is not the full growing target torus.

Late BDR, BCV and CBDV overlap changed event credit, not mathematical truth.
BC1/BC2, BD1, BC3/BC4, BW1 and IR1/IR3/IR4 are retained as
reconstructions/refinements with zero final new credit. See the scoped reads
in [BCV phase review](validation/BCV-PHASE-DEDUP.md),
[BCV strip review](validation/BCV-STRIP-INTAKE.md),
[CBDV coherence review](validation/CBD-COHERENCE-DEDUP.md) and
[CBDV preparation review](validation/CBD-IR-DEDUP.md). The latter deliberately
retains only the explicit two-dimensional mesoscopic exponents/full one-step
deflation failure in IR2, rather than claiming a new general distinction
between energy and fidelity. Incoming authors' programs were not replayed.
All remaining open dynamical and external-audit costs are in OPEN-INPUTS.md.
