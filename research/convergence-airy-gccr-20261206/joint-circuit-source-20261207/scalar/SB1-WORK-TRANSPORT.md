# SB1 — Exact work identities need a transported variance budget

**PROVED-DRAFT; exact finite conditional Wilson controls.** Base `381d76408692ff6cf1a804bfe19ef8db49d34b57`. The target is the actual class scalar, not a normalized Fisher distance. This ticket was opened in TRIGGERS.md before primary proof reading.

## Obstacle, source, and return

An exponential-work estimator gives the missing unnormalized ratio, but can it do so at controlled cost? We read Caselle–Costagliola–Nada–Panero–Toniato, *Jarzynski's theorem for lattice gauge theory*, arXiv:1604.05544v2, §2, equations (2)–(12) and the telescoping invariant-kernel construction. The usable mechanism is an exact weighted-path identity, not an assertion about practical variance or physical mass. Our return is a finite-step identity without detailed balance and an explicit original-Wilson counterexample with a zero scalar but exponentially bad work variance, followed by its exact center-transport repair.

## Finite-step, same-source identity

Let `w_j>0` be actual integrable weights on one fixed configuration space, with all class constants, source factors and boundary labels included, and `Z_j=integral w_j`, `p_j=w_j/Z_j`. Let `K_j` be any probability kernel preserving `p_j`, not necessarily reversible. Draw `X_0~p_0`, then `X_j~K_j(X_{j-1},.)`. Define

\[
 R=\prod_{j=1}^n\frac{w_j(X_{j-1})}{w_{j-1}(X_{j-1})}.
\]

Then **for every finite n**, `E R=Z_n/Z_0`. Proof: multiplication by the first ratio turns the initial measure into `w_1/Z_0`; integrating `K_1` leaves it invariant. Iterate. This specified discrete update order has an exact identity; no continuous interpolation limit or detailed-balance theorem is needed. A different update rule must be checked separately. Physical Euclidean time and algorithmic work-path time are unrelated.

For a differentiable invertible transport `Phi` with the same base reference measure, use instead `R_Phi(x)=w_1(Phi(x)) J_Phi(x)/w_0(x)`. The change-of-variables theorem gives the same ratio. Triangular Haar-preserving center changes have `J=1`. A source inside the modified coordinates must be evaluated at `Phi(x)` too.

## Exact original six-plaquette counterexample

Freeze the complement of one link in a four-dimensional Wilson lattice, with its six staples all equal to the identity. In quaternion coordinates `u in S^3`, its original conditional weight is

\[
 w_0(u)=e^{6\beta u_0}.
\]

Flip the six corrected plaquette signs incident to that link, the contractible center coboundary `delta 1_e`. This gives `w_1(u)=e^{-6 beta u_0}`. With probability Haar,

\[
 Z_4(h)=\int e^{h u_0}\,du=\frac{2I_1(h)}h
       =\sum_{n\ge0}\frac{h^{2n}}{4^n n!(n+1)!},\qquad Z_1/Z_0=1.
\]

The direct one-step work is `R=e^{-12 beta u_0}`. Nevertheless,

\[
 \mathbb E_0R^2=\frac{Z_4(18\beta)}{Z_4(6\beta)}
 \sim 3^{-3/2}e^{12\beta}.
\]

Thus a vanishing free-energy difference does not control the second moment. A product of conditionally isolated stars multiplies these factors; this is a conditional calibration, not an assertion that the full Wilson vacuum is a product law.

Now use the exact allowed change `Phi(u)=-u`. Then `w_1(Phi(u))=w_0(u)`, and the transported work equals **1 at every configuration**. Equivalently exact conditional Haar integration pays this entire contractible contribution before estimation. This operation does not erase a nontrivial global twist: a cohomologically nonzero cocycle cannot be written as a private-link coboundary.

## Verification and scope

`sb_checks.py` encloses each Bessel series by exact rational positive terms and a geometric tail. At beta=1,2,4 the untransported second moments are approximately `32838.5091`, `5.211719324e9`, and `1.364922750e20`; the exact ratio and transported second moment are both 1. An independent 81-path rational calculation uses nonreversible three-state invariant kernels and checks the finite-step ratio `9/7`.

No Monte Carlo, Markov-chain mixing theorem, rare-event probability estimate, or continuum assertion is made. The Abelian circle analogue replaces `Z_4` by `I_0` and has the same algorithmic obstruction. The next gate is a bounded two-sided **actual scalar** bracket after exact erasure, including non-invariant sources; this triggers SB2.
