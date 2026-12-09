# BP43-1 versus JC1–JC3: strict object-level deduplication

Date:2026-12-09. Reviewer: joint_cold workstream, same team/model.
Review/import event count: **0**. This memo performs scope and duplication
review; it does not promote an incoming PROVED-DRAFT to independently
audited status.

## Read scope

Read in full the incoming8cc63fe8 packet's
`etd43-signed-boundary-preparation-20261209/boundary_prepare/REPORT.md`,
and the corresponding BP43-1 section of
`ETD43-POSITIVE-BRIDGE-SIGNED-DYNAMICS.md`. Also read its event ledger.
Content hashes at review:

* Boundary preparation REPORT:
  `34073814ff4c629bcce732c4a17683debd4217db6e083d1ca85b27887124d2a8`.
* Main report:
  `85fca817bbb8866085cd60a2d104140878f98d439effba91fb4169103241f1e8`.

Comparison is against our frozen JC1,JC2,JC3 proofs and their exact
contracts. No code was run or replayed for this memo. No existing frozen
file, incoming report, count or source claim was modified.

## Verdict

**BP43-1 is not a duplicate of JC1,JC2 or JC3 at the level of its proved
objects and returns.** Preserve the separate theorem identities and their
dependencies. The general product-logarithm accumulation step is common
standard algebra and contributes no separate novelty or event count to
either packet. The matching exponents beta^-2 and beta^-4 do not identify
the states, measures or error coefficients being compared.

## 1. BP43-1 and JC1 compare different actual states

| Feature | BP43-1 | JC1 |
|---|---|---|
| Reference being approximated | Actual Perron vacuum Omega_beta of the complete one-cell Gram operator G_beta | Actual normalized magnetic seed h_beta=M_beta1/||M_beta1|| |
| Trial/reference family | Heat-character vector with coefficients `(n+1) exp[-sqrt(2)n(n+2)/beta]`, followed by explicit spectral corrections | Gaussian density in the principal configuration logarithm chart, including the Haar Jacobian |
| Variables used in the correction | Thermal representation label `(n+1)/sqrt(beta)` | Configuration vector `x=sqrt(beta) log U` |
| Original growing geometry | Filled squares joined by original bridge links forming a cactus tree; full rooted angular carriers, common Gauss and correlated bridge rotations retained | Free-boundary filled planar disk, including neighboring faces with shared original edges; exact independent Haar face coordinates apply to the magnetic law only |
| Quantities actually controlled | True vacuum fidelity and true Perron-normalized Rayleigh fraction; also full deflation failure on an actually uniformly gapped graph family | Hellinger fidelity/TV between the magnetic seed law and its Gaussian approximation; no true-vacuum or full Rayleigh estimate |

BP's one-cell fidelity coefficient is
`C_0=3571/65536+15sqrt(2)/2048`, whereas JC1's product seed fidelity has
coefficient1/16. They are not two evaluations of the same quantity.
The first solves an actual eigenvector perturbation problem containing the
magnetic and kinetic operators. The second expands the exact single-face
Wilson probability density, whose square root is a specified seed.

BP additionally pays the same-grid weighted Fourier remainder and a
spectral residual against the isolated true Perron root. JC1's compact
configuration-tail argument does not supply that eigenvector theorem.
Conversely, BP does not prove JC1's exact original-planar magnetic-law
comparison or its TV statement on that larger class of filled disks.

Width retuning in BP and covariance retuning in JC1 both leave an
irreducible fourth-order polynomial component, but those components live
in different expansions. This shared projection mechanism is not an extra
event in either packet, and the two numerical coefficients must not be
identified.

## 2. BP43-1 and JC2 repair different targets

BP multiplies an actual character trial by
`1+h_1((n+1)/sqrt(beta))/beta`, then recursively constructs higher
eigenvector corrections on the same character grid. Its leading-coefficient
induction proves that **every fixed preparation order in that specified
family** has a nonzero next mismatch with the true Perron vacuum. Both
true fidelity and true Rayleigh losses are quantified. Its cactus return
also uses an inherited complete rooted spectral bound to distinguish a
failed trial from a genuinely slow physical mode.

JC2 instead constructs a positive configuration-space radial transport

\[
T_\beta(y)=\left[1+\frac{|y|^2-3}{24\beta}\right]y
\]

for the actual magnetic seed density. It proves one explicit next score
and the coefficient2721/40960 in the product squared-fidelity logarithm.
It does **not** prove nonzero corrections at all fixed orders or a
Perron-normalized Rayleigh coefficient. Its conditional observation about
the cost of a first nonzero remaining score is not BP's all-order theorem.

JC2's exact radial CDF completion is an additional distinction. It sends
the known magnetic seed exactly to a Gaussian for every beta and face
count. It does not send the unknown true Perron vacuum to that Gaussian.
The transformed complete operator still contains

\[
Z_{\rm mag}^{M}\sqrt{\gamma_M(y)}\,
k_{\rm actual}(Q_\beta(y),Q_\beta(y'))\,
\sqrt{\gamma_M(y')}.
\]

That surviving actual kinetic kernel carries the unproved dynamical
comparison. Therefore JC2's exact seed transformation neither contradicts
nor solves BP's fixed-order true-vacuum preparation obstruction.
An exact seed coordinate change and a finite-order Perron trial are not
interchangeable claims.

BP's growing-time statement uses exact spectral powers on its cactus
and proves that the chosen trial denominator remains inadequate even
when true propagation contracts well. JC2 asserts no corresponding
uniform-time preparation or residual bound. This part of BP is also
not covered by JC2's exact unitary identity.

## 3. BP43-1 does not duplicate JC3's coarse-law theorem

JC3 retains the outer holonomy of the actual planar magnetic seed law.
Its distribution is the exact convolution `w_beta^{*M}`. It pays every
representation using a Riccati Bessel bound and proves TV-to-Haar control
when M/beta grows, plus whole-group heat-law convergence when M/beta
approaches a positive constant.

BP concerns a true-vacuum preparation and full Rayleigh/deflation problem.
Its weighted thermal-grid Fourier expansion is not a coarse holonomy
distribution theorem. In particular its temporal power N is not JC3's
face count M or the coarse diffusion parameter M/beta. Neither report
can be substituted for the other by relabeling these parameters.

The exact SU(2) characters, Bessel recurrences and prior full-cell
Gaussian kernel are shared mathematical infrastructure. They receive no
new credit in this comparison. The objects and completed returns remain
distinct.

## 4. Integration and counting recommendation

* Preserve BP43-1's existing one-event identity in its own incoming ledger.
  This import/review does not add that event again to our workstream.
* Preserve JC1–JC3 with their narrower statements. Do not describe JC1 as
  proving a true-vacuum preparation failure, or JC2 as constructing a
  true vacuum, merely because BP establishes related statements elsewhere.
* Do not split quartic corrections, width retuning, logarithm algebra,
  parameter values, all-order consequences, temporal deductions or replay
  into extra event counts. The existing packets already group these.
* Retain the separate inherited hypotheses: BP's exact rooted cactus
  bridge factorization and all-mode bound; JC's actual planar Haar face
  coordinates and unchanged coupled temporal operator.
* Neither packet proves the target three-dimensional spatial-torus
  preparation or complete four-dimensional fixed-physical-time contraction.
  All statements retain PROVED-DRAFT scope and the physical gap stays OPEN.

This is a zero-count deduplication record, not a fresh extension of either
mathematical result or an independent verification of their executable checks.
