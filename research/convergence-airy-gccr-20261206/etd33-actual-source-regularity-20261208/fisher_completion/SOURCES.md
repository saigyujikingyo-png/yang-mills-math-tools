# ETD33-FC — primary sources, discovery, and read scope

2026-12-08. This is the source ledger for `REPORT.md` and `EVENTS.json`.
Source theorems supply mechanisms under their own hypotheses. The displayed
actual-law statements and countermodels are proved in this packet. No source
is presented as having proved the Wilson hypotheses that remain open.

## Primary reads used in the five returns

### P1 — score projection; FC1 and the FC2 conditioning audit

David Pollard, **A note on insufficiency and the preservation of Fisher
information**, arXiv:1107.3797v2, PDF revision 20 April 2012.

<https://arxiv.org/pdf/1107.3797>

Actually read: Theorem 7 and its proof in §5, including the conditional
expectation of the score and the quadratic-mean argument. The distinction
between information preservation and sufficiency was retained.

Mechanism used: a score after an actual statistic/marginal is a conditional
projection of the original score. The adaptation differentiates a smooth
actual pair law and computes the conditional score variance explicitly.
The source does not give the reverse essential-supremum budgets J or R for
the Wilson model. Its general theorem is not invoked to identify an
independently redrawn posterior variable with the original conditioned one.

### P2 — rare smooth modes with a paid mean derivative budget; FC2

NIST Digital Library of Mathematical Functions, **10.29.3** (I0 derivative)
and **10.40.1** (fixed-order large-positive-argument asymptotic).

<https://dlmf.nist.gov/10.29>

<https://dlmf.nist.gov/10.40>

Actually read: the displayed formulas, variable/order restrictions and
large-argument sector. The circle kernel uses I0 and I1 at positive real
eta. The Fisher identity is also derived directly by periodic integration
by parts, rather than inferred from numerical Bessel evaluations.

Mechanism used: the normalized von Mises Fourier eigenvalue I1/I0 tends to
one, while its Fisher cost is eta I1/I0. A rare stationary component pays
this cost in the mean and leaves the normalized L2 eigenmode intact.

Oleg Lazarev and Elliott H. Lieb, **A smooth, complex generalization of the
Hobby–Rice theorem**, arXiv:1205.5059v3, 30 March 2014; published in
Indiana University Mathematics Journal 62 (2013), 1133–1141.

<https://arxiv.org/pdf/1205.5059>

Actually re-read here: introduction, Theorem 1.1, Corollary 1.2 and its
displayed change-of-variable proof. The introduction explicitly leaves the
derivative size uncontrolled. A full new read of the main proof is not
claimed. The real SU(2) function w_K is the existing explicit ETD30 DS5
construction, not a real-valued conclusion attributed to this complex-phase
theorem. The **new** FC2 step is the rare-component Fisher estimate and the
bounded-mean countermodel.

### P3 — exact change of measure; FC3

Leonard Gross, **Invariance of intrinsic hypercontractivity under
perturbation of Schrödinger operators**, Advanced Nonlinear Studies 25(4)
(2025), 951–1024, DOI 10.1515/ans-2023-0190.

<https://www.degruyterbrill.com/document/doi/10.1515/ans-2023-0190/html>

Actually read: §6.1, Lemma 6.1 and proof, including equations (6.1)–(6.7).
Mechanism used: exact multiplication by a half-density transfers between
Hilbert spaces, with derivative/potential terms kept. Our two-endpoint
channel transformation and the row budget I_H are derived in full.

We do not import the paper's perturbative hypercontractivity conclusion,
potential assumptions, or any logarithmic Sobolev constant for Wilson
marginals.

### P4 — finite core and orthogonal residuals; FC4

Nathan Halko, Per-Gunnar Martinsson and Joel A. Tropp, **Finding structure
with randomness: probabilistic algorithms for constructing approximate
matrix decompositions**, arXiv:0909.4061v2, 14 December 2010.

<https://arxiv.org/pdf/0909.4061>

Actually read: §8.1–8.2, Propositions 8.1–8.5 and their displayed proofs,
including the block positive-semidefinite and orthogonal-projection
estimates. Mechanism used: separate an exact retained block from orthogonal
residual directions. Our two-endpoint Hilbert-space inequality and its
one-sided counterexample are proved directly.

The randomized approximation algorithms are not used as a certification
oracle. A floating matrix norm without a valid enclosure is not promoted
to a full-source theorem.

### P5 — subspace concentration; FC5

Erwin Riegler and Helmut Bölcskei, **Uncertainty Relations and Sparse
Signal Recovery**, arXiv:1811.03996v4, 26 March 2020.

<https://arxiv.org/pdf/1811.03996>

Actually read: §1.3.2–1.3.3, Lemmas 1.4 and 1.6 and their proofs.
Mechanism used: simultaneous concentration is controlled by an operator
norm between subspace projectors. The adaptation retains the actual
exceptional-set frame Gram and composes it with a preceding channel.
The elementary principal-angle bound and reserve composition are proved
in FC5, including the sharp threshold delta<sqrt(1-theta).

No Fourier incoherence, generic-position frame property, or Wilson
occupation estimate is imported.

## SciSpace discovery and partial/failed primary access

The SciSpace search actually returned **Meta Derivative Identity for the
Conditional Expectation**, Alex Dytso, Martina Cardone and Ian Zieder
(2023), IEEE Transactions on Information Theory:

<https://scispace.com/papers/meta-derivative-identity-for-the-conditional-expectation-m4q1mfqw>

The author/institutional records were opened:

<https://digitalcommons.njit.edu/fac_pubs/1610/>

<https://mcardone.umn.edu/publications>

Only abstract/metadata were available from that path; the NJIT record did
not provide the document. This is discovery and scope confirmation, **not
a read proof**. Pollard's accessible original proof and the direct
derivation in FC1 supply the used mechanism. Other SciSpace results were
not promoted to theorem evidence.

Donoho–Stark, **Uncertainty Principles and Signal Recovery**, SIAM Journal
on Applied Mathematics 49 (1989), 906–931, was located at:

<https://web.eng.ucsd.edu/~massimo/ECE287C/Handouts_files/DohonoStark.pdf>

The open returned no extracted text; attempted screenshot calls did not
return readable images in this tool path. No proof read is claimed. The
read Riegler–Bölcskei arguments provide the source mechanism actually used.

## Existing cards and current intake

Read from the local repository:

* ETD30 `DIRECT-CONTINUATION.md`, especially DS4 residual certification,
  DS5 finite-source invisibility and its explicit smooth SU(2) construction.
* ETD30 `WORD-CONTINUATION.md`, especially the actual signed source Gram,
  exceptional-set form inequality, exterior-adaptive source contract and
  actual L2 tail requirement.
* Incoming `ASR20-ACTUAL-PHASE-CYCLE-ROW-RESERVE.md`, the overview supplied
  under `next33_intake`. FC5 takes the stated reserve as a conditional input;
  the full incoming cycle proof and its checker were not replayed by this
  agent.
* `AGENTS.md`, the relevant current workflow and source-contract sections.
  The coordinator resolves the live branch and handles integration.

These reuses, source refreshes and compatibility reads add zero events.
The initial integration head is pinned in `REPORT.md`. Files in this
subdirectory are additive and do not modify older results.

## Shared laboratory-method refresh — zero extra events

The parallel `wilson_high_modes` agent owns the current-round public
OpenAI/Anthropic/DeepMind refresh and its exact retrieval ledger:
[shared source cards](../wilson_high_modes/SOURCES.md). This ledger was
read after it was written. It records actual opens, complete returned
texts, exact commit hashes and Git blob identifiers for OpenAI
`lean/docs/119.md`, Anthropic `FinalCheck.lean`, and DeepMind
`aletheia/README.md`. The original remote opens were performed by that
agent; reading its ledger is not counted as a second independent refresh.

This packet uses their methodological separation of proposed theorem,
formal scope, adversarial verification and revision. It does not claim
those laboratory files contain a Wilson proof, that their code was run
here, or that another model independently reviewed this packet. No count
is added for that refresh.
