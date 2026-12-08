# ETD30 direct signed-source ledger

Baseline supplied by the coordinator: active HEAD
`e3581554d0722292821d91de3c0fea03be494dde`.
The alternate-branch ETD29 center-redundancy draft at `1f7d13ed` was read as
a scoped reference only; it is not copied into or treated as integrated work.
This subtask does not modify GitHub, repository state, or other writers' files.

The named gate is **P1-ACTUAL-SIGNED-HOLONOMY-DIRECT-COMPRESSION**. The actual
conditional pair law, its two true marginals, all retained exterior/source
weights, global (not coordinatewise) center parity, and physical-time scope
must be retained. No inference from rowwise absolute Gram loss is permitted.

## Trigger DS1 — direct tensor spectrum loses its scope under source caps

Observed obstruction: ETD29's independent Wilson columns have a strongly
contracting odd operator while their absolute Gram overlap vanishes
exponentially in the number of columns. A norm argument should avoid that
overlap, but the existing uncapped tensor model does not by itself license
arbitrary conditioned endpoint weights. Need to establish exactly which
source caps retain tensorization, and test globally even caps that correlate
columns.

Retrieval plan: primary maximal-correlation tensorization proof, then a direct
Hilbert-space parity derivation for the actual capped product law. The
anticipated adversary is a positive, globally center-even cap that aligns all
columns, potentially turning the product channel into a collective rotor.
Status: completed scoped return DS1; proof and finite continuous controls below.

## Trigger DS2 — a direct global norm can be defeated by a rare slow sector

Observed obstruction: discarding the absolute-Gram criterion does not remove
the known rare-mode failure. A near-unit singular value can live on a set of
small actual probability while every bounded prescribed marker has little
mass there. Neither excluding that sector nor normalizing it to unit source
mass is legitimate for the present scalar.

Retrieval plan: primary spectral-profile/localization mechanism, followed by
a new direct spectral-projection estimate for the signed Gram operator itself.
No theorem for a positive Markov kernel will be imported into a sign-changing
kernel without a fresh proof. Need an actual nonhomogeneous, bounded-source
composition rule and a continuous-space rare-mode control.
Status: completed scoped return DS2; direct capacity and full leakage proof below.

## Trigger DS3 — spectral capacity is not automatically an executable input

Observed obstruction: introducing a slow spectral projector is not a proof
that the actual source avoids it. A computable test must use signed moments
under the correct law; finitely many small moments cannot by themselves prove
absence of an arbitrarily small mass at eigenvalue one.

Retrieval plan: primary moment-duality/quadrature method. Reattack with an
explicit polynomial majorant, retaining the worst slow mass allowed by the
moments. Test both a single exact continuous-group mode and a two-component
rare-mode distribution. Physical-time use will require an actually repeated
operator, not merely alternating conditional replicas of one band.
Status: completed scoped return DS3; sharp moment return and nonnormal control below.

## Initial discovery, not completed cycles

The first search located the primary arXiv paper 1304.6133, Goel--Montenegro--
Tetali's 2006 spectral-profile paper, and Bertsimas--Popescu's 2005 moment
optimization paper. Discovery snippets do not count as completed ETD cycles.
Completed reading scope, derivations, actual checks and remaining blockers
are recorded below. No twenty-cycle completion is claimed.

## Completed return DS1 — product-cap theorem and correlated-cap obstruction

**Failure attacked.** The uncapped column eigenvalue cannot license an
arbitrary exterior cap. Taking rowwise absolute Gram loss also loses the
known column tensor contraction exponentially with M.

**Original-source read.** Peyre, arXiv:1004.1602v2, Theorem 1.1.19 and its
product proof; §3.1 conditional-correlation warnings and definitions.
Anantharam et al., arXiv:1304.6133, true-marginal SVD formulation and
Theorem 2 including its tensor/Kronecker proof. A SciSpace search
independently identified Peyre's paper; the mathematical reading was the
primary arXiv PDF, not that search synopsis. The conditional N-against-M
extension was inspected only as a possible future adapter; its actual
Wilson partial-conditioning hypotheses were not paid.

**Substantive return.** DIRECT-SIGNED.md §2 proves exact parity
tensorization under product individually even caps, using true capped
marginals, and a cap-uniform O(beta)-width reference bound. It also
constructs positive globally-even correlated caps whose limiting odd
Rayleigh value is I2(M beta)/I1(M beta). A finite M=2 law reduces by exact
Haar integration to a one-dimensional integral, with analytic zero-cap
and infinite-cap controls. U1 has the same obstruction.

**Actual checks.** 30 finite positive capped product laws; maximum global
odd norm identity error 3.331e-16. Continuous SU2/U1 double-column
quadrature: 48 parameter pairs, orders 128/256, 24 comparisons to adaptive
QUADPACK; maximum two-rule difference 1.4761e-13. Analytic zero-cap
control error at most 1.7764e-15. These are reference integrals, not
interacting Wilson samples. The largest adaptive error *estimate* was
3.901e-9, so agreement of two rules is not an interval certificate.

**Blocker remaining.** Actual transverse/cap correlations and their
source-dependent exterior distribution are not bounded by this theorem.
The correlated caps were not assumed to be admissible new Wilson
sources: they refute the broader algebraic inference only.

## Completed return DS2 — bounded spectral capacity and exact source leakage

**Failure attacked.** A direct all-source norm can still be governed by
a rare slow sector. Conversely, looking only at a finite compressed
matrix can miss leakage into its orthogonal complement.

**Original-source read.** Goel--Montenegro--Tetali,
arXiv:math/0505690, restricted eigenvalues, spectral profile, Theorem 2.1
and its semigroup proof. Botchev--Grimm--Hochbruck 2013, §2 exact
projected residual and §4 formula (4.2), Lemma 4.1 and its proof.
No positive Markov spectral-profile theorem is applied to a signed
kernel; the paper's localization mechanism prompted a separate proof.

**Substantive return.** DIRECT-SIGNED.md §§3--4 proves bounded-source
capacity for the true signed Gram spectral projector, including
nonhomogeneous composition, and the exact source leakage matrix
C-A* A. Its discrete residual identity gives a full-space composition
bound. A continuous Haar partition model has odd norm 1-epsilon but
bounded slow capacity exactly p, with no deleted states.

**Actual checks.** Six exact Fraction continuous-block laws; 48 vertex
capacity checks and 48 exact source-power equalities. For 96 consistent
positive-law chains containing 384 strictly positive lifted kernels,
maximum leakage identity error 2.221e-16, true-marginal matrix error
1.666e-16, telescoping error 2.776e-17, and no composition-bound
violation at tolerance 2e-11. A separate 40-law capacity check used
1,840 cube vertices and 1,280 bounded sources. Wrong Haar normalization
was detected: a source Gram error reached 2.8907.

**Blocker remaining.** Actual Wilson spectral capacities or source-frame
entries and leakage have not been bounded on the physical refinement
path. Bounded source control does not cover normalized rare-set L2
sources.

## Completed return DS3 — exact moment envelope retaining slow mass

**Failure attacked.** A slow-projector quantity is not automatically an
executable input, and a few small moments cannot rule out a small atom
at eigenvalue one. Gram powers can also be confused with nonnormal
physical composition.

**Original-source read.** Bertsimas--Popescu, SIAM J. Optim. 15 (2005),
§2 moment primal/dual and weak-duality proof; univariate polynomial
formulation. Its majorant mechanism was returned to the same true
signed Gram spectral measure. No unconstrained strong-duality claim
was needed.

**Substantive return.** DIRECT-SIGNED.md §5 proves the sharp three-moment
bound m_n <= w+(m0-w)a^n using an explicit Hermite majorant and a
matching two-atom extremizer. It supplies an uncertainty-safe polynomial
version. The rare eigenvalue-one mass is retained exactly. A nonnormal
two-state signed channel has B^2 source value 1/16 while the actual
two-step squared norm is 1/4; the manuscript excludes that erroneous
physical-time substitution.

**Actual checks.** Exact Fraction: 261 spectral ensembles; 2,040
envelope inequalities, 765 moment-matching equalities, 48 edge-case
equalities, 1,617 pointwise polynomial majorants, 2,349 uncertain-moment
inequalities. The rare plateau was recovered as exactly 1/101, not
rounded to zero.

**Blocker remaining.** Actual signed moments still need rigorous Wilson
bounds, and powers of one Gram operator are not a generic
nonhomogeneous/physical-time chain.

## New trigger and completed return DS4 — full matrix suffixes with certified Gram data

**Failure encountered after DS1--DS3.** Even the direct source-frame
bound can lose true cancellation by replacing matrix products with
products of norms. A strictly positive lifted law with a nilpotent
signed transfer has single-step norm alpha near one but T^2=0.
Additionally, approximate orthogonalization in a wrong/uncertain
marginal Gram can manufacture a false small compressed norm.

**New primary mechanism read.** Rump, Acta Numerica 19 (2010),
§10.3 preconditioning and Theorem 10.2, §10.8.1 positive definiteness
through residuals, §10.11 verified spectral norm upper bounds.
The mechanism is a rigorous enclosure from original matrix data,
not reliance on a floating singular-value approximation.

**Substantive return.** DIRECT-CONTINUATION.md §§1--3 proves the
whole-matrix suffix estimate
||T1...Tr U_r|| <= ||Ahat1...Ahat_r|| +
sum rho_i ||Ahat_(i+1)...Ahat_r||.
It derives rho from actual nonorthogonal Gram, signed cross and
squared-image Gram data with explicit uncertainty bounds. These
formulas retain nonnormal matrix propagation and every accessible
complement component.

**Actual checks.** An exact Fraction certificate uses three true
nonorthogonal Gram matrices, rational preconditioners, positive
two-state lifted kernels and nonzero 1e-8 input perturbations.
All square-root bounds are rounded upward by integer arithmetic.
Its proved two-step bound is at most **0.00500573**, versus the
single-step-norm product **0.9801**; the actual two-step operator in
that model is exactly zero. Seventy-two additional floating diagnostic
chains with 240 uncertain nonorthogonal blocks show no bound
violations; maximum isometry error 4.118e-15.

**Blocker remaining.** This validates a certificate design and an exact
finite example, not measured/certified four-dimensional Wilson
moments. The main continuum field law and source family remain unpaid.

## New trigger and completed return DS5 — finite statistics cannot certify the full spectrum

**Failure encountered after DS4.** Even exact true G, M, C and all
positive-time moments on one finite source frame could leave a whole
bounded odd mode invisible. Better arithmetic cannot repair missing
source coverage.

**New primary mechanism read.** Pinkus's author-hosted 1976 paper,
Theorem A and full proof, giving the Hobby--Rice finite-integral
annihilator via an odd map on the l1 sphere. The original 1965 AMS
PDF could not be opened and is not claimed as read. Lazarev--Lieb
arXiv:1205.5059v3 Theorem 1.1, Corollary 1.2 and proof setup were
also inspected; their smooth complex multiplier is not used to
assert positivity of a real channel.

**Substantive return.** DIRECT-CONTINUATION.md §§4--7 constructs
a center-odd w=+/-1 orthogonal to any specified finite source space.
The positive kernel 1+alpha w(u)w(v) has unchanged true Haar
marginals and exactly the same selected-source G, M, C and every
positive-time correlation as complete mixing, but odd norm alpha.
A smooth SU2 construction tanh(K Re(z1^N)) makes every prescribed
finite coordinate/Peter--Weyl degree cutoff invisible while retaining
a near-unit odd eigenvalue. The exact source-completion quantifiers
and an actual-marginal regularity adapter are stated. U1 shares
the obstruction.

**Actual checks.** Two exact continuous Haar partition models satisfy
1,024 source-coordinate power equalities with hidden odd eigenvalues
999/1000 and 999999/1000000. Smooth SU2/U1 diagnostics check
140 low-source overlaps, maximum 8.647e-17. Separately, a proved
analytic inequality plus exact rational arithmetic certifies a
smooth SU2 kernel with positivity floor 1/200 and hidden odd
eigenvalue at least
9912944534171/10004096000000 = 0.99088858545...,
while every degree<=3 polynomial source is exactly invisible.
That last lower certificate does not depend on floating quadrature.

**Blocker remaining.** These are positive continuous-group reference
countermodels, not Wilson counterexamples. They prove that finite
source data alone cannot discharge a universal full-spectrum claim.
Actual source completion and uniform tail control remain necessary.

## Actual execution record

Both commands were run in the new packet directory:

1. python3 direct_signed_checks.py --json direct_signed_checks.json >
   direct_signed_checks.log 2>&1
2. python3 direct_continuation_checks.py --json direct_continuation_checks.json >
   direct_continuation_checks.log 2>&1

Both exited 0 and report ALL CHECKS PASS. The first completed run started
2026-12-08T21:26:13.603527+00:00 and ended
2026-12-08T21:26:14.452625+00:00. The continuation run started
2026-12-08T21:34:25.329773+00:00 and ended
2026-12-08T21:34:25.465732+00:00. Environment: Python 3.12.16,
NumPy 2.3.5, SciPy 1.17.0, Linux x86_64. Before the recorded first
successful diagnostic run, a direct launch found one unmatched
Python parenthesis; it was fixed before any test executed. No
mathematical failed case was omitted.

Fraction statements, the exact upward-rounded finite certificate, and
the analytic smooth-kernel lower certificate are distinguished from
float64 SVD/eigenspace checks and ordinary quadrature diagnostics.
Neither floating point precision agreement nor an adaptive integrator's
error estimate is an interval proof.

The mathematical returns are self-contained drafted proofs plus
same-model cross-checks. No independent external model, Lean proof,
interacting Wilson Gibbs chain, ETD11 tail audit, or new complete
three-lab primary review was performed. The five recorded events
are genuine focused returns for this subtask, not the completion of
the full twenty-event repository objective.

## Late concurrent intake — zero counted events

After the two runs, read the new relative-reflection R6 row-quantile
argument and ETD29-ORBIT-STABILITY README/LATE-INTEGRATION at the
coordinator-reported live HEAD 0329d83a. No concurrent checker was
replayed and no concurrent file was modified.

DIRECT-CONTINUATION.md §9 explains the relation: the row-quantile
potential is valid but bounded by the same mean absolute Gram loss,
so the column redundancy control still distinguishes the direct
signed route. Preserve the stronger concurrent weak-coercivity
constant and the sharp whole-path Delta(max eta) reference error,
which is independent of band number. They are not overwritten by
the present finite-source criteria.

## Primary retrieval URLs

* <https://arxiv.org/pdf/1004.1602>
* <https://arxiv.org/pdf/1304.6133>
* <https://arxiv.org/pdf/math/0505690>
* <https://na.math.kit.edu/download/papers/BotchevGrimmHochbruck-2013.pdf>
* <https://web.mit.edu/~dbertsim/www/papers/ioana/Optimal-inequalities-in-probability-theory-A-convex-optimization-approach-SIAM15.pdf>
* <https://www.tuhh.de/ti3/rump/intlab/ActaNumerica2010.pdf>
* <https://pinkus.net.technion.ac.il/files/2021/02/hr.pdf>
* <https://arxiv.org/pdf/1205.5059>

No discovery-only snippet is counted as a read proof. Each source
mechanism is distinguished from the new direct derivation and from
the still-unproved actual Wilson hypothesis.
