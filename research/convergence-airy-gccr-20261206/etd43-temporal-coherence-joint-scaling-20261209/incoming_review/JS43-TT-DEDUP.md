# ETD43-JS PB1/PB2 versus TCJS T1/TT1/TT2

2026-12-09. Same-team scoped review by temporal_trial43.
**Zero new ETD events.** No tests were run and no prior proof, frozen
packet or event ledger was changed for this review.

Incoming proof commit: `38b987e0e3e750641a4d71bb2af263c45e7538f8`.
Shared navigation HEAD: `f6254eb43d5822c4df12efa8440e7f49f1d15de7`.

## 1. Complete reading scope

Read the entire incoming [propagator_band/REPORT.md](../../etd43-joint-scaling-20261209/propagator_band/REPORT.md),
including the actual-law contract, PB0, the complete PB1 and PB2 proofs,
and their controls/remaining gate. Also read its
[LATE-INTAKE-DEDUP.md](../../etd43-joint-scaling-20261209/propagator_band/LATE-INTAKE-DEDUP.md)
and event ledger. Read the full local
[T1](../T1-ACTUAL-TIME-BLOCK-COMPRESSION.md) and compared against the
already fully read/authored frozen
[TT1](../temporal_trial/TT1-CDF-PHASE-TEMPORAL-RESPONSE.md) and
[TT2](../temporal_trial/TT2-MIXED-LOCAL-PROBES-MISS-THE-VACUUM.md).

The purpose is exact claim overlap and admissible scope. It is not an
independent re-audit of all ETD36 tilt or CBDV vacuum-curvature inputs,
the cited approximation-theory sources, or numerical certification.

## 2. PB0 and T1 coincide; both remain zero

They apply the same inherited positive kinetic tilt to the exact
normalized full block X_t=(G/lambda)^t, t>=1. The factorization through
X_1^(1/2), or domination 0<=X_t<=X_1, gives time-independent charge
moments. The existing Jackson second-difference proof then gives

\[
\|X_t-\Phi(X_t)\|\le C_J\beta\sum_xw_x^{-2}.
\]

Both preserve the complete endpoint charge labels and multiplicities,
all relevant electric sectors, and the actual Perron normalization.
Both explicitly distinguish this operator from a product of individually
filtered microscopic time steps. Neither computes the full block or
its unknown complete nonvacuum margin. This is an exact shared return,
already assigned zero on both sides. Its additional domain exposition,
spectral bookkeeping and physical-time placement create no extra count.

## 3. PB1 is distinct, with a narrower dynamical implication than its name may suggest

PB1 ranges over every probability phase measure whose Fourier support
lies in [-W,W]. The finite-shift numerical-radius argument yields

\[
|\widehat\mu(k)|\le
\cos\frac{\pi}{\lfloor W/k\rfloor+2}.
\]

Combined with the explicitly inherited actual-vacuum partial-charge
atom cap, it gives finite-beta bounds on both P−Phi_mu(P) and the norm
loss of Phi_mu(P), for the true Perron projector P. The characteristic
scale is beta/(W+c sqrt(beta))², with explicit h,zeta constants in the
incoming proof. The two independent draws of the scalar marginal p_m
are an algebraic identity for this rank-one input, not a declaration of
independence between original boundary sites.

This is not already T1's upper approximation bound or its inherited
subthermal-band corollary. It also goes beyond BW3's particular Jackson
kernel and ordered fixed-square cold sharpness. The distinction is the
whole positive finite-Fourier-band channel class and the finite-beta
actual-vacuum statement. TT1's CDF phase computation supplies neither.

However, the incoming complete-time-block consequence is exactly

\[
1-\|\Phi_\mu(X_t)\|\ge(1-q_t)\delta,
\qquad q_t=\|X_t-P\|.
\]

The unknown complete physical contraction remains in 1−q_t. It is not
removed by the vacuum estimate. Therefore PB1 does not produce a
nonperturbative margin or uniformly strengthen every time-dependent
conclusion in T1. Its finite-beta channel-class improvement and its
conditional dynamical use must be reported separately. The inherited
vacuum-curvature/charge-cap input remains explicit; no all-window or
reflection-positivity assumption should be silently added or dropped.

The lower bound applies to positive finite-band phase averages. It is
not a lower bound for every band matrix, boundary trial family or
algorithm, and is not automatically additive in the number of switches.
Within these limits PB1 is a distinct incoming result. Do not recount
it as a TCJS event during intake.

## 4. PB2 is a distinct signed operator correction and does not preserve PSD

PB2 applies one polynomial to the joint channel,

\[
\mathcal B_r=I-(I-\Phi)^r.
\]

Its multiplier vanishes wherever the original joint band multiplier
vanishes, so the external rectangular charge band does not grow by r.
Its map norm is at most 2^r−1, independent of boundary size. The proof
uses all-order original kinetic-tilt moments and commuting-charge
functional calculus to bound every mixed commutator. Repeated symmetric
second differences then yield, for fixed r,

\[
\|X_t-\mathcal B_r(X_t)\|
\le\pi^{2r}D_{2r}
\left(\beta\sum_xw_x^{-2}\right)^r,
\qquad t\ge1.
\]

This higher-order joint-channel cancellation is absent from T1, TT1
and TT2. T1 is the positive first-order Jackson comparison. TT1 changes
a trial state's phase and computes its exact time response; it does not
form a signed linear combination of channels. TT2's mixed observables
are individual bounded physical operators, not endpoint phase-channel
corrections. The phrase “mixed commutators” in PB2 refers to charge
generators at several switches, not TT2's magnetic/partial-kinetic
Gaussian bridge.

The positivity cost must accompany every use of PB2. For r=w=2 the
incoming three-charge multiplier matrix has determinant
−2225/11664. The exact continuous square's strictly positive Perron
coefficients turn it into a congruent negative-determinant principal
minor of B_2(P). Norm convergence X_t→P on that fixed finite graph then
transfers the failure of positivity to sufficiently long finite actual
blocks. The corrected operator is Hermitian, but is **not generally
positive semidefinite**, and is not a new positive Wilson probability
law. It cannot be inserted unchanged into a theorem requiring a
positive residual or positive-order comparison.

The report retains the necessary controls: r is fixed before all
limits, the constants D_(2r) grow rapidly, the original full block
still must be evaluated, and a block evaluation error eta is amplified
by at most (2^r−1)eta. For r=2, the stated tolerance improvement does
not remove the extensive switch factor. These limits prevent an
unjustified growing-order or efficient-algorithm claim.

## 5. Exact square overlap and the absence of a duplicated TT2 probe

PB2's nonpositivity control and TT1 share the already inherited exact
square character kernel

\[
G_\beta(n,m)=c_n^2c_m^2e^{-\beta}
[I_{|n-m|}(\beta)-I_{n+m+2}(\beta)]
\]

and its strictly positive Perron coefficients. Those data receive zero
new credit. The conclusions differ: PB2 tests whether a signed channel
output remains PSD; TT1 evaluates the CDF-winding phase's complete
time response through the inherited Mehler/Laguerre spectrum. TT1
already counts zero and remains zero.

No PB0–PB2 result supplies TT2's full-mode normalizer for B_p K_e^s B_p,
its uniform O((L+1)^−3) vacuum/excited expectation comparison, or the
strong limit of an individual original partial convolution K_e. The
new PB report contains no duplicate of that mixed-probe return.
Conversely TT2 does not establish PB1's universal positive-channel
coefficient bound or PB2's collective signed correction.

## 6. Final accounting and scope verdict

- PB0 and T1: exact overlap, both zero.
- TT1: supporting completion, zero; its inherited square data are shared
  ingredients of PB2's control, not another event.
- PB1 and PB2: distinct incoming claims relative to the inspected TCJS
  proofs, subject to their explicit inherited assumptions and positivity
  restrictions. Their counts stay in the incoming ledger.
- TT2: no duplicate mixed-probe theorem found; its previous at-most-one
  retained status is unchanged.
- This review, source reopening and integration: zero.

No blocking conflict was found within this scoped comparison. All
complete-block approximation bounds still leave the actual centered
physical-time contraction unpaid. The signed repair is an approximation
tool with a paid Hermitian perturbation error, not a positive-residual
certificate or a mechanism producing a four-dimensional mass gap.
