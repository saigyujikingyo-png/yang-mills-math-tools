# Bridge43 / TT2 concurrent deduplication

2026-12-09. Reviewer: temporal_trial43, same active model team.
**Review/integration only: zero ETD events.** No numerical program was
rerun and no additional theorem was opened for this review.

Live shared HEAD read: `e008ecb38153443593d16f9566e94eccdf619335`.
Incoming Bridge43 packet was reported at `8cc63fe8` and is retained in
that shared tree. The two following proof files were read **in full**:

- [SL2-GOOD-RELATIVE-FRAME-SOFT-SOURCE.md](../../etd43-signed-boundary-preparation-20261209/signed_loss/SL2-GOOD-RELATIVE-FRAME-SOFT-SOURCE.md)
- [SL3-ALL-FACE-FRAME-CONCENTRATION.md](../../etd43-signed-boundary-preparation-20261209/signed_loss/SL3-ALL-FACE-FRAME-CONCENTRATION.md)

Compared against the complete frozen local
[TT2-MIXED-LOCAL-PROBES-MISS-THE-VACUUM.md](../temporal_trial/TT2-MIXED-LOCAL-PROBES-MISS-THE-VACUUM.md).
This is a strict novelty/scope comparison, not a new external proof audit
of every imported SL lemma or of SK1/SK2.

## 1. Common material must receive no new credit

The graph family, original Wilson law and spectral counterexample state
are the same. Both streams use the filled L by L planar disk with free
boundary and complete Gauss projection. Both inherit SK1/SK2's complete
fixed-graph cold transfer theorem and its true A=MKM stationary covariance.
Both select the unique lowest sine mode and its SO(3)-invariant radial
quadratic, with eigenvalue ratio exp(−2 omega_L).

TT2's normalized wavefunction Psi is exactly SL2's limiting normalized
physical eigenvector phi=Omega f, up to a harmless global sign convention:

\[
f=(|Z|^2-3)/\sqrt6,\qquad
\Psi=\sqrt{2/3}(S_0|q_0|^2-3/2)\Omega.
\]

Since Z=sqrt(2S_0) q_0, these formulas coincide. The actual isolated
eigenbranch, exact vacuum orthogonality, physical state admission and
beta-first order of limits also coincide. They must not be described as
two discoveries of an admitted soft physical mode.

The complete propagation ratio q^N and the two-replica loss 1−q^(2N)
come from the same spectral fact. Using N of diameter order in TT2 and
N=o(L) in SL2/SL3 does not create another spectral mechanism. The
different time scales illustrate different consequences of that same
mode and add no independent event credit.

## 2. The measured quantities and returned estimates are different

| Item | SL2 / SL3 | TT2 |
|---|---|---|
| Observable | A nonlinear relative adjoint frame in two stationary replicas, minimized over a common O and direction n | The original bounded operator B_p K_e^s B_p, with a magnetic multiplier on each side of one temporal link convolution |
| Law / weight | Source-weighted pair law with squared difference-lift density | Vacuum and excited-state quantum expectations on the same full physical A space |
| New quantitative issue | Good frame occupation despite small full signed source loss | Every selected mixed temporal probe has nearly equal vacuum and excited expectations despite exact vacuum orthogonality |
| Main estimate | Four-anchor small-ball control (SL2), then all-face frame concentration with full Tr Sigma² budget (SL3) | Exact mixed bridge normalizer and Wick ratio, with a uniform O((L+1)^−3) discrepancy at every original p,e |
| Extra actual-operator input | Convergence of the full A eigenwavefunctions and rooted magnetic frame multipliers | Strong convergence of the individual original partial convolution K_e and fixed powers, proved separately from full A convergence |

The probes in TT2 include adjacent original p,e. Their factors genuinely
do not commute. They are not multiplication observables on the spatial
pair law and are not the optimized unsigned frame statistic. Conversely,
TT2 does not prove SL2's source-weighted four-anchor occupation or SL3's
all-face concentration. Neither displayed return is obtained just by
substituting notation into the other.

## 3. Why TT2's mixed response remains a substantive additional return

The key TT2 computation keeps the full mode vectors a,b and their actual
shared-edge contraction d=B_pe. For fixed u,s it gives

\[
F_0=[(1+u v_b)(1+s v_a+su d^2/4)]^{-3/2},
\]
\[
\frac{\langle\Psi,B_pK_e^sB_p\Psi\rangle}{F_0}
=(1-\zeta-\eta)^2+\frac32(\eta-\zeta)^2,
\qquad
\zeta+\eta\le\frac{2\pi(\sqrt2u+s)}{(L+1)^3}.
\]

The d² term and both marginal/cross-covariance effects are essential.
The normalizer has a uniform positive lower bound for bounded parameters.
These are mixed matrix elements with a temporal insertion, not the
Gaussian frame small-ball or matrix-concentration calculation in either
SL proof. The all-face concentration result does not supply this
normalizer or the relative expectation estimate.

Moreover, norm convergence of M K M alone does not justify replacing an
individual unlocalized factor K_e by its cold limit. TT2 separately
uses the exact original-link insertion, tree-regauged word map, its
face-incidence derivative and the normalized Wilson increment law.
It proves compact-core weak convergence and uses K_e² to obtain vector
norm convergence; contractions and density then give strong convergence
on the fixed-L extended logarithmic physical space. This specific
actual-observable admission is absent from SL2/SL3, whose extra
observables are spatial frame multipliers.

Consequently TT2 answers a further proposed repair: after failure of
spatial frame or curvature information, adding the displayed local
magnetic/temporal tests still does not select the vacuum. It does so
with a paid original-operator comparison. This is a genuine additional
observable-level obstruction, although it uses the same soft mode and
does not generate a new infrared dynamical estimate.

## 4. Strict count recommendation and scope

**Retain TT2 as at most one new linked return.** Its new content is the
mixed original temporal-probe formula, quantitative uniform comparison
and separate actual partial-K passage, taken together. Count the state,
old spectrum, Gaussian radial normalization, physical admission, time
restatement, individual checks and this review zero. TT1 remains zero.

Conceptually group TT2 and SL2/SL3 within the same broader obstruction
family: a delocalized physical mode can defeat acceptance based on
unsigned spatial frames or a specified collection of local tests. Do
not advertise them as independently discovered nonperturbative
mass-generating mechanisms, or count their common counterexample state
again. The incoming authors' SL2/SL3 counts remain their own; this
review neither imports nor adds them to the local event total.

All three proofs retain the ordered cold planar scope. None pays the
target simultaneous beta~log L limit or all winding sectors on a
three-dimensional spatial torus. TT2 establishes neither arbitrary
local spacetime tomography equivalence nor a counterexample to a
collective conditional-variance inequality with additional paid
dynamical hypotheses. SL3 likewise explicitly leaves such comparisons
open. Their limitations and the physical mass-gap status are aligned.

No changes to the frozen temporal packet or its checksums were needed.
