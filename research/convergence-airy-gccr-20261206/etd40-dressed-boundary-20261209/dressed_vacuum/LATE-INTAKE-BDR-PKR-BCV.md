# Late shared-branch intake and conservative DV deduplication

2026-12-09. Reviewer: `/root/dressed_vacuum40`, same model/team. This is
an additive provenance and scope review, **zero research events**. It is
not an outside independent review, a primary-source audit of every
incoming dependency, or a numerical replay. The earlier DV proofs,
execution records, event file and manifest remain frozen. The parent
round's final deduplication ledger supersedes their earlier count.

## Checkpoints and exact read scope

The first late intake was ETD40-BDR at
`d40e0478e61623c76158b1da538c68f610002103`, including the earlier ETD40-PKR
proof checkpoint `379d88ab860c9cfe90062f938a9e54e7a975316b`.
The second was ETD41-BCV proof checkpoint
`b240c08e5058f83be01b110d23629f8db59e35bf`; local navigation HEAD was
`aa3c6a90c331fc85ab675ece0ff6a176d6e5e7ea` when its files were read.

Read in full for this intake:

- `ETD40-BDR-JOINT-BOUNDARY-RANK-DRESSED-TRIAL.md`.
- `ETD40-POSITIVE-KERNEL-RELATIVE-FRAME.md`, and the full targeted proof
  `etd39-positive-kernel-residual-20261209/magnetic_native/MN2-OFF-WELL-NATIVE-NO-GO.md`.
- `boundary-coherence-20261209/dressed_trial/RESULTS.md`.
- `boundary-coherence-20261209/root/BC1-ACTUAL-HEAT-DRESSED-VACUUM.md`.

The remaining PKR proofs, BCV root results and their complete source
packets were not individually reread here. The dispositions below concern
overlap with DV1/DV2, not blanket certification of those other packets.
No incoming execution totals or rational certificates were replayed by
this reviewer. A broad search whose output was truncated was discarded;
the targeted MN2 proof was subsequently reread in full.

## 1. DV1 and BDR R3: the main construction is the same result

Both use the seven-link, two-face original theta graph, its complete
physical operator, the inherited full-Hilbert--Schmidt cold limit with
normal covariances 3 and 5, and the same explicitly defined compact trial.
Writing `D(U)=1-Re U`, their coefficients agree exactly:

    a = gamma_5 = sqrt(1/4+1/5),
    c = (gamma_3-gamma_5)/2,
    f_beta(U,V) proportional to
        exp[-beta {a(D(U)+D(V))+c D(U V^{-1})}].

Both pay the global compact-group tails, normalize the Haar trial before
passing to the limiting vacuum, and transport it by the actual
`V=K^(1/2)M`, with `A=V*V` and `G=VV*`. The actual Gram Rayleigh fraction
then tends to one. This is substantive overlap, not merely a shared
lemma. DV1's complete-deflation limit follows from the same vacuum
convergence and the inherited full physical spectrum; it is not a
separate new event.

**Disposition: DV1 contributes zero retained new events.** Its proof and
diagnostics remain useful as a same-team reconstruction. The old count
is not silently edited; this note and the parent ledger record the late
change.

The following DV1 refinements may remain documented without event credit:
the explicit actual one-layer trial `G1/||G1||`, its cold squared vacuum
overlap about 0.996477, its actual Rayleigh fraction about 0.996615, and
the complete deflation/Rayleigh upper bound about 0.0470893; the exact
representation change; and thermal-scale occupancy bounds for the
constructed vector. Additional formulas, numeric agreement at beta16,
and the decomposition of this argument do not create separate returns.

BCV DT1 makes the same core return with a different compact extension of
the same tangent-space quadratic form: a quaternion-vector cross term
in place of the relative-holonomy expression. BCV already assigns DT1
zero new credit against BDR R3. This further agrees with the conservative
DV1 disposition.

## 2. DV2 and BDR R4: connected planar depth is not bouquet filtering

BDR R4 attaches theta cells only at a root. There are no cross-cell
magnetic faces or shared electric edges between their separate cells.
The cell Perron state factorizes before the common root projection, and
each cell has a fixed cold gap. Its `O(log M)` local filtering depth pays
the accumulated error of `M` such cells. It is a useful gapped control,
but its factorization is specific to that geometry.

DV2 instead uses the complete `L` by `L` filled planar Wilson square
complex. Every adjacent face shares its actual original edge. The cold
covariance is the two-dimensional Dirichlet face Laplacian, with

    mu_jk = 4 sin^2(j pi/[2(L+1)])
           +4 sin^2(k pi/[2(L+1)]),
    epsilon_jk = 2 asinh(sqrt(mu_jk)/2),
    epsilon_11 of order 1/L.

These geometry and full-spectrum limits are inherited SK inputs and
count zero. DV2's return is the actual original-group trial `G^n1`, the
localized-seed identity `G^n1=V A^(n-1)M1`, and the resulting complete
all-mode fidelity, Rayleigh and deflation bounds. In the sequential cold
then growing-size limit, depth `n=o(L)` loses Rayleigh mass at target
propagation `N` of order `L`, even though that full target propagator has
a nontrivial cold contraction. Choosing
`n=N=ceil((L+1)/2)` pays the actual vacuum denominator and gives

    sup_L limsup_(beta -> infinity) q_cert <= 0.1203415 < 0.13.

This is not a consequence of a factorized bouquet with a uniform cell
gap, and the square's soft collective modes cannot be replaced by such
a factorization. Conversely it supplies no uniform beta threshold in L,
no joint beta proportional to log L theorem, and no periodic electric
sectors. Those restrictions remain explicit.

## 3. DV2 and BCV DT2/DT3: temporal depth versus spatial trial range

The fully read DT strip construction keeps every original edge and face
of a one-plaquette-wide strip. It is genuinely connected. Its limiting
covariance, however, is

    Sigma_b = 4 I - A_path,
    sigma_k = 4-2 cos(k pi/(b+1)) in (2,6).

The fixed transverse width leaves a uniform lower covariance bound and
a uniform one-step cold physical gap. DT2 approximates the dense vacuum
precision by a polynomial in the path adjacency matrix. The spatial
range grows as `O(log b)`, with exponentially small operator error per
range and an explicitly paid full-wavefunction error. DT3 proves
exponential Rayleigh loss for **fixed range in that specified trial
family**, even after the exact A-to-G filtering. It does not exclude
every possible finite-range trial.

DV2's square has a closing one-step soft mode and a two-dimensional mode
budget. Its variable `n` is the number of applications of the actual
transfer, not a polynomial spatial precision range. Its proved
necessity/sufficiency concerns `n` of order `L` at target time `N` of
order `L`, rather than logarithmic spatial range on a width-one strip.
The two statements have different hypotheses, failure mechanisms and
constructive returns.

DT's final widening-square paragraph recognizes the same soft
two-dimensional covariance, but explicitly labels it a Gaussian
normal-form control. It does not construct DV2's compact-group square
trial or pay its actual seed, complete Rayleigh denominator and
time-dependent deflation. DV2 likewise does not subsume DT's explicit
coercive spatial-precision trial. They can be cited as complementary
controlled graphs without treating the shared Mehler algebra as new.

**Disposition: DV2 remains one retained research return.** Its all-mode
Gaussian identities are already credited to the simultaneous IG2
derivation and contribute zero additional events. All DV2 asymptotic
regimes and constants form one return, not multiple countable events.

## 4. BCV BC1 and the DV1 one-layer refinement

BC1 is an explicit heat-character trial on the original four-link,
single-magnetic-face square. Its coefficients are
`(n+1) exp[-s n(n+2)/beta]`, with the optimal choice `s=sqrt(2)`.
The manuscript pays the compact heat-kernel tails and actual Gram
normalization. It also reports separate exact-rational full-tail
acceptance at beta16 and beta64. Those certificates were read, not
recomputed, in this intake.

DV1's additional `G1` construction is on the two-face shared-edge graph
and is an actual transfer image of the constant, not a prescribed
one-cycle heat-character vector. Its cold overlap is close to, but
strictly below, one. BC1's optimized heat vector has cold overlap one.
The graphs, explicit states and finite-beta evidence are therefore not
the same. The distinction does not reverse DV1's zero count: its main
construction already overlaps BDR, and the one-layer refinement is not
split off into an extra event. In particular, DV floating spectra must
not be presented as the exact-rational BC1 certificates.

## 5. PKR: native-column range and residual compression are separate

PKR's positive native-kernel approximation, thermal sampling and residual
moment machinery preserve the actual physical operator and its Perron
normalization. They are not DV2's explicit connected-square trial. Their
full four-dimensional application retains the paid heat/signed-residual
inputs identified as open in that report.

The targeted MN2 theorem excludes fixed finite collections of one-step
native nodes bounded away from the magnetic well on a filled cycle. It
proves exponential magnetic column suppression with explicit compact
Wilson action bounds, a finite Gram lower bound and a true Perron lower
bound. It expressly does **not** exclude moving nodes at thermal distance
or native sections of `A^N` at increasing N. It therefore neither
contradicts nor duplicates the propagation-depth conclusion for DV2.
MN3's original-lattice curvature version retains that one-step/time-scope
restriction. The native positive low-rank operator and a normalized
single trial vector are also different objects.

No additional DV event is claimed from rephrasing these native-kernel
results, their one-cycle certificates, or their full-physical-scope
guards. Their reported numerical and exact-rational evidence remains
attributed to their own execution records.

## Final scoped disposition

The frozen DV work contains two executed research returns, of which one
is retained after this shared-branch deduplication: **DV1 zero, DV2 one**.
The same-team IG2--IG4 normalization and proof review is recorded in
`CROSS-REVIEW-IG.md`; no material defect was found at those declared free
Gaussian/Maxwell scopes. Neither review claims an independent external
audit or a non-Abelian mass-gap theorem. No old DV file was modified and
no extra optional tests were run during late intake.
