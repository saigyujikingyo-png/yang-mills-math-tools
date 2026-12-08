# Scoped same-team cold mathematical reviews — zero events

Reviewer task: `/root/physical_sources`, 2026-12-08. These are actual
separate-task readings and derivations within the same research team, not
external-model, Lean, or independent human validation. The reviewed claims
remain PROVED-DRAFT with this scoped audit. No new ETD cycle is counted.

## Root R1: physical one-cut realization

Read the complete `../root/R1-SINGLE-CUT-PHYSICAL-SPECTRUM.md` after the
ordinary-character normalization correction. Verified:

1. For normalized fundamental trace, `1+Re U=chi_0+chi_(1/2)/2`.
   Nonnegative tensor multiplicities prove positivity of the omitted
   character tail as well as of the retained polynomial. This supplies
   genuine Loewner order, separately from pointwise positivity.
2. Congruencing by the exact physical half-block and retaining Gauss
   projection gives `0<=F<=A^N` in form order. The separate pointwise
   error domination gives `||A^N-F||<=epsilon lambda_0^N`.
3. The two-sided normalized eigenvalue enclosure follows from ordered
   min–max and the Perron comparison. It does not identify the two vacua;
   in particular the second neutral eigenvalue is compared correctly.
4. The complete invariant-tensor kinetic basis gives precisely the stated
   physical Gram. The map `A^q M` is injective on the physical subspace,
   so the rank count is not merely an upper bound caused by unknown
   dependencies. All physical electric sectors and the remaining rank
   tail are retained.

**Verdict:** scoped pass. A minor notation request was sent: define the
edge label in `0<=n_e<=J` as highest weight `2j_e`, because the rotor
notes use `n` for representation dimension. The coordinator made that
clarification. This review does not evaluate the physical Gram.

## Root R3: true capped measure and moving neutral centering

Read the complete `../root/R3-PAID-PERRON-CAP.md`. The pointwise kernel
envelope gives the cap's row-ratio bounds without a gap premise. The
actual pair law is normalized by `<u,Lu>`, and its Haar unitary image is
`r^(-1/2) L r^(-1/2)`, not `L` with an unchanged measure. Generalized
min–max proves the ordered congruence bounds without commutation. The
neutral second eigenvalue and all nontrivial electric sectors are then
compared under their correct caps. The signed-power acceptance threshold
`eta>1-kappa^(2k)` retains the cap's error cost.

**Verdict:** scoped pass. Actual signed row occupation and uniform
physical-time contraction remain missing inputs.

## Root R4: full rational physical realization

Read the complete `../root/R4-RATIONAL-PHYSICAL-REALIZATION.md`. Independently
checked the following potentially delicate steps:

- A length `N=2q+1` reflected block has `2NP` magnetic half factors and
  `(N-1)E` ordinary noncentral kinetic factors in addition to the retained
  central crossing. The displayed multiplicative envelope counts them
  correctly, including the `q=0` case.
- Changing both magnetic factors does not preserve the earlier Loewner
  comparison. The proof correctly uses pointwise Perron domination and
  a two-sided operator-norm error instead. The resulting normalized
  enclosure includes the full tail beyond the polynomial range.
- At an external endpoint, the per-edge degree is bounded by the outside
  kinetic degree plus four times the spatial magnetic degree. Gauge
  averaging cannot increase degree in an original endpoint link.
- The normalized S3 moment formula is rational. Exact gauge/electric
  projection of the complete monomial span, followed by exact Gram
  elimination, removes identities without discarding invariant tensors.
  The resulting generalized eigenproblem contains every nonzero
  eigenvalue, not only a trial-source lower spectrum.
- One positive neutral direction is allowed in the inertia test. All
  remaining neutral eigenvalues and all charged eigenvalues are bounded
  by the common `u`, while a neutral Rayleigh trial supplies `ell` for
  the common Perron scalar. Thus `u/ell+d_plus<1` is sufficient under
  the actual finite physical normalization, without guessing a vacuum.

**Verdict:** scoped pass. Rational arithmetic is a specified certificate
procedure, not evidence that the large interacting matrix or a uniform
continuum margin has been evaluated.

## Cycle CP1 and CP2

Read the complete `../cycle_physics/CP1-SIGNED-POWER.md` and
`../cycle_physics/CP2-CUTOFF-DEPTH.md`.

For CP1, the positive spectral measure of `B=T*T` gives the k-th root
Jensen bound. Symmetry of `|B^k|` supplies the row majorant. Its bridge
denominator is retained, and `J_k<=1-2 kappa_(2k)` yields the displayed
negative-cycle adapter. Taking absolute values only after integration
strictly differs from the older killed `|B|` paths.

For CP2, all-spin Turán monotonicity gives the geometric tail with
`S(z)=(1+z)/(1-z)^3-1`. The constants `S(z)<=8z` for `z<=1/8`,
`u_k<=4 sqrt(M) r^k`, and the stated logarithmic k threshold check.
The even/odd uniform remainder yields likelihood mean `8a^2+O(a^4)`,
variance `16a^2+O(a^4)` and Lyapunov ratio `O(M^(-1/2))`, leading to
`2 Phi(2 sqrt(tau))-1`. No hidden finite representation cutoff is used.

**Verdict:** scoped pass for the displayed original-action engineered
conditional. It is not a typical Wilson exterior theorem or a physical
time identification. A future complex-phase kernel generalization would
need `|B^k|^2` in the bridge formula; the present signed real kernels and
complex source vectors do not create that issue.

## Review of this stream by other tasks

The root coordinator reviewed all five new returns and records its scope
in `../root/REVIEW-OTHER-CHAINS.md`. The `cycle_physics` task separately
checked PS1 and both PS4 notes. It identified the need to state a genuine
rectangular coarse mesh, rather than merely arbitrary disjoint straight
paths; PS1 was corrected before final handoff. It also independently
checked the new PS4 incidence constant24, the interaction-path tail,
conditional projection, physical Gram distinction and collar scaling.
Its separate artifact is linked by the coordinator; none of these checks
adds a research event or constitutes an outside-model run.
