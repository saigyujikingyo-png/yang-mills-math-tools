# Late concurrent ETD28 intake: Fricke-Gram compatibility and source guard

2026-12-08. Reviewer: `literature_signed`, internal same-model parallel agent.
Read-only intake from fetched git ref `67af884` in the parent's isolated
checkout. The concurrent packet was introduced at
`ca02345c10478827c47e058365148ebf271ce09e` and continues ETD27
`09a6e00cb4e0a00bf80f17fb86662e703b468a88`.

This note records a scoped analytical reading. It does not claim a full audit
of `GAUSSIAN-GRAM.md`, the sphere angle-averaging proof, a Gaussian/Wilson
comparison theorem, a checker rerun, or the complete concurrent packet.
It adds **zero ETD cycles**. The concurrent author's files are preserved.

## Files actually read

- `research/convergence-airy-gccr-20261206/ETD28-SIGNED-GRAM-QUOTIENT-REMAINDER.md`
- `research/convergence-airy-gccr-20261206/etd28-quotient-gram-20261208/README.md`
- `.../proofs/FRICKE-GRAM.md`, in full.
- `.../proofs/SIGNED-REMAINDER.md`, in full.
- `.../proofs/ORBIT-ERASURE.md`, opening contract and sections A/A2 as displayed
  in the first 80 lines. Its later energy and localization proofs were not read
  as part of this quick intake.

## 1. Fricke-Gram statement is compatible with the oriented rank-four guard

The identity

\[
1-\tfrac12\operatorname{Tr}
[v_i^{-1}v_j,v_i^{-1}v_k]=2\det G_{ijk}
\]

is correct for unit quaternions. Independently left-normalizing by `v_i^-1`
gives `(1,a,b)`; the determinant is the squared cross product of the imaginary
parts of a and b, and the commutator scalar part is one minus twice that
quantity. This also confirms the factor 2.

The sum of all triple Gram determinants vanishes exactly at real rank at most
two, equivalent after left-normalization to the relative staples lying in one
common U(1). This is a **local Abelianity diagnostic**, not a completeness
theorem for all gauge-invariant data or a global U(1) reduction.

Consequently there is no conflict with the ETD28B oriented-volume obstruction.
A full Gram matrix is O(4)-invariant. Actual two-sided SU(2) gauge changes are
orientation-preserving SO(4) transformations. At rank four the sign of an
oriented four-vector determinant can distinguish the two SO(4) orbits with the
same Gram matrix. Three-vector commutator traces do not require that sign;
more general oriented loop-word data can. The concurrent text claims the
former and does not assert the latter is determined.

The paired commuting/noncommuting examples in FG3 also check out:
`H=(2 beta+4 lambda cos(theta))1` in both, while the chosen triple determinant
is zero versus `sin(theta)^4`. The six-vector identity
`D=18-|sum v_j|^2/2` gives the stated common mismatch. The actual-star
realization is explicitly a deterministic exterior assignment, with all other
plaquettes retained and no lower Gibbs-probability assertion.

## 2. Signed remainder and moving-observable guards agree with our interfaces

The auxiliary Gaussian representation for
`Q=(L^2-h^2)/(2L)` follows by completing the square, including the scalar
`exp(-L/2)` and the four-dimensional normalizer. It is an auxiliary integral,
not an independent Gaussian replacement of the retained Wilson law.

For the fixed-cutoff interpolation

\[
d\mu_t\propto
\exp[-\textstyle\sum\widehat Q_e-t\mathcal E],d\nu,
\]

the fixed-sign derivative is exactly `-Cov_mu_t(s,E)`. The cutoff does not move
with t, so its lack of smoothness in other parameters causes no missing term
in this interpolation. The low-alignment part and the reference signed bias
remain explicitly unpaid in the concurrent proof.

The SR3/SR4 cumulant replacement keeps a single measure for every variance.
The factor 2 comes from `|s-E s|<=2`, followed by Cauchy-Schwarz on the three
expanded residual terms. This is correct. I did not independently audit the
strong-window Bessel derivative bounds imported from `GAUSSIAN-GRAM.md`.

The SR5 total-covariance decomposition correctly preserves the conditional
mean's class dependence. Its formula for a moving quotient observable W_t
also correctly includes `E partial_t W_t` in addition to the density-score
covariance. These are compatible with our source-space and full-kernel guards.

The quotient involution identity SR5 (numbered within the proof's SR4 section)
is the same exact signed pairing mechanism as our optional quotient-transport
adapter. This overlapping derivation should not be counted twice. Existing
band flips fix `W=s product xi_i`; repeated averaging within that group cannot
create further sign cancellation.

## 3. One source qualification must be retained for the label-only flip

In `SIGNED-REMAINDER.md`, SR4 states that flipping m alone has exact density
ratio

\[
\Delta=2\beta s C(z).
\]

This holds for the unweighted law, or when **every other retained density
factor, including the admitted source, is invariant under m alone**. It is
not a consequence of invariance under the combined ETD27 band transformations
T_i. Those transformations change both endpoint links and m.

For example, write the actual orbit-even density schematically as

\[
w(z)=B(z)\,e^{\beta sC(z)}w_0(z),
\]

where B is a retained source factor and w0 is m-flip invariant. For
`J_m(U,m,k)=(U,m+1,k)`, the correct identity on positive support is

\[
\boxed{\quad
\Delta=\log\frac{w}{w\circ J_m}
=2\beta sC(z)+\log\frac{B(z)}{B(J_mz)}.
\quad}
\]

Any additional noninvariant prior factor would contribute its log ratio too;
the inherited equal bare target prior contributes none. If zeros are allowed,
retain the density difference/sum form as the concurrent proof already does.

An admissible **physical target-label-independent** source satisfies the needed
m-only invariance when its arguments are otherwise unchanged. An unrestricted
orbit-invariant source can depend on m through a retained invariant and need
not. The integrated report should state the former condition or retain the
extra ratio; it should not silently promote the broader invariant-source
contract to label-only invariance.

This is a source-contract guard, not a refutation of the general involution
identity or of its unweighted specialization. Preserve the author's proof and
record this qualification in reconciliation.

## 4. Concurrent erasure threshold strengthens, rather than contradicts, ours

The packet's README and ORBIT-ERASURE A2 state a global all-completions
admissibility threshold

\[
\delta_* = \min_i[1-\cos(\pi/(2w_i))],
\]

and an equal-action quarter-turn pair attaining it when the complement is
long enough. It also exhibits a coherent band with endpoints I and a pure
imaginary quaternion B for which conjugation fixes I, sends B to -B, and gives
`K_i=K_i o T_i` exactly.

Our topology packet's `1-cos(pi/w)` sharpness is expressly **for the coherent
I-to-minus-I representative**, not the globally optimal ambiguity threshold.
There is no contradiction. The new quarter-turn/fair-band construction is a
strictly stronger complementary control and must be attributed to the
concurrent packet. The angle-averaging proof supporting its full sharpness was
not independently rederived in this quick intake.

Neither packet claims that its explicit coherent exterior has typical Wilson
weight. In particular the threshold does not settle the optimal statistical
decoder or occupation under the true growing-volume law.

## 5. Publication assessment

The concurrent packet is compatible with the ETD28B source-space,
partial-staple exchange and oriented-Gram guards. Preserve both contributions
and their independent provenance. Attach the m-only source qualification and
avoid calling the I-to-minus-I threshold globally optimal. All actual signed
physical balance, source coverage and continuum gates remain OPEN.
