# ETD30 word-fiber root ledger — A1 through A5

2026-12-08. Initial live baseline:
`e3581554d0722292821d91de3c0fea03be494dde`.
The prior result of this conversation is `a7f40c598a07e87b6ae8cca5f1bada058b23df69`;
the intervening ETD28B/29 results were read before beginning these attacks.
Later concurrent results and the publication parent are separately recorded
in `CONCURRENT-INTEGRATION.md` and `PROVENANCE.json`.

**Count: five substantive obstacle → source mechanism → return events.**
The shared-Haar word discovery is attributed to W1, including the geometry
line's independent derivation; it is not counted in A1 again. A1 is its
non-Haar conjugacy-reflection extension. Numerical checks, source reopens
used only for integration, same-model cold review, fixes, publication and
the intake of other packets add zero events. No claim of twenty sequential
outside-model calls is made.

## A1 — Can the exact shared-word cancellation survive a non-Haar holonomy?

**Failed estimate / obstacle.** Full Haar comparison of the input is too
strong for the actual Wilson holonomy. Ordinary center symmetry of the
input cannot suffice, because the word is invariant under changing the
sign of P and retains its center-even modes.

**Source mechanism read and reused.** The primary Schur averaging in
Kopp–Wiltshire-Gordon, Lemmas 3.2–3.3, was shared by W1 and independently
opened/read by root during integration. Root directly read Jewett
§15.4C–E (orbital convolution and Haar density), NIST DLMF 18.5.2
(Chebyshev U formula), and the explicit independent-generator scope in
Magee–Puder Theorem 1.1. No general surface-word theorem is applied to a
weighted, repeated-generator word without calculation.

**Return.** For a central P weight a(x), x=Re(P²), the all-dimensional
Schur formula and the identity
`chi_(2m)(P)^2=2(1+x) U_(m-1)(x)^2` prove exact center-even output whenever
`a(x)=a(-x)`. A paired density comparison proves the robust bound
`|b_F| <= tanh(Delta/2)` for `|log a(x)/a(-x)| <= Delta`, for every common
terminal of finite nonzero pooled mass. Arbitrarily large weights
`exp(Kx²)` are allowed. A positive orbital integral supplies an independent
formulation, rather than truncating the character series.

**Evidence / limit.** `ANGLE-PAIRING.md` A1 and `angle_pairing_checks.py`.
The actual Wilson conditional joint weight need not be central or have
this reflection. That admission remains OPEN.

## A2 — Do correct pairwise Haar laws determine the three-variable channel?

**Failed inference / obstacle.** After accepting a shared generator, one
might verify all two-variable marginals and infer the joint word law.
Three-variable dependence is not constrained by those marginals.

**Source mechanism.** Reuse the Haar-preserving multiplication/Nielsen
change in Kopp–Wiltshire-Gordon §2, the Schur conjugation mechanism, and the
already read ETD26/28 continuous Wilson/Bessel character identity. Root
also reopened the exact NIST integral representations 10.32.1–3 to check
the normalization and the final I0/I1 expressions. The new coupling and
counterexample are direct deductions, not a result attributed to those
papers. The later source reopening is verification, not an extra event.

**Return.** For P,Q independent Haar and independent E with continuous
Wilson law p_eta, let R=PQE. The full joint density is strictly positive
for every finite eta, and each of its three two-variable marginals is
exactly product Haar. Nevertheless `E Re W=I3(eta)/(2I1(eta))`. The limit
R=PQ gives the central law of `-H²`, scalar density
`pi^-1 sqrt((1+c)/(1-c))`, and terminal bias `I1(t)/I0(t) -> 1`.
This excludes a universal strict capacity based only on the pairwise data.

**Evidence / limit.** `ANGLE-PAIRING.md` A2; direct quaternion identities
and continuous quadrature. The finite-eta statement is explicit; the
limiting singular relation is not represented as a finite-eta equality.
The constructed law is not asserted to be the actual Wilson exterior.

## A3 — Can character balance replace the full source-dependent joint law?

**Failed inference / obstacle.** Character moments describe a central
output marginal. A retained direction can make the relevant output/source
joint law noncentral after conditioning, even when its unconditional
output law is central and center even.

**Source mechanism.** Re-enter the full matrix form of Schur averaging
(Kopp–Wiltshire-Gordon Lemmas 3.2–3.3), rather than its trace alone, and
the actual change-of-weight/disintegration rule of Chang–Pollard Theorem
3. The latter was read in the original paper by the word task and
independently reopened by root. Prior ETD28 source-normalizer cards are
reused; no bare-source spectral claim is imported.

**Return.** For `a(P,N)=1+kappa Im(P²)·N` and Haar Q,R, all center-odd
character moments vanish, but `E Im W=kappa N/16`. The common positive
terminal `1+lambda Im W·N` has exact bias `kappa lambda/16`. Averaging N
uniformly and co-rotating it makes the whole experiment gauge covariant;
the bias survives. One must retain the same N/source in the joint law.

**Evidence / limit.** `ANGLE-PAIRING.md` A3; exact rational S3 moment
`1/16`, deterministic directional integrals and same-team algebra review.
This is an actual-joint-law countermodel, not an estimate of a physical
Wilson source. It motivates W4's complete matrix pencil.

## A4 — Replace angle reflection by a geometric positive admission class

**Failed estimate / obstacle.** A1's paired-angle symmetry is not known in
the actual model. Requiring it would merely move the old dynamical gap to
a finely balanced input distribution. Seek a whole angle range that
contracts without any reflection of its mixing weights.

**Source mechanism.** Reuse and reopen the original SU(2) orbital
convolution proof in Jewett §15.4C–E, extracting the *support and density*
information rather than only the character moments. Hare–He's orbital
measure paper was inspected to distinguish group conjugacy from
symmetric-space double cosets; no general theorem from that paper is
required for the return.

**Return.** The exact conditional scalar density is a spherical-triangle
length. A piecewise comparison proves full output capacity exactly 1/3
on `-1<x=Re(P²)<0`, zero at x=0,-1, and one at x>0. Thus every central
mixture on x in [-1,0] is an admissible 1/3 channel under the stated
conditional orbital independence. An actual positive subkernel of pooled
source mass alpha would give `|b| <= 1-2alpha/3`. U(1) commutators cannot
give this algebraic mechanism.

**Evidence / limit.** `ANGLE-OCCUPATION-GRAM.md` A4; 16,191 exact rational
piecewise comparisons and continuous angular integrals. Full conditional
axis law and the actual source-weighted subkernel mass remain unpaid.
This is a different admission class from A1, not a refinement of its
constant.

## A5 — Test angle occupancy against surviving gauge-invariant Gram coupling

**Failed inference / obstacle.** A4 does not justify counting every large
P angle as a good channel. Uniform individual conjugacy-image marginals
can still retain a strong relative Gram interaction.

**New primary reading.** R. A. Fisher, *Dispersion on a sphere* (1953),
original pp.295–297, §§1.1 and 2.1: continuous sphere exponential density,
its exact `sinh(kappa)/kappa` normalizer and hyperbolic-cotangent moment.
The M. E. Fisher 1964 Heisenberg-chain paper was discovered but only its
abstract was readable; it is not counted as a proof read.

**Return.** At P²=-I, the correctly transported conjugacy axes give
`Re W=n·m`. A strictly positive Gram tilt `exp(kappa n·m)` preserves both
full conditional Haar marginals Q and R but has exact capacity
`tanh|kappa|`. A smooth positive full-Haar extension with P weight
`exp[-sigma(ReP)²]` preserves those marginals and makes the large-angle
probability tend to one while the biased response persists. At finite
sigma=16,kappa=8, the continuous integral gives large-angle probability
about .9999574 and bias about .3863268 for the fixed bounded terminal
`1+(Re W)/2`, exceeding 1/3. These are diagnostics for an analytically
proved family, not Wilson Gibbs frequencies.

**Evidence / limit.** `ANGLE-OCCUPATION-GRAM.md` A5;
`angle_occupation_checks.py` independently checks transport, sphere
normalizers and finite smooth-parameter quadrature. The coefficient and
more general interactions of the actual Wilson word-fiber kernel are
still unknown. This identifies the physically meaningful coupling that
must be retained, rather than another raw-coordinate exchange defect.

## Source locations and source-scope discipline

- [Kopp–Wiltshire-Gordon, original paper](https://arxiv.org/pdf/1102.4353).
- [Magee–Puder, original paper](https://arxiv.org/pdf/1902.04873).
- [Jewett, original paper](https://doi.org/10.1016/0001-8708(75)90002-X),
  §15.4, pp.97–98; title corrected against the original title page.
- [NIST DLMF 18.5](https://dlmf.nist.gov/18.5), equation 18.5.2;
  [NIST DLMF 10.32](https://dlmf.nist.gov/10.32), equations 10.32.1–3.
- [Chang–Pollard, original-paper copy](https://www.cs.tufts.edu/comp/150FP/archive/david-pollard/ConditioningAsDisintegration.pdf),
  Theorem 3 and its proof; word task read the larger scope in WORD-LEDGER.
- [R. A. Fisher, original-paper scan](https://palaeo.spb.ru/pmlibrary/pmpapers/fisher_1953.pdf).

SciSpace word/surface discovery and the three laboratory method-card
refreshes are recorded in `WORD-LEDGER.md`. Root's additional broad
surface search was discovery only and did not supply a theorem. The
laboratory sources guide proof scope, conditional bookkeeping and
adversarial checks; none is invoked as proof of a Wilson estimate.

The two root checkers supply exact finite arithmetic and floating
continuous integration, separately labeled. An independent check by a
same-model task is a scoped internal review. No independent external
model, Lean kernel or interacting Wilson Gibbs simulation was run.
