# ETD34-TS — physical slice sources and relative center sheets

Date: 2026-12-08. Live intake: 258468b8b26108fbc62546e775164deda46e52c3.
Analytic results are **PROVED-DRAFT** under displayed hypotheses.
No Wilson Gibbs sampling, formal proof, outside-model audit, or physical mass
gap is asserted. Five linked obstacle/source/return events are recorded.

The strongest finite original-law bound is
\[
0\preceq A_e^{\rm slice}(N)\preceq
 [\tanh(\beta M_i)]^{NN_i}B^{\rm slice}(N),\quad e_i=1.       \tag{TS.0}
\]
Here \(M_i\) is transverse spatial area. Uniform temporal twists are needed
for the left inequality. The absolute right bound needs only an equal
prior for the selected twist. It covers the entire physical initial-slice
source space, but its margin degenerates under physical refinement.
The single-slice signed Gram is also a stronger object than the physical
transition operator; an exact massive Gaussian control separates them.

## 0. Frozen law and inherited inputs

Use a rectangular periodic four-dimensional lattice, \(N_\mu\ge4\).
Physical time is direction 2; spatial directions are \(0,1,3\).
Write \(N=N_2\), \(\Sigma=\{x_2=0\}\), and let \(X\) contain all spatial
links on \(\Sigma\). Fix arbitrary static magnetic twist \(k\).
Temporal twists are \(h=(h_0,h_1,h_3)\in H=(\mathbb Z_2)^3\). The original
positive Wilson weight, with probability Haar, is
\[
e^{S_{k,h}(U)},\quad
S_{k,h}=\sum_p\beta_p(-1)^{c_k(p)+\sum_i h_i t_{2i}(p)}
                       \tfrac12\operatorname{Tr}U_{\partial p}. \tag{TS.1}
\]
All faces remain. Binary chains/cochains use \(\mathbb F_2\).
Sources are unchanged twist-independent functions \(F(X)\); nonnegative
weights are \(|F|^2\), with every matrix cross term preserved through
arbitrary linear combinations. Gauge-invariant functions are the physical
subfamily. At fixed finite lattice and finite beta, Haar \(L^2\) sources
suffice because the actual density is bounded above and below.

Inherited, counted zero: APO20 SA1–SA5 (private stars, six-edge detector,
source-current expansion); ETD27's abstract commuting orbit identity;
ETD33's actual physical transfer \(A=P_GT\), temporal gluing and electric
projectors; standard spin networks and electric-flux Fourier projection.
The new claims below concern actual source geometry and quantitative
applications, not new versions of those general principles.

## 1. TS1 — exact relocation relative to a whole physical slice

### Obstacle and source mechanism

APO20's six-edge detector is gauge invariant and twist independent, yet
has \(E[sG]\) near one. It contains direction-2 links and is not an
equal-time source for time 2. Moving a sheet while preserving that bare
source formula would change the original observable.

Kovács–Tomboulis, hep-lat/0010076v1, §2 moves coclosed twist sets by Haar
changes of variables. Alexandru–Haymaker, hep-lat/0002031v1, §2 and
Appendix C retains the global center coset. We impose a zero restriction
on the complete source slice.

If \(t'=t+d\zeta\), the Haar change
\[
m'=m,\quad U'_e=(-1)^{m\zeta_e}U_e                         \tag{TS1.1}
\]
takes target action \(t\) to \(t'\), while the source becomes
\(F_m(U')=F((-1)^{m\zeta}U')\). Thus \(Z_t[F]=Z_{t'}[F_m]\),
with the same full normalization. One cannot set \(F_m=F\) without a
source invariance argument. A center-current component \(A_a\) acquires
\(s^{\langle\zeta,A_a\rangle}\), so a Gram entry acquires
\(s^{\langle\zeta,A_a+A_b\rangle}\). A common source character cancels
in all Gram products; different characters need the displayed correction.

### Explicit relative cochains

Let \(t_{r,s}\) be all (2,3) faces with lower coordinates
\(x_2=r,x_3=s\), and arbitrary transverse \(x_0,x_1\). Set
\(t_*=t_{N_2-1,N_3-1}\). Define \(\zeta_{r,s}=\alpha_r+\gamma_{r,s}\):

* \(\alpha_r=1\) on direction-3 links at \(x_3=N_3-1\) and
  \(x_2\in\{r+1,\ldots,N_2-1\}\);
* \(\gamma_{r,s}=1\) on direction-2 links at \(x_2=r\) and
  \(x_3\in\{s+1,\ldots,N_3-1\}\);
* both are constant in \(x_0,x_1\), zero elsewhere, with empty intervals zero.

Every non-(2,3) face sees zero or two selected edges. Direct incidence gives
\[
d\alpha_r=t_*+t_{r,N_3-1},\quad
d\gamma_{r,s}=t_{r,N_3-1}+t_{r,s},
\]
hence
\[
\boxed{d\zeta_{r,s}=t_*+t_{r,s},\quad
       \zeta_{r,s}|_{E(\Sigma)}=0.}                         \tag{TS1.2}
\]
The direction-3 part avoids time zero; the source slice has no direction-2
links. Therefore every initial-slice source is fixed, without a bound on
its representation degree, spatial extent or dimension.

This is a relative statement. Arbitrary sources on temporal trajectories,
or pins/caps on relocation links, do not inherit it. The six-edge witness
is excluded by its actual support; no gauge-invariant center bit is
discarded by decree.

## 2. TS2 — temporal area selection without source-area loss

### Obstacle and source mechanism

APO20 SA5 uses individually contractible currents with chosen bounded
fillings. It does not cover winding physical spin networks. Baez,
gr-qc/9411007v1, §2, Lemmas 1–3, derives the complete finite-graph
gauge-invariant spin-network basis from Peter–Weyl and vertex
intertwiners. A spin network's center current consists of its odd highest
weight edges; vertex invariance makes it a binary cycle, and its spatial
homology gives its electric center character.

### Relative surface theorem

For any face set \(F\) with
\[
\operatorname{supp}\partial F\subset E(\Sigma),\qquad
\langle t_*,F\rangle=1,
\]
TS1 gives
\[
\langle t_{r,s},F\rangle
=1+\langle d\zeta_{r,s},F\rangle
=1+\langle\zeta_{r,s},\partial F\rangle=1.
\]
The \(N_2N_3\) stacks are disjoint, all in orientation (2,3). Therefore
\[
\boxed{|F\cap P_{23}|\ge N_2N_3.}                         \tag{TS2.1}
\]
No source filling area is subtracted.

In the inherited exact center expansion, each source pair has
\(\partial F=A_a+A_b\) supported on \(\Sigma\), and the signed insertion
forces \(\langle t_*,F\rangle=1\). Thus every signed term obeys (TS2.1).
For a fixed beta-independent finite source family, every Taylor
coefficient of total order below \(N_2N_3\) vanishes at beta zero.
This is fixed-geometry analytic information, not high-beta cancellation.

Extend a spatial center one-cocycle through all time slices. Its
coboundary is zero, so it preserves the full original action at every
\(k,h\). Unsigned and signed source Gram entries between different
electric characters vanish. Same-charge currents differ by a spatial
boundary, but no individual charged source is removed.

For arbitrary slice \(L^2\) sources, the finite center Fourier expansion
on the finite slice graph is exact and has no representation tail.
Gauge invariance removes noncycle currents; all cross terms remain.
Finite spin networks are dense in each physical charge sector, also in
the equivalent actual source norm at fixed finite beta. This is not a
cutoff-uniform continuum density theorem.

### Source slab extension — no extra event

For a contiguous source slab \(0\le x_2\le w<N_2\), with only its internal
temporal links included, place the target outside the slab. Relative
cochains in the complement force
\[
|F\cap P_{23}\ {\rm outside\ the\ source\ slab}|
 \ge(N_2-w)N_3.                                          \tag{TS2.2}
\]
There are that many disjoint translated outside stacks. Sources on
complementary wrap temporal links violate this contract.

At high beta, the surface weights can have either sign and their
absolute values need not be small. The actual signed sum and its
normalizer are still unpaid.

## 3–5. Continued proofs and final contract

- [TS3](TS3-PHYSICAL-SLICE-POSTERIOR.md) identifies the exact full
  initial-slice signed Gram as the actual positive electric-sector
  heat-diagonal posterior and audits its temporal prior.
- [TS4](TS4-DIAGONAL-SPECTRAL-SEPARATION.md) gives exact massive and
  compact controls separating this complete source criterion from
  physical propagation, and displays the extra intrinsic diagonal price.
- [TS5](TS5-FULL-STACK-ELECTRIC-BOUND.md) proves the simultaneous
  source-preserving full-stack Wilson orbit, the finite electric-sector
  spectral bound, and the loss of its certified refinement margin.

The full packet's navigation, exact evidence scopes, source ledger and
review record are in [README](README.md). All original normalizers,
source cross terms, temporal-prior conditions and the order of limits
are part of the theorem contracts.

