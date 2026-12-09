# ETD43-JS versus the frozen NI packet: scope and deduplication

Date: 2026-12-09. This is a scoped same-team comparison, not a new proof
mechanism, numerical replay, external audit, or ETD event.

Incoming proof commit: `38b987e0e3e750641a4d71bb2af263c45e7538f8`.
Incoming shared navigation head: `f6254eb43d5822c4df12efa8440e7f49f1d15de7`.
The following were read in full directly from the immutable proof commit:

- `ETD43-JOINT-SCALING-NONABELIAN-BOUNDARY.md`;
- `etd43-joint-scaling-20261209/closed_cell/REPORT.md`, including all CC1 and
  CC2 geometry, Ward, cold-limit and rare-fiber source arguments;
- the same closed-cell packet's `README.md`.

The root subsequently restored the complete JS packet in the shared worktree.
No incoming or frozen file was changed, and no checker was executed for this
deduplication task. The detailed KT/NG/PB proofs were not independently audited
here; the comparison with those streams below is limited to their main-report
contracts.

## Decision

**CC1 and CC2 do not duplicate NI1, the merged NI2–NI3 mechanism, or NI4.**
They concern a different original graph, a different actual probability law,
different observables, and a different source-admission question. Preserve
their incoming identities and scope; do not count their import or this review
as new TCJS returns. The existing root decision to count NI2–NI3 together is
unaffected.

The similarity of phrases such as “closed cell,” “three SU(2) variables,”
“Gram,” “non-Abelian,” or “rare source” is not an identity of the underlying
result.

## 1. The two finite geometries are genuinely different

| Feature | JS CC1–CC2 | TCJS NI4 / inherited SK3–SK7 |
| --- | --- | --- |
| Original links and vertices | Twelve original edges, eight vertices | Three original periodic links, one vertex |
| Original magnetic faces | All six square faces of an ordinary cube | Three commutator faces of a one-site spatial three-torus |
| Topological closure | Root-transported six-face Bianchi word | Three pairwise commutator relations |
| Variables after tree gauge | Five independent Haar SU(2) variables | Three original SU(2) variables, with simultaneous-conjugation Gauss constraint |
| Remaining three-variable law | Obtained by integrating two genuine variables | Already the three original variables |
| Magnetic density | `p(A)p(B)p(C) h(ABC)/Z6`, `h=p^{*3}` | `exp[-2 beta sum_{i<j}|u_i cross u_j|^2]/Zmag` |
| Kinetic/Perron object in the result | None in CC1–CC2 | Actual `A=MKM`, physical Perron vector and its squared law |

CC's explicit original-edge calculation gives the six face traces
`a, b, d, e c^{-1}, c, a e b^{-1} d^{-1}`. Its triangular Haar-preserving
change of variables yields five one-face factors and the ordered factor
`p(ABCDE)`. This is the reason that integrating `D,E` produces `h(ABC)`.
It is not an alternative coordinate presentation of NI4's three-commutator
action.

In particular an ordinary filled cube has no noncontractible spatial toron
holonomies of the kind used in NI1. The closed-cell magnetic law's cold
calculation and the torus's rank-changing constant modes address different
geometric structures. The incoming report correctly does not identify its
source-free cube law with an arbitrary cube marginal embedded in the full
interacting four-dimensional lattice.

## 2. CC1's signed orientation is not the NI toron response

CC1 retains the scalar traces and the complete pair Gram matrix of the three
remaining imaginary quaternion vectors. Those data determine `|chi|`, where
`chi=det(u,v,w)`, but leave two simultaneous-SO(3) orbits. The exact ordered
boundary factor distinguishes them through

\[
 \operatorname{Re}(ABC)=t-\chi,\qquad
 \operatorname{Re}(CBA)=t+\chi.
\]

Its returned observable is the signed actual magnetic mean

\[
 \mathbb E\chi=-\frac{2}{\beta^3}
 \frac{\sum_n(n+1)^2n(n+2)c_n^6}
      {\sum_n(n+1)^2c_n^6},
\]

with the orientation-response cold limits recorded in CC1. This involves
the order of a noncommutative boundary word after exact continuous magnetic
integration.

The NI returns have different targets:

| Frozen return | Object actually controlled | Why CC1 does not duplicate it |
| --- | --- | --- |
| NI1 | Original periodic `L^3` torus flat moduli, charged Hessian, gauge and Bianchi directions | Global commuting holonomies and quadratic ranks, not the ordered three-face magnetic boundary law |
| NI2–NI3, merged | Full discrete-time harmonic normal winding potential, uniform `1/L` scale, actual constant-link metric and quartic crossover | Normal quantum zero-point reference and its rank-changing failure, not the actual finite-cube signed determinant mean |
| NI4 | Bare magnetic versus actual Perron measure separation and a concrete seed's necessary temporal depth | Compares two actual laws and a true transfer evolution on another graph; it has no CC1 ordered `h(ABC)` boundary factor |

NI1's linearized covariant Bianchi relation and CC1's exact original cube word
share the requirement to preserve closure. That methodological connection is
not a repeated theorem. Likewise NI3's soft-profile cubic coefficient and
CC1's explicit cubic orientation response share a Lie-algebra expansion but
do not prove the same statement: CC1 computes the actual normalized signed
magnetic observable and its full moment limit; NI3 identifies a torus
harmonic-to-quartic layer and explicitly leaves the nonlinear quantum
comparison unpaid.

Do not describe CC1's orientation sign as an electric center sector. Its
report explicitly excludes that interpretation.

## 3. CC2's rare regular Gram fibers are distinct from NI4's vacuum obstruction

CC2 fixes a regular, nondegenerate Gram fiber represented by
`A=i, B=j, C=k`. The two orientation values of the ordered boundary word are
`-1,+1`. Its actual positive convolution integrals give

\[
 h_\beta(-1)/h_\beta(1)\sim9\beta e^{-3\beta/2}.
\]

Smooth conjugation-invariant bumps on two nearby regular Gram neighborhoods
then produce centered normalized configuration sources with correspondingly
small conditional orientation variance. The result blocks promotion of an
unweighted average orientation estimate to a lower bound for **all** sources.

Crucially, CC2 does not claim that these rare-fiber sources are in an actual
low-energy kinetic window. That admission price remains open in its proof.
NI4 instead concerns the actual Perron vector, a specific physical magnetic
seed, and its true propagation under `A^N`, using the inherited SK7 actual
first-moment estimate. NI4 proves neither CC2's regular-fiber locking ratio
nor its conditional-source construction; CC2 proves neither NI4's Perron
measure separation nor its preparation-depth obstruction.

The common lesson that average local data are insufficient is background
motivation, not a reason to merge these distinct returns. Conversely neither
result licenses treating the other's arbitrary configuration sources as
admitted physical low-energy sources.

## 4. Boundaries for integration with the rest of JS

The main JS report contains several mechanisms related to broader TCJS
themes. Based on the stated contracts, none identifies the NI theorem with
a repeated result:

- JS KT2 compares Wilson and heat kinetic choices with the same magnetic
  action and pays an extensive relative Perron cost on an actual connected
  cactus. NI4 compares a magnetic trial state to the actual vacuum of one
  fixed Wilson operator on a one-site torus. Shared Perron/fidelity language
  does not equate these objects.
- JS NG1–NG3 concern specified conditional Gaussian approximations at private
  original links and a rational Haar repair. NI4's near-commuting tube and
  center-volume comparison do not assert those approximation bounds or their
  repair. Shared Haar geometry supplies background tools only.
- The actual positive half-kinetic bridge CC3/KB1 is already marked as
  overlapping PBSD-PK43-1 and zero-count in JS. No claim in the frozen NI
  packet revives it as a new event.
- JS PB statements and KT1 require separate comparison with the appropriate
  TCJS temporal/band streams; this NI-scoped review does not certify those
  detailed proofs or make their novelty decisions.

No independent-cube multiplication theorem follows by placing CC1 next to
NI1 or NI4. Original inter-cube connector words, actual source/vacuum
weights, temporal propagation and growing-volume costs remain to be paid.
Likewise the typical CC1 response `E xi^2=O(beta^-1)` cannot simply be
inserted into the NI2 harmonic normal potential as an already controlled
nonlinear correction.

## 5. Accounting

Incoming JS retains CC1 and CC2 under its own ledger. TCJS retains its root
deduplication of NI1, NI2–NI3 together, and NI4. This file does not add either
stream's counts to the other and contributes **zero events**. It contains no
new mechanism, test run, inherited-proof certification, or claim that the
four-dimensional fixed-physical-time dynamical gate has closed.
