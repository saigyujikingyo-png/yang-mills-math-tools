# ETD31B — actual block coverage gives a full-lattice adjoint connection bound

Date: 2026-12-08. Status: **PROVED-DRAFT**, finite lattice and actual
Wilson probability. This is one new obstacle–source–return event, GA1.
It proves a high-probability bound for the **full four-dimensional original
adjoint connection Laplacian**. It does not prove a transverse-slice gap,
a center-odd transfer reserve, a physical mass gap, or confinement.

## 1. What is inherited, and what is newly paid

A search of the existing local, relative-capacity, and ETD29 packets found:

- ETD29 R5 already has conditional loop telescoping, with no actual anchor
  coverage theorem.
- The present root LI2 proves actual local occupation using independent
  private links; LI3 computes its shrinking adjoint anchor.
- Relative-capacity RC4 already proves a global connection bound for a
  specially constructed deterministic exterior. Its typical probability
  under the Wilson law is explicitly not established there.

The new obstacle is spatial coverage: a positive density of anchors does
not alone rule out a large anchor-free region supporting a low-energy
test field. We use the **conditional independence** actually proved in
LI2, rather than just its mean density, to pay coverage of every coarse
box. Covariant canonical paths then turn that actual probability event
into one inequality valid simultaneously for every vector-valued test
field.

Primary-source reattack: Diaconis–Saloff-Coste, *Comparison Theorems for
Reversible Markov Chains* (1993), Section 2B, Theorem 2.1 and its
path-length/edge-use coefficient, supplies the path-congestion method.
Bandeira–Singer–Spielman, *A Cheeger Inequality for the Graph Connection
Laplacian*, Section 1.3, fixes the covariant energy and normalization.
The scalar comparison theorem is not blindly imported as a Wilson
statement; the vector transport proof is given below. All probabilistic
input comes from the actual local Wilson theorem.

## 2. Model, sources, and the operator being bounded

Initially take dimension \(d=4\), a periodic rectangular lattice
\[
 \Lambda=\prod_{j=0}^{3}\mathbb Z/N_j\mathbb Z,\qquad N_j\ge4,
 \qquad V=\prod_jN_j.
\]
Use the original positive links \(U_{x,j}\in SU(2)\), probability Haar,
and density proportional to
\[
 F(U,h)\exp\!\left(\sum_p\beta_p z_p(h)
                   \tfrac12\operatorname{ReTr}U_p\right),
 \qquad 0\le\beta_p\le\beta.
\]
Here the center corrections \(z_p(h)\in\{\pm1\}\) may be fixed or mixed
over labels with their actual nonnegative prior weights. The normalizing
mass must be finite and nonzero. The nonnegative source \(F\) must avoid
all private links in the deterministic selected set below. It may depend
on the remaining links and labels. Neither equal target priors nor
target independence is needed for this center-even local statement;
using it in a target-sensitive argument requires that argument's
additional source contract as well.

Set \(R_{x,j}=\operatorname{Ad}U_{x,j}\in SO(3)\). For an arbitrary real
vector field \(f:\Lambda\to\mathbb R^3\), define
\[
 \mathcal E_U(f)=
 \sum_{x\in\Lambda}\sum_{j=0}^{3}
 |f(x)-R_{x,j}f(x+\widehat j)|^2,\qquad
 \|f\|^2=\sum_x|f(x)|^2.                                  \tag{2.1}
\]
Every original unoriented nearest-neighbor edge is counted once.
Let \(L_U\) be the symmetric matrix with quadratic form (2.1), and write
\[
 \lambda_{\min}(L_U)=\inf_{f\ne0}\mathcal E_U(f)/\|f\|^2.
\]
There is no removal of a scalar constant mode: the adjoint connection
may have no parallel nonzero section. For the normalized degree-eight
connection Laplacian the bound below is divided by eight.

This spectrum is invariant under local gauge transformations and link
center signs, since these respectively conjugate the matrix orthogonally
or leave its adjoint transports unchanged.

## 3. Actual local anchor input

Put
\[
 n_j=\lfloor N_j/4\rfloor,\qquad
 \mathcal S=\{(4i_0,\ldots,4i_3):0\le i_j<n_j\}.
\]
At each seed \(x\), use the based plaquettes
\(A_x=U_{01}(x)\), \(B_x=U_{23}(x)\), and the private links
\[
 e_A(x)=(x+\widehat1,0),\qquad
 e_B(x)=(x+\widehat3,2).
\]
The spacing-four geometry ensures that no original plaquette contains
two selected private links, and neither observed plaquette uses another
seed's private link. This is the geometry of LI2.

Define
\[
 a(h)=\frac{I_2(h)}{hI_1(h)},\quad a(0)=\tfrac14,\qquad
 \kappa_0=6a(6\beta)^2,\qquad p_0=\frac1{36}.
\]
The root local theorem gives, after conditioning on the common complement
of all these private links and the label, independent seed events
\[
 G_x=\left\{1-\tfrac12\operatorname{Tr}[A_x,B_x]\ge\kappa_0\right\},
 \qquad \mathbb P(G_x\mid\mathrm{ext},h)\ge p_0.             \tag{3.1}
\]
The conditional exterior is allowed to be fully interacting. No ETD11
tail bound or Gaussian replacement appears in (3.1).

For a seed define its adjoint anchor matrix
\[
 H_x=(I-\operatorname{Ad}A_x)^{\mathsf T}
          (I-\operatorname{Ad}A_x)
     +(I-\operatorname{Ad}B_x)^{\mathsf T}
          (I-\operatorname{Ad}B_x).
\]
The exact LI3 formula implies
\[
 G_x\ \Longrightarrow\ \lambda_{\min}(H_x)\ge\kappa_0.       \tag{3.2}
\]
This is a shrinking anchor: \(\kappa_0\sim1/(6\beta^2)\).

## 4. Rectangular partition with arbitrary side-length remainders

Choose any integers
\[
 1\le r_j\le n_j,\qquad P=\prod_{j=0}^3r_j.
\]
Write \(n_j=k_jr_j+t_j\), where
\(k_j=\lfloor n_j/r_j\rfloor\ge1\) and \(0\le t_j<r_j\).
Partition the seed indices in direction \(j\) into \(k_j-1\) chunks of
length \(r_j\), followed by one chunk of length \(r_j+t_j\).
Thus every chunk has between \(r_j\) and \(2r_j-1\) seeds.

For a chunk of seed indices \([a,b]\), take the physical coordinate
interval \([4a,4(b+1)-1]\). In the final chunk only, extend its upper end
to \(N_j-1\). This absorbs the remainder \(N_j-4n_j\in\{0,1,2,3\}\).
Cartesian products are disjoint boxes covering every lattice vertex.

Let \(\mathcal B\) be the resulting boxes and \(B=|\mathcal B|=\prod_jk_j\).
Every box has at least \(P\) seeds. If \(M_C\) is a box's number of
vertices and \(D_C\) its internal Manhattan diameter, then
\[
 M_C\le M_*:=\prod_j(8r_j-1),\qquad
 D_C\le D_*:=\sum_j(8r_j-2).                               \tag{4.1}
\]
Each seed's two positive plaquettes lie wholly inside its box: its
coordinates have at least three physical sites after the seed before
the chunk boundary, while those loops use only offsets zero and one.
No periodic boundary edge is needed for the internal paths.

Conditional independence in (3.1) yields
\[
 \begin{aligned}
 \mathbb P(\exists C\in\mathcal B:
                  C\text{ has no occupied seed}\mid\mathrm{ext},h)
 &\le\sum_{C\in\mathcal B}(1-p_0)^{|\mathcal S\cap C|}\\
 &\le B(35/36)^P
 \le B e^{-P/36}.
 \end{aligned}                                             \tag{4.2}
\]
The same bound holds after the actual exterior and label are averaged.
Independence of the boxes without conditioning has not been asserted.

## 5. Covariant loop and path energy, with constants

### 5.1 The local cycle cost

For a directed path \(v_0,\ldots,v_\ell\), use the original adjoint
transport in the forward direction and its transpose in the reverse
direction. Orthogonal telescoping gives
\[
 f(v_0)-R_{\rm path}f(v_\ell)
 =\sum_{i=0}^{\ell-1}R_{0:i}
    \bigl[f(v_i)-R_{i,i+1}f(v_{i+1})\bigr].
\]
Consequently
\[
 |f(v_0)-R_{\rm path}f(v_\ell)|^2
 \le\ell\sum_{e\in{\rm path}}
      |f(e_-)-R_e f(e_+)|^2.                              \tag{5.1}
\]
For the two length-four plaquette loops at an occupied seed \(x\),
(3.2) and (5.1) imply
\[
 \kappa_0|f(x)|^2
 \le4\sum_{e\in\partial A_x\cup\partial B_x}
      |f(e_-)-R_e f(e_+)|^2.                              \tag{5.2}
\]
These are eight distinct unoriented edges. The factor is four, not
eight: each of the two four-edge inequalities is added once.

### 5.2 Every test field is controlled by one occupied seed in its box

On the event in which all boxes are covered, choose the first occupied
seed \(x_C\) of each box in a fixed order. This choice depends on \(U\),
not on the test field. For each vertex \(v\in C\), choose the
coordinate-ordered Manhattan path from \(v\) to \(x_C\).
It stays in \(C\), has no repeated edge, and has length \(\ell_v\le D_C\).
Let
\[
 \Gamma_C=\max_{e\text{ internal to }C}
                \sum_{\{v:e\in\gamma_v\}}\ell_v
 \le M_CD_C.                                               \tag{5.3}
\]
Writing \(\mathcal E_C\) for the energy of all internal edges of \(C\),
(5.1) gives
\[
 \sum_{v\in C}|f(v)-R_{\gamma_v}f(x_C)|^2
 \le\Gamma_C\mathcal E_C(f).
\]
Minkowski in the direct sum of the vector spaces at all vertices, then
(5.2), yields
\[
 \begin{aligned}
 \left(\sum_{v\in C}|f(v)|^2\right)^{1/2}
 &\le\sqrt{M_C}|f(x_C)|+\sqrt{\Gamma_C\mathcal E_C(f)}\\
 &\le\left(2\sqrt{M_C/\kappa_0}+\sqrt{\Gamma_C}\right)
              \sqrt{\mathcal E_C(f)}.
 \end{aligned}
\]
Thus
\[
 \sum_{v\in C}|f(v)|^2
 \le\frac{M_C}{\kappa_0}
       (2+\sqrt{\kappa_0D_C})^2\,\mathcal E_C(f).            \tag{5.4}
\]
The test field is arbitrary and may depend on the configuration.
The deterministic inequality holds simultaneously for all \(f\).

Internal edge sets of different boxes are disjoint. Summing (5.4)
discards only nonnegative inter-box edge energies. We have proved:

**Theorem (actual global adjoint coverage).** Under the model and source
contract of Section 2, for every admissible \(r_j\),
\[
 \boxed{
 \mathbb P\!\left\{
 \lambda_{\min}(L_U)\ge
 \frac{\kappa_0}{M_*(2+\sqrt{\kappa_0D_*})^2}
 \right\}
 \ge1-\min\{1,B(35/36)^P\}.
 }                                                         \tag{5.5}
\]
The probability bound \(1-Be^{-P/36}\) may be used when positive.
The weaker, simpler lower bound
\[
 \frac{\kappa_0}{M_*(8+2\kappa_0D_*)}                       \tag{5.6}
\]
is also valid, since
\((2+\sqrt{x})^2\le8+2x\).

This is an actual probability theorem, rather than the deterministic
special-exterior construction of RC4. Its cost remains explicitly
dependent on \(\beta\) and the covering scale.

## 6. Logarithmic coverage and general lengths

Fix \(0<\delta<1\), and put
\[
 q=36\log(V/\delta),\qquad
 r=\left\lceil q^{1/4}\right\rceil.                        \tag{6.1}
\]
The ceiling is outside the fourth root. If
\(\min_j\lfloor N_j/4\rfloor\ge r\), take every \(r_j=r\).
Since \(B\le V\) and \(r^4\ge q\), (5.5) holds with probability at least
\(1-\delta\), and
\[
 \boxed{
 \lambda_{\min}(L_U)\ge
 \frac{\kappa_0}
 {(8r-1)^4\left(2+\sqrt{\kappa_0(32r-8)}\right)^2}.
 }                                                         \tag{6.2}
\]
If \(\beta\to\infty\) and
\(\beta^{-2}[\log(V/\delta)]^{1/4}=O(1)\), this is
\[
 \lambda_{\min}(L_U)\ge
 \frac{c}{\beta^2\log(V/\delta)}
\]
for a positive constant on the specified regime. The condition is
needed: one may not drop the path term when it is large.
In particular, fixed positive physical side lengths, lattice spacing
\(a\to0\), \(\beta\asymp\log(1/a)\), and polynomially small \(\delta\)
meet the geometric and path-scale conditions. The bound then has order
at least \([\log(1/a)]^{-3}\) in lattice units.

The general theorem does not require comparable side lengths. When
\(\prod_jn_j\ge q\), an anisotropic choice with
\[
 q\le P=\prod_jr_j<2q,\qquad 1\le r_j\le n_j,
\]
can be obtained by filling coordinates successively: while the current
product times \(n_j\) is below \(q\), choose \(r_j=n_j\); at the first
coordinate that reaches \(q\), choose the ceiling of \(q\) divided by the
current product, then set remaining \(r_j=1\).
Use its actual \(M_*,D_*\) in (5.5), with failure at most \(\delta\).
An elongated choice can have a larger diameter cost; no cubic-box
asymptotic is asserted for it.

If the seed set is too small for such a \(\delta\), the theorem still
gives the finite-volume bound (5.5). Choosing \(r_j=n_j\) makes one box
and failure at most \((35/36)^{\prod_jn_j}\). A prescribed arbitrarily
small failure probability cannot be claimed from fewer seeds than the
coverage argument supplies.

### Higher-dimensional variant

For a periodic \(d\)-dimensional lattice, \(d\ge4\), use the same
01 and 23 plaquettes and a spacing-four grid in all coordinates.
Each original link then has \(2(d-1)\) incident plaquettes, so replace
\[
 \kappa_0\quad\hbox{by}\quad
 6a\!\left(2(d-1)\beta\right)^2.
\]
The local moment proof and probability \(p_0=1/36\) are unchanged;
only the uniform field bound changes. All partition and path formulas
hold with products and sums over \(d\) coordinates.
For balanced boxes choose \(r=\lceil[36\log(V/\delta)]^{1/d}\rceil\).
The normalized graph operator has degree \(2d\), so its bound is
(5.5) divided by \(2d\). This extension uses no higher-dimensional
continuum claim.

## 7. Why the transverse-slice and odd-channel gaps remain open

The loops in this proof use directions 0,1,2,3. Their energy is paid by
the full original connection. One cannot delete the 2,3 edges and keep
the bound for a 0,1 slice.

An explicit original-link configuration shows the distinction. Set
\[
 U_0=U_2=I,\quad
 U_1(x)=\exp(\varepsilon x_0\,\mathbf i),\quad
 U_3(x)=\exp(\varepsilon x_2\,\mathbf j)
\]
on a periodic torus; define the displayed coordinates using their
representatives \(0,\ldots,N_j-1\), allowing the usual wrap-edge change
of plaquette angle. At every spacing-four seed the two positive
plaquettes are
\[
 A_x=\exp(\varepsilon\mathbf i),\qquad
 B_x=\exp(\varepsilon\mathbf j),
\]
because those seeds are at least three sites before the wrap.
They have a positive anchor
\(\lambda_{\min}(H_x)=4\sin^2\varepsilon\) whenever
\(\sin\varepsilon\ne0\).
Nevertheless the constant vector field \(f(x)=\mathbf i\) has exactly
zero 0,1 energy, since all transports in those directions fix
\(\mathbf i\). The full four-dimensional energy is different.
Thus even complete coverage by these particular anchors does not give
the transverse-only bound required by RC2/RC4's separate setup.
In particular, at \(\varepsilon=\pi/2\) every seed has \(N_x=2\)
and satisfies \(G_x\), since \(\kappa_0\le3/8\), while the transverse
zero mode remains exact.

Likewise, (5.5) is center blind. It concerns classical adjoint-valued
test-field energy on a random connection, not the signed Wilson
conditional operator \(T=q\xi\), its row loss, a physical transfer
operator, or a theorem about excitation masses. There is no inference
of confinement from its positive finite-volume spectrum.

For compact \(U(1)\) the adjoint transports are trivial; the constant
vector has zero energy and the present noncommuting anchor premise
fails. This algebraic distinction is real, but it still does not turn
the SU(2) conclusion into a non-Abelian mass-gap proof.

Sources must avoid the selected private links across all boxes. A
generic insertion outside the original thin seams can still intersect
this global private set. Such an insertion is not admitted for free.
One may instead remove obstructed seeds and use the exact per-box
seed counts in (4.2), if those remaining counts suffice.

## 8. Targeted checks and provenance

The companion checker is restricted to the new risks: arbitrary
side-length partitioning, loop containment, path congestion,
orthogonal telescoping and the resulting block quadratic-form bound.
It also checks the explicit transverse-only counterexample and the
conditional-mixture coverage calculation. Random Haar matrices in
these checks are deterministic-seed finite diagnostics, not samples
from interacting Wilson dynamics.

Its standard output is one complete JSON object with a PASS status;
no progress messages precede that object. The event ledger credits
LI2/LI3 and the deterministic RC4 path idea, and counts only this new
actual global-coverage return.

The executed standalone run passes 840 one-dimensional partitions,
24 rectangular tori containing 200 coarse boxes, 24 exact rational
exterior-mixture coverage calculations, and four logarithmic coverage
parameter choices. Sixteen finite quaternion connections are checked
against 48 fields, including each actual smallest-eigenvalue
eigenvector. The maximal telescoping discrepancy is
\(1.57\times10^{-15}\), and the maximal gauge-energy discrepancy is
\(2.28\times10^{-13}\). The actual smallest eigenvalue exceeds the
derived certificate in every case. The explicit original-link control
has anchor strength 4, commutator deficit 2, transverse energy zero,
and full energy 512 for its displayed field.

Run the standalone script *checks.py* in this directory. It writes
*CHECKS.json*; *CHECKS.log* records the successful single-JSON stdout.
These are floating diagnostics except for the stated integer geometry
and Fraction coverage calculations. No interval certificate, external
model audit, or additional research cycle is claimed for this replay.

Primary sources:

- P. Diaconis and L. Saloff-Coste, *Comparison Theorems for Reversible
  Markov Chains*, Annals of Applied Probability 3 (1993), 696–730,
  [primary paper](https://www2.stat.duke.edu/~scs/Courses/Stat376/Papers/ConvergeRates/ComparisonReversMC_DiaconisSalaffCoste_AAP1993.pdf).
  Scoped read: Section 2B, Theorem 2.1 and its path coefficient; Section
  2C located as a possible stronger flow variant but not needed here.
- A. S. Bandeira, A. Singer and D. A. Spielman, *A Cheeger Inequality
  for the Graph Connection Laplacian*,
  [primary preprint](https://arxiv.org/pdf/1204.3873).
  Scoped read: Section 1.3, the connection quadratic form and the
  difference between normalized and unnormalized operators.
  No Cheeger/synchronization theorem is used as a Wilson-law claim.
