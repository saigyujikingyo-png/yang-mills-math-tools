# SV1 — An actual physical spectral sector erased by a full Gram observation

2026-12-09. **PROVED-DRAFT, subject to same-team review.** This is a result
for the connected filled-cactus Wilson graphs defined below. It is not a
result for the refining periodic cubic spatial lattice. The exact
filled-cactus transfer, its Perron normalization, the two-angular-source
fusion factor, and the cold rooted operator limit are inherited and count
zero. The older pointwise warning that a Gram matrix forgets orientation
also counts zero. The new return is a *complete physical spectral sector*,
its uniform norm, and an exact description of the actual physical source
space removed by the Gram observation.

## 1. Actual graph, continuous integration, and retained law

Take $M\geq3$ filled square loops with disjoint link sets and join their
designated root vertices by a tree $\mathcal T$ of $M-1$ original bridge
edges. Every square has its Wilson magnetic face; every link, including a
bridge, has its original Wilson temporal kinetic factor. There are no
additional crossing magnetic faces on this cell complex. None have been
deleted from a cubic target lattice to obtain an alleged equality.

Normalize Haar to probability and put

\[
 p_\beta(U)=\frac{e^{\beta\operatorname{Re}U}}{F_0(\beta)},\qquad
 c_n(\beta)=\frac{I_{n+1}(\beta)}{I_1(\beta)},\qquad
 T_\beta=m_\beta K_\beta^4m_\beta,
 \quad m_\beta(U)=e^{-\beta(1-\operatorname{Re}U)/2}.
\tag{1}
\]

$K_\beta$ is convolution by $p_\beta$. $T_\beta$ acts on the
complete rooted-loop $L^2(SU(2),dU)$. Let its true normalized Perron pair
be $\lambda_\beta,\Omega_\beta$, with $\Omega_\beta>0$ and
$\|\Omega_\beta\|_2=1$. Its exact Doob operator $P_\beta$ is
stationary for $\pi_\beta=\Omega_\beta^2dU$. Uniqueness makes
$\Omega_\beta$ a class function.

Actual tree integration and the remaining Gauss projection $G$ give

\[
 A_M=T_\beta^{\otimes M}R_\beta G,\qquad
 R_\beta=\int\prod_{(ij)\in\mathcal T}p_\beta(g_ig_j^{-1})
                \bigotimes_i C_{g_i}\prod_{i\ne1}dg_i,\quad g_1=1,
\tag{2}
\]

where $C_g$ conjugates the original loop holonomy and $G$ imposes
*simultaneous* conjugation. The tree weight has total mass one by leafwise
continuous Haar integration. Each $C_g$ commutes with $T_\beta$.
The product Perron vector survives both $R_\beta$ and $G$, so the
actual physical Perron root is $\lambda_\beta^M$. Consequently

\[
 P_M=P_\beta^{\otimes M}R_\beta G
 \quad\hbox{on }L^2(\pi_\beta^{\otimes M})^{\mathrm{diag}\,SU(2)}.
\tag{3}
\]

These inherited facts are proved in ETD38-GRAM, neutral_replica/REPORT
§4 and NR3-D §1. The random conjugations in (2) are correlated; the final
physical transition is not asserted to be a product transition. No
independent class projection is made. In particular the relative axes
of different loop holonomies remain physical variables.

## 2. A complete odd physical subspace

Write $U=(t,x)\in S^3\subset\mathbb R\oplus\mathbb R^3$. Let

\[
 (\mathcal IF)(U_1,\ldots,U_M)=F(U_1^{-1},\ldots,U_M^{-1}).
\tag{4}
\]

This is a unitary involution for the actual stationary measure; it
preserves the physical Gauss subspace. $T_\beta$ commutes with single
loop inversion because its magnetic halves are class functions and the
central convolution kernel obeys

\[
 p_\beta^{*4}(U^{-1}V)=p_\beta^{*4}(UV^{-1}).
\]

Every conjugation also commutes with inversion. Thus $P_M\mathcal I=
\mathcal IP_M$. Denote the full physical odd subspace by

\[
 \mathcal H_{M,-}=\{F:\ G F=F,\ \mathcal IF=-F\},\qquad
 q_{M,-}(\beta)=\|P_M|_{\mathcal H_{M,-}}\|.
\tag{5}
\]

The rooted conjugation decomposition is

\[
 L^2(SU(2))=\widehat\bigoplus_{\ell=0}^\infty
 \mathcal R_\ell\otimes V_\ell,
\tag{6}
\]

where $V_\ell$ is the integer angular-spin-$\ell$ representation of
$SO(3)$, including its full radial multiplicity $\mathcal R_\ell$.
Inversion acts on this summand as $(-1)^\ell$, since $x\mapsto-x$
acts so on spherical harmonics. Let

\[
 q_\perp(\beta)=\|P_\beta|_{\ell\geq1}\|,
 \qquad r_\beta=\|P_\beta|_{\ell=1}\|>0.
\tag{7}
\]

Compactness and positivity supply a real normalized top radial
eigenfunction in the spin-one block. Choose a corresponding real triplet
$\Phi=(\phi_1,\phi_2,\phi_3)^T$ such that

\[
 P_\beta\phi_a=r_\beta\phi_a,\qquad
 \int\phi_a\phi_b\,d\pi_\beta=\delta_{ab},\qquad
 \Phi(gUg^{-1})=\operatorname{Ad}(g)\Phi(U).
\tag{8}
\]

Each component has mean zero, and $\Phi(U^{-1})=-\Phi(U)$.
The spin-one radial eigenfunction need not be given an unjustified
closed formula: (8) uses the true rooted Wilson eigenfunction with its
true Perron weighting and all radial modes retained.

### Theorem 1: full odd norm and a growing exact eigenfamily

For a triple $I=\{i,j,k\}$, in increasing order, define

\[
 f_I(U)=\frac1{\sqrt6}
     \det\bigl(\Phi(U_i),\Phi(U_j),\Phi(U_k)\bigr).
\tag{9}
\]

Let (L(I)) be the number of bridge edges in the minimal subtree
connecting these three vertices. Then the $\binom M3$ sources $f_I$
are orthonormal, centered, genuine physical sources in
$\mathcal H_{M,-}$, and

\[
 P_M f_I=a_I f_I,\qquad
 a_I=r_\beta^3c_2(\beta)^{L(I)}.
\tag{10}
\]

Moreover, on the **entire**, infinite-dimensional odd physical subspace,

\[
 \boxed{\quad r_\beta^3c_2(\beta)^2
       \leq q_{M,-}(\beta)\leq q_\perp(\beta)^3.\quad}
\tag{11}
\]

**Proof.** The alternating tensor $\epsilon_{abc}$ is invariant under
the actual adjoint $SO(3)$ action, so (9) is Gauss invariant. Three
inversions change its sign. Its squared norm is

\[
 \frac16\sum_{abc,a'b'c'}\epsilon_{abc}\epsilon_{a'b'c'}
 \delta_{aa'}\delta_{bb'}\delta_{cc'}=1.
\]

For different triples an index occurs in only one triple; integrating its
centered component makes the inner product zero. This uses the actual
stationary product representation justified by the true Perron vector,
not an invented product transition.

The product of rooted transitions multiplies (9) by $r_\beta^3$.
For (2), integrate the genuine bridge increments from the leaves. An
edge outside the minimal connecting subtree separates either zero or
all three active triplet factors and carries total angular spin zero.
An edge inside separates one factor from two. A single active factor is
spin one; the two factors opposite it fuse, through the alternating
tensor, to spin one as well. The integral of the original central
Wilson density in spin one is exactly $c_2(\beta)I_3$, by
Peter–Weyl orthogonality. Thus each of the $L(I)$ edges contributes
one $c_2$, and all other edges contribute one. This proves (10),
including paths with spectator vertices or a three-way branch.

For the upper bound in (11), decompose the full tensor space using (6).
A simultaneous invariant tensor cannot have exactly one nonscalar
factor. If it has exactly two, their spins must be equal to fuse to a
singlet; their total inversion parity is therefore even. Every odd
physical invariant tensor consequently has at least three nonscalar
factors. On any such block, the product transition has norm at most
$q_\perp^3$; the remaining factors have norm at most one. This bound
passes to the orthogonal direct sum with every radial multiplicity
included. The commuting operator $R_\beta G$ is a contraction, so it
cannot increase the bound. Finally any tree with $M\geq3$ contains a
three-vertex path of length two. Its triple in (10) yields the lower
bound. ∎

### Corollary: a uniform cold limit, with a fixed-cell scope

The full, rotation-equivariant Hilbert–Schmidt limit in inherited
SC5 §§2–3 gives

\[
 r_\beta\longrightarrow\rho,
 \qquad q_\perp(\beta)\longrightarrow\rho,
 \qquad \rho=3-2\sqrt2.
\tag{12}
\]

The restriction to spin one is legitimate because the actual exponential
chart and Haar Jacobian intertwine rotations exactly. The limiting
oscillator eigenvalue on that whole block is $\rho$ relative to the
Perron root. Also $c_2(\beta)\to1$. Therefore

\[
 \boxed{\quad
 \sup_{M\geq3,\ \mathcal T}
 |q_{M,-}(\beta)-\rho^3|\longrightarrow0.
 \quad}
\tag{13}
\]

Uniformity follows from the same two bounds (11) for every tree and
every number of cells; it is not an exchange of a fixed-graph limit
with an unproved growing-graph approximation. The inherited complete
physical norm tends to $\rho^2$; (13) resolves a smaller physical
sector and does not improve that already known overall contraction.

## 3. What even the complete pair-Gram observation loses

Observe all scalar parts and all pair inner products:

\[
 \mathscr G(U)=\bigl(t_i,\ x_i\cdot x_j:\ 1\leq i,j\leq M\bigr).
\tag{14}
\]

Let $\mathcal C_{\mathscr G}$ be conditional expectation under the
actual $\pi_\beta^{\otimes M}$, restricted to physical sources.
Then

\[
 \boxed{\quad
 \mathcal C_{\mathscr G}=\frac{I+\mathcal I}{2}
 \quad\hbox{on the full physical Hilbert space}.\quad}
\tag{15}
\]

**Proof.** Equality of scalar parts and vector Gram matrices identifies
the $O(3)$ orbit of the vector tuple: the isometry sending its spanning
vectors to the second tuple extends orthogonally to $\mathbb R^3$.
For tuples of rank three, this orbit is the union of two $SO(3)$
orbits, exchanged by global inversion. Their actual conditional weights
are equal because both Haar and the true class Perron density are
inversion invariant. Physical functions are already constant on
$SO(3)$ orbits. Averaging their two values gives (15). If the span has
rank less than three, an orientation-reversing transformation on the
orthogonal complement fixes the tuple, so the $O(3)$ orbit is already
an $SO(3)$ orbit and the same formula holds. Equivalently, compact
orbit disintegration makes the equality an $L^2$ conditional
expectation identity; no pointwise choice of a gauge section is needed.
∎

It follows that every $f_I$, and in fact every odd physical source, is
erased. Since (15) commutes with $P_M$, for every integer $N\geq1$,

\[
 \boxed{\quad
 \|P_M^N-\mathcal C_{\mathscr G}P_M^N\mathcal C_{\mathscr G}\|
     =q_{M,-}(\beta)^N.
 \quad}
\tag{16}
\]

In particular, if a relative spectral window $E_\theta(P_M)$ contains
one of the eigenvalues $a_I\geq\theta$, then

\[
 \|(I-\mathcal C_{\mathscr G})E_\theta(P_M)\|=1.
\tag{17}
\]

Thus a pair-Gram trial space can omit entire actual physical modes even
when all individual class functions, every pair inner product, and the
actual joint law of those configuration observables are retained. The
lost variable is a relative orientation sign. The algebraic possibility
was already known in ETD28B. Equations (10)–(17) pay its actual Wilson
Gauss, Perron and spectral weight here.

## 4. Comparison, source coverage, and limits

* **Abelian control.** $U(1)$ conjugation is trivial. There is no
  nontrivial adjoint angular-spin-one representation and no physical
  alternating triple (9). This is a specifically non-Abelian source
  structure. The local Wilson contraction itself is also present for
  $U(1)$, as inherited SC5 explains; (13) is not a confinement test.
* **Massive Gaussian control.** Three independent three-dimensional
  oscillator vectors with common rotations have the normalized
  determinant source $\det(Z_i,Z_j,Z_k)/\sqrt6$. Under a product
  Ornstein–Uhlenbeck transition of correlation $\rho$, its ratio is
  $\rho^3$, and pair Grams erase it. This checks that physical chirality
  can be real while its contraction is a local oscillator mechanism.
* **Full source scope.** The upper bound (11) covers the whole odd
  physical sector on these graphs, including every high representation
  and radial multiplicity. The family (9) is a distinguished finite
  subspace of that sector, not the whole sector. The even neutral
  complement is not estimated afresh here.
* **Electric sectors.** A filled-cactus has no noncontractible spatial
  electric sectors. No electric sector of a periodic cubic target has
  been discarded by calling it neutral. Rather the graph does not
  contain those sectors. The inherited free-winding-spectator guard
  still applies: adjoining a noncontractible unfilled loop gives modes
  $c_n(\beta)^L\to1$, including center-neutral even $n$. The result
  cannot be promoted to full target coverage.
* **Physical time.** $N$ counts original steps on this specified graph.
  A fixed positive physical time on a refining cubic lattice has
  $N\asymp a^{-1}$. No such target comparison, original crossing-face
  estimate, or physical mass scale is proved. A spectral window with
  threshold approaching one need not contain the fixed-cell chiral
  modes. Equation (17) is stated only at its actual threshold.

## 5. Primary-source return and novelty boundary

Baez, *Spin Network States in Gauge Theory*, arXiv:gr-qc/9411007v1,
§2, Lemmas 1–3 and their proofs, printed pp.2–5, supplies the complete
Gauss-invariant tensor framework used to identify the alternating
singlet. Pumir–Singer–Boumal, *The generalized orthogonal Procrustes
problem in the high noise regime*, arXiv:1907.01145v2, §2.1,
Propositions 2.2–2.4 with proofs, supplies the Gram-to-orthogonal-orbit
identification. Its symmetry group is $O(d)$, not the actual adjoint
$SO(3)$; the two-orbit and inversion argument above is supplied here.

The concrete obstruction was that complete class or pair-Gram trial
spaces might still remove physical relative phases. No simultaneous
measurement of configuration Grams and noncommuting electric charge
projectors is asserted. The return is the
actual entire odd spectral sector (11), not merely the existence of a
determinant invariant or the previously known two-source bridge factor.
All inherited ingredients and exact read scopes are listed in
SOURCES-AND-EVENTS.md.
