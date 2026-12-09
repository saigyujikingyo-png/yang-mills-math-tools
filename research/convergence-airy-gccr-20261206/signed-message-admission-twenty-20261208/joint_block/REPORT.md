# JB1–JB5 — Exact cyclic Wilson integration, source-matrix locking and the packing obstruction

2026-12-08. Status: **PROVED-DRAFT**, with hypotheses distinguished below.
Five distinct returns to P1-ACTUAL-SIGNED-CYCLE-SOURCE-ADMISSION.
The physical mass gap is **OPEN**. These are original finite Wilson
conditional/marginal statements, not claims that a four-dimensional volume
is a two-dimensional solvable model.

## Common conventions and prior-work distinction

All SU(2) Haar measures have total mass one. A unit quaternion u represents
an SU(2) matrix; Re u is half its trace. Let

\[
 F_0(h)=\int e^{h\operatorname{Re}u}\,du=2I_1(h)/h,
 \quad f_h(u)=e^{h\operatorname{Re}u}/F_0(h),
 \quad a_n(h)=I_n(h)/I_1(h).
\]

Use the continuous values at h=0: a_1=1 and a_n=0 for n>1. The n-dimensional
irreducible character is chi_n, so chi_n(I)=n and
chi_n(-u)=(-1)^(n-1)chi_n(u). The action convention is positive in the
Boltzmann exponent. Periods are at least four unless stated otherwise.

APO20 BT1–BT5 supplied an exact two-parallel-link/eleven-face domino and
proved a full-joint obstruction to within-domino products. Older TW2 is a
four-**parallel**-link interaction graph with twenty faces. The block here
is the four oriented boundary links of one original plaquette, with one
quartic face and twenty linear faces. Its 21-face incidence also appeared
as geometry in the NR10 defect trial; that geometry is reused, not counted
as our new theorem. The exact cyclic message, its complete flat saddle,
actual finite-source matrix locking and full-stack packing statement are
new returns. Root's new finite-moment theorem on this same block belongs
to SM5 and is not recounted here.

For a canonical target 23 stack, the central face of a selected block is
marked by s=(-1)^m. It is the only face in this block carrying that target
bit. The other five twist labels can affect the frozen external staples.
All remaining target faces and all outside label-dependent action belong
to C_s(R); they must remain in the global integral

\[
 Z_s^{\rm global}=\int C_s(R)K_s(R)\,dR.
\tag{J.0}
\]

A ratio of the local K_s is not a ratio of the global Z_s.

## JB1 — A full original plaquette has an exact cyclic Haar message

**Trigger.** Closing the domino into an elementary face introduces a
quartic Wilson interaction. Multiplying separately normalized link or path
messages omits it. The central-convolution gluing in Chevyrev–Garban,
Lemma 3.2 and the proof of Lemma 3.3, supplies the operation. Its planar
full-volume theorem is not applied to our four-dimensional lattice.

### Geometry and conditional action

For a face p=(x;mu,nu), orient its boundary cyclically:

\[
 u_1=U_\mu(x),\quad u_2=U_\nu(x+\hat\mu),\quad
 u_3=U_\mu(x+\hat\nu)^{-1},\quad u_4=U_\nu(x)^{-1}.
\]

Two distinct boundary links share no other original plaquette. Each is in
six faces. Thus one face contains all four private links, and twenty
additional distinct faces contain exactly one. Freezing all other links
and the other labels gives exactly

\[
 S_s(u;R)=s\beta\operatorname{Re}(u_1u_2u_3u_4)
              +\sum_{i=1}^4 a_i(R)\cdot u_i,
 \qquad |a_i|\le5\beta .                              \tag{JB1.1}
\]

No original boundary face or source scalar is removed. The a_i are the
five actual corrected oriented staples. Write h_i=|a_i| and v_i=a_i/h_i
when h_i>0. The v_i have the same endpoint gauge transformation as u_i.
Consequently G=v_1v_2v_3v_4 transforms by conjugation at x. If some h_i=0,
the formula below is independent of the arbitrary choice of that v_i.

### Exact normalized kernel and all-spin tail

For arbitrary frozen fields, including noncommuting v_i,

\[
 \boxed{K_s(R)=F_0(\beta)\prod_iF_0(h_i)\,
       k_{\boldsymbol h,\beta}(sG),\qquad
 k=f_\beta*f_{h_1}*f_{h_2}*f_{h_3}*f_{h_4}.}          \tag{JB1.2}
\]

Equivalently,

\[
 k(g)=\sum_{n\ge1}n\,a_n(\beta)\prod_i a_n(h_i)\chi_n(g).
                                                               \tag{JB1.3}
\]

**Proof.** Under the product density proportional to exp(sum a_i.u_i),
write u_i=v_i X_i with independent central X_i of density f_hi. Moving
v_i to the left of the product conjugates later X's by deterministic
products of v's. Centrality preserves their joint product law. The
product u_1...u_4 therefore has a translated central convolution law
with translating group element G. Integrating the remaining original
central factor gives (JB1.2). Character orthogonality gives (JB1.3).
The temporary product law is an exact integration device before inserting
the central factor; the resulting four-link Wilson law is joint, not
product. Positivity of K follows from its original integral.

The inherited Riccati bound a_n(h)<=q(h)^(n-1), q(h)=h/(h+3/2), gives a
uniform absolute remainder, with q=q(beta) product_i q(h_i):

\[
 |k-k^{(N)}|\le
 q^N\left[\frac{(N+1)^2}{1-q}
       +\frac{2(N+1)q}{(1-q)^2}
       +\frac{q(1+q)}{(1-q)^3}\right].                 \tag{JB1.4}
\]

This is an absolute tail; converting it to a relative error requires a
positive lower bound on the particular k(g). In the negative channel that
lower bound can be exponentially small. Numerical checks use high
precision and a second positive integral, not cancellation-prone double
precision character subtraction.

An alternative tail from the Bessel recurrence is useful for computation.
With c_n=a_n(beta) product a_n(hi), the envelope T_n=n^2 c_n obeys

\[
 T_{n+1}/T_n\le r_n:=((n+1)/n)^2
          \frac{\beta\prod_i h_i}{[2(n+1)]^5}.
\]

r_n decreases in n. For r_N<1 the tail after N is at most
T_N r_N/(1-r_N). This is an analytic real-number inequality; floating or
high-precision evaluation of its inputs is not an interval certificate.

**Returned interface.** The exact first cyclic message depends on four
radial fields and one ordered boundary holonomy. It retains every source
inside a subsequent full matrix integral; it is not a scalar replacement
for an arbitrary internal source.

## JB2 — Vanishing within-link external Gram mismatch does not fix the cycle

**Trigger.** JB1 exposes G. Can the previously controlled local Gram data
and h_i replace it? Tong's original lattice-holonomy construction,
Section 4.2.1, separates endpoint gauge covariance from the invariant
ordered closed product. We use it to construct the following actual
periodic counterexample rather than infer a new global confinement theorem.

For each private edge let its five external unit staples be w_i1,...,w_i5,
and define D_i^ext=sum_(j<k)(1-w_ij.w_ik). There are original periodic
exteriors with

\[
 h_i=5\beta,\quad D_i^{ext}=0\quad\text{for every }i,
 \qquad \operatorname{Re}G=\cos\theta
\]

for any theta in [0,pi]. Thus the four external Gram matrices and field
magnitudes are identical throughout this family, but

\[
 \xi(G):=\frac{K_+(G)-K_-(G)}{K_+(G)+K_-(G)}
\]

has xi(-I)=-xi(I), xi(I)>0 for beta>0, and xi(G)=0 when Re G=0.

### Original-link realization

Take a periodic 23 plane with N2,N3>=6 and repeat it identically in
coordinates 0 and 1. Let f(x2,x3) equal theta at (0,0), -theta at (0,3),
and zero elsewhere. Its sum in each x2 row is zero. Put all links except
direction 2 equal to I, and

\[
 U_2(x)=\exp\left[-\mathbf i\sum_{t=0}^{x_3-1}f(x_2,t)\right].
                                                               \tag{JB2.1}
\]

The 23 face holonomy is exp(i f(x2,x3)); every 0/1 mixed face is I.
Take the private face at x2=x3=0. Its four neighboring 23 faces are flat,
as are its sixteen external faces in directions 0 and 1. At the displayed
reference private links all twenty external corrected faces are I.
Their five staple vectors consequently equal that edge's reference u_i.
This gives h_i=5beta and zero external Gram mismatch, while their ordered
product is exp(i theta). The distant compensating plaquette is retained;
it is not deleted. All local and global periodic Bianchi constraints hold
because the construction starts from original links.

The character expansion proves xi(I)>0: K_+(I)-K_-(I) is twice the strictly
positive sum over even n. At Re G=0, chi_n(G)=0 for every even n, giving
exact balance. This loss of information already occurs in an Abelian
subgroup and has a U(1) counterpart; scalar center contrast at this level
cannot serve as a specifically non-Abelian confinement criterion.

**Scope.** D_i^ext involves five external staples. It is not ETD27's full
six-staple mismatch: the sixth staple depends on the other three integrated
links. No old six-staple inequality is contradicted. The new requirement is
to retain the cyclic holonomy when jointly integrating a plaquette.

## JB3 — Joint integration of the complete loop preserves an exponential center barrier

**Trigger.** It remains possible that joint integration washes out the
barrier visible in individual links. Kirwin's compact-local Laplace
mechanism (Theorem 1.1, its proof in Section 3.2) suggests checking both
the classical minimum and the full fluctuation determinant. We supply
both and an independent all-beta positive-integral bound.

Set all h_i=5beta and G=I. Write delta_i=1-Re u_i and
Delta_P=1-Re(u_1u_2u_3u_4). The quaternion triangle inequality gives

\[
 0\le\Delta_P\le4\sum_i\delta_i.                       \tag{JB3.1}
\]

The exact two exponents are

\[
 S_+=21\beta-\beta(5\sum_i\delta_i+\Delta_P),\quad
 S_-=19\beta-\beta(5\sum_i\delta_i-\Delta_P).           \tag{JB3.2}
\]

Both have the unique maximizer u_i=I: the positive deficit is at least
5 sum delta_i, and the negative deficit is at least sum delta_i. The
maximum values differ by 2beta. In tangent coordinates x_i in R3, the
Hessian in each color component is

\[
 H_+=5I_4+\mathbf1\mathbf1^T,
 \qquad H_-=5I_4-\mathbf1\mathbf1^T .                   \tag{JB3.3}
\]

The eigenvalues are (9,5,5,5) and (1,5,5,5), respectively. The normalized
Haar density at the origin is (2pi^2)^(-4). Compactness and the strict
quadratic bounds localize the full twelve-dimensional integrals, giving

\[
 K_+\sim\frac{4}{\pi^2(9\,5^3)^{3/2}}\,
          \beta^{-6}e^{21\beta},\qquad
 K_-\sim\frac{4}{\pi^2(5^3)^{3/2}}\,
          \beta^{-6}e^{19\beta},
\]

and hence

\[
 \boxed{K_-/K_+\sim27e^{-2\beta}.}                     \tag{JB3.4}
\]

This is fixed dimension. No asymptotic theorem with an unbounded number
of jointly integrated variables is invoked.

For a bound at every beta>0, (JB3.1) implies

\[
 K_-\le e^{15\beta}F_0(\beta)^4,
 \qquad K_+\ge e^{-15\beta}F_0(9\beta)^4.
\]

The preserved Bessel inequality A(t)=I2(t)/I1(t)>=1-3/(2t), integrated
between beta and 9beta, gives

\[
 \boxed{K_-/K_+\le9^6e^{-2\beta}.}                     \tag{JB3.5}
\]

The bound is loose at small beta and remains valid there. U(1) has the
same classical barrier; the one-color Laplace determinant gives
K_-/K_+~3e^(-2beta). The SU(2) prefactor27 is its three-color counterpart.
Thus the local barrier is not a diagnostic of non-Abelian confinement.

**Returned obstruction.** Integrating all twelve continuous coordinates
of this elementary loop does not by itself randomize its center. The next
question is whether this behavior survives typical actual exteriors and
finite source weights.

## JB4 — Actual near-locking survives finite source matrices, with an explicit probability price

**Trigger.** An engineered flat exterior is insufficient, and a Markov
bound of order1/beta can be destroyed by polynomial source normalization.
Biskup's Theorem5.2 and its proof were read; the needed original-Wilson
reflection hypotheses are supplied only by the narrower ETD30B R2 theorem.
Its derivation, including pooled closed-cochain restrictions, was read.
No older ETD11 tail is imported or newly audited.

### Deterministic comparison from the actual 21 corrected energies

For a full actual sample (R,u,s), put

\[
 D=\delta_0+\sum_{i=1}^4D_i,
 \quad\delta_0=1-s\operatorname{Re}(u_1u_2u_3u_4),
 \quad D_i=\sum_{j=1}^5(1-u_i\cdot w_{ij}).            \tag{JB4.1}
\]

These are exactly the21 distinct corrected plaquette deficits. Regard the
sampled private links as a temporary reference and change integration
coordinates by their deterministic Haar translations/conjugations. The
flat reference fields are 5beta times these private links. Their total
field error is at most beta sqrt(40 sum_i D_i). The central loop shift
from its class-aligned identity costs at most beta sqrt(2delta_0).
Cauchy–Schwarz therefore gives a uniform comparison of both complete
conditional exponents:

\[
 |S_t^{actual}-S_{ts}^{flat}|\le\beta\sqrt{42D},
 \qquad t=\pm1.                                      \tag{JB4.2}
\]

The coordinate change is the same for t=+ and t=-. Applying the bound to
both positive integrals and using JB3.5 yields

\[
 \frac{K_{-s}(R)}{K_s(R)}
 \le9^6\exp[-2\beta+2\beta\sqrt{42D}].                \tag{JB4.3}
\]

In particular, with

\[
 D_*:=1/168,\quad r_\beta:=9^6e^{-\beta},
\]

D<=D_* implies K_-s/K_s<=r_beta and

\[
 s\xi(R)\ge\frac{1-r_\beta}{1+r_\beta}\ge1-2r_\beta.
                                                               \tag{JB4.4}
\]

The reference u was used only to prove the existence of a valid comparison
for this R. No new conditional law or independent sampling of u is assumed.

### Actual probability

If the original source-free law obeys E delta_p<=C_E/beta, then

\[
 P(D>D_*)\le3528C_E/\beta.                             \tag{JB4.5}
\]

Under the **additional** ETD30B R2 assumptions—dyadic periods at least four,
uniform prior on a coordinate subgroup of twists, source-free original
measure—let M_(beta,V) be its actual one-face moment constant:

\[
 E\exp(\beta\delta_p/32)\le M_{\beta,V}.
\]

Generalized Holder over these21 faces (not independence) gives
E exp(beta D/672)<=M. Thus

\[
 \boxed{P(D>D_*)\le M_{\beta,V}
                     \exp[-\beta/112896].}            \tag{JB4.6}
\]

M is uniformly bounded along the R2 refinement regimes; at fixed volume
its stated beta dependence must be retained. This is a local theorem with
very conservative constants, not a fitted physical prediction.

### All interference in a finite internal source frame

Let phi_a(R,u) be any finite family with degrees at most L_i in each of
these four private quaternions. The coefficient functions of R must be
identical in both target labels. Let

\[
 \mathcal M_s(R)=\int e^{S_s(u;R)}\phi\phi^*\,du,
 \qquad H(R)=\int\phi\phi^*\,du.
\]

The original-conditionals argument of APO20 SP3 applies to this joint
four-link law: every one-link conditional still has at most six staples.
Set

\[
 a_{int}=\prod_i c_{L_i}(1+6\beta)^{-2L_i},\quad
 D_{int}=\prod_i d_{L_i},\quad R_{int}=D_{int}/a_{int}.
\]

Then, in Loewner order and including every off-diagonal source term,

\[
 a_{int}K_sH\preceq\mathcal M_s\preceq D_{int}K_sH.
\]

On any exterior admitting D<=D_* in the sampled class s,

\[
 \boxed{\mathcal M_{-s}\preceq
       r_\beta R_{int}\mathcal M_s.}                  \tag{JB4.7}
\]

For \(\mathcal A=\mathcal M_+-\mathcal M_-\) and
\(\mathcal B=\mathcal M_++\mathcal M_-\), this implies

\[
 s\mathcal A\succeq
 \frac{1-r_\beta R_{int}}{1+r_\beta R_{int}}
 \mathcal B.                                         \tag{JB4.8}
\]

The statement is on the common support of H; common zero fibers contribute
zero and no ratio is assigned to them. This proves near-locking of the
entire finite internal message matrix, not merely of the scalar kernel.
It preserves sources that depend on the integrated links; source-free
response positivity is never assumed for those sources.

To price occurrence under a globally inserted source F, assume F is the
same gauge-invariant finite polynomial in the complete unpinned Wilson
law, with the graph-chord price R_C from APO20 SP5. Then

\[
 P_{\mu_F}(D>D_*)\le
 \min\{1,R_C M_{\beta,V}e^{-\beta/112896}\}.            \tag{JB4.9}
\]

The event implication JB4.7 is pointwise in R, so this is also an occurrence
bound for local source-matrix locking under the same actual source law.
For fixed source graph chord degrees, polynomial R_C cannot cancel the
exponential in beta. Growing source spaces need their entire R_C budget;
arbitrary pins/caps and affine/nonuniform twist priors are not covered by
the exponential claim. Equation JB4.5 remains available in its broader
mean-energy scope.

**Global caution.** Neither JB4.8 nor JB4.9 removes C_s(R) in J.0. They
show that the small local loop message remains informative; they do not
prove a large global class bias, a physical-source violation, or a mass-gap
obstruction. JB5 tests whether these local blocks can even enter the
independent multiband orbit construction.

## JB5 — Packing all target plaquette boundaries destroys the independent-block orbit

**Trigger.** To combine local K_s through ETD27 one needs a genuinely
factorized family and center flips preserving all other original faces.
The twisted-boundary construction in de Forcrand–von Smekal (pp.1–2,
Eq.3) and the conditional factorization discipline of Luescher–Weisz
motivate checking actual incidence and the retained closed-surface pairing.
The topological pairing itself was already used by ETD28B; our new return
is its precise geometric application to the21-face candidate family.

Take the canonical target23 stack, one face at (x0,x1,N2-1,N3-1) for every
(x0,x1). Let M=N0N1 and privatize the four oriented boundary links for each
selected transverse site y. Assume N0,N1 are even and at least four.

1. Two neighboring sites y,y+e0 or y,y+e1 have **four distinct original
   mixed plaquettes** meeting both four-link blocks—one for each matching
   boundary edge. Nonneighbors have none. Thus the interaction graph of
   the block family is exactly the transverse nearest-neighbor torus.
2. A family with no original face meeting two blocks is an independent set
   in that graph. Pair neighboring sites along direction0 into M/2
   disjoint pairs: at most one can be selected from each pair. Therefore
   n<=M/2. The checkerboard attains this bound. Its21n affected faces are
   indeed distinct.
3. For every unselected transverse y, the entire coordinate23 torus at y
   is retained: every erased edge belongs to a selected y. Let S_y be its
   mod-two face cycle and t the target two-cocycle. Then
   <t,S_y>=1 and partial S_y=0.
4. A center link flip a that would change m while preserving each retained
   corrected face would require da=t on that retained complex. Pairing
   with S_y gives 0=<a,partial S_y>=<t,S_y>=1, a contradiction.

Hence the independent elementary-loop family cannot provide ETD27's
facewise-invariant target-class flip while this complete retained torus
survives. This is a statement about the center-cochain/facewise orbit
mechanism, not every possible nonlinear transport of the full measure.

If instead every target face's four boundary links is integrated, all M
blocks form **one connected interacting region**. There are M original
quartic central faces, 8M mixed faces with two private links, and4M faces
with one private link: **13M distinct original affected faces**. Replacing
that joint integral by the product of M elementary kernels deletes the
8M mixed interactions. They cannot be absorbed into frozen external fields.

This gives a concrete choice for the next attack: jointly integrate and
control the connected target sheet (or a legal separator decomposition
with exact messages), or find another geometric erasure that removes the
retained target cycle while paying all mixed faces. Sparse elementary
plaquette integration by itself does not meet that admission requirement.

## Evidence and final scope

`checks.py` checks original four-dimensional incidence, all64 twist labels
at a target block, continuous original-action decomposition, explicit
periodic zero-external-Gram realizations and gauge transforms, positive
continuous convolution integrals versus high-precision all-spin sums,
the complete flat determinants, deterministic near-locking comparisons,
and exact mod-two packing/retained-surface obstructions. Its numerical
quadrature/asymptotic checks are diagnostics, not interval enclosures.
No actual Wilson Gibbs ensemble, external independent model, Lean kernel,
or continuum spectral certificate was run.

The five returns supply an exact cyclic primitive and rule out several
unpaid promotions of it. They neither establish center-relative physical
contraction nor resolve the physical Gauss/electric/neutral spectral or
continuum requirements.
