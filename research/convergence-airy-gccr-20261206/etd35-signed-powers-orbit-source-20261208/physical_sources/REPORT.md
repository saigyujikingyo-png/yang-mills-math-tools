# ETD35-PS — Physical slice sources, complementary time, and the heat-diagonal price

Base: `afbccabc773be13c5164844eda5b67dc888bc015`. Date: 2026-12-08.
All new mathematical statements are **PROVED-DRAFT** with the scopes below.
The actual four-dimensional high-beta signed contraction and physical gap remain OPEN.

This chain starts from a source-admission obstruction, not an attempt to change
the prescribed physical Hilbert space. APO20 SA3's six-edge ribbon contains a
direction-2 edge. For the target t23, ETD33-GAUSS chooses direction 2 as time.
The ribbon is therefore not an initial spatial-slice observable. Conversely,
admitting *all two-endpoint* sources can ask for a stronger estimate than the
physical transfer gap. We make both distinctions quantitative.

## 0. Inherited inputs and evidence boundary

The following are inherited and count zero: APO20 SA5's exact center-current
expansion, ETD33-GAUSS's exact physical transfer with Perron normalization,
ETD33-HM's actual-marginal source completion, ETD31's Bessel order bound, and
ETD12's Fourier-positive temporal-prior guard. In particular, positivity of an
arbitrary temporal prior in the original label basis does not imply positivity
of every electric Fourier coefficient.

We read the complete APO20 signed_admission report, SP5, ETD33-GAUSS report,
ETD33-HM report and ETD33-FC report. We did not rerun their original checkers.
The new source retrieval and proof scopes are listed in SOURCES.md. The two-
dimensional Wilson calculation and finite positive transfer below are controls;
neither is described as the interacting four-dimensional Wilson law.

## PS1 — One physical time slice pays no source-area subtraction

### Statement

Let X be a finite rectangular periodic cubical four-torus, all periods at least
four. Use binary chains. Set time t=2, let Sigma be the full spatial slice x2=0,
and let tau=t23 be the canonical cocycle supported on (2,3) plaquettes with
x2=N2-1 and x3=N3-1. A source is independent of the target label m and depends
only on original spatial links in Sigma. The target prior is equal at every
fixed other label k. Other original labels and their prior are unchanged and
may be arbitrary. No source representation cutoff is imposed.

For every face set F with boundary supported in Sigma,

\[
 \langle\tau,F\rangle=1\quad\Longrightarrow\quad
 \boxed{\#\{p\in F:\operatorname{or}(p)=(2,3)\}\ge N_2N_3.}
 \tag{PS1.1}
\]

Consequently every nonzero term in the **exact signed center expansion** of an
initial-slice source product retains at least N2 N3 temporal-(2,3) faces. There
is no subtraction by the area, representation degree, or cycle rank of the
source. This applies to all finite matrix cross terms and, by direct integration,
to any integrable same-slice source product. It is an exact selection theorem at
every beta, not a high-beta magnitude estimate.

### Proof without an unproved filling bound

Project the cubical torus onto Sigma by erasing its time coordinate. On binary
cellular chains this sends every spatial edge/face to its copy in Sigma and
every cell containing a time direction to zero in the same degree. Call the
map p. On a temporal plaquette the two surviving spatial boundary edges have
the same image and cancel; on a spatial plaquette the boundary is preserved.
Thus p1 boundary=boundary p2. If boundary F is in Sigma, then

\[
 B=p_2F,\qquad\partial B=p_1\partial F=\partial F.
\]

Hence C=F triangle B is closed. B contains no (2,3) face, so C and F have
identical (2,3) faces and pair equally with tau. For each pair (a,b) of time
and direction-3 coordinates translate tau to the stack tau_(a,b). These N2 N3
cochains are cohomologous: a one-step translation is the coboundary of the
intervening link sheet. A closed C therefore pairs once with every tau_(a,b).
Their supports are disjoint and contain only (2,3) faces. C must meet every
stack, proving (PS1.1). This explicitly constructs the spatial filling from F;
no assumption about the area of a separately chosen source filling is needed.
The chain-map mechanism was checked against Hatcher, Proposition 2.9; the
specific cubical projection and target-face count are proved here [S1].

For the source statement, perform the finite center expansion only on links
outside Sigma, retaining the links in Sigma as actual SU2 variables. All terms
with a boundary outside Sigma vanish. The equal target-prior sum in a signed
entry forces <tau,F>=1. Thus (PS1.1) applies before multiplying or integrating
the source. A full center Fourier decomposition of the source gives the same
conclusion but is unnecessary and incurs no Fourier coefficient count. At a
fixed finite beta, the positive Wilson density is bounded above and below by
positive constants, so integrability in the actual same-slice marginal is
equivalent to the reference integrability needed for this finite sum.
The finite center-character transformation is the inherited mechanism of
APO20 SA5, with Alexandru--Haymaker Section 2 as the primary reference [S2].

### Electric sectors and the exact scope of positivity

Global spatial center transformations C_h preserve every original action and
every fixed twist class. Decompose any same-slice amplitude into their finite
electric characters. Products from distinct characters integrate to zero in
both the signed and unsigned matrices. This block decomposition is exact and
does not discard physical electric sectors.

If only the target temporal twist is summed, all other temporal twists are
zero, and static magnetic twists are fixed, the inherited transfer formula
also makes the signed same-slice matrix positive semidefinite: its quadratic
form is Tr[M_|F|² E_- A^N] divided by Tr[E_+ A^N], with the exact physical
positive transfer A and E_±=(I±C3)/2. Uniform pooling of a subgroup of the
other temporal twists gives the analogous positive projector. Arbitrary
remaining temporal priors need their Fourier-positive hypothesis. The
topological conclusion (PS1.1) needs no such positivity assumption.

APO20's six-edge detector is not refuted: its boundary is not contained in
Sigma. The physical target still requires dynamical cancellation of the
large temporal surface terms, which need not have positive weights at high beta.

## PS2 — Two observed slices reveal the complementary time arc

### Why PS1 cannot be transferred to a two-endpoint source by convention

Let source center currents A0 and Ad be supported on spatial slices 0 and d,
where 1<=d<=N2-1. Suppose boundary F=A0 triangle Ad. Each source current is
a spatial cycle. Their spatial homology classes must agree, because projection
onto a slice sends boundary F to a spatial boundary. Let e3 be their common
direction-3 winding parity. For target-independent sources and an insertion
s^j, j=0,1, the exact expansion requires <tau,F>=j.

Then the number of temporal-(2,3) faces obeys the sharper oriented statement

\[
 \boxed{\#F_{23}\ge N_3\{d(j\mathbin{\oplus}e_3)+(N_2-d)j\}.}
 \tag{PS2.1}
\]

In particular a signed entry j=1 needs N2 N3 faces in an even electric
direction-3 sector but only (N2-d)N3 faces in an odd sector. The latter is the
time arc containing the canonical wrap seam. This is the exact source/geometry
price; total time N2 alone does not specify it.

### Direct parity proof and sharpness

For each time layer t and direction-3 coordinate z, define

\[
 q_t(z)=\sum_{x_0,x_1}1_F(x_0,x_1,t,z;2,3)\pmod2.
\]

Sum the boundary equation over time-directed edges at fixed t,z and all x0,x1.
The (0,2) and (1,2) contributions cancel periodically, giving
q_t(z)=q_t(z-1). Thus q_t is independent of z. Summing the boundary equation
over direction-3 edges gives

\[
 q_t\oplus q_{t-1}=e_3 1_{t=0}\oplus e_3 1_{t=d}.
\]

The canonical pairing fixes q_(N2-1)=j. Therefore q_t=j xor e3 on 0<=t<d,
and q_t=j on d<=t<N2. Every q_t=1 forces at least one (2,3) face at every
z, proving (PS2.1). The proof keeps all other directions and faces; it is not
a dimensional truncation of the original model.

For e3=1 choose A0,Ad to be the same straight direction-3 winding cycle at
the two times. The direct cylindrical strip has d N3 faces and j=0; the
complementary strip has (N2-d)N3 faces and j=1. For e3=0 and j=1, a full
(2,3) coordinate torus attains N2 N3 with empty boundary. Arbitrary homologous
spatial source currents can be reached by adding spatial fillings, which do
not alter this temporal face count. Thus the oriented count is sharp.

### Moving the seam must move its source record

Let tau'=tau+d ell be another representative. The exact Haar transformation
U'_e=s^(ell_e) U_e sends the tau action to the tau' action, keeps all other
label priors and the common normalizer, and has unit Jacobian. A pure center-
character source f_a with current Aa transforms as

\[
 f_a(U')=s^{\epsilon_a}f_a(U),\qquad
 \epsilon_a=\langle\ell,A_a\rangle.
\]

Accordingly its unsigned/signed matrix entry transforms with insertion
j -> j xor epsilon_a xor epsilon_b. It is incorrect to keep the old raw
source and silently retain the old j. For a one-slice source, moving a temporal
seam through that slice restricts ell to a spatial center sheet; epsilon_a is
the corresponding electric parity. Within each nonzero electric block the
two signs cancel, and cross blocks vanish exactly. Thus the complete one-slice
matrix is representative compatible. For two separated slices, a seam move
between them can affect just one source and interchange the direct and
complementary arc. This explains, rather than removes, (PS2.1).
The source-transport check used the explicit twist-coset formulas in
Alexandru--Haymaker Appendix C and the temporal-twist/electric-sector
Fourier projection in de Forcrand--von Smekal [S2--S3].

The underlying cochain covariance is inherited center algebra; the new return
is the sharp physical two-slice temporal-face price and its exact source
admission consequence. No extra event is counted for the covariance formula.

## PS3 — An exact gauge-invariant Wilson control has a physical gap but endpoint sign locking

This section concerns **the full two-dimensional SU2 Wilson theory on a
spatial circle**, not an engineered four-dimensional frozen exterior. Its
center label is an actual temporal twist. The control therefore resolves the
logical source/geometry question without equating an auxiliary endpoint-lift
parity to the four-dimensional target m.

### Exact cylinder and true pair law

Let the spatial circle have L original links. Probability Haar is used. On the
physical Hilbert space of conjugation-invariant functions of its holonomy,
characters chi_n, n=0,1,..., are orthonormal; chi_n(-U)=(-1)^n chi_n(U).
The normalized one-plaquette weight has character coefficients

\[
 e^{\beta\operatorname{Re}U}/F_0(\beta)
 =\sum_{n\ge0}(n+1)c_n(\beta)\chi_n(U),\qquad
 c_n=I_{n+1}(\beta)/I_1(\beta).
\]

Successively integrating the original links of a cylinder multiplies the
Fourier coefficients. Averaging the remaining relative boundary gauge frame
uses Schur orthogonality
integral chi_n(x h y^-1 h^-1) dh=chi_n(x)chi_n(y)/(n+1).
Thus the exact one-time-step physical transfer P has eigenvalues
lambda_n=c_n^L and the w-step cylinder kernel is

\[
 K_w(x,y)=\sum_{n\ge0}\lambda_n^w\chi_n(x)\chi_n(y).
 \tag{PS3.1}
\]

All constants removed from P are common Perron factors F0(beta)^L. The
vacuum is chi_0=1 with Perron root one. The kernel is strictly positive:
it is the conjugation average of the positive Lw-fold convolution density
of the original Wilson factor. No multiplicity (n+1)^2 is inserted into the
physical spectrum. The character expansion and sewing mechanism are standard;
the signed two-arc source calculation below is the new return. We read the
class-function kernel, sewing, boundary-measure and center-projection proofs
in Grignani--Paniak--Semenoff--Sodano Section 3 [S4]. That paper's continuum
Casimir kernel is not being substituted for the finite-Wilson Bessel kernel.

Let N=w+v and observe both spatial holonomies x,y. Sum the actual temporal
center twist m with equal prior. With K_v^±(x,y)=[K_v(x,y)±K_v(x,-y)]/2,
the true joint law and its signed integral have densities

\[
 \mu(dx,dy)=Z_+^{-1}K_w(x,y)K_v^+(x,y)\,dxdy,
 \quad
 s\mu(dx,dy)=Z_+^{-1}K_w(x,y)K_v^-(x,y)\,dxdy,
 \quad Z_+=\sum_{n\ \mathrm{even}}\lambda_n^N.
 \tag{PS3.2}
\]

The notation s mu in (PS3.2) denotes the signed marginal after summing m,
not a positive density. Both actual endpoint marginals are
h_N(x)dx/Z_+, h_N=(E_+P^N)(x,x). All normalizers remain present.

### A fixed, nonrare physical source witnesses the failure

Take f=chi_1, the fundamental winding Wilson character. The character product
chi_1 chi_n=chi_(n-1)+chi_(n+1), with the negative-index term absent, gives
exactly

\[
 B_f:=E|f(x)|^2
 =\frac{1+2\sum_{n\ge2,\ n\ \mathrm{even}}\lambda_n^N}{Z_+}
 =2-Z_+^{-1}\in[1,2),
\tag{PS3.3}
\]
\[
 A_f:=E[s f(x)f(y)]
 =\frac{\lambda_1^v+
 \sum_{n\ge2,\ n\ \mathrm{even}}\lambda_n^w
 (\lambda_{n-1}^v+\lambda_{n+1}^v)}{Z_+}.
\tag{PS3.4}
\]

For the signed conditional endpoint operator S, Cauchy-Schwarz gives
||S||>=A_f/B_f. This witness has a bounded nonvanishing actual second moment;
the failure is not caused by dividing by a rare source mass.

Now take lattice spacing a=1/n, spatial length L=n, beta=n^2,
w=tau n with a fixed positive integer tau, and v=1. Both the spatial physical
length and total physical time approach fixed positive values. This is the
two-dimensional Wilson scaling used only for this control. For each fixed
representation r,

\[
 c_r(n^2)=1-\frac{r(r+2)}{2n^2}+O(n^{-4}),\qquad
 \lambda_r^w\longrightarrow e^{-\tau r(r+2)/2},\quad
 \lambda_r^v\longrightarrow1.
\]

The fixed-order asymptotic uses NIST DLMF 10.40.1 [S5]; it is not asserted to
be uniform in an unbounded representation index.
The inherited order inequality c_r<=c_1^r supplies a uniform geometric
dominating series for every displayed sum, because lambda_1^w converges to
exp(-3 tau/2)<1. Dominated convergence in (PS3.3)--(PS3.4) proves

\[
 \boxed{\|(I-\Pi_0)P^{w+v}\|
 =\lambda_1^{w+v}\longrightarrow e^{-3\tau/2}<1,
 \qquad \|S\|\longrightarrow1.}
 \tag{PS3.5}
\]

Thus a complete physical spectral contraction at fixed time does not imply a
uniform signed **two-endpoint posterior** contraction when the complementary
arc shrinks to zero physical time. A finite fundamental source already sees
the discrepancy. This is a control for the implication, not a four-dimensional
counterexample or a statement that the prescribed properly buffered gate fails.

The same phenomenon has an Abelian control. For 2D U1 replace c_r by I_|r|/I0,
characters by exp(i r theta), and use f=exp(i theta). Its variance is exactly
one. The signed numerator is the sum over even r of lambda_r^w lambda_(r+1)^v,
divided by sum over even r lambda_r^N. Under the same L,beta,w,v scaling it
converges to one while the centered physical transfer norm tends to exp(-tau/2).
Hence this source/conditioning effect is not evidence of non-Abelian confinement.

## PS4 — Actual Wilson transfer pays a heat-diagonal ratio

The preceding exact model suggests a missing quantitative input. The next
theorem applies directly to the original finite four-dimensional physical
Wilson transfer from ETD33-GAUSS, with every spatial plaquette and exact Perron
normalization retained. It does not assume rotor convolution or independent
coordinates.

### Contract

Fix static magnetic twists. Let A=P_G T be the physical positive transfer,
or its gauge-quotient representation, and normalize P=A/lambda0 by its actual
Perron root. It has continuous strictly positive symmetric kernels k_j for
integer j>=1 and commutes with the target spatial center involution C.
Let E_±=(I±C)/2. Only this temporal twist is pooled, with equal prior; other
temporal twists are zero. Uniform pooling of other commuting temporal twists
may instead be included as a positive kernel projector. An arbitrary temporal
prior is not silently identified with such a projector.

For w,v>=1, N=w+v, observe the complete physical slices x,y on the two arcs.
The actual normalized signed operator in reference L2 coordinates has kernel

\[
 S_{w,v}(x,y)=
 \frac{k_w(x,y)\,k_v^-(x,y)}{\sqrt{h_N(x)h_N(y)}},
 \quad k_v^-=(E_-P^v)(x,y),\quad
 h_N(x)=(E_+P^N)(x,x)>0.
 \tag{PS4.1}
\]

This is the unitary half-density form of its actual conditional operator,
not a separately normalized class kernel. The common trace Z_+=Tr(E_+P^N)
cancels exactly from the two endpoint normalizers.
For the optional uniform subgroup projection Q on other commuting temporal
twists, replace E_± in (PS4.1) and Z_+ by Q E_±. The first arc remains k_w;
the second has the actual averaged center kernel. The same q=||P E_-||
is a valid upper bound and the proof below applies with Q E_- throughout.

### Theorem

Write q=||P E_-||<=1. For every integer 1<=r<=v define the actual nonnegative
heat-diagonal ratio

\[
 H_r(x)=\frac{k_{w+r}(x,x)}{h_{w+v}(x)}.
\]

Then

\[
 \boxed{0\preceq S_{w,v}\preceq q^{v-r}M_{H_r},\qquad
 \|S_{w,v}\|\le\min\{1,q^{v-r}\|H_r\|_\infty\}.}
 \tag{PS4.2}
\]

The first statement is a quadratic-form inequality. Neither q<1 with useful
physical scaling nor a useful uniform H_r has been proved for 4D Wilson here.

### Proof

Spectral calculus and commutation give
0<=E_-P^v<=q^(v-r)P^r. Both sides have continuous kernels. Positive operator
order therefore gives positive definiteness of their kernel difference: test
the quadratic form on continuous approximate point masses, or use a Mercer
feature representation. The kernel k_w is positive definite. The product of
two positive definite kernels is positive definite by their tensor-product
features (Aronszajn's product theorem, Section 8, printed p.361 [S6]).
Pointwise Schur multiplication by k_w
and positive half-density conjugation preserve this order. In particular S is
positive semidefinite, and it is bounded above by q^(v-r) times the operator R
with nonnegative symmetric kernel

\[
 R(x,y)=k_w(x,y)k_r(x,y)/\sqrt{h_N(x)h_N(y)}.
\]

Put g(x)=f(x)/sqrt(h_N(x)). The elementary inequality
2|g(x)g(y)|<=|g(x)|^2+|g(y)|^2 and the semigroup identity yield

\[
 \langle f,Rf\rangle
 \le\int |g(x)|^2\!\int k_w(x,y)k_r(y,x)\,dy\,dx
 =\int |f(x)|^2 H_r(x)\,dx.
\]

This proves the form bound, including complex f by real-part domination.
The actual conditional construction gives ||S||<=1 independently. QED.

### What the price measures and what it does not pay

Let Omega be the actual positive unit Perron vector. In the vacuum Doob
probability pi=Omega² dx, k_j(x,x)/Omega(x)² is the intrinsic heat diagonal.
Because E_+P^N contains the vacuum, h_N>=Omega². Hence
H_r<=k_(w+r)(x,x)/Omega². When w+r=2l the latter supremum equals the squared
L2(pi)->L-infinity(pi) norm of the Doob P^l. This is the intrinsic
ultracontractivity type quantity whose ground-state normalization and
heat-kernel equivalences are proved by Davies--Simon in Section 3 [S7].
It can grow with cutoff/volume even at a fixed positive gap.

For an actual finite source frame Phi in L2(h_N dx/Z_+), the form inequality
uses the complete two-endpoint signed cross matrix
A_ab=E[s overline(phi_a(X)) phi_b(Y)], the actual same-endpoint Gram
B_ab=E[overline(phi_a(X)) phi_b(X)], and the **unsigned** weighted source Gram
(G_H)_ab=E[H_r(X) overline(phi_a(X)) phi_b(X)]. It gives the finite-frame bound
q^(v-r) lambda_max(B^-1/2 G_H B^-1/2), with inverses only on the support.
This is a direct adapter, counted zero; it does not estimate that Gram or the
physical q. This cross matrix differs from a same-configuration signed Gram.
It shows exactly what an allowed source restriction has to pay.

## PS5 — A fixed physical spectral gap does not remove the diagonal price

The following exact finite countercontrol has no hidden slow mode. Its purpose
is to test deleting H_r from (PS4.2), not to model Wilson dynamics.
The retrieval trigger was the possible missing localization cost: the proof
of Levin--Peres Theorem 12.4 explicitly retains stationary-density factors when
turning a spectral estimate into a relative pointwise estimate [S8]. The
actual closed-path signed-posterior counterexample below is derived here.

Take four states a+,a-,b+,b- with center C interchanging the signs in each
orbit. Let

\[
 \Omega=(\sqrt{(1-\epsilon)/2},\sqrt{(1-\epsilon)/2},
          \sqrt{\epsilon/2},\sqrt{\epsilon/2}),\quad
 P=qI+(1-q)\Omega\Omega^{\mathsf T},\quad0<q<1.
 \tag{PS5.1}
\]

P is strictly entrywise positive, symmetric, positive definite, has Perron
vector Omega and Perron root one, commutes with C, and every nonvacuum
eigenvalue is **exactly q**. Thus its full centered physical transfer contracts
by q^N. Both twisted trace masses are positive:
Tr P^N=1+3q^N and Tr C P^N=1-q^N.

Use the exact two-arc path law from (PS4.1) and the bounded center-odd source
f=(0,0,1,-1). It is an exact eigenvector of the signed conditional operator,
with eigenvalue

\[
 \boxed{\lambda_{\rm src}=
 \frac{q^N+\epsilon q^v(1-q^w)}
      {q^N+\epsilon(1-q^N)}.}
 \tag{PS5.2}
\]

Indeed P^j=q^j I+(1-q^j)Omega Omega^T and E_-P^j=q^j E_-.
The Hadamard product in (PS4.1) is block diagonal on the two center orbits.
Applying the b-orbit 2-by-2 block to (1,-1) gives (PS5.2). Its actual source
second moment and scalar signed mean are

\[
 E f^2=\frac{q^N+\epsilon(1-q^N)}{1+q^N},\qquad
 E s=\frac{2q^N}{1+q^N}.
 \tag{PS5.3}
\]

Let q=1/2, w=v=l, N=2l, and choose epsilon=o(q^N). Then both arcs tend to
infinity in units of the fixed physical spectral gap, q^N->0, and E s->0,
but lambda_src->1. This strengthens the short-arc control in PS3 in a different
direction: even long arcs do not give a source-uniform posterior contraction
without controlling rare boundary localization. There is still no slow physical
mode, unlike ETD33-FC's deliberately slow rare-mode examples.
This is a sequence of actual finite laws with epsilon depending on N. For a
single fixed epsilon>0 the eventual posterior can contract. The obstruction
is to a uniform bound across laws depending only on q and the arc lengths.

For exact rational certificates set t=2^-N,
a=(1-t²)/(1+t²), b=2t/(1+t²), epsilon=b², and
Omega=(a,a,b,b)/sqrt(2). Then every entry of Omega Omega^T and P is rational;
all displayed identities and positivity are checked without floating arithmetic.

At the rare orbit, the heat-diagonal factor is exactly

\[
 H_r(b)=\frac{2q^{w+r}+\epsilon(1-q^{w+r})}
 {q^N+\epsilon(1-q^N)}.
\]

For epsilon<<q^N it cancels q^(v-r) up to the factor two. The additional
quantity in PS4 is therefore not an artifact of ignoring the original
normalization. A fixed finite source count or small scalar bias also does not
pay it. An admitted physical family must control its actual weighted Gram,
prove a uniform intrinsic heat-diagonal input, or use a spectral route that
does not require this stronger posterior norm.

## Return to the main gate

The paid improvements are: a full one-slice topological selection rule with no
source-area penalty; a sharp two-slice complementary-arc cost; a gauge-invariant
continuous Wilson control separating physical contraction from endpoint sign
admission; and an exact actual-4D transfer comparison with a named unsigned
heat-diagonal price. The finite fast-spectrum countercontrol shows why that
price cannot be erased on abstract positivity grounds.

The next dynamical task must freeze the actual physical source/time contract.
For the one-slice electric trace route, estimate the actual charge-to-neutral
weights or pinned heat traces with the inherited sector/Perron matching. For
the two-endpoint signed-message route, retain a positive complementary physical
time and pay the actual H_r/source-Gram or another genuine occupation estimate.
The source geometry cannot be repaired by deleting center-odd physical states.
During assembly a concurrent ETD34 open-bridge packet appeared at commit
5f0f9b7cef0a39c33ccd5832fc53e4808fc27c54. Its complete report was read for
deduplication. Its middle-pin bridge Gram compares the physical spectra
directly and avoids the stronger two-endpoint posterior requirement considered
here. That route and PS4 are compatible. The heat-diagonal price is a price
for the stated posterior comparison, not a necessary price for every physical
spectral proof. No part of the concurrent bridge construction is re-counted.
No four-dimensional occupation theorem, source-uniform physical gap, Lean run,
interval proof, external independent review, or Wilson Gibbs simulation is
claimed by this packet.
