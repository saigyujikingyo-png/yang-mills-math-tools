# ETD41-IR — coherent dressing, vacuum alignment, and the infrared preparation scale

Date: 2026-12-09. Initial baseline
`e1a424c19cc205fcf4473c560eec08178b52f046`; later ETD40-PKR main/open-input
intake is recorded below. All analytic results are **PROVED-DRAFT**. The exact
finite algebra checks and floating diagnostics have separate scopes.

## Contract and main result

The question is whether restoring nonzero boundary charges and magnetic
coherence really repairs a proposed vacuum. We test an especially generous
repair: apply the **actual full Wilson transfer** repeatedly to the actual
magnetic seed. No crossing interaction or representation is discarded.

On an L by L planar square complex with free boundary, all original SU(2)
edges and filled square faces, exact Gauss projection, untwisted action, let

\[
 V=\sum_p(1-\operatorname{Re}U_p),\quad M_\beta=e^{-\beta V/2},\quad
 A_\beta=M_\beta P_GK_\beta M_\beta,\quad
 v_{\beta,N}=\frac{A_\beta^N M_\beta}{\|A_\beta^N M_\beta\|}.
\tag{IR.0}
\]

Here K is the product of the original normalized Wilson link convolutions,
not a heat-kernel replacement. This finite connected magnetic graph is an
actual continuous Wilson model. It is **not** the three-dimensional periodic
spatial slice of the target four-dimensional theory. Its graph has no
noncontractible electric winding sectors; its full Gauss physical space is
nevertheless infinite-dimensional and is retained completely.

For each fixed L and N first take beta to infinity. We reuse, with zero new
event credit, the complete fixed-graph Hilbert–Schmidt limit SK1 and the
planar covariance and physical spectrum SK2. After that first limit, write
T_L for the Gaussian transfer on the full simultaneous-SO(3)-invariant
space, lambda_0 for its actual Perron root, Omega_L for its unit Perron
vector, and v_N for the limit of (IR.0). The new quantities are

\[
 O_{L,N}=|\langle\Omega_L,v_N\rangle|^2,\qquad
 R_{L,N}=\frac{\langle v_N,T_Lv_N\rangle}{\lambda_0},\qquad
 Q_{L,N}=\frac{\|P_{v_N^\perp}T_LP_{v_N^\perp}\|}
 {\lambda_0R_{L,N}}.
\]

The principal obstruction is stronger than an inadequate denominator:

\[
 \boxed{N=\lfloor L^\alpha\rfloor,\quad 2/3<\alpha<1:
 \quad R_{L,N}\longrightarrow1,\quad O_{L,N}\longrightarrow0,
 \quad Q_{L,N}>1\ \text{eventually}.}
\tag{IR.1}
\]

Thus even an actual, fully magnetically dressed trial with an asymptotically
perfect relative Rayleigh quotient can be the wrong vacuum-deflation
direction. We also give two explicit repairs, at the cold fixed-graph scope:
a slab of depth 2(L+1), and a coherent rational precision built from
O(log^2 L) global shifted resolvents. Both retain the known massless
1/L physical gap scale. They do not create a refinement-uniform Yang–Mills
mass or justify a Gaussian substitution on the actual isotropic path.

## IR1. Exact slab integration, including the scalar normalization

### 1. The inherited cold transfer, with the coordinate choice fixed

Let B be the oriented face-edge incidence matrix of the planar graph. Then

\[
 C=BB^{\mathsf T}=L_L\otimes I+I\otimes L_L,
 \quad L_L=\operatorname{tridiag}(-1,2,-1),
\]

and its complete eigenvalues are

\[
 \mu_{jk}=4\sin^2\frac{\pi j}{2(L+1)}+
 4\sin^2\frac{\pi k}{2(L+1)},\quad 1\le j,k\le L.
\tag{IR1.1}
\]

In face-curvature coordinates, one color of the Gaussian transfer is

\[
 T_C(x,y)=e^{-|x|^2/4}\,g_C(y-x)\,e^{-|y|^2/4}.
\]

All three adjoint colors are present and the residual **single** common
SO(3) projection is imposed. In an eigenmode of C set

\[
 \omega(\mu)=2\operatorname{arsinh}(\sqrt\mu/2),\quad
 r(\mu)=e^{-\omega(\mu)},\quad
 w(\mu)=\tfrac12\sqrt{1+4/\mu}=\frac{1+r}{2(1-r)}.
\tag{IR1.2}
\]

The scalar Perron wavefunction is proportional to exp(-w x^2/2), with
eigenvalue sqrt(r). The complete physical first ratio is the inherited
q_L=r(mu_11)^2: linear Hermite excitations are SO(3) vectors, while the
radial quadratic excitation of the slowest color triplet is physical.
This complete-spectrum fact is used in IR3, not re-proved or re-counted.

**A/G distinction.** This section concerns A=MKM. Its face-coordinate
precision w is not the kinetic-Gram G=K^(1/2)M^2K^(1/2) precision. The
operators are exactly polar-unitarily equivalent on the finite graph, so
spectral and deflation statements may be transported together with their
trial vectors. Local curvature/charge multipliers and a fixed trial
function cannot simply be identified across that unitary.

### 2. Actual slab Schur recursion

The normalized magnetic seed tends to the Gaussian of precision a_0=1/2
in each face mode. Integrating one whole time layer gives

\[
 a_{n+1}=\frac12+
 \frac{a_n+1/2}{1+\mu(a_n+1/2)}.
\tag{IR1.3}
\]

This is the Schur complement of the full two-endpoint quadratic action.
It is not an independent-face update in the spatial basis: the matrix
recursion contains the actual C, with all shared-edge off-diagonal entries.
The Gaussian integral also supplies the determinant normalization.

Put z_n=(a_n-w)/(a_n+w). Substitution using
mu=(1-r)^2/r proves

\[
 z_{n+1}=r^2z_n,\qquad z_0=-r,\qquad
 a_N=w\frac{1-r^{2N+1}}{1+r^{2N+1}}.
\tag{IR1.4}
\]

All these Gaussian states are simultaneous-rotation invariant. Projecting
to the exact physical space therefore does not alter their scalar products.
The normalized overlap of two one-dimensional Gaussians is

\[
 |\langle v_a,v_w\rangle|^2=\frac{2\sqrt{aw}}{a+w}
 =\sqrt{1-z^2}.
\]

A second two-variable Gaussian integral gives
\(\langle v_a,T_\mu v_a\rangle/\sqrt r
=\sqrt{(1-z^2)/(1-r^2z^2)}\).
Multiplying all three colors and all spatial modes yields

\[
 \boxed{O_{L,N}=\prod_{j,k}
 (1-r_{jk}^{4N+2})^{3/2},\qquad
 R_{L,N}=\prod_{j,k}
 \left(\frac{1-r_{jk}^{4N+2}}{1-r_{jk}^{4N+4}}\right)^{3/2}.}
\tag{IR1.5}
\]

The powers 3/2 are color multiplicity plus Gaussian normalization, not a
count of independent physical source sectors. All source interference and
the true Perron normalization are retained in the definition of Q.

For every fixed N the logarithms of both products divided by L^2 tend to
strictly negative integrals over (0,pi)^2. Near zero the overlap integrand
has only an integrable logarithmic singularity; the Rayleigh integrand
extends continuously, with ratio (4N+2)/(4N+4)<1. Consequently both O and R
decay exponentially in the number of faces for fixed depth. Arbitrarily
many local thermal labels alone do not remove this extensive price.

### 3. Actual finite-beta provenance of the trial

For fixed L, the same global magnetic localization used in SK1 implies
that the exactly rescaled unit seed M_beta/||M_beta|| converges in L2 to
the Gaussian seed. The Haar Jacobian is included in that unitary scaling.
SK1 operator-norm convergence then gives convergence of A_beta^N times the
seed for each fixed integer N. Their nonzero norms converge, so normalized
vectors converge. The simple isolated Perron projection converges as well.
Thus (IR1.5) is the actual beta-to-infinity limit of the continuous Wilson
Rayleigh fraction, vacuum overlap and compression norm for each fixed L,N.
It is not merely a fitted harmonic diagnostic.

No rate uniform in L,N has been supplied. In particular nothing here
permits beta proportional to log L to be inserted into this limit.

## IR2. The preparation scales for energy and vacuum overlap are different

Define t=4N+2 and

\[
 F_L(t)=\sum_{j,k}-\log(1-e^{-t\omega_{jk}}).
\]

Then -log O=(3/2)F_L(t) and
-log R=(3/2)(F_L(t)-F_L(t+2)). If t tends to infinity while t/(L+1)
tends to zero, the following two limits hold:

\[
 \frac{t^2}{(L+1)^2}F_L(t)\longrightarrow\frac{\zeta(3)}{2\pi},
 \qquad
 \frac{t^3}{(L+1)^2}\sum_{j,k}
 \frac{\omega_{jk}}{e^{t\omega_{jk}}-1}
 \longrightarrow\frac{\zeta(3)}{\pi}.
\tag{IR2.1}
\]

### Proof of the limits and constants

Set p=(pi j/(L+1),pi k/(L+1)). Uniformly on a compact set of u=t p,
t omega(u/t) tends to |u|. On the entire Brillouin quadrant one has
c|p| <= omega(p) <= |p| with an absolute c>0; this follows from
sin(p_i/2)>=p_i/pi and monotonicity of arsinh(s)/s on [0,sqrt(2)].
The scaled lattice spacing is pi t/(L+1), which tends to zero.

For the first sum the dominating radial function is
g(c|u|)=-log(1-exp(-c|u|)). It is integrable over the quadrant. Upper-right
rectangle sums of this decreasing function are bounded by its integral;
the region |u|<eta contributes O(eta^2|log eta|), and the far tail decays
exponentially, uniformly in the mesh. Ordinary Riemann convergence on the
remaining compact annulus proves the first limit. The polar integral is

\[
 \frac1{\pi^2}\frac\pi2\int_0^\infty
 u[-\log(1-e^{-u})]\,du=\frac{\zeta(3)}{2\pi}.
\]

Here expansion into positive exponentials and Tonelli give the integral
sum sum_{n>=1}n^(-3). For the second sum use the decreasing integrable
function u/(e^u-1), which is bounded at zero. Its radial integral is
\(\int_0^\infty u^2/(e^u-1)du=2\zeta(3)\).
Finally

\[
 F_L(t)-F_L(t+2)=\int_t^{t+2}\sum_{j,k}
 \frac{\omega_{jk}}{e^{s\omega_{jk}}-1}\,ds.
\]

Monotonicity bounds the integrand between the values at t and t+2;
both have the same limit in (IR2.1). This proves the derivative difference
without differentiating an uncontrolled asymptotic remainder.

Consequently, for 1<<N<<L, with C_*=3 zeta(3)/(64 pi),

\[
 \boxed{-\log O_{L,N}\sim C_*\frac{L^2}{N^2},\qquad
 -\log R_{L,N}\sim C_*\frac{L^2}{N^3}.}
\tag{IR2.2}
\]

At depth N comparable to L^(2/3), R already has a fixed positive limiting
reserve. At any power depth N=L^alpha with 2/3<alpha<1 it tends to one.
But O is exponentially small in L^(2-2alpha).

### Proof that the actual deflation still fails

For any positive operator T with normalized top vector Omega and any unit
v, positivity gives T >= lambda_0 |Omega><Omega|. Compress this inequality
to v-perp. Since ||P_(v-perp)Omega||^2=1-O,

\[
 Q_{L,N}\ge\frac{1-O_{L,N}}{R_{L,N}}.
\tag{IR2.3}
\]

For N=L^alpha in the specified range,
1-R is asymptotic to C_* L^(2-3alpha), whereas
O=exp[-(C_*+o(1))L^(2-2alpha)]. Thus O<1-R eventually, and the lower
bound (IR2.3) is strictly greater than one. This proves (IR.1).

This conclusion is not inferred merely from small overlap; the Rayleigh
deficit and overlap were compared at their actual different scales.
The criterion fails even though the seed was propagated with every true
magnetic and kinetic factor. For each L it also holds at sufficiently large
finite beta by IR1's convergence, with an L-dependent threshold. Selecting
such thresholds gives actual continuous Wilson diagonal sequences, but
not the prescribed physical beta~log L sequence.

## IR3. An explicit complete-physical repair and a massive control

Let g_L=1-q_L be the complete physical cold gap. The spectral theorem gives

\[
 \frac{\|P_{v^\perp}T_LP_{v^\perp}\|}{\lambda_0}
 \le 1-g_L|\langle\Omega_L,v\rangle|^2.
\tag{IR3.1}
\]

This uses the whole physical complement, not a finite family of observables.
The inherited sine eigenvalues imply, writing ell=L+1 and h=sqrt(j^2+k^2),

\[
 \frac h\ell\le\omega_{jk}\le\frac{\pi h}\ell,
 \qquad g_L\ge\frac7{6\ell}.
\tag{IR3.2}
\]

For the first inequality one may use
omega>=sqrt(mu)/sqrt(3)>=2h/(sqrt(3)ell)>=h/ell.
For the gap use 1-exp(-x)>=x/(1+x), omega_11>=sqrt(2)/ell, and ell>=2;
the resulting coefficient 4-2sqrt(2) exceeds 7/6.

Choose N=2ell. Put a=exp(-4sqrt(2))<1/250. Since t>=8ell,
exp(-t omega_jk)<=a^(j+k). Therefore

\[
 -\log O\le\frac32\frac{a^2}{(1-a)^2(1-a^2)}<\frac1{40000},
\]

and, using the integral for F(t)-F(t+2) and h<=j+k,

\[
 -\log R\le\frac{6\pi a^2}{\ell(1-a)^3(1-a^2)}<\frac1{3000\ell}.
\tag{IR3.3}
\]

Thus O>=39999/40000 and delta=1-R<=1/(3000ell). The rational inequality
\((7/6)(39999/40000)-1/3000>1\) and (IR3.1) imply

\[
 \boxed{Q_{L,2(L+1)}\le1-\frac1{L+1}.}
\tag{IR3.4}
\]

For every fixed L, norm convergence of operator, trial and Perron root
then gives the actual finite-beta certificate
Q_(beta,L,2(L+1)) <=1-1/[2(L+1)] for all beta>=beta_0(L), for some finite
uncomputed beta_0(L). This is a construction in the actual continuous
magnetic model, with every omitted representation still in the norm.
It pays a preparation depth of the order of the spatial diameter and
recovers a gap of order its inverse. There is no uniform beta_0 claim.

### Massive Gaussian control

For the comparison family replace C by C+m^2 I with fixed m>0. This is
an explicitly different Gaussian theory, not a Wilson comparison estimate.
Now omega>=omega_m=2 arsinh(m/2)>0 and q<=exp(-2omega_m)<1 uniformly in L.
The exact products give

\[
 -\log O\le\frac{3L^2e^{-(4N+2)\omega_m}}
 {2(1-e^{-(4N+2)\omega_m})},\qquad R\ge O.
\]

Choosing N=O_m(log L+log(1/delta)) gives O,R>=1-delta. Taking
delta=(1-exp(-2omega_m))/4 in (IR3.1) yields a fixed complete deflation
reserve. The lattice mass m has been fixed here; if m=a m_phys its inverse
must be restored in the depth bound. A scalar U(1)/Maxwell cold family has
the same two preparation exponents in (IR2.2), with color coefficient 1/2
instead of 3/2 and first ratio r rather than r^2. These facts distinguish
massive versus massless scales, not non-Abelian confinement.

## IR4. A finite-range polynomial dressing cannot silently repair the vacuum

Consider orthonormal transverse edge coordinates q, related to the face
coordinates by x=C^(1/2)q. Equivalently the isometry into the original
edge cycle space is B^T C^(-1/2). The exact cold Perron precision in q is

\[
 S(C)=\frac12\sqrt{C(C+4I)}.
\tag{IR4.1}
\]

It behaves as sqrt(C) at low momentum. This is a fractional, spatially
nonlocal precision. The square root cannot be replaced by a polynomial
of fixed degree merely because all Fourier momenta are finite at any one L.

We make the ansatz class precise. Let p_L be a real polynomial of degree
at most R_L, with p_L(0)=0, positive on spec(C), and
sup_(0<=u<=8)|p_L(u)|<=C_UV independently of L. The zero at zero means that
p_L(B^TB) annihilates linearized gauge gradients; its matrix range on
original edges is at most R_L times the curl-curl interaction range.
The normalized trial is exp[-q^T(p_L(C) tensor I_3)q/2]. It is a full
simultaneous-SO(3) physical state. The ultraviolet cap and the polynomial
form are hypotheses, not consequences of an arbitrary tensor ansatz.

Markov's derivative inequality scaled from [-1,1] to [0,8] gives
sup|p_L'|<=C_UV R_L^2/4. At the slowest mode,

\[
 t_L:=\frac{p_L(\mu_{11})}{S(\mu_{11})}
 \le\frac{C_{\rm UV}\pi}{2\sqrt2}\frac{R_L^2}{L+1},
\tag{IR4.2}
\]

because S(mu)>=sqrt(mu) and sqrt(mu_11)<=sqrt(2)pi/(L+1).
The three slowest-color Gaussian overlaps alone bound the whole overlap:

\[
 O_L\le\left(\frac{2\sqrt{t_L}}{1+t_L}\right)^3\le8t_L^{3/2}.
\tag{IR4.3}
\]

In particular R_L=o(sqrt(L)) implies O_L->0. To retain O_L>=sigma>0,
the displayed bound requires

\[
 R_L^2\ge\frac{2\sqrt2}{C_{\rm UV}\pi}
 (\sigma/8)^{2/3}(L+1).
\tag{IR4.4}
\]

For degree bounded by a fixed R, even the Rayleigh fraction decays
exponentially in L^2, uniformly over the stated ultraviolet-bounded
polynomials. Here is the compactness argument, which avoids equating
overlap and Rayleigh. Coefficients of bounded-degree polynomials bounded
on [0,8] form a compact set. A hypothetical sequence avoiding extensive
loss has a uniformly convergent subsequence p_L->p, with p>=0. Since the
nonpolynomial S is not p, on some closed interval inside (0,8) their
precision ratios stay apart (if p vanishes there, the loss is larger).
The one-mode Rayleigh factor
\(\sqrt{(1-z^2)/(1-r^2z^2)}\), z=(p-S)/(p+S), is then uniformly below
one. The limiting planar spectral density assigns positive measure to
that interval, so a positive fraction of the L^2 modes incur this loss.
A finite compact covering makes the exponential constant uniform for
fixed R,C_UV. This contradicts the hypothetical sequence.

This is a no-go for the specified bounded-range quadratic precision
family, not for general local circuits, charge tensors or rational kernels.
It has exactly the same massless Gaussian origin as the Maxwell control.

## IR5. Positive global resolvents construct a coherent trial with paid errors

The preceding obstruction suggests retaining all spatial scales explicitly.
We now construct a positive rational precision without diagonalizing C.
The mechanism is the logarithmic-resolvent/sinc quadrature of
Bonito–Pasciak; the constants and *relative* whole-state budget below are
proved directly for the needed square root.

### 1. Relative square-root approximation

For 0<a<=x<=b and 0<epsilon<=1/2 define

\[
 h=\frac{\pi^2}{\log(32/\epsilon)},\qquad
 B_0=\log\frac{32(1+h)}\epsilon,
\]

\[
 n_- =\left\lfloor\frac{\tfrac12\log a-B_0}{h}\right\rfloor,
 \quad n_+=\left\lceil\frac{\tfrac12\log b+B_0}{h}\right\rceil,
\]

\[
 R_\epsilon(x)=\frac{2h x}{\pi}
 \sum_{n=n_-}^{n_+}\frac{e^{hn}}{x+e^{2hn}}.
\tag{IR5.1}
\]

Every coefficient and denominator is positive, and

\[
 \boxed{|R_\epsilon(x)/\sqrt x-1|\le\epsilon
 \quad(a\le x\le b).}
\tag{IR5.2}
\]

Proof. Start from sqrt(x)=(2x/pi) integral e^y/(x+e^(2y))dy. After
c=(log x)/2, the relative integrand is sech(y-c)/pi. The Fourier transform
of sech is pi/cosh(pi xi/2). This follows by shifting a rectangular
contour by i pi, accounting for its sole pole at i pi/2, and then taking
the horizontal length to infinity. Poisson summation applies since sech
and its derivatives decay exponentially. The relative infinite trapezoid
error is at most

\[
 2\sum_{j\ge1}\frac1{\cosh(\pi^2j/h)}
 \le\frac{4e^{-\pi^2/h}}{1-e^{-\pi^2/h}}
 =\frac{4\epsilon/32}{1-\epsilon/32}.
\]

Both removed tails together are at most
\(4h e^{-B_0}/[\pi(1-e^{-h})]\le4(1+h)e^{-B_0}/\pi
=\epsilon/(8\pi)\), because h/(1-e^(-h))<=1+h. The two bounds sum to
less than epsilon. This is a relative bound; no small-eigenvalue additive
error was divided by an unknown minimum afterward.

### 2. Original-edge coherent precision and full-state budget

Put D=C(C+4I), whose spectrum lies in
[a_L,b]=[32/(L+1)^2,96]. The lower bound follows from mu_11>=8/(L+1)^2.
Define

\[
 \widetilde S=\tfrac12R_\epsilon(D),\qquad
 \epsilon=\frac1{8L\sqrt{L+1}}.
\tag{IR5.3}
\]

This is a positive weighted sum of the positive operators
D(D+exp(2hn)I)^(-1); each term requires a global shifted solve for the
local positive operator D. In original edge language use the corresponding polynomial
Q(Q+4I), Q=B^TB, restricted to its cycle space; the formula vanishes on
gauge gradients. It is invariant under the common color rotation and
has no charge cutoff or independent boundary sampling.

For an explicit construction directly in the original face coordinates
x, the same trial has precision

\[
 \widetilde W=C^{-1/2}\widetilde S C^{-1/2}
 =\frac h\pi\sum_{n=n_-}^{n_+} e^{hn}
 (C+4I)(D+e^{2hn}I)^{-1}.
\tag{IR5.3a}
\]

Indeed D=C(C+4I) and every displayed factor commutes with C. This gives
the state as exp[-x^T(\widetilde W tensor I_3)x/2] using the same shifted
solves, without computing a dense C^(-1/2) or a spectral decomposition.
The square-root coordinate change is a device for its analysis, not a
hidden additional construction oracle. All spatial solves remain global.

For each of the b=L^2 spatial modes let t_i be the precision ratio and
z_i=(t_i-1)/(t_i+1). From (IR5.2), |z_i|<=epsilon. Normalized Gaussian
integration, with all 3b directions retained, gives

\[
 -\log\widetilde O\le2b\epsilon^2=\frac1{32(L+1)},
 \qquad 1-\widetilde R\le-\log\widetilde R
 \le2b\epsilon^2=\frac1{32(L+1)}.
\tag{IR5.4}
\]

For the second bound use
log[(1-r_i^2 z_i^2)/(1-z_i^2)] <= z_i^2/(1-z_i^2), and epsilon<=1/2.
For the first use -log(1-z_i^2)<=z_i^2/(1-z_i^2). Thus
O>=63/64 and, with the same full-physical bound (IR3.1),

\[
 \boxed{\widetilde Q_L\le1-\frac1{L+1}.}
\tag{IR5.5}
\]

Indeed (7/6)(63/64)-1/32>1. This is a complete cold physical certificate,
not just a Gaussian-sector Rayleigh estimate: the upper spectral bound
used all physical Hermite sectors.

The number of shifted solves obeys

\[
 n_+-n_-+1\le3+
 \frac{\tfrac12\log(b/a_L)+2B_0}{h}=O(\log^2 L).
\tag{IR5.6}
\]

Each shifted solve is **global** on the connected spatial graph. This
count is not a local-circuit depth, an independent-block decomposition,
a total runtime bound, or proof that the determinant normalization is
computationally free. The global resolvents explicitly carry the spatial
coherence that a fixed-range polynomial lacks.

### 3. Compact-group lift and the unpaid step

For each fixed L the trial can be lifted to an actual SU(2) physical
function: tree-gauge the graph, use its principal logarithmic chart,
apply the exact Haar-to-Lebesgue unitary rescaling to the normalized
Gaussian of precision (IR5.3), including the fixed invertible linear
change from tree-log coordinates to face coordinates and then q=C^(-1/2)x,
with its determinant, and cut off at a fixed radial chart radius
less than pi. The cutoff is simultaneous-conjugation invariant. The
discarded Gaussian tail tends to zero, and the inverse exact unitary
includes the Haar Jacobian. No measure is changed in A_beta. Hence the
same fixed-graph operator convergence gives (IR5.5) with half its margin
for sufficiently large, L-dependent beta.

The construction does not need the actual Perron vector to define its
trial, but its guarantee is a **fixed-graph cold guarantee**. The
non-Gaussian remainder along beta proportional to log(1/a), the three-
dimensional spatial geometry, all seven electric sectors, and a
refinement-uniform physical-time gap remain unpaid. The spatial square
root and its rational approximation are also available to massless
Maxwell theory. A non-Abelian infrared contribution must be proved in
addition; none is generated by this approximation algorithm.

## Evidence, incoming work, and remaining gate

`checks.py` verifies 316 exact rational relations/inequalities, 32 complete
finite Gaussian mode diagnostics, five mesoscopic diagnostics with
explicit discarded-mode bound formulas, 12 massive controls, 11,011
scalar relative sinc samples, eight complete Gaussian rational trials,
12 independent scalar quadratures, and 24 polynomial-precision controls.
The numerical sums and quadratures are not interval certificates. In
the five very large-L diagnostics only the stated relevant low modes
are evaluated; the rest have a displayed analytic upper bound, evaluated
in floating point. No 4D Gibbs or finite-beta growing-graph simulation
is represented by those numbers.

The full ETD40-PKR main report and OPEN-INPUTS were read after arrival
at proof `379d88ab` / live `877e75fc` as supplied by the root. PKR's
native positive residual, source-energy admission and fixed off-well
node no-go are preserved. Their exact subproofs and programs were not
audited by this stream. The present slab family, precision obstruction
and coherent rational construction are different; this intake adds no
new event.

The immediate new admission test is two-part: a proposed charge-dressed
trial must retain **vacuum direction**, not only a good Rayleigh
denominator, and its complete physical residual must have a paid
long-distance margin. The formulas above make those two tests concrete
on a nontrivial interacting Wilson control. The actual isotropic
four-dimensional nonperturbative contraction remains **OPEN**.
