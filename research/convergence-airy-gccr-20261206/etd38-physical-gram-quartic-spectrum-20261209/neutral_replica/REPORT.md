# NR — physical two-replica cancellation and typical-volume locking

2026-12-09. Initial baseline fec2cdf76673dd65e90b7c738928c70026acb23c. Mid-round ETD36 low-energy-residual and ETD37 boundary-charge reports were read at the scopes in SOURCES.md. All analytical assertions here are **PROVED-DRAFT**. No external independent audit, Lean run, interval spectrum, full 4D Gibbs sampling or continuum mass gap is claimed.

This report contains the first two retained substantive returns. A third,
subsequently triggered return is in `NR3-D-COMPLETE-SOURCE-DEPTH.md`.
NR1's new content is unavoidable determinant frustration in the actual
original4D Gauss-integrated Wilson kernel. Its exterior-power admission is
inherited, also present in late ETD38 R1, and counts zero. NR2 is retained
narrowly for the connected filled Wilson cactus, its complete physical
spectral reserve and its regular transported-source Gram locking. The
Gaussian typical matching-lock mechanism overlaps late ETD38 R3/PST20
EX2; the Gaussian source refinements below are supplemental controls,
not independent new events. Exact tree bridge averaging and source/sector
adapters retain zero separate count, including explicit credit to incoming
ETD37 charge fusion. Full late-intake scope is in `DEDUPLICATION.md`.

## 1. Actual physical exchange, with all normalization fixed

Let A be the actual positive Gauss-projected finite-lattice Wilson transfer, with every original spatial face and fixed static background retained. Its positive Perron vector is Ω, normalized in Haar L2, and λ0 is its Perron root. Write

\[
P(U,V)=\frac{A(U,V)}{\lambda _0\Omega(U)\Omega(V)},\qquad
d\pi(U)=\Omega(U)^2dU.
\tag{NR.1}
\]

P is the actual selfadjoint positive Markov operator. Its nonzero spectrum is the physical transfer spectrum divided by λ0; the nonphysical Gauss complement is zero. A physical block A^N can be used in the same construction. Nothing below identifies an endpoint-exchange marker with the earlier periodic magnetic class m.

Take two independent stationary replicas at one endpoint. On unordered pairs y={U1,U2}, let η be the pushforward of π⊗π, and choose a measurable ordering of each pair. Coincident pairs have measure zero in this continuous law. For two ordered representatives x=(U1,U2), y=(V1,V2), put

\[
a=P(U_1,V_1)P(U_2,V_2),\quad
b=P(U_1,V_2)P(U_2,V_1),\quad
Q_\wedge=(a+b)/2,\quad S_\wedge=(a-b)/2.
\tag{NR.2}
\]

The positive measure Qwedge(x,y)dη(x)dη(y) has both marginals η. Its marker has conditional mean (a−b)/(a+b). Under the isometry from functions on unordered pairs to antisymmetric functions on ordered pairs, Swedge is exactly the restriction of P⊗P. Consequently

\[
\boxed{\|S_\wedge\|=\lambda _1(A)/\lambda _0(A).}
\tag{NR.3}
\]

Indeed an eigenbasis ψ0=1,ψ1,… gives antisymmetric products
(ψi⊗ψj−ψj⊗ψi)/sqrt2 with eigenvalues λi(P)λj(P), i<j. Since P is positive and λ0(P)=1 is simple, the largest is λ1(P). This covers all electric sectors and neutral excitations simultaneously; it does not require subtracting a vacuum rank-one kernel and pretending the remainder has a probability marginal. All signed-power and incoming signed-coarea results apply to this actual positive exchange law at their displayed hypotheses. The identification itself is an inherited exterior-power mechanism and has no separate event count.

For a separately neutral estimate, first average P over the center group in EACH one-body copy, then form the exchange quotient. This gives the second eigenvalue within the actual neutral sector. Imposing only a simultaneous center action on both copies is insufficient: two individually charged states can have neutral total charge. An exact U(1) Wilson-circle guard is given below.

## 2. NR1: unavoidable negative exchange triangles in the actual Wilson kernel

### 2.1 A local kernel metric

Consider the one-step kinetic Gauss kernel K=PG Kβ, normalized with the original pβ(U)=exp(β Re U)/F0(β), on a finite connected spatial lattice with two vertex-disjoint elementary plaquettes. It is real analytic and positive as a kernel and as an operator. It has feature expansion

\[
K(U,V)=\langle\Phi(U),\Phi(V)\rangle,
\quad \Phi=(\sqrt{k_\alpha}\,\phi_\alpha)_\alpha,
\tag{NR.4}
\]

where φα is a complete real physical spin-network basis and kα>0 is the actual product of original edge Bessel ratios. Differentiating the smooth kernel, define on physical tangent directions

\[
G_z(v,w)=\partial_{U,v}\partial_{V,w}\log K(U,V)|_{U=V=z}
=\frac{\langle D\Phi_v,D\Phi_w\rangle}{K(z,z)}
-\frac{\langle D\Phi_v,\Phi\rangle\langle\Phi,D\Phi_w\rangle}{K(z,z)^2}.
\tag{NR.5}
\]

This is a positive semidefinite Gram form. It is unchanged by multiplying the kernel by a positive function of U times a positive function of V. In particular the complete original magnetic halves and the actual Perron factors in (NR.1) cancel from G exactly. They are not dropped from the probability law.

Let φj(U)=Re Wpj(U), j=1,2, be the two disjoint original plaquette traces. They are gauge invariant, mutually Haar orthogonal, have Haar squared norm1/4, and are exact kinetic eigenfunctions with eigenvalue c1(β)^4, where c1=I2/I1. They belong to the RKHS of K with squared norm 1/[4 c1^4]. Set every link to I except one distinct edge in each plaquette, with value exp(iπσ3/2), so φ1(z)=φ2(z)=0. Vary those two edge angles; the two trace derivatives are independent, each of magnitude1.

For any linear combination v of those two coordinate derivatives, the RKHS Cauchy–Schwarz inequality, applied to linear combinations of φ1 and φ2 which vanish at z, gives

\[
G_z(v,v)\ge \frac{4c_1(\beta)^4}{K(z,z)}(v_1^2+v_2^2)>0.
\tag{NR.6}
\]

This calculation is on genuine physical directions. A raw gauge tangent annihilates every φj and cannot supply this lower bound. An explicit but volume-expensive upper bound is K(z,z)≤pβ(I)^(E−V+1): bound every chord factor by pβ(I) and integrate the spanning-tree factors leaf by leaf. No typical-configuration conclusion is inferred from that bound.

### 2.2 Three negative minors

Choose three unit vectors v1,v2,v3 in this two-plane with G-inner products −1/2 off the diagonal. Let xi+=(z+εvi), xi−=(z−εvi) in smooth local link coordinates; use each pair as an ordered representative of an unordered pair. For the actual Perron kernel, let

\[
\Delta_{ij}=P(x_i^+,x_j^+)P(x_i^-,x_j^-)
-P(x_i^+,x_j^-)P(x_i^-,x_j^+).
\]

Taylor expansion of the logarithmic cross ratio gives

\[
\Delta_{ij}=4\varepsilon^2 P(z,z)^2G_z(v_i,v_j)+o(\varepsilon^2)<0
\quad(i\ne j)
\tag{NR.7}
\]

for sufficiently small positive ε. The three pairs are distinct, and the strict inequalities persist on open neighborhoods of the six original configurations. Thus the true positive pair law assigns positive mass to a negative closed triangle. Reordering any pair multiplies incident minors by the same sign; the triangle product is invariant and remains negative.

**Therefore no choice of pair ordering, even a measurable one, can make the full physical exchange kernel entrywise nonnegative.** The almost-everywhere assertion follows because an everywhere-negative product on three positive-measure neighborhoods cannot be removed by pointwise sign conjugation. This forbids a direct nonnegative noncollision interpretation of this physical determinant kernel. It does not forbid signed cancellation estimates.

The same mechanism applies to a physical block A^N: a null derivative Gram would mean that a nonzero projected first-order distribution at z is annihilated by A^N. The kinetic operator is injective on gauge-invariant distributions because every Peter–Weyl multiplier is strictly positive; multiplication by a smooth positive magnetic factor is invertible there. For even N the positive quadratic form is a squared norm after N/2 steps; for odd N insert one kinetic square root in the middle. Thus nullity forces the projected distribution to be zero. The constant observable and the two displayed plaquette traces rule this out on the chosen two-plane. At one step (NR.6) additionally supplies an explicit metric bound; no useful uniform bound for growing N or volume is claimed.

### 2.3 Why the sign is not a non-Abelian confinement diagnostic

The mechanism only uses two independent physical coordinates and a strictly positive feature metric. For the massive Gaussian Ornstein–Uhlenbeck kernel with correlation q∈(0,1), G=q/(1−q²) times the Euclidean metric. Three directions at120 degrees therefore give exactly the same negative triangle, despite the completely known positive gap. U(1) lattices with two independent Wilson-loop coordinates satisfy the same rank argument.

An explicit continuous SU(2) one-loop control makes the sign visible without a tangent limit. For the conjugacy-averaged one-link Wilson kernel, with x=Re U and y=Re V,

\[
K_\beta(x,y)=\frac{e^{\beta xy}}{F_0(\beta)}
\frac{\sinh(\beta\sqrt{1-x^2}\sqrt{1-y^2})}
{\beta\sqrt{1-x^2}\sqrt{1-y^2}}.
\tag{NR.8}
\]

This follows by actual Haar averaging the relative axis, whose cosine is uniform on[-1,1]. Let the three ordered pairs be A=(1/2,1), B=(−1,−1/2), C=(−1/2,1/2). Omitting the common positive F0^−2 factor,

\[
\Delta_{AB}=e^{-\beta}-e^{-5\beta/4}\frac{\sinh(3\beta/4)}{3\beta/4},
\qquad
\Delta_{AC}=\Delta_{BC}=\frac{\sinh(3\beta/4)}{3\beta/4}
(e^{\beta/4}-e^{-\beta/4}).
\tag{NR.9}
\]

At β=4 the first is negative and the latter two positive. A strict elementary certificate is e²>7 and e^−4<1, giving e²−e^−4>6 and hence sinh3>3e. This control is a one-loop graph, not a nondegenerate4D spatial torus. The actual4D conclusion is supplied separately by (NR.4)–(NR.7).

Karlin–McGregor's primary first-coincidence proof explains the failed transplant: on a line with continuous or nearest-neighbor paths, ordering excludes the opposite uncollided wiring. The general permutation identity is signed; that one-dimensional ordering hypothesis is unavailable here. Positive physical transfer does not imply positivity of all its off-diagonal2×2 minors.

## 3. NR2: nearly every exchange row can lock while the physical gap stays positive

For any P, the absolute exchange row is

\[
c(x_1,x_2)=\int |S_\wedge(x,y)|d\eta(y)
=\operatorname{TV}(P(x_1,\cdot)\otimes P(x_2,\cdot),
P(x_2,\cdot)\otimes P(x_1,\cdot)).
\tag{NR.10}
\]

This identity uses total variation with its standard factor1/2. It is gauge invariant because P is already physical. Define h(x,y)=∫sqrt(p(x,z)p(y,z))dπ(z). For a genuine product of M observed transition channels, the overlap bound min(a,b)≤sqrt(ab) gives

\[
1-c\le\prod_{j=1}^M h(x_j,y_j)^2,\qquad
\mathbb E(1-c)\le t^M,\quad t=\mathbb E_{\pi\otimes\pi}h(X,Y)^2.
\tag{NR.11}
\]

If the channel is not rank one then t<1. Equality t=1 would force almost every two transition rows to coincide by equality in Cauchy–Schwarz, making the channel rank one. Hence

\[
\Pr\{1-c>\epsilon\}\le t^M/\epsilon.
\tag{NR.12}
\]

The event of row locking has probability tending to1, not merely an adversarial rare corner. This is a statement about a particular absolute-row sufficient criterion; it does not say the signed operator has norm near1.

### 3.1 Exact massive Gaussian calculation, including the transported source matrix

Take P=Pq^⊗d under standard Gaussian stationary measure. Its complete centered norm is q, independent of d. Conditional pair wiring is a binary test between two Gaussian means, so with G=(X1−X2)/sqrt2 standard Gaussian in R^d,

\[
1-c(X_1,X_2)=2\Phi\!\left(-\frac{q|G|}{\sqrt{1-q^2}}\right),
\qquad
\mathbb E(1-c)\le(1-q^2)^{d/2}.
\tag{NR.13}
\]

Use the admitted exchange source F=(X1,j−X2,j)/sqrt2, with norm1 and nonrare first-chaos distribution. For B=S*wedge Swedge=S²wedge and D=Q*wedge Qwedge=Q²wedge, the full signed power B^k corresponds to P^(2k). Put r=q^(2k) and σ²=1−r². Its row posterior-square is

\[
J_k=\int\frac{(a-b)^2}{2(a+b)},\qquad
1-J_k=\int\frac{2ab}{a+b}.
\]

Here a,b are the two actual Gaussian wirings for correlation r. The overlap L=∫min(a,b) satisfies L≤1−Jk≤2L. Since D^k F²=r²F²+σ², the actual transported coefficient θF=∫(D^kJk)F²dη obeys

\[
\boxed{1-2(1-r^4)(1-r^2)^{d/2}\le\theta_F
\le\min\!\left(1,\frac{r^2(d+2r^2)}{1-r^2}\right).}
\tag{NR.14}
\]

For the lower bound use 2Φ(−u)≤e^(−u²/2) and the exact Gaussian moments of exp[−r²|G|²/(2σ²)]. For the upper bound use
2(a−b)²/(a+b)≤(a−b)log(a/b), which follows by differentiating log t−2(t−1)/(t+1). The symmetric Gaussian relative entropy gives Jk≤r²|G|²/σ²; integrate against r²Gj²+σ² and use E|G|²Gj²=d+2. Every source/marginal in (NR.14) is the actual one.

For completeness the lower Gaussian moments are
`E exp[-r²|G|²/(2σ²)]=σ^d` and
`E Gj² exp[-r²|G|²/(2σ²)]=σ^(d+2)`.
Their transported-weight combination is
`(1+r²)σ^(d+2)=(1-r^4)σ^d`, explaining the exact coefficient in NR.14.
The upper combination is
`r²[ r²(d+2)+σ²d ]/σ²=r²(d+2r²)/σ²`.

Thus fixed k, and even k=o(log d), cannot give a fixed reserve in this transported Gram despite the genuine norm q. Conversely for q<q*<1, r²≤1/2 and

\[
k\ge\frac{\log[2(d+1)]}{4\log(q_*/q)}
\]

make the displayed upper bound at most q*^(4k). This explains precisely why taking the complete power before modulus matters. The logarithmic-depth principle itself was already present in earlier rotor work; this new calculation is a physically matched neutral exchange/source countercontrol, not another count for that principle.

### 3.2 An actual connected continuous Wilson family

Let the spatial graph consist of M disjoint four-edge square plaquettes, connected at designated root vertices by bridge edges forming a tree. Each square has its full Wilson magnetic factor, every original edge its ordinary temporal Wilson kinetic factor, and the full Gauss projection is imposed at every original vertex. This is a connected Wilson graph family, not the target periodic three-dimensional spatial lattice. No original face of this graph is deleted. Its special geometry is essential.

An elementary complete spectral estimate is already enough to show a volume-uniform gap at fixed β. Before Gauss projection the raw transfer factorizes into its square blocks and bridge-link convolutions. The positive raw Perron vector is a product of square Perron vectors and bridge constants; uniqueness makes every square vacuum invariant under all its gauge actions, so the product survives the full Gauss projection. The square kinetic kernel's max/min ratio is e^(8β). Its exact Doob transition has a common probability minorization of weight e^(−8β): write its transition as K(U,V)M(V)Ω(V)dV divided by its row integral and use Kmin/Kmax. Hence its nontrivial eigenvalues are at most1−e^(−8β). A bridge factor has the stronger minorization e^(−2β). Tensorization and the commuting full Gauss restriction give

\[
\boxed{q_M(\beta)\le1-e^{-8\beta}<1\quad\text{for every M}.}
\tag{NR.15}
\]

This covers the complete physical spectrum, including relative-orientation states; it is not the tensor product of separately physical square class spaces.

The minorization-to-spectrum step can be stated without an L2 comparison
of stationary densities. Its Doeblin decomposition contracts oscillation
of every bounded function by at most `1-exp(-8 beta)`. Nonconstant
eigenfunctions of this continuous compact strictly positive kernel are
bounded, so the same bound applies to every nontrivial eigenvalue. This
proves the complete compact-operator estimate used before tensorization.

Observe only the conjugacy class of each square holonomy. On these observables the transition is exactly the product of the genuine one-square physical transitions, because each observable is already gauge invariant and each raw square block acts on its own edges. Their stationary holonomy marginals are independent under the actual product Perron density. Total variation cannot increase after observing fewer coordinates. Therefore (NR.11)–(NR.12) apply as upper bounds on the full physical pair overlap, with a genuine one-square tβ<1. This proves typical physical exchange locking in the same connected family whose complete gap is bounded in (NR.15).

The obstruction also survives a regular source weight. Take any fixed bounded normalized one-square physical source f with zero stationary mean and put F=(f(U1)−f(U2))/sqrt2 on the pair. For every fixed k let tk<1 be the one-square Hellinger average for its2k-step physical transition. The full transported source coefficient satisfies

\[
\boxed{\theta_F\ge1-2\|F\|_\infty^2 t_k^M.}
\tag{NR.16}
\]

Proof: 1−Jk≤2(1−ck), apply the observed-product overlap bound, and use positivity and the Markov property to bound D^kF²≤||F||∞². This is a normalized physical source depending on one fixed square. It is not supported on a vanishing-probability set. Any source frame containing it inherits the same lower bound on its largest generalized transported-Gram eigenvalue. Thus adding fixed regular sources alone does not repair fixed-depth absolute posterior loss.

## 4. Zero-count positive extension: exact bridge averaging and the cold volume-uniform gap

This extension was derived in the current workstream before reading the incoming ETD37 report. Its scalar/charge fusion mechanism is already present in ETD37 R1/R6 and is credited there, not counted again. The exact arbitrary-tree averaging formula records a useful instance with its complete continuous bridge law.

Set all bridge and square-tree links to I by actual tree gauge. Let Ui be each square holonomy. Eliminate the three internal gauge variables in each square. The rooted square operator is

\[
T_\beta=M_\beta K_\beta^{*4}M_\beta\quad\text{on full }L^2(SU(2)),
\]

with no residual conjugation projection yet. If Cg acts by conjugation and g1=I at one root, the remaining exact operator is

\[
A_{\rm tree}=T_\beta^{\otimes M}R_\beta,\quad
R_\beta=\int\prod_{(ij)\in\mathcal T}p_\beta(g_i g_j^{-1})
\bigotimes_i C_{g_i}\prod_{i\ne1}dg_i.
\tag{NR.17}
\]

The bridge-tree weight integrates to1 by leaves. Thus ||Rβ||≤1. Every Cg commutes with Tβ, and the product Perron vector Ωβ^⊗M is fixed by Rβ. The final residual simultaneous conjugation projection is retained. This gives the actual Perron root λ0(Tβ)^M; no independently normalized subblocks have been substituted into a different global measure.

Let q0 be the second normalized eigenvalue in the scalar (class-function) sector of Tβ, and q⊥ its largest normalized eigenvalue on the nontrivial conjugation sectors. A physical state containing one nonscalar factor and otherwise only scalar factors cannot be a global singlet. Decompose the full tensor space into vacuum, scalar-excited and nonscalar factors. Every nonvacuum global singlet therefore has either one scalar excitation or at least two nonscalar factors. Since Rβ is a commuting contraction,

\[
q_0(\beta)\le q_M(\beta)\le\max\{q_0(\beta),q_\perp(\beta)^2\}.
\tag{NR.18}
\]

The lower bound uses a scalar one-square eigenfunction, on which all bridge conjugations act trivially. Concurrent spatial_kinetic SK1 supplies the full cold norm limit of the rooted single square, without truncating spin or source space:

\[
q_0(\beta)\to r(4)^2,\quad q_\perp(\beta)\to r(4),\quad
r(4)=3-\sqrt8.
\]

Consequently the complete physical ratios converge to r(4)² uniformly over the number and arrangement of bridge-tree squares, as β→∞. In particular qM<1/25 for every M once β is sufficiently large; no explicit threshold β is certified. All absolute-row locking conclusions above remain compatible with this positive physical dynamical bound. The accompanying U(1) construction has no nontrivial conjugation sectors and also has a strict local cold reserve, so this is not a non-Abelian confinement theorem.

For two excitations in the same angular spin ℓ≥1, contracted to a global singlet and separated by d original bridge edges, direct Haar integration gives the additional exact factor c_(2ℓ)(β)^d. This is a representation-theoretic physical transport factor, unlike a raw gauge-coordinate exchange penalty. It does not justify deleting bridge factors on a general graph.

Adding an unfilled independent connector cycle breaks the tree hypothesis: its genuine gauge-invariant Wilson holonomy is a free physical rotor. A lengthL connector cycle contributes eigenvalues c_n(β)^L, including a center-even mode c2(β)^L→1. Thus the same locally contracting square cells do not give a cold global gap on every topology. This guard is an elementary use of inherited rotor spectra, counted0.

## 5. Zero-count sector and capacity adapters

On a U(1) spatial circle of L original links with ordinary isotropic temporal Wilson faces, the physical Fourier eigenvalues are an=(I_|n|(β)/I0(β))^L. Under the half-circle center flip, the neutral sector consists of even n, with true neutral norm a2. In the two-replica exterior power restricted only by the diagonal center, the two odd modes n=+1 and n=−1 are allowed together and give a1². In fact the norm of that diagonal-neutral exterior space is a1²>a2, by I1²>I0I2. Independent center projection in each copy before antisymmetrizing gives a2 instead. This is an actual continuous Wilson control for the sector-ordering guard, not a new charged/neutral matching theorem.

The incoming signed coarea/capacity bounds now have a legitimate neutral application through (NR.2) after the appropriate one-body center projection. The exchange marker is bounded and its positive law has the correct marginals. All actual profile or capacity estimates remain to be paid. On the cactus control, (NR.18) plus the incoming inequality 1−||S||≤2h shows h≥(1−max(q0,q⊥²))/2 despite typical absolute-row locking. This demonstrates why a support/phase profile can retain information lost by absolute row sums; it is a direct adapter and adds no event.

For an already paid finite cap u, use its own Markov kernel and own pair marginal in (NR.2). Its exterior norm equals its one-body second eigenvalue, so the existing one-body cap comparison is applied once, not blindly squared. No source/vacuum comparison or cap bound is invented here.

## 6. What this changes, and what remains open

The physical neutral complement can be included in a true bounded-marker construction, and the construction has unavoidable signed triangles after all Gauss integrations. Those signs are present in Abelian and massive Gaussian controls too. Positive triangle occupation or typical unweighted exchange activity therefore cannot by itself establish the desired non-Abelian physical dynamics.

The connected Wilson countercontrol is stronger than a rare slow-row example: a complete positive physical spectral gap coexists with almost every pair row and a fixed regular physical source Gram having negligible absolute cancellation at fixed power depth. The missing target remains an actual signed physical source/profile estimate, with legal powers and source coverage, under the full interacting three-dimensional spatial slice. The arbitrary cactus bridge law is solved here only because the connecting graph is a tree and no magnetic face crosses between the square cells. Restoring the real4D crossing faces requires the paid residual in incoming ETD37; none of the present tensor arguments pays it. All spatial/continuum mass-gap obligations remain OPEN.
