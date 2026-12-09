# SK — actual cold spatial transfer and non-Abelian quartic zero modes

Date: 2026-12-09. Baseline `fec2cdf76673dd65e90b7c738928c70026acb23c`.
Incoming ETD36 kinetic tilt/spatial cut was read in full. This report attacks
`P1-ACTUAL-SPATIAL-CUT-RELATIVE-NORM`; it does **not** establish the target
four-dimensional refinement-uniform norm. Analytic claims are PROVED-DRAFT.
The exact rational subchecks and floating diagnostics below have separate scopes.
The subsequent sixth attempt, including its full proof, is in
[SK6-EIGHT-CENTER-SPECTRAL-LIMIT.md](SK6-EIGHT-CENTER-SPECTRAL-LIMIT.md).
The next quantitative electric estimate is in
[SK7-ACTUAL-CENTER-AGMON-BOUND.md](SK7-ACTUAL-CENTER-AGMON-BOUND.md).
Late ETD38 SC5/SC6 already proves the theta full cold-spectrum result in
SK1; that independently written general formulation is retained with **new
count zero**. The six retained new returns are SK2–SK7. See the complete
provenance in [CONCURRENT-INTAKE.md](CONCURRENT-INTAKE.md).

## Contract and distinction from the incoming result

The incoming actual kinetic-image tail and interface-rank theorems remain
unchanged. A finite-rank or small-interface description alone does not give a gap.
The first return below instead estimates an actual **complete physical spectrum**
in a specified fixed connected Wilson geometry. Its spatial extension shows why
its attractive numerical constant cannot be used as a universal local mixing
constant. The later returns examine the degenerate flat directions that the first
hypothesis excludes.

Every kinetic link uses probability density
`p_beta(U)=exp(beta Re U)/F0(beta)`, with `Re U=Tr(U)/2` and Haar probability.
Every original spatial face uses its actual Wilson multiplier; the common
constant shift makes

\[
V(U)=\sum_p(1-\operatorname{Re}U_p),\qquad M_\beta=e^{-\beta V/2},
\qquad A_\beta=M_\beta P_G K_\beta M_\beta.
\]

Thus `0<=A_beta<=I` in operator norm and form, but no false pointwise-to-form
comparison is used. Physical sources lie in the exact Gauss-invariant subspace.
Static twists are trivial in the geometries proved here. None is asserted to be a
conditional marginal of the target four-dimensional periodic system.

## SK1. Complete fixed-graph cold limit

### Geometry

Let a fixed finite connected graph have `E` edges, `v` vertices, and cycle rank
`b=E-v+1>0`. Fix a spanning tree and set its links to the identity by actual Haar
gauge change. The remaining `b` chord holonomies `z` have Haar product measure;
the only residual gauge action is simultaneous conjugation. All original faces
are retained. Assume:

1. `V(z)=0` only at `z=(I,...,I)` in these tree coordinates.
2. The face-word differential at this point has matrix `D` of full column rank.

Let `R` be the fundamental oriented cycle matrix, normalized so its chord
columns are the identity. Put

\[
C=RR^{\mathsf T}>0,\quad H=D^{\mathsf T}D>0,\quad
\{\mu_j\}_{j=1}^b=\operatorname{spec}(C^{1/2}HC^{1/2}),\quad
0<\mu_1\le\cdots\le\mu_b,
\]

where eigenvalues are counted with multiplicity. Define

\[
r(\mu)=\frac{2+\mu-\sqrt{\mu^2+4\mu}}2
       =\exp[-2\operatorname{arsinh}(\sqrt\mu/2)].
\]

**Theorem SK1.** After the unitary logarithmic rescaling `z_j=exp(x_j/sqrt(beta))`
and zero extension to `L2(R^(3b))`, the tree-reduced transfer operators, with
the non-root Gauss variables already integrated and the residual root
projection still to be imposed, converge in Hilbert–Schmidt norm to

\[
(T_{C,H}f)(x)=e^{-x^T(H\otimes I_3)x/4}
\int g_{C\otimes I_3}(y-x)e^{-y^T(H\otimes I_3)y/4}f(y)\,dy.
\tag{SK1.1}
\]

The same is true after the residual exact `SO(3)` Gauss projection; this is the
actual physical restriction of the original transfer. The nonphysical Gauss-null
complement of the original raw link Hilbert space is not identified with the
whole tree-coordinate space. If
`lambda_0(beta)>lambda_1(beta)>=...` denotes the complete physical spectrum,
then

\[
\boxed{\lim_{\beta\to\infty}\frac{\lambda_1(\beta)}{\lambda_0(\beta)}
       =r(\mu_1)^2<1.}
\tag{SK1.2}
\]

There is no finite representation truncation in this assertion. All physical
modes, including those whose spin grows with beta, are covered by norm convergence.
The convergence rate is **not** claimed uniform over a growing graph.

### Proof: exact gauge integral, local limit, domination

Let `k_beta(z,z')` be the tree-reduced kinetic kernel obtained by integrating the
`v-1` non-root gauge variables. Do not integrate the root here; restrict to
simultaneous-conjugation invariants at the end. Its exact integrand is the product
of the `E` original normalized link kernels, with the corresponding endpoint
holonomies inserted. This follows by the Haar change of tree gauge at both ends
of the actual Gauss-projected operator.

Bound the `b` chord factors by `||p_beta||_infty`. The remaining tree factors
integrate to one, leaf by leaf. Hence

\[
0\le k_\beta(z,z')\le\|p_\beta\|_\infty^b\le C_G\beta^{3b/2}
\quad(\beta\ge1).
\tag{SK1.3}
\]

The last bound follows directly from the radial Haar integral for `F0`, or its
large-argument asymptotic plus continuity on a compact beta interval.

For `q=exp(x/sqrt(beta))`, normalized single-link densities in exponential
coordinates converge to standard three-dimensional Gaussian densities. Indeed,
`Re q=cos(|x|/sqrt(beta))`, and Haar density is

\[
j(x)=\frac1{2\pi^2}\left(\frac{\sin|x|}{|x|}\right)^2,
\quad |x|<\pi.
\]

Taylor expansion and `F0(beta)~sqrt(2/pi) exp(beta) beta^(-3/2)` give the
claim. A global integrable majorant follows from
`1-cos theta>=2 theta^2/pi^2` for `0<=theta<=pi` and a lower bound on `F0`.
For fixed rescaled endpoints, the tree factors localize every non-root gauge
variable near the identity: their only common maximizer is the identity gauge,
since the root is fixed. Rescale them too. The resulting Gaussian integral is
the quotient of independent unit-variance edge increments by tree gradients.
The cycle increments are `R xi`, so its covariance is exactly `C=RR^T`.
Integrating the tree variables therefore gives the density in (SK1.1).
The Gaussian domination follows either by leaf integration with the preceding
single-link majorant or by splitting off the region where one tree difference
has a fixed positive geodesic distance. This proves pointwise convergence of the
rescaled kinetic kernel; every number of variables here is fixed.

The magnetic action satisfies globally

\[
V(z)\ge c_G\sum_{j=1}^b d(z_j,I)^2.
\tag{SK1.4}
\]

Near the identity this follows from the positive Hessian `H`; away from it,
compactness and the unique-zero hypothesis give a positive minimum for the
ratio. Consequently, in logarithmic scaled coordinates,
`M_beta<=exp(-c_G|x|^2/2)`. The exact unitary kernel includes the factors
`beta^(-3b/2) sqrt(j(x/sqrt(beta))j(y/sqrt(beta)))` and is, by (SK1.3), bounded
by `C exp(-c(|x|^2+|y|^2))`. The Jacobians are bounded above. This is a square
integrable bound on `R^(3b) x R^(3b)`. Pointwise convergence and dominated
convergence prove Hilbert–Schmidt convergence, hence operator-norm convergence.
The logarithmic unitary intertwines simultaneous conjugation with the same
orthogonal rotation of all `x_j`, so the physical projection passes through the
limit without any source approximation.

### Proof: the whole Gaussian spectrum and physical Gauss constraint

Whiten the quadratic magnetic form and diagonalize the kinetic covariance. The
operator becomes a tensor product of `3b` one-dimensional kernels

\[
t_\mu(x,y)=(2\pi\mu)^{-1/2}
 e^{-x^2/4-(x-y)^2/(2\mu)-y^2/4}.
\]

A Gaussian integral with ground state `exp(-omega x^2/2)` gives
`omega=sqrt(mu^2+4mu)/(2mu)`. The Hermite generating function, equivalently
Mehler's formula, gives all eigenvalues `l_0(mu) r(mu)^n`, `n>=0`.
Hermite completeness gives the full spectrum. This calculation uses the actual
discrete Gaussian transfer; it does not replace it by `exp(-H)` with an
uncontrolled Trotter error.

The tensor ground state is rotation invariant. Degree-one Hermite excitations
are vectors under the residual `SO(3)` and have no physical scalar component.
Every nonconstant physical excitation has total degree at least two. The radial
second Hermite polynomial of a slowest mode is a scalar with eigenvalue ratio
`r(mu_1)^2`; every degree at least two has ratio at most this. Compact positive
operator min–max and norm convergence then give (SK1.2). This also proves the
physical centering: the Perron root is the convergent leading eigenvalue of the
same actual operator.

### The incoming theta graph, now analytically settled at its stated scope

For two adjacent square faces, the graph has path lengths `3,3,1`. The joint loop
covariance, up to a harmless face orientation change, is

\[
C=\begin{pmatrix}4&1\\1&4\end{pmatrix},\quad H=I,
\quad \mu_1=3,\quad\mu_2=5.
\]

Hence

\[
\boxed{q_{\mathrm{SU}(2),\theta}(\beta)\longrightarrow
\left(\frac{5-\sqrt{21}}2\right)^2
=\frac{23-5\sqrt{21}}2\simeq0.0435607626104.}
\tag{SK1.5}
\]

The shared edge is responsible for the off-diagonal covariance. It has not been
deleted or independently resampled. In particular, for this graph there exists
`beta_0<infinity` such that its complete physical ratio is below, for example,
`1/20` for all `beta>=beta_0`. This is an existence statement; no numerical value
of `beta_0` is certified here. It complements, rather than changes, the incoming
strict beta=1,2 certificates and floating beta=4,8,16 data.

The corresponding `U(1)` graph has no nontrivial residual conjugation on its
linearized loop angles. Its first physical ratio tends to `r(3)`, not `r(3)^2`.
Both models have a strict fixed-graph reserve. Thus that reserve alone is not a
non-Abelian confinement criterion; the factor of two in oscillator degree is
an actual Gauss-projection effect.

## SK2. The connected spatial extension has an exact soft collective mode

Use a planar rectangle of `m x n` elementary square faces with free spatial
boundary, and **all** its original edges and faces. This is an actual finite
spatial Wilson graph, not an independent product of cells and not a periodic
three-dimensional slice. Tree-gauge plaquette coordinates are obtained by a
successive leaf/row construction, with product Haar Jacobian one. They show that
flat face holonomies force the unique trivial tree configuration and that the
face differential is invertible. Thus SK1 applies for each fixed `m,n`.

Let `B` be the complete oriented face-edge incidence matrix. The positive
oscillator parameters are eigenvalues of `BB^T`: this follows from
`B=D R`, since `D` is square invertible in the planar disk. On the rectangle,
`BB^T` has diagonal4 and off-diagonal minus1 precisely for faces sharing an edge.
It is the dual Dirichlet matrix

\[
L_{m,n}=L_m\otimes I_n+I_m\otimes L_n,
\qquad L_m=\operatorname{tridiag}(-1,2,-1).
\]

The complete sine basis gives

\[
\mu_{jk}=4\sin^2\frac{j\pi}{2(m+1)}
         +4\sin^2\frac{k\pi}{2(n+1)},
\quad 1\le j\le m,\ 1\le k\le n.
\tag{SK2.1}
\]

This is checked directly by the addition formula for sine. No stochastic
independence between face variables or magnetic deletion enters the argument.
Consequently

\[
\lim_{\beta\to\infty}q_{m,n}(\beta)=r(\mu_{11})^2.
\tag{SK2.2}
\]

For `m=n=L`,

\[
\mu_{11}=8\sin^2\frac\pi{2(L+1)},\qquad
-\log q_{L,L}^{\rm cold}=4\operatorname{arsinh}
       \left(\sqrt2\sin\frac\pi{2(L+1)}\right)
\sim\frac{2\sqrt2\pi}{L+1}.
\tag{SK2.3}
\]

Thus the actual fixed-graph cold limits contain ratios arbitrarily close to one
as the region grows. Applying the theta constant face by face would miss this
collective mode. The massive Gaussian control replaces `mu_11` by
`mu_11+mass^2` and keeps a positive large-L oscillator reserve; this identifies
the missing mass mechanism precisely.

One may compute the sequential Gaussian control: if `N/(L+1)->tau/ell`, then
`(q_cold)^N->exp(-2 sqrt(2) pi tau/ell)`. This statement concerns the already
taken cold limit. SK1 does **not** control `beta~log L`, so it cannot interchange
that limit with spatial refinement or prove the corresponding actual Wilson
formula. Even the sequential result tends to one when `ell->infinity` at fixed
tau. Boundary-induced oscillator mass is not a physical infinite-volume gap.

## SK3. Actual commutator cell: all electric sectors and neutral slow trials

Take the original one-site spatial three-torus, with three `SU(2)` links
`U_1,U_2,U_3`, exact simultaneous-conjugation Gauss constraint, and all three
spatial plaquettes `U_i U_j U_i^{-1} U_j^{-1}`. Spatial periods are one; this is a
**scoped finite graph control**, outside the target periods>=4 geometry. It is
useful because it retains the genuine non-Abelian commutator interaction and all
three center flips. In quaternion notation `U_i=(u_i^0,u_i)`,

\[
V(U)=2\sum_{i<j}|u_i\times u_j|^2.
\tag{SK3.1}
\]

Let `q_chi(beta)` be the leading physical normalized eigenvalue in each of the
seven nontrivial characters of `(Z_2)^3`, and `q_neut(beta)` the second normalized
eigenvalue in the neutral sector. There is an explicit absolute constant `C_*`
from the two radial trial functions below such that

\[
\boxed{q_\chi(\beta)\ge1-C_*\beta^{-1/3},\qquad
q_{\rm neut}(\beta)\ge1-C_*\beta^{-1/3}\quad(\beta\ge64).}
\tag{SK3.2}
\]

A negative right side is simply vacuous. This is an upper bound on possible
one-step reserve, not a lower bound on the physical gap or a tunneling asymptotic.

### Kinetic Dirichlet bound with its actual normalization

Under `p_beta`, set `t=1-Re U`. Its radial density is proportional to
`e^(-beta t) t^(1/2) sqrt(2-t) 1_[0,2]`. This is a Gamma(shape3/2,rate beta)
density tilted by a decreasing function, so it is stochastically dominated by
that Gamma law. For completeness, if `w` decreases and `f` increases then
`Cov(f(T),w(T))<=0`, as seen from two independent copies; apply to `f(t)=t`.
Therefore `E t<=3/(2beta)`. Since geodesic `theta^2<=pi^2 t/2`,
`E theta^2<=3pi^2/(4beta)`.

For a single link, integrate the geodesic fundamental theorem of calculus and
Cauchy–Schwarz. Averaging the uniform rotation axis gives

\[
\langle f,(I-K_\beta)f\rangle
\le\frac{\mathbb E\theta^2}{6}\|\nabla f\|_2^2
\le\frac{\pi^2}{8\beta}\|\nabla f\|_2^2.
\tag{SK3.3}
\]

For the product of three positive commuting contractions,
`I-K_1K_2K_3<=sum_i(I-K_i)`, so (SK3.3) holds with the full nine-dimensional
Dirichlet energy. The Gauss projection is the identity on the trial space.

### A paid physical source subspace

On the product of three geodesic balls `d(U_i,I)<delta`, define

\[
\phi_0=\prod_{i=1}^3(1-r_i^2/\delta^2)_+^2,\qquad
\phi_1=\left(\sum_i r_i^2/\delta^2-9/13\right)\phi_0.
\tag{SK3.4}
\]

These are real, gauge invariant, independent `H1` functions. At `delta<=1/4`
the radial Haar/Euclidean density ratio on each ball is at least `(95/96)^2`;
therefore the three-link lower ratio is `c_J=(95/96)^6`. The radial metric equals
the Euclidean radial metric. Direct beta integrals give normalized Euclidean
Gram `G=diag(1,12/169)` and energy matrix `E=[[33,-21/13],[-21/13,756/169]]`, computed exactly in checks.py. Thus `tr(G^(-1)E)=96`.
The finite generalized energy bound is

\[
\|\nabla f\|^2\le C_D\delta^{-2}\|f\|^2,
\qquad C_D=c_J^{-1}\operatorname{tr}(G^{-1}E)
\tag{SK3.5}
\]

for every linear combination of the two functions. Using the trace bounds the
largest positive generalized eigenvalue; no floating eigenvalue is needed.

Translate this subspace to each of the eight center triples `sigma`. Their
supports are disjoint for `delta<=1/4`. For each center character `chi`, take the
signed orbit sum `sum_sigma chi(sigma) phi_j(sigma U)`. This gives a two-dimensional
subspace in **each** actual physical electric sector, with the same norm and
Dirichlet bound. Cross terms in the kinetic quadratic form need not vanish:
(SK3.3) applies directly to the full sums. The magnetic bound below likewise
holds on their complete support.

On that support, `|u_i|<=delta`, hence `V<=6delta^4` and
`||f-Mf||<=3beta delta^4 ||f||`. Since `||K||<=1` and `||M||<=1`,

\[
\langle f,A f\rangle\ge\|f\|^2
-\frac{\pi^2 C_D}{8\beta\delta^2}\|f\|^2
-6\beta\delta^4\|f\|^2.
\tag{SK3.6}
\]

Set `delta=beta^(-1/3)` for beta>=64 and
`C_*=(pi^2/8) C_D+6`. Min–max gives two actual eigenvalues at least this lower
bound in each center sector, and `lambda_0<=1` gives (SK3.2). Thus every required
sector is included; this is not a statement about an auxiliary periodic-class
posterior.

For the corresponding `U(1)` one-site graph all magnetic commutators are exactly
one, so the physical operator is the product of three circle convolutions. The
first odd Fourier ratio is `I1(beta)/I0(beta)=1-1/(2beta)+O(beta^-2)`. The two
models therefore have different local potential mechanisms, while neither has
a beta-uniform one-step reserve. Nothing here controls `q(beta)^(tau/a)` on a
four-dimensional refinement sequence.

## SK4. Actual local quartic tangent and a non-Abelian coercivity theorem

The preceding localization balance has an exact local operator meaning. Let
`h=beta^(-1/3)`, use `U_i=exp(h x_i)`, and let `W_h` be the corresponding unitary
change of coordinates with Haar Jacobian. For any compactly supported smooth
function `f` on `R^9` invariant under simultaneous `SO(3)`, embed it in the
identity well by `f_beta=W_h^{-1}f` for sufficiently large beta. Then

\[
\boxed{\lim_{\beta\to\infty}\beta^{1/3}
\langle f_\beta,(I-A_\beta)f_\beta\rangle
=\langle f,H_{\rm quart}f\rangle,\qquad
H_{\rm quart}=-\frac12\Delta+2\sum_{i<j}|x_i\times x_j|^2.}
\tag{SK4.1}
\]

This is convergence of quadratic forms on displayed compact tests. It is **not**
a norm-resolvent or complete-spectrum convergence theorem for the compact
multi-center problem.

To prove it, the exact quaternion commutator identity gives uniformly on compact
sets `V(exp(h x))=2 h^4 sum |xi cross xj|^2+O(h^6)`. Thus
`M_beta=1-h sum |xi cross xj|^2+O(h^2)` on those sets. A normalized Wilson
increment has covariance `beta^-1 I_3+o(beta^-1)` in logarithmic coordinates and
Gaussian tails, by the same radial calculation as SK1. After rescaling by h,
its covariance is `h I_3+o(h)`; first-order odd moments vanish. Taylor's theorem
for a compact smooth function gives `(I-K_beta)/h -> -Delta/2` on quadratic
forms. The group-composition and Haar-Jacobian corrections vanish after division
by h: their coefficients on a fixed rescaled compact set tend to their Euclidean
ones, and the next increment moments are `O(h^2)`. Contributions outside a fixed
small original chart are exponentially small in beta. Combining the two
magnetic halves gives the potential coefficient2 in (SK4.1). Polarization gives
the corresponding bilinear statement. This also shows why using the
`beta^-1/2` harmonic scale at a quartic center would be incorrect.

The classical quartic potential vanishes for all collinear triples, an unbounded
set. Nevertheless, its Friedrichs Hamiltonian satisfies

\[
\boxed{H_{\rm quart}\ \ge\ -\frac14\Delta
             +\sqrt2\,(|x_1|+|x_2|+|x_3|).}
\tag{SK4.2}
\]

Proof: write it exactly as

\[
H_{\rm quart}=-\frac14\Delta+
\sum_{j=1}^3\left[-\frac14\Delta_{x_j}
                   +2|x_j\times x_{j+1}|^2\right],\qquad x_4=x_1.
\]

For each summand freeze `x_(j+1)`. The two directions perpendicular to it are
harmonic oscillators `-(1/4)d^2/dt^2+2|x_(j+1)|^2 t^2`; the sum of their ground
energies is `sqrt(2)|x_(j+1)|`. The parallel kinetic term is nonnegative. The
fiber inequality can be integrated over every other variable; adding these
three valid form inequalities proves (SK4.2), with no independence assumption.

The right side has compact resolvent. Explicitly, a form-bounded sequence has a
uniform H1 bound and a uniform first spatial moment, so its L2 mass outside a
ball of radius R is at most `C/R`; Rellich compactness inside the ball completes
the proof. Thus so does `H_quart`. Its nonnegative smooth Schrödinger potential
on connected Euclidean space gives a positivity-improving heat semigroup, hence
a simple positive ground state. Rotational symmetry makes that ground state
physical. There is a strictly positive gap above it on the neutral physical
subspace, without a numerical constant asserted here.

This is the zero-point transverse-oscillator mechanism in Simon's primary proof,
specialized with an explicit coefficient to the actual Wilson local tangent.
It is absent in the Abelian control: commutators vanish and the tangent is a
free Laplacian with no compact resolvent. The familiar result about bosonic
matrix models is credited, not claimed as a new general theorem. The new scoped
return is its derivation from this exact Wilson transfer and the explicit
coercive comparison at the normalization in (SK4.1).

### What still prevents using this as the physical answer

There are eight center wells and continuous commuting configurations between
them in the compact problem. A single-well tangent Hamiltonian does not determine
the relative splitting of center-character combinations. Form convergence on
compact tests does not control escaping states, global tunneling, all spectral
tails or a growing spatial lattice. SK5 below supplies a global compact
uncertainty bound; the subsequent SK6 separately pays the complete leading
fixed-cell low spectrum. Neither provides a growing-lattice comparison. The
actual four-dimensional bulk/interface
relative norm still needs a quantitative bound that simultaneously treats the
spatial soft modes of SK2, the flat modes of SK3, all center sectors, the neutral
complement, and source/vacuum matching. Those are still OPEN.

## Non-counted scope checks

- The incoming kinetic-image truncation can be carried into a magnetic-Schur
  compression by the existing Gram factorization. That is an adapter, not a new
  event, and no additional theorem count is assigned.
- Gram-only orientation loss was checked against ETD28B SG3 / ETD31B QT3 and
  found inherited. It is not used to manufacture a fifth event.
- The neutral-replica teammate independently reconstructed the two-face
  covariance and physical Hermite degree selection; that is a same-model scoped
  review, not another event or an external independent audit.
- All Gaussian/cold limits here are derived from the actual specified Wilson
  graphs. They are not substituted for the target4D law.

## SK5. Global compact-valley uncertainty and sharp ground-energy scale

SK4 only controls fixed compact tests in one rescaled well. To handle possible
escape along the **complete compact commuting valley**, consider the exact
compact electric–magnetic Hamiltonian on the same `SU(2)^3` configuration space,

\[
\mathscr H_\beta=-\frac1{2\beta}\Delta_{(S^3)^3}
                  +2\beta\sum_{i<j}|u_i\times u_j|^2.
\tag{SK5.1}
\]

This operator has the original commutator Wilson potential and the electric
Casimir generator at the displayed normalization. It is an explicitly identified
**Hamiltonian comparator**, not `-log A_beta` and not the isotropic transfer
operator from SK3. A one-sided, actual transfer comparison is proved below;
no equivalence of their full low spectra is assumed.

### Exact transverse uncertainty on S3

For any two orthogonal ambient coordinates of a unit quaternion put
`q=u_a^2+u_b^2`. Direct differentiation on the unit three-sphere gives

\[
\Delta q=4-8q,\qquad |\nabla q|^2=4q(1-q).
\]

Integrate the nonnegative square `|grad f+t f grad q|^2`. For all `t>=0`,

\[
-\Delta+(4t^2+8t)q\ \ge\ 4t.
\]

Indeed the difference equals the nonnegative square form plus
`4t^2 int q^2 |f|^2`. Setting `t=sqrt(1+L/4)-1` proves the global inequality

\[
\boxed{-\Delta_{S^3}+Lq\ \ge\ 4(\sqrt{1+L/4}-1).}
\tag{SK5.2}
\]

This holds for arbitrary complex H1 functions, with no radial or independence
restriction. In the commutator fiber, `q` is the squared component of `u_j`
perpendicular to the frozen vector `u_(j+1)`; when that vector is zero the
inequality remains valid by continuity. Split (SK5.1) cyclically as in SK4.
Taking `L=8 beta^2 |u_(j+1)|^2` yields

\[
\boxed{\mathscr H_\beta\ge-\frac1{4\beta}\Delta+
\sum_{i=1}^3\frac{\sqrt{1+2\beta^2|u_i|^2}-1}{\beta}
\ge-\frac1{4\beta}\Delta+\sqrt2\sum_i|u_i|-\frac3\beta.}
\tag{SK5.3}
\]

Thus the transverse quantum cost controls the distance from all eight center
points even though the original magnetic action vanishes on noncentral commuting
triples. This inequality is global on the compact group, not a Taylor estimate.

### Ground-energy scale and low-energy concentration

Let `C_S` be any valid sphere Sobolev constant
`||g||_6^2<=C_S(||grad g||_2^2+||g||_2^2)` for Haar probability on unit S3.
Such a fixed finite constant follows from the Euclidean Sobolev proof and a
finite smooth coordinate partition; the constant has no beta dependence. The
Euclidean proof was read at the scope in [SOURCES.md](SOURCES.md). The finite
compact-chart transfer is supplied directly here, not claimed as a fully read
theorem from an inaccessible source section. No sharp numerical constant is
claimed.

Explicitly, choose finitely many relatively compact smooth charts and a smooth
partition of unity. In each chart the metric, its inverse and volume density
have fixed upper and lower bounds. Apply the Euclidean three-dimensional
Sobolev inequality to the compactly supported coordinate representative of each
partitioned function. The product rule bounds its gradient by a fixed multiple
of `|grad g|+|g|`. Sum the finitely many L6 norms by Minkowski and use
Cauchy–Schwarz on this finite sum. This proves precisely the displayed sphere
inequality, with a finite constant independent of beta.

Put `r=|vec U|`. For `0<R<=1/2`, the two Haar caps satisfy
`Pr_Haar(r<=R)<=4 R^3`, by integrating the exact `sin^2 theta` radial density.
For a unit g with

\[
E=\left\langle g,\left[-\frac1{4\beta}\Delta+\sqrt2r\right]g\right\rangle,
\]

if `E<1/(2sqrt2)`, choose `R=sqrt2 E`. At least half its L2 mass lies in these
caps, while Hölder and Sobolev give

\[
\frac12\le 2\,4^{2/3}C_S E^2(4\beta E+1).
\tag{SK5.4}
\]

Let `A_S=2*4^(2/3)*C_S` and

\[
d=\min\{1/(2\sqrt2),(32A_S)^{-1/3},(8A_S)^{-1/2}\}>0.
\]

If `E<d beta^(-1/3)` and beta>=1, the right side of (SK5.4) is at most1/4,
a contradiction. The alternative `E>=1/(2sqrt2)` gives the same lower bound.
Thus each scalar factor is at least `d beta^(-1/3)`; tensorization here concerns
the already proved additive comparison operator, not the interacting law.
Combining with (SK5.3), for `beta>=(2/d)^(3/2)`,

\[
\frac{3d}{2}\beta^{-1/3}\le E_0(\mathscr H_\beta)
\le C_H\beta^{-1/3}.
\tag{SK5.5}
\]

The upper bound is supplied by the SK3 compact radial trial, with the displayed
Laplacian coefficient instead of the Wilson-step bound. Its positive Gauss
average is nonzero, so the ground energy on the physical space obeys the same
bounds; in fact the strictly positive unique ground state is already invariant.
The lower bound holds on every sector. The same trial construction gives upper
bounds of this order on the first two energies of each center character, but
**does not** bound differences of energies of different sectors from below.

For every normalized state with `int f* H_beta f<=C beta^(-1/3)`, the full compact
form inequality also proves

\[
\mathbb E_{|f|^2}\sum_i|u_i|
\le\frac{C\beta^{-1/3}+3/\beta}{\sqrt2},\qquad
\Pr_{|f|^2}\{\max_i|u_i|>L\beta^{-1/3}\}
\le\frac{C+3\beta^{-2/3}}{\sqrt2 L}.
\tag{SK5.6}
\]

These are actual all-source low-energy statements for the specified compact
Hamiltonian. They handle the escape obstruction absent from SK4's compact tests.
The next subsection pays a one-sided transfer-energy map; it does not equate
the Wilson generator to the Laplacian or resolve the relative sector splitting.

### Actual Wilson smoothing map and sharp Perron-loss order

The previous local tangent cannot on its own establish an estimate on the actual
transfer. Here that additional step can be paid at the level of absolute
Perron loss. The incoming ETD36 R1 Bessel differential inequality gives, by
integration from beta to infinity at fixed n,

\[
-\log c_n(\beta)\ge n\log\left(1+\frac{n+2}{2\beta}\right).
\]

Bernoulli's inequality therefore proves

\[
\boxed{n(n+2)c_n(\beta)\le2\beta(1-c_n(\beta)).}
\tag{SK5.7}
\]

This also follows for n=0 by equality. Fixed-order `c_n(beta)->1` is justified
by the Bessel asymptotic; no uniform-in-n limit exchange occurs. For the product
kinetic multiplier `k=prod_i c_(n_i)`, multiplying and summing gives

\[
\sum_i n_i(n_i+2)k\le2\beta\sum_i(1-c_i)\prod_{j\ne i}c_j
\le2\beta(1-k).
\]

The last scalar inequality follows by expanding `prod_i(1+a_i)` with
`a_i=(1-c_i)/c_i>=0`. Hence with `L=-Delta`, on the complete physical Hilbert
space,

\[
LK_\beta\le2\beta(I-K_\beta).
\tag{SK5.8}
\]

This is an operator inequality before magnetic multiplication; it is not a
pointwise comparison of kernels.

The actual transfer `A=M K M` has the same nonzero spectrum as
`B=K^(1/2) M^2 K^(1/2)`. For a unit physical vector psi, write

\[
h=K^{1/2}\psi,\quad g=Mh,\quad
D=1-\langle\psi,B\psi\rangle=d_K+d_M,
\]

where `d_K=<psi,(I-K)psi>` and `d_M=int(1-M^2)|h|^2` are nonnegative.
Then `||g||^2=1-D`. The exact commutator potential has

\[
|\nabla V|^2\le32V.
\tag{SK5.9}
\]

Indeed its ambient derivative with respect to vector `u_i` is
`4 sum_(j!=i) u_j cross (u_i cross u_j)`. Squaring the two summands and using
`|u_j|<=1` gives `32 sum_(j!=i)|u_i cross u_j|^2`; summing i and restricting
to the sphere tangent gives (SK5.9).

Equation (SK5.8), the product rule, and `x exp(-x)<=1-exp(-x)` give

\[
\begin{aligned}
\frac1{2\beta}\|\nabla g\|^2
&\le\frac1\beta\|\nabla h\|^2
 +\frac\beta4\int|\nabla V|^2e^{-\beta V}|h|^2
 \le 2d_K+8d_M,\\
\beta\int V|g|^2&\le d_M.
\end{aligned}
\]

Consequently the exact, source-dependent comparison is

\[
\boxed{\langle g,\mathscr H_\beta g\rangle\le9D,
\qquad\|g\|^2=1-D.}
\tag{SK5.10}
\]

Every multiplication and smoothing uses the actual common operator. No
independent field law or unknown inverse vacuum enters. If the compact
Hamiltonian is bounded below by `e_beta>0`, then `e_beta(1-D)<=9D`.
Apply this to the actual Perron eigenvector of B and use (SK5.5):

\[
\boxed{\lambda_0(A_\beta)\le\frac9{9+e_\beta},\qquad
1-\lambda_0(A_\beta)\ge\frac{e_\beta}{9+e_\beta}
=\Omega(\beta^{-1/3}).}
\tag{SK5.11}
\]

Together with the SK3 trial upper loss, this proves the **actual**, globally
controlled order

\[
\boxed{1-\lambda_0(A_\beta)=\Theta(\beta^{-1/3})}
\tag{SK5.12}
\]

on the stated one-site Wilson graph, in the fixed common normalization
`p_beta` and `M_beta=e^(-beta V/2)` used throughout. This is a new actual
transfer conclusion, beyond compact-test tangent convergence. It quantifies
the non-Abelian common vacuum response; it is **not** the normalized physical
gap `1-lambda_1/lambda_0`. The common Perron loss cancels in that ratio. The
Abelian cell has `V=0` and `lambda_0=1`, so this mechanism is absent there.

### Original all-source spectral-window consequence

The smoothing map also pays a bound directly on the original physical source
space, rather than only on its smoothed image. Let `f` belong to the complete
spectral window of `A` with eigenvalues at least `lambda_*>0`. Put

\[
\psi=K^{1/2}M A^{-1}f.
\]

This inverse is bounded on the stated window. Then the map used above gives
`M K^(1/2) psi=f` and `||psi||^2=<f,A^(-1)f>`. The homogeneous version of
(SK5.10) therefore proves

\[
\boxed{\langle f,\mathscr H_\beta f\rangle
\le9\langle f,(A_\beta^{-1}-I)f\rangle
\le9(\lambda_*^{-1}-1)\|f\|^2.}
\tag{SK5.13}
\]

There is no source-degree restriction, no independent sampling, and no replacement
of the Perron vector. In particular choose
`lambda_*=lambda_0 exp(-E_* beta^(-1/3))` with a fixed nonnegative `E_*`.
For beta large enough that `C_* beta^(-1/3)<=1/2` and
`E_* beta^(-1/3)<=1`, SK3 and `exp(t)-1<=e t` on `[0,1]` imply

\[
\langle f,\mathscr H_\beta f\rangle
\le C_E\beta^{-1/3}\|f\|^2,\qquad
C_E=18(C_*+eE_*).
\tag{SK5.14}
\]

Consequently every unit vector in this **actual full physical window**, including
all linear combinations of neutral and electric sectors, satisfies (SK5.6) with
`C=C_E`. This is source-weighted center-cap concentration on the original
configuration space. The relative energy scale here is the natural
`beta^(-1/3)` scale of this fixed commutator cell; it is not identified with a
four-dimensional physical time step. This consequence adds no separate event.

The same smoothing algebra is available more generally when an original
magnetic potential satisfies `|grad V|^2<=C V`, with factor `1+C/4` (or the
maximum of that and2) in place of9. For a source whose physical eigenvalue is
only known relative to a small Perron root, its unnormalized deficit D may be
large. Therefore (SK5.10) does not automatically give a useful four-dimensional
vacuum-subtracted source bound. Controlling **relative** center/neutral
splittings on a growing graph and the spatial/refinement limit remains the
main open gate.

## SK6. Complete fixed-cell spectral continuation

[The complete next proof](SK6-EIGHT-CENTER-SPECTRAL-LIMIT.md) applies the paid
smoothing map to `g=A f`, proves asymptotic collective compactness, upgrades the
local expansion to strong generator convergence on a smooth core, and proves
norm-resolvent convergence to eight copies of the physical quartic Hamiltonian.
For each fixed physical eigenvalue index j and each center character chi,

\[
\lambda_{\chi,j}(\beta)=1-\beta^{-1/3}\epsilon_j+o(\beta^{-1/3}).
\]

Thus the neutral second/Perron gap has leading coefficient
`epsilon_1-epsilon_0>0` at scale beta^(-1/3), while all seven leading electric
relative gaps are o(beta^(-1/3)). The common Perron is the actual full neutral
one. This resolves the escape and all-fixed-low-level obstruction for this
specified compact graph. At this stage it leaves the subleading center splitting
open; SK7 subsequently pays an exponential upper estimate, while a matching rate
and every growing-spatial/refinement obligation remain open. This is one event;
its spectrum, sector and time-scale corollaries are not separate counts.

## SK7. Actual Perron localization and quantitative electric splitting

[The full weighted proof](SK7-ACTUAL-CENTER-AGMON-BOUND.md) first converts the
SK5 smoothing bound into an all-physical-source form inequality for the actual
bounded Wilson operator,

\[
I-A_\beta\ge \frac{\sum_i|u_i|}{9\sqrt2+6}
                 -\frac{3\sqrt2}{\beta(9\sqrt2+6)}I.
\]

The exact Perron ground-state identity, the normalized original kinetic
increment law and its Gamma exponential-moment domination then pay an Agmon
weight relative to fixed neighborhoods of the eight centers. Gauge-invariant
clipped trace products times the actual vacuum supply a trial in each of the
seven nontrivial center characters. With explicit constants c>0 and beta0,

\[
0<1-\frac{\lambda_{\chi,0}}{\lambda_0}
\le\frac{54\pi^2}{\beta}e^{-c\sqrt\beta}
                  +2^{15/2}e^{-\beta/256},\qquad\beta\ge\beta_0.
\]

This is an actual relative-gap upper estimate, quantitative beyond SK6's o(h).
It does not identify the true tunneling rate or prove a matching lower bound.
It remains a fixed one-site non-Abelian graph result; no growing-lattice
spatial gluing or target four-dimensional refinement estimate has been paid.
The barrier, weight, seven trials and their consequences are one event.
