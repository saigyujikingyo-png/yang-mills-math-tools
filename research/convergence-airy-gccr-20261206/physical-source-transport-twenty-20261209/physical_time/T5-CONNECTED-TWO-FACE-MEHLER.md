# T5 — an actual shared-link two-face spectral limit

**Final novelty status: WITHDRAWN-CONCURRENT-DUPLICATE (zero event credit).**
The same complete operator limit is proved in incoming ETD38 SC6 section 5.
This valid proof draft is preserved as a same-team reconstruction; see
`LATE-INTAKE-ETD38.md`.

**PROVED-DRAFT.** The graph consists of two adjacent squares sharing one
edge: seven original spatial links, six vertices, two magnetic faces.
All original factors of this graph are retained. It is the connected
finite graph of ETD36 R4, not a periodic three-dimensional spatial torus.

## Theorem T5.1

For the original isotropic SU(2) physical transfer A_beta on this graph,
with normalized per-link electric factors and unshifted magnetic
multiplier, the complete first nonvacuum ratio satisfies

\[
 \boxed{\lim_{\beta\to\infty}\frac{\lambda_1(A_\beta)}{\lambda_0(A_\beta)}
 =\left(\frac{5-\sqrt{21}}2\right)^2
 =\frac{23-5\sqrt{21}}2\approx0.0435607626.} \tag{T5.1}
\]

The strict inequality from one is a finite-graph conclusion. No statement
about an isotropic four-dimensional refinement limit follows.

## 1. Exact common latent rotor, before approximation

Collapse the degree-two vertices of the two length-three outer paths.
Let their holonomies be P,Q, and let C be the shared length-one path,
all oriented between the same two endpoints. The two face holonomies
may be chosen as `A=P C^-1`, `B=Q C^-1`; reversing the orientation of
one physical face leaves its real trace unchanged. Spanning-tree gauge
reduction gives probability Haar `dA dB` and simultaneous conjugation
invariance. The kinetic convolution of each length-three path is exactly
`p_beta^{*3}`, while that of the shared path is `p_beta`.

For a physical function F(A,B), the exact kernel is therefore

\[
 k_\beta((A,B),(A',B'))=
 \int p_\beta(Z)
 p_\beta^{*3}(A'ZA^{-1})
 p_\beta^{*3}(B'ZB^{-1})\,dZ. \tag{T5.2}
\]

To verify it directly, use the old gauge C=I and set
`C'=Z,P'=A'Z,Q'=B'Z` in the product of the three path transition
kernels. Haar invariance gives `dP' dQ' dC'=dA' dB' dZ`.
This retains the shared variable Z once; replacing it by two independent
variables would change the model.

The kernel is symmetric and positive definite. Equivalently the kinetic
operator is the product of the two commuting individual central
convolutions and a simultaneous-right convolution. The latter has
nonnegative character multipliers in every tensor representation. On
the physical simultaneous-conjugation subspace, its spin-network
eigenvalues are exactly

\[
 c_n(\beta)^3 c_m(\beta)^3 c_l(\beta),\quad
 |n-m|\le l\le n+m,\quad n+m+l\text{ even}.
\]

This is the inherited ETD36 basis, now used to check the exact kernel,
not an independent-face product. The finite-graph gauge and intertwiner
construction is also established in Baez, gr-qc/9411007v1, section 2.

The true magnetic half multiplier is
`M_beta=exp[beta(Re A+Re B)/2]`. Removing the common scalar exp(2beta)
from the full transfer replaces it by

\[
 m_\beta(A,B)=
 \exp[-\beta\{(1-\operatorname{Re}A)+(1-\operatorname{Re}B)\}/2]
\]

on each endpoint. Nothing is separately renormalized by a face or sector.

## 2. Coupled six-dimensional limit

Set `A=exp(i a.sigma/sqrt(beta))`, `B=exp(i b.sigma/sqrt(beta))`,
and similarly at the other endpoint. Rescale Z by z/sqrt(beta) in
T5.2. T4's fixed-convolution local limit gives the normalized Euclidean
transition density

\[
 \int_{\mathbb R^3}\varphi_1(z)
 \varphi_3(a'-a+z)\varphi_3(b'-b+z)\,dz
 =\varphi_\Sigma((a',b')-(a,b)),
\]

\[
 \Sigma=\begin{pmatrix}4&1\\1&4\end{pmatrix}\otimes I_3. \tag{T5.3}
\]

The off-diagonal covariance is the original shared edge. Orientation
conventions can change its sign but not its eigenvalues 3 and 5.

Unitary rescaling by the two exact Haar Jacobians embeds the operator
in L2(R6). Its kernel converges to

\[
 G_\Sigma(x,y)=\varphi_\Sigma(y-x)
                 e^{-(|x|^2+|y|^2)/4}. \tag{T5.4}
\]

This is again Hilbert--Schmidt convergence, not just a pointwise limit.
Indeed `p_beta^{*3}<=C beta^(3/2)` and `int p_beta=1`, so
`k_beta<=C beta^3`. The two rescaled endpoint Haar square roots cancel
that beta^3. The exact magnetic factors give the integrable domination

\[
 |\widetilde A_\beta(x,y)|
 \le C e^{-(|x|^2+|y|^2)/\pi^2}.
\]

For the pointwise local limit, T4's Gaussian bound on the rescaled Z
density dominates the entire Z integral and both other scaled factors
are bounded. Thus dominated convergence applies first to the latent
integral and then to the square of the complete endpoint kernel.

Simultaneous conjugation becomes the same SO(3) rotation on a and b.
The unitary rescaling and the orthogonal change of variables below
commute with this action, so convergence holds on the full physical
singlet space. This explicitly controls high spin modes that increase
with beta.

## 3. Physical spectrum, including the mixed singlets

Use `x_+=(a+b)/sqrt2`, `x_-=(a-b)/sqrt2`. The kinetic variances are
sigma_+=5 and sigma_-=3, while the magnetic quadratic form remains the
identity. The Gaussian operator factors into two three-dimensional
Mehler operators. Define

\[
 \rho_3=(5-\sqrt{21})/2,\qquad
 \rho_5=(7-3\sqrt5)/2,\qquad 0<\rho_5<\rho_3<1.
\]

Its ground eigenvalue is `(rho_3 rho_5)^(3/2)`. A Hermite state with
degrees r in x_- and s in x_+ has relative eigenvalue `rho_3^r rho_5^s`.
There is no physical degree-one state, because each coordinate triple
is a nontrivial SO(3) vector. At total degree two the singlets include
the centered `|x_-|^2`, centered `|x_+|^2`, and the mixed `x_-.x_+`.
Their respective ratios are

\[
 \rho_3^2,\qquad\rho_5^2,\qquad\rho_3\rho_5.
\]

Every state at higher total degree has ratio at most rho_3 squared.
The soft radial singlet attains that value. Completeness of the Hermite
basis, followed by SO(3) averaging, proves that this is the complete
first physical excitation, not merely one variational trial. The
positive ground eigenvalue and the compact norm limit prove T5.1.

## 4. What has changed, and what remains open

The actual shared-link coupling changes the limiting gap from the
single-face value `rho_4^2` to `rho_3^2`. Treating the two faces as
independent would miss precisely this soft relative mode. This pays
a real connected magnetic test, with the original Gauss projection,
true Perron denominator and all representation modes.

For U(1), simultaneous conjugation is trivial. The same exact latent
integration gives the two real oscillator modes with covariance
[[4,1],[1,4]], and the limiting first ratio is rho_3, also below one.
Thus even this connected local spectral certificate cannot distinguish
the required non-Abelian infrared confinement mechanism. Its SU(2)
singlet selection is real kinematics, not a raw gauge-coordinate lock.

In a growing spatial lattice there are flat holonomy directions and
soft spatial modes absent from this two-face graph. Neither the
nondegenerate finite-graph magnetic well nor the fixed number of
convolutions used in the proof is uniform in that limit. The next
physical input remains the complete interacting spatial residual or
the source-admissible signed propagator at fixed physical time.
