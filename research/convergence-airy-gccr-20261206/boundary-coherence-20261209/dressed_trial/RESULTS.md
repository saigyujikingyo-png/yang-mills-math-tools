# DT — correlated thermal trials on original continuous-group graphs

Date: 2026-12-09. Base: `e1a424c19cc205fcf4473c560eec08178b52f046`.

**Status: PROVED-DRAFT.** The numerical comparisons are separately
**NUMERICAL-DIAGNOSTIC**. No independent external audit, Lean verification,
interval spectrum, or four-dimensional Wilson Gibbs experiment was performed.

Named target: `P1-ACTUAL-THERMAL-BOUNDARY-DRESSED-GLUING`. These results pay
correlated trial construction and full deflation on connected original
finite graphs. They do not pay the target four-dimensional infrared gate.
The order of limits in the growing-strip results is explicitly
`beta -> infinity at fixed b`, followed by `b -> infinity`.

**Late concurrent deduplication:** incoming
`d40e0478e61623c76158b1da538c68f610002103`, ETD40-BDR R3, independently
constructs a compact correlated two-face trial with actual Gram Rayleigh
fraction tending to one. DT1 is therefore a valid independent reconstruction
with **zero new event credit**. Its full deflation limit follows directly
from that result and the inherited spectrum; it is not recounted. DT2 and
DT3 retain two new events: their adjacent original cells share electric
edges, unlike the separable root-identified cell control of incoming R4.
The initial five-event subtask aim is not met; final new count two, shortfall
three. No result is deleted or relabeled as external review.

## 1. Actual graph, law, and inherited input

Consider the seven-link graph of two squares sharing an edge. All seven
electric factors and both magnetic factors are kept. Write the two outer
length-three path holonomies as P,Q and the shared link as C, with all
three paths oriented between the same endpoints. The rooted gauge
coordinates are A=PC^-1 and B=QC^-1. The physical Hilbert space is

\[
 \mathcal H=L^2(SU(2)^2,dA\,dB)^{\operatorname{Ad}SU(2)}.
\]

Here and below Haar is probability Haar. Put `Re U = Tr U / 2`,
`d(U)=1-Re U`, and write the quaternion vector part as `v(U)`.
The normalized electric density and actual operators are

\[
 p_\beta(U)=e^{\beta\operatorname{Re}U}/F_0(\beta),\qquad
 c_n(\beta)=I_{n+1}(\beta)/I_1(\beta),
\]
\[
 k_\beta((A,B),(A',B'))=
 \int p_\beta(Z)p_\beta^{*3}(A'ZA^{-1})
                         p_\beta^{*3}(B'ZB^{-1})\,dZ,
\]
\[
 m_\beta=e^{-\beta(d(A)+d(B))/2},\quad
 \mathsf A_\beta=m_\beta K_\beta m_\beta,
 \quad \mathsf G_\beta=K_\beta^{1/2}m_\beta^2K_\beta^{1/2},
 \quad V_\beta=K_\beta^{1/2}m_\beta.
\tag{1.1}
\]

Only a single common scalar has been removed from the transfer operator.
Every Rayleigh fraction below uses the actual Perron root of that same
operator. The spin-network kinetic eigenvalues are exactly
`c_n^3 c_m^3 c_l`, with the complete triangle/parity constraints on n,m,l.
No electric or magnetic interactions have been deleted.

The incoming ETD38 SC6 and the duplicate PST20 T5 prove, on the **complete
physical Hilbert space**, that the exact Haar rescaling gives
Hilbert--Schmidt convergence to

\[
 T_\Sigma(x,y)=\varphi_\Sigma(y-x)e^{-(|x|^2+|y|^2)/4},
 \qquad
 \Sigma=\begin{pmatrix}4&1\\1&4\end{pmatrix}\otimes I_3.
\tag{1.2}
\]

We inherit that result and count it as **zero new events**. Its full
high-representation tail is not replaced here by a numerical cutoff.
See [T5 at the pinned base](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/e1a424c19cc205fcf4473c560eec08178b52f046/research/convergence-airy-gccr-20261206/physical-source-transport-twenty-20261209/physical_time/T5-CONNECTED-TWO-FACE-MEHLER.md).

For a scalar covariance sigma, the normalized Gaussian kernel has
vacuum precision and geometric eigenvalue ratio

\[
 s_\sigma=\frac12\sqrt{1+4/\sigma},\qquad
 \rho_\sigma=\frac{2}{\sigma+2+\sqrt{\sigma(\sigma+4)}}.
\tag{1.3}
\]

Completing the Gaussian integral proves that the vacuum wavefunction
is proportional to `exp(-s_sigma x^2/2)`. The eigenvalues are
`sqrt(rho_sigma) rho_sigma^n`. In (1.2) the variances are 3 and 5, each
of multiplicity three. Simultaneous conjugation removes the degree-one
vector modes, while the degree-two radial soft mode survives. Thus the
complete physical first ratio is `rho_3^2`. This too is inherited.

## 2. DT1: a concrete correlated compact-group vacuum trial

The obstacle left by the known spectrum is constructive: an independent
neutral vacuum is the wrong vector, and independent face dressing does
not reproduce the shared-edge covariance. Merely knowing the limiting
eigenvalue does not identify an actual globally defined SU(2) trial.

Set

\[
 s_3=\tfrac12\sqrt{7/3},\qquad s_5=\tfrac3{2\sqrt5},\qquad
 s_d=(s_3+s_5)/2,\qquad s_o=(s_5-s_3)/2<0,
\]
\[
 \boxed{\displaystyle
 \phi_\beta(A,B)=Z_\beta^{-1/2}
 \exp\{-\beta[s_d(d(A)+d(B))+s_o v(A)\cdot v(B)]\}.}
\tag{DT1.1}
\]

This is a smooth physical function on the original compact configuration
space. Its coefficients are explicit; neither the unknown finite-beta
vacuum nor its Perron root occurs in its definition.

### Theorem DT1

Let

\[
 v_\beta=V_\beta\phi_\beta/\|V_\beta\phi_\beta\|,
 \quad \mu_\beta=\langle v_\beta,\mathsf G_\beta v_\beta\rangle,
 \quad Q_\beta=I-|v_\beta\rangle\langle v_\beta|.
\]

Then, on the full physical space,

\[
 \boxed{\frac{\mu_\beta}{\lambda_0(\mathsf G_\beta)}\longrightarrow1,\qquad
 \frac{\|Q_\beta\mathsf G_\beta Q_\beta\|}{\mu_\beta}
 \longrightarrow \rho_3^2=\frac{23-5\sqrt{21}}2.}
\tag{DT1.2}
\]

The corresponding trial phi_beta has Rayleigh fraction tending to one
for the actual configuration operator A_beta as well.

### Proof

First, the compact trial has a unique concentrating well. If
`Re U=cos theta`, then `|v(U)|=sin theta` and

\[
 |v(A)\cdot v(B)|\le\sin\theta_A\sin\theta_B
 \le d(A)+d(B).
\]

The last inequality follows from `sin^2 theta <= 2(1-cos theta)` and
`2sqrt(xy)<=x+y`. Consequently its exponent potential is at least
`s_5[d(A)+d(B)]`. This pays global compact-group tails, including the
neighborhood of the nontrivial center. Conjugation rotates both vector
parts by the same SO(3) rotation, so the dot product is physical.

Under `A=exp(i a.sigma/sqrt(beta))`, `B=exp(i b.sigma/sqrt(beta))`,
the potential beta times the bracket in (DT1.1) tends to

\[
 \tfrac12s_d(|a|^2+|b|^2)+s_o a\cdot b
 =\tfrac12x^TSx,
 \quad S=\tfrac12\sqrt{I+4\Sigma^{-1}}.
\]

Using the exact Haar Jacobian, coercivity gives Gaussian domination
of the rescaled trial and its square. Its normalization therefore
converges to the full Gaussian normalization, and the normalized vector
converges in L2 to the vacuum of (1.2). The inherited HS convergence
implies norm convergence and convergence of the simple Perron
projection. Thus the squared overlap with the **actual** A_beta vacuum
tends to one. Its Rayleigh fraction tends to one as well.

The factorization `A=V*V`, `G=VV*` pays the change of representation.
If Omega_A is a normalized Perron vector and
`Omega_G=V Omega_A/sqrt(lambda_0)`, then for any unit phi,

\[
 |\langle\Omega_G,V\phi/\|V\phi\|\rangle|^2
 =\frac{\lambda_0|\langle\Omega_A,\phi\rangle|^2}
        {\langle\phi,A\phi\rangle}
 \ge |\langle\Omega_A,\phi\rangle|^2.
\tag{2.1}
\]

It tends to one. The norm difference between its rank-one projector
and the true Perron projector tends to zero. Compressing the positive
normalized operator by these projectors changes its norm by at most
twice that projector difference. The actual complete second ratio
tends to rho_3^2, proving (DT1.2). No selected excitation, representation
cutoff, or independent-face normalization was substituted. QED.

This proves an actual replacement for the failed neutral trial on this
connected graph. It does **not** supply a beta-uniform rate, a growing
three-dimensional block, or a non-Abelian infrared mechanism.

## 3. Original strip graphs and their paid fixed-graph limit

Let Gamma_b be a one-plaquette-wide open rectangular strip of b squares:
`2(b+1)` vertices, `3b+1` original links, and b magnetic faces. Orient
faces consistently. A spanning tree consists of all bottom horizontal
links and all vertical links. Gauge-fixing this tree gives b top-link
holonomies H_i, each being the corresponding face holonomy transported
to the common root. Haar is product Haar, with residual simultaneous
conjugation. All original link factors remain in the kernel.

For clarity, one may define the rooted kinetic kernel exactly by
integrating the original product kernel over the gauge variables at
all nonroot vertices:

\[
 k_{\beta,b}(H,H')=
 \int\prod_{e=(u,v)}p_\beta\bigl(s(H)_e^{-1}
              g_u s(H')_e g_v^{-1}\bigr)
       \prod_{v\ne o}dg_v,\qquad g_o=I.
\tag{3.1}
\]

Here s sets tree links to I and inserts the rooted holonomies on the
remaining links. This is the compression of the original positive
electric operator to functions invariant under the nonroot gauge group;
restriction to the residual root singlets is the original physical
space. It is not an independent-face convolution.

### Fixed-b complete operator lemma

For each fixed b, the exact Haar-rescaled magnetic sandwich converges
in Hilbert--Schmidt norm to (1.2) with

\[
 \Sigma_b=(4I-A_b)\otimes I_3,
\tag{3.2}
\]

where A_b is the adjacency matrix of the b-vertex path. The limit holds
on the full physical singlet space. Its complete first physical ratio is

\[
 q_b=\rho_{\sigma_{\min,b}}^2\le(2-\sqrt3)^2,
 \qquad \sigma_{k,b}=4-2\cos\frac{k\pi}{b+1}\in(2,6).
\tag{3.3}
\]

**Proof with tails and normalization.** Drop the b nontree factors in
(3.1) after bounding each by `C beta^(3/2)`. The integral of the tree
factors is one: change from vertex gauge variables to the tree-edge
increments, a product-Haar change of variables. This proves
`k_beta,b <= C^b beta^(3b/2)`. The exact endpoint Haar square roots
cancel this beta power. The real magnetic factors and
`1-cos theta >= 2theta^2/pi^2` then dominate the complete rescaled
kernel by

\[
 C_b\exp[-(|x|^2+|y|^2)/\pi^2].
\tag{3.4}
\]

For the local limit, use the independent tree-edge increments as the
integration variables. Their rescaled normalized densities are bounded
by a fixed Gaussian, and each scaled nontree density is bounded. Products
of the finitely many increments linearize to sums. The original edge
increments are independent three-dimensional Gaussians of variance one.
If C is the oriented face-edge incidence matrix, their induced cycle
increments have covariance `CC^T`. The tree incidence minor is
unimodular, so the change of variables has unit Jacobian in the edge
coordinates. Each face has four edges, neighboring faces share one
with opposite signs, and nonneighbors share none. Hence `CC^T=4I-A_b`.
The normalized pushforward Gaussian is exactly `varphi_Sigma_b`;
no determinant or volume factor is omitted. Dominated convergence in
the tree increments and then in the square of the endpoint kernel
proves HS convergence. This controls every representation mode.

An orthogonal transform diagonalizes (3.2). It commutes with simultaneous
SO(3). The vacuum is a singlet, degree-one excitations are vectors, and
the radial degree-two state of the softest mode is a singlet. The full
Hermite basis shows that every other nonvacuum singlet has no larger
ratio. This proves (3.3). QED.

For b=2 an inversion of every other face changes the off-diagonal sign
and recovers (1.2). The added lemma above is used to pay actual growing
graph provenance, not as a separate event for reciting Mehler spectra.
Its constants depend on b. It does not justify a joint `b=b(beta)` limit.

## 4. DT2: logarithmic spatial range suffices for correlated strip trials

The exact limiting vacuum precision is a dense matrix:

\[
 S_b=f(4I-A_b),\qquad f(t)=\tfrac12\sqrt{1+4/t}.
\]

The obstacle is to approximate that vacuum by an explicitly local compact
trial without an extensive loss of Rayleigh mass. A pointwise error per
face does not solve this problem.

The following positive Stieltjes representation is elementary:

\[
 f(t)=\frac12+\frac1{2\pi}\int_0^4
             \frac{\sqrt{(4-s)/s}}{t+s}\,ds,\qquad t>0.
\tag{4.1}
\]

Substitute `s=4sin^2 u`, or evaluate the elementary integral, to verify
(4.1). Define the fully specified range-L precision

\[
 S_{b,L}=\frac12I+\sum_{k=0}^L a_k A_b^k,\qquad
 a_k=\frac1{2\pi}\int_0^4
       \frac{\sqrt{(4-s)/s}}{(4+s)^{k+1}}\,ds>0.
\tag{4.2}
\]

Its entries vanish beyond graph distance L. The Neumann remainder and
`||A_b||<=2` give

\[
 \boxed{\|S_b-S_{b,L}\|\le\delta_L=C_0\,2^{-L-1},
 \qquad C_0=(\sqrt3-1)/2.}
\tag{4.3}
\]

Indeed the integrated remainder is at most
`2^(-L-1) (2pi)^(-1) integral_0^4 sqrt((4-s)/s)/(2+s) ds`,
which is the claimed constant. All coefficients and row sums are paid:

\[
 (S_{b,L})_{ii}\ge1/2,\quad S_{b,L}\text{ is entrywise nonnegative},
 \quad\max_i\sum_j(S_{b,L})_{ij}\le f(2)=\sqrt3/2.
\tag{4.4}
\]

Consequently each diagonal exceeds its off-diagonal row sum by at least
`kappa_0=1-sqrt(3)/2>0`. Also every eigenvalue p of S_b,L is at least
1/2: in the resolvent expansion the finite geometric sum
`sum_(k=0)^L z^k` is positive for `|z|<=1/2`. This observation is about
eigenvalues, separately from entrywise positivity.

Define an actual gauge-invariant compact trial

\[
 \phi_{\beta,b,L}=Z_{\beta,b,L}^{-1/2}e^{-\beta W_{b,L}},
\]
\[
 W_{b,L}(H)=\sum_i(S_{b,L})_{ii}d(H_i)
     +\sum_{i<j}(S_{b,L})_{ij}v(H_i)\cdot v(H_j).
\tag{4.5}
\]

The tree transports in H_i are part of its definition; their relative
phases have not been discarded. The interaction range refers to the
rooted face coordinates. In original links the relative transports run
along the chosen spanning tree; no claim of a gauge-independent tensor
factorization is made. Equations (4.4) and the compact inequality in
DT1 give `W_b,L >= kappa_0 sum_i d(H_i)`. Thus the trial is globally
coercive on the original compact group and converges under exact Haar
rescaling to the Gaussian of precision S_b,L.

Because S_b,L commutes with S_b, let s_j,p_j be their simultaneous
eigenvalues. Direct Gaussian integration gives their squared vacuum
overlap

\[
 F_{b,L}=\prod_{j=1}^b
     \left(\frac{2\sqrt{s_jp_j}}{s_j+p_j}\right)^3.
\tag{4.6}
\]

Put `t_j=(p_j-s_j)/(p_j+s_j)`. We have `s_j+p_j>=1` and
`|t_j|<=delta_L`. Since `1-(1-t^2)^(3/2)<=3t^2`, the elementary
product inequality proves

\[
 \boxed{1-F_{b,L}\le3b\delta_L^2
             =3bC_0^2\,4^{-L-1}.}
\tag{4.7}
\]

This is a complete-wavefunction bound, not a list of local marginals.
No independence of the interacting face variables is assumed; the
normal-mode change of variables diagonalizes the exact coupled limit.

### Full deflation, with actual Perron denominator

For any positive operator H with simple top lambda_0, true nonvacuum
ratio q, and unit trial w with squared vacuum overlap F,

\[
 H/\lambda_0\le qI+(1-q)P_\Omega,\quad
 \langle w,Hw\rangle/\lambda_0\ge F,
\]
\[
 \frac{\|(I-P_w)H(I-P_w)\|}{\langle w,Hw\rangle}
 \le q+\frac{1-F}{F}.
\tag{4.8}
\]

The first inequality follows by spectral decomposition; on w-perp the
norm of the compressed P_Omega is `1-F`. Dividing by the actual Rayleigh
lower bound proves the second display. This elementary acceptance
inequality itself is not counted as a new result.

Use the original actual factorization V_beta,b and define
`v_beta,b,L=V_beta,b phi_beta,b,L/||V_beta,b phi_beta,b,L||`.
Equation (2.1) improves its vacuum overlap relative to that of phi.
The full strip HS lemma therefore transfers (4.7)--(4.8) to the actual
Gram operator in the fixed-b cold limit. Choose explicitly

\[
 L(b)=\max\{0,\lceil\log_4(6bC_0^2)\rceil\}.
\tag{4.9}
\]

Then `3bC0^2 4^(-L-1)<=1/8`, and the new constructive statement is

\[
 \boxed{\sup_{b\ge1}\limsup_{\beta\to\infty}
 \frac{\|Q_{\beta,b,L(b)}\mathsf G_{\beta,b}Q_{\beta,b,L(b)}\|}
      {\langle v_{\beta,b,L(b)},\mathsf G_{\beta,b}v_{\beta,b,L(b)}\rangle}
 \le(2-\sqrt3)^2+\frac17<0.215.}
\tag{DT2}
\]

The trial uses a **logarithmically increasing range** and the full
shared-link covariance. The exact Perron normalization and every
nonvacuum mode are included. The supremum is **outside** the fixed-b
limsup; no uniform beta threshold is asserted.

## 5. DT3: any fixed range in this trial family loses Rayleigh mass

The preceding range growth pays a real obstruction. Fix a finite L in
(4.2), rather than allowing it to grow. Set

\[
 a(\theta)=2\cos\theta,\quad
 s(\theta)=f(4-a(\theta)),\quad
 p_L(\theta)=\tfrac12+\sum_{k=0}^L a_k a(\theta)^k,
\]
\[
 t_L=(p_L-s)/(p_L+s),\quad r(\theta)=\rho_{4-a(\theta)}.
\]

The precision difference is nonzero on a set of positive measure:
f(4-a) is not a polynomial in a. In particular the exact Neumann
remainder is nonzero for `0<a<2`.

The Gaussian squeezed-vacuum moment, proved by direct Gaussian
integration or the even-Hermite generating series, is

\[
 \langle\phi_p,(T_\sigma/\lambda_0)^q\phi_p\rangle
 =\sqrt{\frac{1-t^2}{1-\rho_\sigma^{2q}t^2}},
 \qquad t=(p-s_\sigma)/(p+s_\sigma),\quad q=1,2.
\tag{5.1}
\]

The exact Gram trial is obtained by V, not by simply reusing the
configuration trial. Its Rayleigh fraction is consequently the ratio
of these two moments. On the b-face strip its cold limit is

\[
 R_{G,b,L}=\prod_{j=1}^b
 \left(\frac{1-\rho_{\sigma_j}^2t_j^2}
              {1-\rho_{\sigma_j}^4t_j^2}\right)^{3/2}.
\tag{5.2}
\]

This distinction matters: Gram filtering reduces the mismatch but does
not remove an extensive mismatch. Taking the Riemann sum gives

\[
 \boxed{R_{G,b,L}=e^{-c_L b+o(b)},\quad
 c_L=\frac3{2\pi}\int_0^\pi
 \log\frac{1-r(\theta)^4t_L(\theta)^2}
          {1-r(\theta)^2t_L(\theta)^2}\,d\theta>0.}
\tag{DT3.1}
\]

For any unit vector w and positive H, the elementary rank-one deflation
lower bound is `||Q_w H Q_w|| >= lambda_0-<w,Hw>` (trivial if the
right side is zero). Indeed `H>=lambda_0 P_Omega`, the compressed
Perron projector has norm `1-|<w,Omega>|^2`, and
`<w,Hw>>=lambda_0 |<w,Omega>|^2`. Applying it
to the actual Gram trial and then taking the paid fixed-b cold limit
proves

\[
 \boxed{\lim_{b\to\infty}\liminf_{\beta\to\infty}
  \frac{\|Q_{\beta,b,L}\mathsf G_{\beta,b}Q_{\beta,b,L}\|}
       {\langle v_{\beta,b,L},\mathsf G_{\beta,b}v_{\beta,b,L}\rangle}
 =+\infty.}
\tag{DT3.2}
\]

At the same time the true cold physical ratio is uniformly at most
`(2-sqrt(3))^2`. This is a counterexample to keeping L fixed in this
explicit thermal trial family, **not** a theorem excluding every
possible finite-range ansatz. It also does not assert failure of the
actual Yang--Mills mass gap. The new content is the explicit actual
connected-graph family and its paid extensive error; the general
rank-one lower bound is inherited and contributes zero event credit.

## 6. Scope controls and the remaining physical input

**U(1).** Replacing each SU(2) rotor by U(1) changes the tangent-space
multiplicity from three to one, and residual conjugation is trivial.
The same original tree integration yields Sigma_b. The first ratio is
rho_(sigma_min), not its square. The same logarithmic range is sufficient
and (4.8) gives `q_cert <= 2-sqrt(3)+1/7 < 0.411`. Fixed L still gives
exponential Rayleigh loss, with the factor 3 removed from c_L. Thus the
construction repairs a correlated vacuum problem shared with Abelian
models; it is not a confinement discriminator.

**Massive Gaussian.** The coupled Gaussian kernels used above already
have `sigma in [2,6]` and a uniform positive oscillator gap, while any
fixed L loses the joint Rayleigh mass exponentially. This explicitly
checks ETD39's warning that a good physical gap does not imply good
independent or fixed-accuracy vacuum gluing. Logarithmic range repairs
this particular covariance loss. The normal-mode calculation accounts
for the complete massive Gaussian spectrum.

**Widening Maxwell normal-form control.** To see the missing long-scale
input explicitly, replace the path adjacency in the Gaussian comparison
by the adjacency of an N-by-N square array. Its soft covariance eigenvalue
is `sigma_min=8 sin^2(pi/(2(N+1)))`, which tends to zero. The U(1) first
ratio is rho_(sigma_min), and even after imposing SU(2)'s Gaussian singlet
selection the first ratio is rho_(sigma_min)^2; both tend to one. Thus
the singlet selection alone does not remove the soft Maxwell modes.
The uniform spectral interval `[2,6]`, the constant C0 in (4.3), and the
compact diagonal-dominance argument no longer apply. This is an explicit
Gaussian control of the proposed mechanism, not a paid comparison to
the full non-Abelian growing-volume Wilson operator.

**Electric and neutral scope.** Gamma_b is an open simply connected
filled strip. It has no periodic electric winding sectors. All physical
spin networks and all intertwiners of this graph are included, but it
does not represent the complete physical/electric space of a periodic
three-dimensional spatial lattice. Adding flat torons or long-wavelength
spatial modes would change the limit and is not paid here.

**Unpaid joint limit.** (3.4), local linearization, and the HS convergence
rate have constants depending on b. DT2 cannot be read as
`limsup_beta sup_b`, nor as a statement for a target path b=b(a).
The width-one geometry has a transverse Dirichlet mass: its covariance
eigenvalues stay above two. This is absent in the full infrared problem.

The next genuine mathematical input is a comparison for a target
three-dimensional block, with b and beta growing along the physical
refinement, which both (i) controls its correlated boundary vacuum at
the **global** precision needed for a useful Rayleigh fraction and
(ii) bounds the complete fixed-positive-physical-time nonvacuum
propagator, including required electric sectors. Neither input follows
from the trial construction or from its finite-graph full-tail limit.
