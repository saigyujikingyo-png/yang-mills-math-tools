# DV2 — a paid dressing depth on the connected original Wilson rectangle

2026-12-09. **PROVED-DRAFT**, conditional only on the explicitly inherited
SK1/SK2 fixed-graph Hilbert–Schmidt theorem and spectrum. This is a new
actual-state return after DV1, not a new discovery of the Gaussian spectrum
or Mehler products. The simultaneous
[IG2](../infrared_gaussian/IG2-INTEGRATED-SLAB-DEPTH.md) workstream supplied
the Gaussian projection formulas; that algebra is credited there, not twice.

**Scope throughout:** the connected L by L planar square complex with free
spatial boundary, every original edge and face present, isotropic continuous
SU(2) Wilson links, complete physical Gauss space, and the sequential limit
beta to infinity at each fixed L followed by L to infinity. This is not a
subsystem marginal of the four-dimensional torus. No joint beta~log L estimate
is proved.

## 1. The question left by the useful two-face trial

DV1's exact one-step trial G_beta1/||G_beta1|| repairs the true Perron
denominator on the shared-edge two-face graph. It is tempting to regard that
as a local building block with a uniform cost. Incoming SK2 already proves
that the *full connected* rectangle has a soft collective mode. The new
question is therefore about the constructed trial itself: how many exact
Wilson dressing layers are needed before it has a nonvanishing true-vacuum
reserve at a propagation time proportional to the spatial diameter?

This question has both a positive and a negative answer below. A bounded or
subdiameter depth fails. A specified diameter-order depth supplies a uniform
full-deflation reserve in the sequential cold family. The physical size/time
dependence and the order of limits are essential.

## 2. Actual finite-depth trial and the constant-seed issue

On the original physical space put

\[
A_\beta=M_\beta K_\beta M_\beta=V_\beta^*V_\beta,
\quad G_\beta=V_\beta V_\beta^*,\quad
V_\beta=K_\beta^{1/2}M_\beta,
\quad M_\beta=e^{-\beta\sum_p(1-W_p)/2}.
\]

All magnetic and kinetic factors are actual Wilson ones. Let lambda_beta be
their common Perron root and define, for integers n>=1, N>=1,

\[
v_{n,\beta}=\frac{G_\beta^n1}{\|G_\beta^n1\|},\qquad
F_{n,\beta}=|\langle\Omega_{G,\beta},v_{n,\beta}\rangle|^2,
\]

\[
R_{n,N,\beta}=
\frac{\langle v_{n,\beta},G_\beta^N v_{n,\beta}\rangle}{\lambda_\beta^N}.
\tag{2.1}
\]

The constant vector is a legitimate physical vector at every compact finite
graph. It is not a normalized L2 vector after a naive infinite Euclidean
chart limit; applying an operator limit to it without a normalization argument
would be invalid. The following exact identities pay that issue:

\[
G_\beta^n1=V_\beta A_\beta^{n-1}M_\beta1,
\quad
\|G_\beta^n1\|^2=\langle M_\beta1,A_\beta^{2n-1}M_\beta1\rangle,
\tag{2.2}
\]

\[
R_{n,N,\beta}=
\frac{\langle h_\beta,A_\beta^{2n+N-1}h_\beta\rangle}
{\lambda_\beta^N\langle h_\beta,A_\beta^{2n-1}h_\beta\rangle},
\]

\[
F_{n,\beta}=
\frac{\lambda_\beta^{2n-1}|\langle h_\beta,\Omega_{A,\beta}\rangle|^2}
{\langle h_\beta,A_\beta^{2n-1}h_\beta\rangle},
\qquad h_\beta=M_\beta1/\|M_\beta1\|.
\tag{2.3}
\]

They follow from K_beta^{1/2}1=1 and G_beta V_beta=V_beta A_beta. They do not
use a positive convolution kernel for the Wilson spectral square root, do
not use the unknown vacuum to construct the state, and do not replace any
original face by an independent reference.

In actual planar rooted face coordinates, Haar is a product measure and the
magnetic action is the sum of the L^2 original face deficits (the inherited
SK2 coordinate construction). Consequently h_beta has the normalized
Gaussian chart limit exp(-|x|^2/4). Its global domination is exactly the
positive magnetic Gaussian domination used in SK1. The complete A_beta
operator and its Perron projection converge in norm. For fixed L,n,N, every
numerator and denominator in (2.3) therefore converges, and the limiting
denominators are strictly positive. This justifies the actual-group passage
for the seed and every representation tail.

## 3. Complete mode product of the actual trial

The inherited SK2 loop covariance is the complete dual Dirichlet matrix.
Its parameters and per-coordinate normalized oscillator ratios are

\[
\mu_{jk}=4\sin^2\frac{j\pi}{2(L+1)}
          +4\sin^2\frac{k\pi}{2(L+1)},\quad
\epsilon_{jk}=2\operatorname{arsinh}(\sqrt{\mu_{jk}}/2),
\quad \rho_{jk}=e^{-\epsilon_{jk}},\quad 1\le j,k\le L.
\tag{3.1}
\]

There are three real color components per mode. The simultaneous SO(3)
projection is retained. The ground vector and the actual trial limit are
invariant, so their scalar products equal their scalar products in the full
coordinate Gaussian space. This is **not** an identification of the physical
heat trace with a full Fock partition function. The physical first excitation
is degree two, which is why its ratio is rho_11^2.

For one real Gaussian coordinate, the Gram companion to a magnetic/kinetic
transfer has ground width gamma_G=2/sqrt(mu(mu+4)). Its normalized n-step
image of 1 has width gamma_G tanh(n epsilon). Completing the square or
iterating Mehler's kernel gives its vacuum-overlap squared
sqrt(1-exp(-4n epsilon)). The exact Rayleigh fraction after N additional
steps is sqrt((1-exp(-4n epsilon))/(1-exp(-(4n+2N)epsilon))). These formulas
can equivalently be evaluated using only (2.3) and the A Gaussian kernel;
no convergence theorem for the actual Wilson K_beta^{1/2} kernel is invoked.

Taking all coordinates, (2.3) proves the actual compact-group limits

\[
\boxed{F_{n,\beta}\longrightarrow F_{L,n}:=
\prod_{j,k=1}^L(1-e^{-4n\epsilon_{jk}})^{3/2},}
\tag{3.2}
\]

\[
\boxed{R_{n,N,\beta}\longrightarrow R_{L,n,N}:=
\prod_{j,k=1}^L
\left[\frac{1-e^{-4n\epsilon_{jk}}}
{1-e^{-(4n+2N)\epsilon_{jk}}}\right]^{3/2}.}
\tag{3.3}
\]

All modes and their common normalization are included. The formula has not
been reduced to a fixed set of low oscillator levels. In particular

\[
F_{L,n}\le R_{L,n,N}\le1,
\qquad q_{L,N}^{\rm cold}=e^{-2N\epsilon_{11}}.
\tag{3.4}
\]

The exact complete physical deflation inequality, for every beta, is

\[
\frac{\|P_{v_n}G_\beta^NP_{v_n}\|}
{\langle v_n,G_\beta^Nv_n\rangle}
\le
\frac{q_\beta^N+(1-q_\beta^N)(1-F_{n,\beta})}
{R_{n,N,\beta}},
\tag{3.5}
\]

where q_beta=lambda_1/lambda_beta is the full physical ratio. Its cold limit
is already known from SK2. This is a paid numerical bound for an explicitly
constructed actual trial, not an unevaluated acceptance condition.

## 4. A bounded dressing depth fails on the connected graph

Since 0<mu_jk<8, every rho_jk is at least

\[
\rho_8=5-2\sqrt6>0.
\]

At any fixed n,

\[
F_{L,n}\le(1-\rho_8^{4n})^{3L^2/2}\longrightarrow0.
\tag{4.1}
\]

The one-step Rayleigh denominator also decays exponentially in the number
of faces:

\[
R_{L,n,1}\le
\left[\frac{1-\rho_8^{4n}}{1-\rho_8^{4n+2}}\right]^{3L^2/2}
\longrightarrow0.
\tag{4.2}
\]

To check the monotonicity used here, set t=rho^2. The factor is
(1-t^{2n})/(1-t^{2n+1})=1-1/(sum_{r=0}^{2n}t^{-r}), which decreases on
0<t<1. For any N>=1, R_{L,n,N}<=R_{L,n,1}. These statements concern the
complete connected original-Wilson cold limits, not a product of independent
filled cells.

There is a sharper physical-time obstruction. Suppose

\[
\frac{n_L}{L+1}\to0,\qquad \frac{N_L}{L+1}\to\tau>0.
\]

The inherited exact soft parameter gives
epsilon_11~pi sqrt(2)/(L+1). Already its single factor in (3.2)–(3.3) shows

\[
\boxed{F_{L,n_L}\to0,\qquad R_{L,n_L,N_L}\to0,}
\tag{4.3}
\]

while the true complete physical ratio tends to
exp(-2tau pi sqrt(2))<1. Thus the trial denominator can fail even when the
full propagator has a strict reserve at this geometry-scaled time.

For any positive operator H and unit v, its full orthogonal compression is
at least lambda_0(H)-<v,Hv>. With H=G_beta^{N_L}, this gives the actual
certificate obstruction

\[
\frac{\|P_vG_\beta^{N_L}P_v\|}{\langle v,G_\beta^{N_L}v\rangle}
\ge\frac1{R_{n_L,N_L,\beta}}-1.
\tag{4.4}
\]

The lower bound diverges in the stated sequential limit. A subdiameter
number of exact dressing steps is insufficient for this trial family.

## 5. A constructive diameter-order depth succeeds, with an all-mode bound

Take explicitly

\[
n_L=N_L=\left\lceil\frac{L+1}{2}\right\rceil.
\tag{5.1}
\]

We bound the complete product uniformly in L, without discarding its tail.
For 1<=j,k<=L, sin(j pi/[2(L+1)])>=j/(L+1), and
asinh(x)/x is decreasing for x>0. Since sqrt(mu)/2<=sqrt(2),

\[
\epsilon_{jk}\ge
\kappa\frac{\sqrt{j^2+k^2}}{L+1},\qquad
\kappa=\sqrt2\operatorname{arsinh}\sqrt2.
\tag{5.2}
\]

Put A=2kappa and u=exp(-A/sqrt(2))=(sqrt(3)-sqrt(2))^2. Then
4n_L epsilon_jk>=A sqrt(j^2+k^2). Using
-log(1-z)<=z/(1-z), j^2+k^2>=(j+k)^2/2, and the complete infinite geometric
sum,

\[
-\log F_{L,n_L}\le
B:=\frac{3}{2(1-e^{-A\sqrt2})}
\left(\frac{e^{-A/\sqrt2}}{1-e^{-A/\sqrt2}}\right)^2
=\frac{3u^2}{2(1-u^2)(1-u)^2}.
\tag{5.3}
\]

Consequently

\[
F_{L,n_L}\ge e^{-B}=:p_0=0.9810453044121\ldots,
\quad R_{L,n_L,N_L}\ge p_0,
\quad q_{L,N_L}^{\rm cold}\le u=0.1010205144336\ldots .
\tag{5.4}
\]

Insert these actual limits into (3.5). The numerator decreases with F and
increases with q. We obtain, for every L,

\[
\boxed{\limsup_{\beta\to\infty}
\frac{\|P_{v_{n_L,\beta}}G_\beta^{N_L}P_{v_{n_L,\beta}}\|}
{\langle v_{n_L,\beta},G_\beta^{N_L}v_{n_L,\beta}\rangle}
\le\frac{u+(1-u)(1-p_0)}{p_0}
=0.1203414321351\ldots<0.13.}
\tag{5.5}
\]

The strict rational target 0.13 does not rely on floating evaluation:
u<102/1000, B<2/100 and exp(-B)>1-B>98/100 yield

\[
\frac{u+(1-u)(1-p_0)}{p_0}
<\frac{0.102+0.898(0.02)}{0.98}<0.123<0.13.
\]

The inequalities u<.102 and B<.02 follow directly from (5.3), for example
sqrt(6)>2449/1000 gives u=5-2sqrt(6)<.102 and substitution of .102 into its
increasing positive rational expression bounds B<.02. All denominators are
positive. Thus (5.5) supplies a genuine complete deflation reserve for this
specified actual trial and connected Wilson family in its stated order.

This implies: for every fixed L there exists beta_0(L) such that the actual
full physical certificate is below .13 for beta>=beta_0(L). It does **not**
imply one beta_0 works for every L, and it supplies no bound on beta_0(L).
Writing sup_L limsup_beta is legitimate here; replacing it by a joint
refinement limit is not.

## 6. Fixed physical-depth limit and the missing infrared mass

More sharply, let n/(L+1)->c>0 and N/(L+1)->tau>0. Pointwise mode convergence
and the same summable majorant from (5.2) give

\[
F_{L,n}\to\prod_{j,k\ge1}
(1-e^{-4c\pi\sqrt{j^2+k^2}})^{3/2}>0,
\]

\[
R_{L,n,N}\to\prod_{j,k\ge1}
\left[\frac{1-e^{-4c\pi\sqrt{j^2+k^2}}}
{1-e^{-(4c+2\tau)\pi\sqrt{j^2+k^2}}}\right]^{3/2}>0.
\tag{6.1}
\]

This identifies the actual sequential dressing cost as a finite fraction of
the graph diameter. If a is a hypothetical spatial mesh and physical side
length is ell=a(L+1), the dressing extent is approximately c ell. The
physical propagation time is approximately tau ell. The associated true
ratio exp(-2pi sqrt(2) tau) depends on time/side-length. At fixed physical
time while ell grows, it tends to one. A boundary-induced finite-volume
oscillator reserve is not a positive infinite-volume physical mass.

The actual U(1) rectangle obeys the same full state-construction proof with
power 1/2 in the products and physical ratio exp(-N epsilon_11), because
there is no simultaneous-conjugation removal of degree one. Diameter-order
dressing works there too. This prevents interpreting (5.5) as non-Abelian
mass generation. A free noncontractible Wilson spectator has an electric
character ratio c_1^ell_loop->1 in the cold limit; its constant seed is already
the spectator vacuum, yet the full deflated spectrum remains slow. The
contractible filled disk hypothesis cannot hide such a mode. The parallel
infrared_gaussian workstream treats a genuinely massive Gaussian comparison,
the nonlocal vacuum covariance and extensive mismatch at their exact scopes.

## 7. Evidence, provenance and next obstacle

The program evaluates every mode for L=1,2,4,8,16,32,64,128 and three depths
(bounded, square-root, and (5.1)), checks the analytic uniform bound, and
preserves log-products when the product underflows. These are **NUMERICAL-
DIAGNOSTIC** evaluations of the proved cold formulas, not direct finite-beta
multi-face spectra. Only DV1's six finite-cutoff continuous theta matrices
were diagonalized. All-tail and all-source control in (2.3) is analytical.

After the pre-search trigger, SciSpace and primary retrieval led to
Greensite, Matevosyan, Olejnik, Quandt, Reinhardt and Szczepaniak,
arXiv:1102.3941v1, section III equations (57)–(59), plus the exact free-field
kernel and its stated limits in section II equations (5)–(7). The read
section makes the transfer-matrix vacuum limit of a complete Wilson
time-slice path integral explicit. We do not import a Monte Carlo conclusion,
an infinite-time state at finite depth, or a mass parameter from a variational
ansatz. Mehler's primary formula reference (DLMF 18.18.28) and the Gaussian
projection algebra are reused and credited, not counted as extra searches.
The compact finite-depth identity (2.2), the full actual group-limit return,
and the original connected geometry with its all-mode uniform bound form
this one DV2 event.

The unresolved next issue is quantitative joint control at the target
refinement beta(a), including non-Abelian corrections, topology, all electric
sectors, and the growing three-dimensional physical geometry. Neither a
more accurate theta trial nor this sequential planar theorem pays it.

Sources: [primary vacuum-measurement construction](https://arxiv.org/pdf/1102.3941),
[DLMF Mehler formula](https://dlmf.nist.gov/18.18.E28),
[inherited SK1/SK2 proof](../../etd38-physical-gram-quartic-spectrum-20261209/spatial_kinetic/REPORT.md).
