# DV1 — explicit charged vacuum dressing on the actual shared-edge Wilson graph

2026-12-09. **PROVED-DRAFT**, with the complete fixed-graph Wilson limit in
ETD38 SC6 inherited explicitly. The exact graph, its full spectrum limit and
its charge-cut obstruction are not new here. This return constructs the missing
actual trial, evaluates its true Perron reserve, and pays complete deflation.
It does not prove a four-dimensional or growing-graph mass gap.

## 1. Original operator and the specific spatial cut

Use the original two filled square faces sharing one edge: seven original
links, six vertices, two spatial faces, three paths of lengths 3, 3 and 1.
Write their consistently oriented path holonomies as A, B, C and put
U=AC^{-1}, V=BC^{-1}. Exact Haar/Gauss reduction gives

\[
\mathcal H=L^2(SU(2)^2)^{\mathrm{simultaneous\ conjugation}}.
\]

Let D(U)=1-Re U, with Re U=Tr(U)/2. Every original temporal and spatial
coupling is beta. Use probability Haar and the harmless common action shift

\[
p_\beta(g)=e^{-\beta D(g)}/z_\beta,\qquad
M_\beta=e^{-\beta(D(U)+D(V))/2},\qquad
z_\beta=e^{-\beta}2I_1(\beta)/\beta.
\]

The actual reduced kinetic operator is

\[
K_\beta=K_U^3K_V^3D_{\rm sh},\qquad
(D_{\rm sh}f)(U,V)=\int p_\beta(g)f(Ug,Vg)dg.
\]

The common increment in D_sh is retained. On the complete admissible
path-spin basis (n,m,l), its eigenvalue is

\[
k_{nml}=c_n^3c_m^3c_l,\qquad c_n=I_{n+1}(\beta)/I_1(\beta),
\quad |n-m|\le l\le n+m,\quad n+m+l\equiv0\pmod2.
\]

All radial/representation multiplicities remain. At fixed boundary label m,
there are infinitely many admitted n,l; we do not replace them by one scalar
amplitude. Each admissible trivalent path triple itself has one intertwiner.
The original spatial cut has left side first length-three path plus C and
right side the second length-three path. Its partial charge at both mixed
vertices is m, not a normal-mode angular quantum number.

Work throughout on the full physical space and set

\[
A_\beta=M_\beta K_\beta M_\beta=V_\beta^*V_\beta,
\quad G_\beta=K_\beta^{1/2}M_\beta^2K_\beta^{1/2}
=V_\beta V_\beta^*,\quad V_\beta=K_\beta^{1/2}M_\beta.
\tag{1.1}
\]

The two operators have the same positive spectrum and true Perron root
lambda_beta. Neither positive convolution nor infinite divisibility is
assumed for K_beta^{1/2}; it is the actual positive spectral square root.

## 2. The inherited full-tail input

SC6, sections 1 and 5, proves exact reduction above and Hilbert–Schmidt
convergence of the complete A_beta, after logarithmic chart rescaling and zero
extension, to

\[
T(x,y)=\varphi_{C\otimes I_3}(y-x)e^{-(|x|^2+|y|^2)/4},
\qquad C=\begin{pmatrix}4&1\\1&4\end{pmatrix}.
\tag{2.1}
\]

The same fixed simultaneous SO(3) projection acts before and after this
identification. The domination is a global square-integrable Gaussian on
R^6 x R^6, so every spin tail and every beta-dependent source is covered;
there is no selected-mode approximation.

Put x_-=(x_U-x_V)/sqrt(2), x_+=(x_U+x_V)/sqrt(2) and

\[
\rho_\mu=\frac{2}{\mu+2+\sqrt{\mu^2+4\mu}},\qquad
\gamma_\mu=\frac{\sqrt{\mu^2+4\mu}}{2\mu}.
\]

The limiting ground vector, its root and complete physical second ratio are

\[
\Omega_\infty(x)\propto
e^{-(\gamma_3|x_-|^2+\gamma_5|x_+|^2)/2},\quad
\lambda_\infty=(\rho_3\rho_5)^{3/2},\quad
q_\infty=\rho_3^2=0.0435607626104\ldots .
\tag{2.2}
\]

These are inherited SC6/SC5 results, independently also in incoming SK1;
they receive zero new-event credit. In particular the positive spectral
gap separating this *fixed-graph limiting* Perron root is already proved.
It is not an assumed target-theory gap.

## 3. An explicit original-holonomy coupled trial

Define positive constants

\[
a=\gamma_5=0.6708203932499\ldots,\qquad
c=(\gamma_3-\gamma_5)/2=0.0464711112880\ldots,
\]

and the normalized actual compact-group vector

\[
f_\beta(U,V)=Z_\beta^{-1/2}
\exp\{-\beta[a(D(U)+D(V))+cD(UV^{-1})]\}.
\tag{3.1}
\]

Here Z_beta is its actual Haar L2 normalization. Every term is invariant under
simultaneous conjugation of the original rooted holonomies. The relative loop
UV^{-1}=AB^{-1} is an explicit trial-state dressing term. It is **not** an
extra face added to the Wilson action: the operator (1.1) retains precisely
the two original magnetic faces.

The quaternion identity

\[
\operatorname{Re}(UV^{-1})=u_0v_0+u\cdot v
\]

shows that (3.1) keeps the relative orientation of the two holonomies. It is
not a function only of the two separate half traces.

**Theorem DV1.1.** The actual normalized vector (3.1) satisfies

\[
\frac{\langle f_\beta,A_\beta f_\beta\rangle}{\lambda_\beta}\to1,
\qquad |\langle f_\beta,\Omega_{A,\beta}\rangle|^2\to1.
\tag{3.2}
\]

**Proof.** For U=exp(x_U/sqrt(beta)), V=exp(x_V/sqrt(beta)), uniformly on
fixed compact sets,

\[
\beta D(U)\to|x_U|^2/2,\quad
\beta D(V)\to|x_V|^2/2,\quad
\beta D(UV^{-1})\to|x_U-x_V|^2/2.
\]

Thus the exponent in (3.1) tends to

\[
-\tfrac12[a(|x_U|^2+|x_V|^2)+c|x_U-x_V|^2]
=-\tfrac12[\gamma_3|x_-|^2+\gamma_5|x_+|^2].
\]

For each coordinate the Haar density in this chart is

\[
j_\beta(x)=\frac{\beta^{-3/2}}{2\pi^2}
\left(\frac{\sin(|x|/\sqrt\beta)}{|x|/\sqrt\beta}\right)^2,
\quad |x|<\pi\sqrt\beta.
\]

The global inequality 1-cos(theta)>=2theta^2/pi^2, together with c>=0 and
a>0, bounds the rescaled unnormalized squared trial by an integrable
Gaussian. Dominated convergence proves both Z_beta asymptotics and strong
L2 convergence of the normalized chart trial to Omega_infinity. Combining
this with the inherited *full operator-norm* convergence proves the Rayleigh
claim. The simple isolated Perron eigenspace converges in norm, proving the
overlap claim. This pays the entire chart, not just the local Taylor terms.
The physical projection preserves the trial exactly. QED.

## 4. Exact return to the kinetic Gram and complete deflation

Let mu_A=<f_beta,A_beta f_beta> and define the actual kinetic-image trial

\[
v_\beta=\frac{K_\beta^{1/2}M_\beta f_\beta}{\sqrt{\mu_A}}.
\tag{4.1}
\]

It has norm one and is physical. This is an explicit original operator
acting on a known holonomy function; it uses no unknown vacuum. In path
spins it multiplies each full magnetic-trial coefficient by sqrt(k_nml).

Exact algebra, valid before taking any limit, gives

\[
\mu_G:=\langle v_\beta,G_\beta v_\beta\rangle
=\frac{\langle f_\beta,A_\beta^2 f_\beta\rangle}{\mu_A},
\quad
p_\beta:=|\langle v_\beta,\Omega_{G,\beta}\rangle|^2
=\frac{\lambda_\beta|\langle f_\beta,\Omega_{A,\beta}\rangle|^2}{\mu_A}.
\tag{4.2}
\]

Hence mu_G/lambda_beta->1 and p_beta->1. No local curvature estimate was
silently transferred from A to G, and no property of a pointwise square-root
kernel was used.

Write q_beta=lambda_1/lambda_beta and P_v=I-|v><v|. Positivity and the complete
physical spectrum imply

\[
G_\beta/\lambda_\beta\preceq
q_\beta I+(1-q_\beta)|\Omega_G\rangle\langle\Omega_G|,
\]

and therefore

\[
q_\beta\le\frac{\|P_vG_\beta P_v\|}{\lambda_\beta}
\le q_\beta+(1-q_\beta)(1-p_\beta).
\tag{4.3}
\]

The lower inequality is the codimension-one min–max principle. Consequently

\[
\boxed{\frac{\|P_{v_\beta}G_\beta P_{v_\beta}\|}{\mu_G}
\longrightarrow\rho_3^2<1.}
\tag{4.4}
\]

This is a proved full residual contraction for the constructed trial at this
fixed original Wilson graph. It includes every physical mode; a selected
observable or neutral-only block norm is not substituted for the numerator.
The beta threshold is existential, not numerically certified.

## 5. Simpler local magnetic dressing already has a useful reserve

It would be false to claim that (3.1)'s relative-loop term is necessary merely
for a useful certificate on this graph. Start from the original constant
physical vector 1 and apply one *actual* Gram step:

\[
v_\beta^{(1)}=G_\beta1/\|G_\beta1\|
=K_\beta^{1/2}M_\beta^2 1/\|K_\beta^{1/2}M_\beta^2 1\|.
\tag{5.1}
\]

The equality uses K_beta^{1/2}1=1. Equivalently, (4.1) is applied to
f_beta=M_beta1/||M_beta1||. This does **not** belong to the independently
partial-Gauss-neutral product space of ETD39. The second original face crosses
the cut, and the common kinetic increment produces the joint boundary state.
The magnetic factors are local face functions, but not independent block
vacua after the actual cut.

For completeness, the normalized one-dimensional Gaussian
g_alpha(x)=(alpha/pi)^{1/4}exp(-alpha x^2/2), the exact limiting transfer with
variance mu has

\[
\langle g_\alpha,T_\mu g_\alpha\rangle
=\sqrt{\frac{2\alpha}{(\alpha+1/2)[2+\mu(\alpha+1/2)]}},
\]

\[
\|T_\mu g_\alpha\|^2
=\frac{\sqrt{\alpha/\alpha'}}{1+\mu(\alpha+1/2)},
\quad \alpha'=\frac12+\frac{\alpha+1/2}{1+\mu(\alpha+1/2)}.
\tag{5.2}
\]

These follow by completing the square in the actual discrete Gaussian kernel,
not replacing it by a continuous-time Hamiltonian. The chart of M_beta1 has
alpha=1/2 in all six coordinates. Insert (5.2) into the exact identities
(4.2), or iterate Mehler's formula, to obtain

\[
p_*=[(1-\rho_3^4)(1-\rho_5^4)]^{3/2}
=0.9964773952032\ldots,
\]

\[
r_*=\left[
\frac{(1-\rho_3^4)(1-\rho_5^4)}{(1-\rho_3^6)(1-\rho_5^6)}
\right]^{3/2}=0.9966153769604\ldots .
\tag{5.3}
\]

Here p_* is the actual G vacuum-overlap limit and r_* the actual normalized
G Rayleigh limit. The original A trial has Rayleigh limit 0.9088708388108...
and vacuum-overlap-squared limit 0.9056692460343...; these are distinct objects.

Equation (4.3) now proves the useful, fully paid bound

\[
\boxed{\limsup_{\beta\to\infty}
\frac{\|P_{v^{(1)}}G_\beta P_{v^{(1)}}\|}
{\langle v^{(1)},G_\beta v^{(1)}\rangle}
\le\frac{q_*+(1-q_*)(1-p_*)}{r_*}
=0.0470892995842\ldots<\frac1{20}.}
\tag{5.4}
\]

The coupled trial makes the limit exactly q_*; a one-step magnetic/kinetic
dressing already repairs the denominator on this controlled graph. This is
the concrete positive return to ETD39's no-go.

## 6. The actual trial contains thermal charges and complete multiplicities

Both constructions have raw pre-kinetic function

\[
u_\beta(U,V)=e^{-\beta[t(D(U)+D(V))+cD(UV^{-1})]},
\qquad t>0,\quad c\ge0,
\]

with (t,c)=(1,0) for (5.1), and t=a+1/2 for (3.1)/(4.1).
Normalization constants of f_beta cancel here. Let P_J be the complete V
Peter–Weyl cutoff m<=J and d_J=sum_{m<=J}(m+1)^2. Its projection kernel has
absolute value at most d_J. Since u_beta is positive and bounded above by
exp[-t beta(D(U)+D(V))],

\[
\|P_Ju_\beta\|^2\le d_J z_{t\beta}^2z_{2t\beta}
=O(d_J\beta^{-9/2}).
\tag{6.1}
\]

P_J commutes with K_beta^{1/2}, a contraction. The denominator is

\[
\|K_\beta^{1/2}u_\beta\|^2
=\langle f_{\rm raw},A_\beta f_{\rm raw}\rangle
\asymp\beta^{-3},
\]

by the proved trial normalization and positive limiting Rayleigh value. Hence

\[
\boxed{\|P_Jv_\beta\|^2\le C_t d_J\beta^{-3/2};
\quad J=o(\sqrt\beta)\Longrightarrow\|P_Jv_\beta\|^2\to0.}
\tag{6.2}
\]

For the upper tail, the exact path-spin formula gives K_beta<=c_J^3 on m>=J.
The ratio ||u_beta||^2/||K_beta^{1/2}u_beta||^2 has a finite positive limit.
For integer orders, the integral
I_r(beta)=pi^{-1}int_0^pi exp(beta cos(theta)) cos(r theta)dtheta,
rescaled by theta=s/sqrt(beta), proves uniformly for J/sqrt(beta) in a fixed
compact set that c_J->exp(-C^2/2). Domination follows from
1-cos(theta)>=2theta^2/pi^2; the denominator I_1 has the same positive
Gaussian normalization. Together with the inherited monotonicity of c_J,
this yields

\[
\limsup_{\beta\to\infty}\|1_{m\ge C\sqrt\beta}v_\beta\|^2
\le C_t' e^{-3C^2/2}.
\tag{6.3}
\]

Equations (6.2)–(6.3) give, for each tolerance, a thermal-order charge window
for the *constructed actual state*. The low and high ends are not silently
projected away. This is included in DV1's single state-construction event,
not counted again as an independent occupation theorem.

## 7. Executed continuous-group diagnostics

The program builds the full admissible trivalent (n,m,l) basis to a displayed
cutoff. Half-trace magnetic multiplication is exact continuous SU(2) fusion.
For a face changing (a,b) to (a+1,b+1), with spectator c, the coefficient is

\[
\frac{(\frac{a+b+c}2+2)(\frac{a+b-c}2+1)}
{2\sqrt{(a+1)(a+2)(b+1)(b+2)}};
\]

for (a+1,b-1), replace the numerator by
( (a-b+c)/2+1 ) ( (-a+b+c)/2 ) and denominator by
2 sqrt((a+1)(a+2)b(b+1)). Reverse entries are symmetric. These are the
two-vertex trivalent recouplings: one half times the square of the 6j symbol
times sqrt((a+1)(b+1)(a'+1)(b'+1)). The code checks 117 squared instances
exactly against Racah's formula and checks the three multiplication operators
commute in an unaffected interior (maximum error 5.55e-17).

The original Gram is sqrt(K) exp[beta(W_U+W_V-2)] sqrt(K). Both trials are
formed with the same matrices; all three relative-loop multipliers are used
for the coupled trial. This is not a finite-group simulation.

| beta | larger cutoff | basis dimension | complete second ratio, float | one-step G trial Rayleigh / lambda0 | coupled trial Rayleigh / lambda0 |
|---:|---:|---:|---:|---:|---:|
| 1 | 15 | 1124 | 0.002966576176 | 0.999999986445 | 0.999958762263 |
| 4 | 20 | 2486 | 0.045896707308 | 0.998767961950 | 0.999538262776 |
| 16 | 30 | 7816 | 0.043604242043 | 0.997091533881 | 0.999983285865 |

Each was compared with a cutoff smaller by four. These are **NUMERICAL-
DIAGNOSTIC** finite-cutoff floats, not rigorous infinite-spin interval
enclosures. The complete-tail analytic result comes from sections 2–6, not
from agreement of two cutoffs. At beta=16 the coupled vacuum overlap squared
is 0.999982570843 and the displayed finite-matrix deflation upper bound is
0.043621640313. See CHECKS.json and the exact execution log.

## 8. Controls, primary retrieval and scope

For the U(1) version all six real tangent coordinates become two. The same
coupled dressing proof works, while its complete physical second ratio is
rho_3 rather than rho_3^2. The positive reserve is therefore not itself a
non-Abelian confinement mechanism. Removing the magnetic factors restores
the inherited slow character c_1^4->1. Adding an unfilled winding spectator
introduces a true slow electric mode; no two-face theorem removes it.

The correlated massive-Gaussian control and accumulation over many modes are
handled in the parallel infrared_gaussian workstream. DV2 pays the analogous
return on an actual connected Wilson family. There is no uniform beta
threshold over growing graphs here, no beta~log(1/a) conclusion, no period>=4
four-dimensional source theorem, and no continuum or infinite-volume gap.

Primary search was opened in TRIGGERS.md before retrieval. SciSpace located
variational vacuum papers. Actually read Greensite–Olejnik,
arXiv:0707.2860v3, section II equations (2)–(14), gauge covariance of (5), and
the free-field kernel (6); also section VI's stated omission of functional
kernel derivatives. The proposal's non-Abelian mass parameter is not an
imported theorem and none is inserted into (1.1). NIST DLMF 18.18.28 and the
L2 Hermite completeness statement in 18.18(i) were retrieved; equations
(5.2) are proved directly above. The only source transfer is the method of
solving the actual Gaussian fixed-point kernel while keeping the full gauge
law. SC6/SK1 provide the already paid compact-group comparison.

Links: [Greensite–Olejnik primary PDF](https://arxiv.org/pdf/0707.2860),
[DLMF Mehler identity](https://dlmf.nist.gov/18.18.E28),
[inherited SC6](../../etd37-physical-compression-20261209/spatial_compression/SC6-CROSSED-THETA-CUTOFF-OBSTRUCTION.md).
One integrated DV1 event; no separate credit for the Gaussian integration,
source reopening, representation check, exact Gram map or its corollaries.
