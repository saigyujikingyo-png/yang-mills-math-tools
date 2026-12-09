# BP43 — finite-order cold vacua have a paid joint beta/volume failure

Date: 2026-12-09. Baseline: 09b434494a4fb1aa8c26fca410f9e54113dd3ead.
Status: **PROVED-DRAFT**. One substantive obstacle–original-proof–return unit.
The polynomial checks are exact algebra; all finite continuous-group spectra
below are **NUMERICAL-DIAGNOSTIC**, not interval acceptances.

## 1. The new statement and its exact scope

ETD41-BCV BC1 constructs the heat-character trial on the actual filled
four-link SU(2) square. Its true Rayleigh fraction and vacuum fidelity tend
to one at fixed graph. ETD40-CBDV DV2, BCV DT2 and ETD42 IR5 leave growing
graph thresholds beta0(volume) uncomputed. ETD42 BW4 pays a collective
charge-filter cost, but explicitly only in successive limits.

Here we compute and control the **finite-beta non-Gaussian error of the
trial itself**, then retain it under the exact original cactus bridge law.
The conclusion holds in a simultaneous limit, with arbitrary growth of the
number M of faces:

\[
 -\log F_{M,\beta}^{[k]}
  =\frac{C_k M}{\beta^{2k+2}}\{1+O_k(\beta^{-1})\},\qquad
 -\log R_{M,\beta}^{[k]}
  =\frac{D_k M}{\beta^{2k+2}}\{1+O_k(\beta^{-1})\},
 \qquad C_k,D_k>0.                                      \tag{1.1}
\]

Here k is any **fixed** nonnegative perturbative preparation order, and
the trial is explicitly specified below. The constants in the relative
remainders do not depend on M or on the original bridge tree. Thus
beta=kappa log M, for every fixed kappa>0, makes F and R tend to zero at
every fixed preparation order. The complete vacuum-deflation certificate
then fails, even though this actual connected control has a genuine
uniform one-step nonvacuum bound.

For k=0 the trial is exactly BCV's heat trial at s=sqrt(2). We obtain

\[
 C_0=\frac{3571}{65536}+\frac{15\sqrt2}{2048}
       =0.0648471452322248\ldots,\qquad
 D_0=-\frac{2141}{1536}+\frac{8439\sqrt2}{8192}
       =0.0629738264404153\ldots.                         \tag{1.2}
\]

An explicit quartic-in-charge correction cancels this leading mismatch.
It raises the sufficient growth range from M=o(beta²) to M=o(beta⁴), with

\[
 C_1=\frac{120163987907}{901943132160}
       -\frac{29416337\sqrt2}{402653184}
       =0.0299107400520262\ldots,
\]
\[
 D_1=-\frac{15116466493}{1006632960}
       +\frac{28559637279\sqrt2}{2684354560}
       =0.0293735644785204\ldots.                         \tag{1.3}
\]

This is a necessary cost for a specified family of finite-order prepared
vacua, **not** a lower bound for every possible preparation algorithm.
The original cactus is not the target three-dimensional spatial torus.
It has no winding electric sectors, and no crossing magnetic faces of that
torus have been deleted to create a comparison. The target4D mass gap
remains **OPEN**.

## 2. Actual complete one-face operator and the grid issue

On the full physical class-function space of a filled four-link square,
use normalized characters chi_n, n>=0, probability Haar, and

\[
 c_n(\beta)=I_{n+1}(\beta)/I_1(\beta),\quad
 m(U)=e^{-\beta(1-\operatorname{Re}U)/2},\quad
 G_\beta=K_\beta^2m^2K_\beta^2.
\]

The unchanged original Wilson operator has the exact continuous matrix

\[
 (G_\beta)_{nm}
 =c_n^2c_m^2 e^{-\beta}
 \{I_{n-m}(\beta)-I_{n+m+2}(\beta)\}.                    \tag{2.1}
\]

The common scalar convention is the one in BCV BC1. Every relative
quantity uses its actual Perron eigenvalue lambda_beta. No original
magnetic term or representation is truncated in the proof.

Set delta=1/beta, Delta=sqrt(delta), x_n=(n+1)Delta, and

\[
 r=3-2\sqrt2,\quad s=2\sqrt2,\quad
 \lambda_* = r^{3/2},\quad
 f_0(x)=2s^{3/4}\pi^{-1/4}x e^{-s x^2/2}\quad(x>0).
\]

The known complete cold character operator is

\[
 T_0(x,y)=\frac{e^{-3(x^2+y^2)/2}}{\sqrt{2\pi}}
                     (e^{xy}-e^{-xy}),                 \tag{2.2}
\]
with eigenvalues lambda_* r^(2j), j>=0, and unit top vector f_0.
The full rooted (not separately class-projected) operator has complete
second/Perron ratio tending to r. That fixed-cell all-mode result is
inherited from SC5/NR3-D and is not recounted here.

A subtlety matters. Embedding lattice vectors as step functions produces
an O(Delta) coordinate discretization error. It is therefore **incorrect**
to assert an operator Taylor expansion in delta for those embedded
operators merely from the pointwise Bessel expansion. We work instead with
sampled Gaussian-polynomial vectors on the same actual character grid.
Their inner products and the needed operator actions have exponentially
small quadrature errors. No derivative of a changing step-function space
is assumed.

For a Schwartz odd Gaussian-polynomial f, define
(S_beta f)_n=sqrt(Delta) f(x_n). In particular the normalized S_beta f_0
is exactly

\[
 v_\beta^{[0]}
 = Z_\beta^{-1/2}\sum_{n\ge0}(n+1)
       e^{-\sqrt2 n(n+2)/\beta}\chi_n.                  \tag{2.3}
\]

The difference between n(n+2) and (n+1)^2 is a common scalar removed by
the actual norm, not a shifted-charge approximation.

## 3. Uniform all-order Fourier remainder on the thermal grid

For every fixed integers J,p>=0 there are constants C_(J,p), beta_(J,p)
such that, for beta above that threshold and every integer ell,

\[
 \sqrt{2\pi\beta}\,e^{-\beta}I_\ell(\beta)
 =e^{-z^2/2}\sum_{j=0}^J\beta^{-j}P_j(z)
      +\beta^{-J-1}E_{\beta,J}(z),\quad z=\ell/\sqrt\beta,
\]
\[
 |E_{\beta,J}(z)|\le C_{J,p}(1+|z|)^{-p}.             \tag{3.1}
\]

The P_j are even polynomials of degree 4j, with leading coefficient
1/(24^j j!). In particular

\[
 P_0=1,\quad P_1=\frac{H_4}{24},\quad
 P_2=\frac{H_6}{720}+\frac{H_8}{1152},                \tag{3.2}
\]
where H_j are the probabilists' Hermite polynomials.

### Proof including the uniform tail

Start with the exact integer Fourier integral

\[
 \sqrt{\beta}\,e^{-\beta}I_\ell(\beta)
  =\frac1{2\pi}\int_{-\pi\sqrt\beta}^{\pi\sqrt\beta}
        e^{\,\beta(\cos(t/\sqrt\beta)-1)}e^{-izt}\,dt. \tag{3.3}
\]

Choose a smooth cutoff equal to one for |t|<=c sqrt(beta) and zero for
|t|>=2c sqrt(beta), with fixed 0<c<1/8. On its support expand

\[
 \beta(\cos(t/\sqrt\beta)-1)
 =-\frac{t^2}{2}+\sum_{j\ge1}
       \frac{(-1)^{j+1}t^{2j+2}}{(2j+2)!}\beta^{-j}.
\]

Taylor's formula with integral remainder is uniform on that support:
for every finite number p of t derivatives, the remainder after J orders
has L1 norm bounded by C_(J,p) beta^(-J-1). To see the required domination,
during the Taylor interpolation 0<=u<=1/beta the condition u t²<=4c²
holds. Each u derivative of u^(-1)(cos(t sqrt(u))-1) is bounded by a
fixed polynomial in t, and its exponential is bounded by exp(-a t²)
for an absolute a>0. Faà di Bruno and the product rule give a polynomial
times that Gaussian for every fixed derivative. Cutoff derivatives lie
where |t|>=c sqrt(beta) and have exponentially small integrals.

Outside the cutoff, 1-cos(t/sqrt(beta)) is bounded below by a positive
constant. Its first p t derivatives are bounded by a fixed polynomial
in beta times exp(-b beta). Integrating this periodic tail by parts p
times is legitimate: at +/-pi sqrt(beta), the derivative values agree,
and the Fourier phases agree because ell is an integer. The boundary
terms cancel. The Gaussian-polynomial comparison terms have zero boundary
terms at infinity. Thus both the zeroth and p-th derivative L1 remainder
bounds imply the (1+|z|)^(-p) Fourier remainder in (3.1).

Fourier transformation of the coefficient polynomials gives (3.2). The
highest power at order j comes only from (t^4/24)^j/j!, and has transform
H_(4j)/[24^j j!]. This proves the degree and leading coefficient.
The argument works at every fixed J; it supplies **no** constant uniform
in J and no convergence claim for the infinite asymptotic series.

This is a strengthened, weighted, finite-order return from the original
discrete-Gaussian Fourier proof read in Chinta–Jorgenson–Karlsson–Smajlovic,
Section 3. Their local-limit result is not cited as though it already
contained our weighted all-order bound.

### Consequence for the actual Wilson matrix

Expanding the scalar denominator in c_n gives

\[
 c_n=e^{-x_n^2/2}
  \left[1+\frac{x_n^4-6x_n^2+12}{24\beta}
       +O(\beta^{-2})\right],                          \tag{3.4}
\]
where the full version of the O term is the weighted remainder (3.1),
not a claim of relative Gaussian error for arbitrarily large x_n.

At every fixed order J the actual matrix therefore has the same-grid
expansion

\[
 G_\beta=\sum_{j=0}^J\beta^{-j}\mathsf T_{j,\beta}
                +\mathsf E_{J,\beta},\qquad
 (\mathsf T_{j,\beta})_{nm}=\Delta T_j(x_n,x_m),
 \quad \|\mathsf E_{J,\beta}\|_{\rm HS}\le C_J\beta^{-J-1}.
                                                               \tag{3.5}
\]

Each T_j is an odd-in-each-variable Gaussian-polynomial kernel.
For completeness, the matrix remainder is bounded entrywise by
C beta^(-J-1) Delta (1+x_n)^(-p)(1+x_m)^(-p).
Use (3.1) for the magnetic Fourier factor and the two kinetic ratios,
choosing larger polynomial decay orders before multiplying. Both
Delta sum_n (1+x_n)^(-2p) are bounded uniformly for Delta<=1.
This proves (3.5), with every omitted character included.

For sampled odd Gaussian-polynomials, Poisson summation gives

\[
 \langle S_\beta f,S_\beta g\rangle=\langle f,g\rangle+O(e^{-c\beta}),
 \quad
 \mathsf T_{j,\beta}S_\beta f
       =S_\beta(T_jf)+O_{\ell^2}(e^{-c\beta}),          \tag{3.6}
\]
with harmless polynomial factors absorbed into a smaller c>0.
Indeed the positive-half-line sum is half the full lattice sum of an even
Gaussian-polynomial; its value at zero vanishes. Nonzero Fourier lattice
images are Gaussian. For the second identity the kernel times the input
is even in the integrated variable and vanishes there at zero; completing
the square gives the same Gaussian image bound, also in the output norm.

## 4. Actual first vacuum correction

Define

\[
 a(x)=\frac{x^4-6x^2+12}{12},\qquad
 p(x)=\frac{x^4-6x^2+3}{24}.
\]

The first kernel in (3.5) is

\[
 T_1(x,y)=(a(x)+a(y))T_0(x,y)
 +\frac{e^{-x^2-y^2}}{\sqrt{2\pi}}
 \{p(x-y)e^{-(x-y)^2/2}-p(x+y)e^{-(x+y)^2/2}\}.       \tag{4.1}
\]

Gaussian integration gives T_1 f_0=lambda_* f_0 P, with

\[
 P(x)=\left(\frac{119}{2}-42\sqrt2\right)x^4
    +\left(\frac{581}{6}-69\sqrt2\right)x^2
    +\frac{105}{4}-17\sqrt2.
\]

Under the probability density f_0² dx, let

\[
 Q_1=x^2-\frac{3}{2s},\quad
 Q_2=x^4-\frac5s x^2+\frac{15}{4s^2}.
\]

They are orthogonal, have means zero, and
E Q_1²=3/(2s²), E Q_2²=15/(2s⁴).
Moreover T_0(f_0Q_j)=lambda_* r^(2j)f_0Q_j.

The relative first eigenvalue coefficient is
l_1=E P=153/64-3sqrt(2)/8. Solving the reduced eigenvector equation gives

\[
 h_1=A_1Q_1+A_2Q_2,\quad
 A_1=-\frac{3\sqrt2}{8}-\frac5{96},\qquad
 A_2=\frac{7\sqrt2}{96}.                              \tag{4.2}
\]

Equivalently,

\[
 \boxed{h_1(x)=\frac{7\sqrt2}{96}x^4
  -\left(\frac{3\sqrt2}{8}+\frac{15}{64}\right)x^2
  +\frac{55\sqrt2}{1024}+\frac9{32}.}                 \tag{4.3}
\]

Thus a fully specified compact-group corrected trial is

\[
 v_\beta^{[1]}=\frac{1}{\mathcal N_\beta}
 \sum_{n\ge0}(n+1)e^{-\sqrt2 n(n+2)/\beta}
       \left[1+\frac{h_1((n+1)/\sqrt\beta)}{\beta}\right]\chi_n.
                                                               \tag{4.4}
\]

It is a smooth physical vector with all charge phases fixed and every
representation present. The polynomial times Gaussian series converges
with every derivative. This trial changes no operator or sampling law.
Positivity of coordinate values is not required for a variational vector.

### Passing from residual to the true finite-beta vacuum

The inherited complete fixed-cell norm limit isolates the actual top
eigenvalue by a fixed positive distance for all sufficiently large beta.
Equations (3.5)–(3.6) and (4.2) imply an O(beta^-2) residual for
S_beta(f_0+beta^-1 f_0h_1) and approximate eigenvalue
lambda_* (1+l_1/beta). Orthogonal spectral resolution bounds the component
outside the true Perron direction by that residual divided by the fixed
isolation distance. The approximate vector has norm tending to one, so
the actual unit Perron vector differs from its normalized version by
O(beta^-2). No unknown Perron vector occurs in the construction.

This is the Hilbert-space residual realization of the reduced-resolvent
derivative formula whose complete proof was read in Kloeckner, Section4.2.
It avoids differentiating the changing character-grid embedding.

The first mismatch vector of v^[0] is f_0h_1. Consequently

\[
 1-|\langle v_\beta^{[0]},\Omega_\beta\rangle|^2
       =C_0\beta^{-2}+O(\beta^{-3}),
\quad
 1-\langle v_\beta^{[0]},G_\beta v_\beta^{[0]}\rangle/\lambda_\beta
       =D_0\beta^{-2}+O(\beta^{-3}),                   \tag{4.5}
\]
where C_0=E h_1² and D_0=E[h_1(1-T_0/lambda_*)h_1],
with f_0 understood in the latter operator form. These give (1.2).
Both coefficients are strictly positive by (4.2) and r<1.

Retuning only the heat width at order beta^-1 can cancel the Q_1 component,
but not Q_2. Specifically s_beta=sqrt(2)+t/beta has first correction
-t Q_1. Its optimally retuned fidelity coefficient remains

\[
 C_{\rm width}=\frac{245}{196608}>0,\qquad
 D_{\rm width}=(1-r^4)C_{\rm width}>0.                \tag{4.6}
\]

The optimal first width shift is t=-A_1. This stated first-order retuning
claim is not an unsupported optimization over arbitrary vacuum ansätze.

## 5. All fixed correction orders leave a nonzero next mismatch

Set f_j=f_0h_j, choose E h_j=0 for j>=1, and define h_0=1.
The kernels in (3.5) construct these polynomials recursively. With
lambda_j=lambda_* l_j, put

\[
 \lambda_j
 =\left\langle f_0,\sum_{i=1}^jT_i f_{j-i}\right\rangle,
\]
\[
 f_j=(\lambda_*-T_0)^{-1}_{f_0^\perp}
 \left[
 \sum_{i=1}^jT_i f_{j-i}
 -\sum_{i=1}^{j-1}\lambda_i f_{j-i}
 -\lambda_j f_0
 \right].                                             \tag{5.1}
\]

All terms are finite odd Gaussian-polynomials. The inverse is only over
their finite Hermite span, where its denominators are
lambda_* (1-r^(2ell)), ell>=1. Thus (5.1) is an explicit algebraic
prescription for each trial order, with coefficients in Q(sqrt(2)).
It does not require the unknown actual vacuum.

At order j, h_j has degree at most 4j. Its highest coefficient is exactly

\[
 \boxed{[x^{4j}]h_j=\frac{1}{j!}
                         \left(\frac{7\sqrt2}{96}\right)^j>0.} \tag{5.2}
\]

Here is the induction. The homogeneous degree-four kernel exponent is
B(x,y)=x^4/12+y^4/12+(x-y)^4/24. At order i, the highest-degree part
of T_i is B^i/i! times the Gaussian branch of T_0; all higher Taylor
terms of the cosine have strictly smaller degree at the same order.
Gaussian integration against f_0 replaces the top power of y by r x.
Set

\[
 b=\frac{1+r^4}{12}+\frac{(1-r)^4}{24},\quad
 a=\frac{b}{1-r^4}=\frac{7\sqrt2}{96}.
\]

If t_j denotes the leading coefficient of h_j, then the eigenvalue
correction terms in (5.1) have smaller degree, and

\[
 t_j=\sum_{i=0}^j \frac{b^i}{i!}\,r^{4(j-i)}t_{j-i}.
\]

The i=0 term is r^(4j)t_j. Equivalently the formal generating function
H(z)=sum_j t_j z^j satisfies H(z)=e^(bz)H(r^4z), H(0)=1.
Coefficientwise solution gives H(z)=e^(az), proving (5.2).
Only the coefficient identity is used; no convergence of the full
perturbation expansion is asserted.

Define the actual order-k trial by

\[
 v_\beta^{[k]}
 =\frac{S_\beta(\sum_{j=0}^k\beta^{-j}f_j)}
       {\|S_\beta(\sum_{j=0}^k\beta^{-j}f_j)\|}.        \tag{5.3}
\]

The residual argument of Section4 at order k+2 gives the normalized true
vacuum expansion through order k+1 with error O_k(beta^-k-2). Therefore

\[
 F_\beta^{[k]}=1-C_k\beta^{-2k-2}+O_k(\beta^{-2k-3}),
\]
\[
 R_\beta^{[k]}=1-D_k\beta^{-2k-2}+O_k(\beta^{-2k-3}),   \tag{5.4}
\]
where

\[
 C_k=\|f_{k+1}\|^2,\quad
 D_k=\langle f_{k+1},(1-T_0/\lambda_*)f_{k+1}\rangle.
\]

The gauge E h_(k+1)=0 eliminates the parallel component in these leading
terms. Formula (5.2) makes f_(k+1) nonzero, and the complete character
spectrum gives D_k>0. In fact
(1-r²)C_k<=D_k<=C_k. The constants depend on k, but not on a future
number of cells.

For reproducibility, the next correction is

\[
\begin{aligned}
h_2(x)={}&\frac{49}{9216}x^8
 -\left(\frac7{128}+\frac{2661\sqrt2}{71680}\right)x^6\\
&+\left(\frac{57599}{245760}+\frac{889\sqrt2}{3072}\right)x^4\\
&-\left(\frac{138115\sqrt2}{196608}+\frac{1705}{12288}\right)x^2
 +\frac{464049}{1048576}-\frac{2005\sqrt2}{32768}.
\end{aligned}                                                   \tag{5.5}
\]

Exact Gaussian moments yield the C_1,D_1 in (1.3). Their positivity follows
structurally from the nonzero orthogonal polynomial, so it is not inferred
from floating subtraction of the algebraic expressions.

## 6. Return to the original connected Wilson graph and simultaneous limits

Take M filled original four-link squares joined by M-1 original bridge
links forming any tree. Retain all original temporal Wilson factors,
every spatial magnetic face and the full Gauss physical space. The actual
rooted Gram factorization inherited from NR3-D and ETD42 BW4 is

\[
 G_{M,\beta}=G_\beta^{\otimes M}R_\beta\Pi,\qquad
 R_\beta=\int\prod_{ij\in{\cal T}}p_\beta(g_i g_j^{-1})
                     \bigotimes_i C_{g_i}\prod_{i\ne o}dg_i.     \tag{6.1}
\]

Pi is the single common Gauss projection, not separate cell projections.
R_beta Pi is a positive contraction, commutes with the rooted cell
operators, and fixes every product of class functions. The bridge rotations
are actually correlated. All their relative angular physical channels
remain in the operator.

The rooted single-cell Perron vector is a class function. Thus

\[
 \Omega_{M,\beta}=\Omega_\beta^{\otimes M},\quad
 \lambda_{M,\beta}=\lambda_\beta^M.                            \tag{6.2}
\]

For the fully specified physical trial
V_(M,beta)^[k]=(v_beta^[k])^(tensor M), exact identities give

\[
 F_{M,\beta}^{[k]}=(F_\beta^{[k]})^M,\qquad
 R_{M,\beta}^{[k]}=(R_\beta^{[k]})^M.                            \tag{6.3}
\]

This exact use of a class product trial is not an assertion that arbitrary
physical states or rows of the original Wilson operator factorize.

Taking logarithms in (5.4) proves (1.1). Because the per-cell remainder
has constants independent of M, this is a simultaneous theorem for any
sequence beta->infinity, M=M(beta), without interchanging limits.

For any fixed k and beta=kappa log M,

\[
 R_{M,\beta}^{[k]}
  =\exp\left[-(D_k+o(1))
             \frac{M}{(\kappa\log M)^{2k+2}}\right]\to0.         \tag{6.4}
\]

The complete physical compression has the exact lower bound

\[
 \frac{\|P_{V^\perp}G_{M,\beta}P_{V^\perp}\|}
      {\langle V,G_{M,\beta}V\rangle}
 \ge \frac{1-F_{M,\beta}^{[k]}}{R_{M,\beta}^{[k]}}
 \ge \frac1{R_{M,\beta}^{[k]}}-1 \longrightarrow\infty.          \tag{6.5}
\]

All source superpositions are covered in this norm. The full rooted norm
convergence gives q_root(beta)<=1/4 for beta>=beta0, with one fixed
finite beta0 independent of M. Tensoring and then applying the commuting
positive bridge/Gauss contraction gives

\[
 q_{M,\beta}\le q_{\rm root}(\beta)\le1/4.                       \tag{6.6}
\]

Its top vector survives by (6.2); on its full orthogonal complement the
rooted tensor product has norm at most q_root times its Perron root.
This proves (6.6) while keeping every angular carrier and internal
multiplicity. No independent-neutral replacement is involved.

Thus (6.5) is a **failed trial certificate on an actually gapped family**,
not a demonstration of physical slow dynamics.

Conversely, for the same finite-order trial, if
M/beta^(2k+2)->0, (1.1) gives F,R->1. The full physical spectral
compression bound gives

\[
 Q_{M,\beta}^{[k]}
 \le q_{M,\beta}+\frac{1-F_{M,\beta}^{[k]}}{F_{M,\beta}^{[k]}}
 \le\frac14+o(1).                                             \tag{6.7}
\]

In particular the explicit correction (4.4) permits M=o(beta⁴).
This is a constructive simultaneous preparation estimate on this actual
graph. The converse and this sufficient bound are consequences of the
single finite-beta return and receive no additional event credit.

### The same preparation failure persists at growing propagation times

This deduction uses the actual positive spectrum, without accumulating
an approximate one-step error. For every integer N>=1 let
R_(beta,N)^[k]=<v^[k],(G_beta/lambda_beta)^N v^[k]>.
For beta>=beta0 the exact spectral theorem gives

\[
 F_\beta^{[k]}\le R_{\beta,N}^{[k]}
 \le F_\beta^{[k]}+4^{-N}(1-F_\beta^{[k]}).             \tag{6.8}
\]

Because the original bridge operator commutes and fixes the trial,
the actual M-cell N-step Rayleigh fraction is (R_(beta,N)^[k])^M.
Consequently its logarithmic loss remains of order M/beta^(2k+2),
uniformly over every N>=1. More precisely its leading coefficient is
between (1-4^-N)C_k and C_k, with the same fixed-k O(beta^-1) relative
remainder; if N also tends to infinity, the coefficient tends to C_k.

Thus N=ceil(t/a), beta=kappa log(1/a) and M comparable to a fixed
positive power of 1/a still give a vanishing trial denominator on this
control, while the true complete physical nonvacuum ratio is at most
4^-N. Conversely M=o(beta^(2k+2)) gives a correct vacuum direction
uniformly in N and complete deflation at most 4^-N+o(1). No change of
physical normalization or repeated approximate kernel is used.
This is a direct consequence of BP43-1 and counts zero additional events.

An exact logarithmic-in-M filtering cure is already in BDR R4, with
original correlated bridge/source consequences in NR3-D. We do not
rebrand it as a second discovery. Formula (6.4) instead explains why
**any fixed number of perturbative corrections** cannot replace that
scale-dependent preparation at beta proportional to log M.

## 7. Controls and limits of the return

**U(1).** In the original filled U(1) square, use every Fourier label
n in Z and the actual c_n=I_n/I_0. The leading vacuum is the even Gaussian,
with the same r and s. Repeating the Fourier calculation gives

\[
 h_{1,U(1)}(x)
 =\frac{7\sqrt2}{96}x^4
 -\left(\frac{3\sqrt2}{8}+\frac9{64}\right)x^2
 +\frac{11\sqrt2}{1024}+\frac3{32},
\]
\[
 C_{0,U(1)}=\frac{3517}{196608}+\frac{3\sqrt2}{2048}>0,\quad
 D_{0,U(1)}=-\frac{25}{64}+\frac{2375\sqrt2}{8192}>0.
\]

Its quartic leading coefficient is the same positive a. The all-order
fixed-preparation obstruction is therefore present in this Abelian
continuous-group control too. It does not diagnose confinement.

**Massive Gaussian.** For the exact Gaussian transfer T_0 itself, every
T_j with j>=1 is zero and the correctly chosen leading trial f_0 is the
exact vacuum for every M. Its complete ratio is bounded away from one.
An approximate covariance can still have the extensive error studied
earlier, but the present specific error comes from the actual non-Gaussian
Wilson factors, not from the failure of a physical mass.

**Rare slow/electric control.** Adding an original unfilled spectator
cycle introduces physical class rotor eigenvalues c_n(beta)^ell which
approach one at fixed cycle length. Formula (6.6) no longer applies to
that enlarged graph. The proof does not suppress such a mode by fitting
vacua of the filled cells. Similarly, the seven target torus electric
sectors are absent here and have not been certified.

**Center/tails.** Equation (2.1) is an exact Haar integral over the whole
compact group; (3.1) includes every character. Neither the antipodal
center region nor a small-weight sector is removed in forming the
operator or its normalization. The local Fourier proof is a controlled
asymptotic of that complete operator.

**No growing-order claim.** C_(J,p) and the perturbation coefficients
are not controlled uniformly in J. Substituting k proportional to log M
into (1.1) would be invalid. An optimally truncated expansion or a
uniform all-orders resummation is still unpaid.

**No target4D claim.** The original crossed magnetic faces on a
three-dimensional spatial slice destroy (6.1). The needed non-Abelian
low-momentum interaction estimate and a fixed-positive-physical-time
full residual are still open. This return pays a concrete joint-limit
failure mode and a limited constructive repair, not that missing theorem.

## 8. Checks and research accounting

The script checks.py derives h_1,h_2, both eigenvalue corrections, all
displayed C,D values, the leading-power induction identity and the
U(1) constants using exact Q(sqrt(2)) algebra. It then evaluates the
actual continuous-SU(2) character kernel at beta=8,16,32,64,128,256,
with explicit numerical tail diagnostics. The six parameters do not
count as separate research events.

| beta | beta²(1-F^[0]) | beta²(1-R^[0]) | beta⁴(1-F^[1]) | beta⁴(1-R^[1]) |
|---:|---:|---:|---:|---:|
| 16 | 0.0699177641 | 0.0677718449 | 0.0342647825 | 0.0335956246 |
| 64 | 0.0660411800 | 0.0641058950 | 0.0309078362 | 0.0303415174 |
| 256 | 0.0651414028 | 0.0632529353 | 0.0301548694 | 0.0296106172 |
| proved limit | 0.0648471452 | 0.0629738264 | 0.0299107401 | 0.0293735645 |

Losses are evaluated through the directly projected error vector, which
avoids catastrophic subtraction from one. The eigensolver is floating
point and the omitted-tail values are not outward-rounded intervals.
These diagnostics corroborate the analytic formula and are not proofs
of the infinite operator.

One retained event BP43-1 encompasses the finite-beta obstruction,
all-order proof and actual graph return. Explicit quartic repair, width
retuning, controls, check runs, prior-proof intake and review are linked
deductions or verification, count zero. The subtask target five is not
met: one retained return, shortfall four. No external independent-model
review, Lean validation, full4D Wilson Gibbs experiment or target4D
spectrum is claimed.

