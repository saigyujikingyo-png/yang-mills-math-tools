# SL2 — Actual local relative frames coexist with a soft complete physical source

2026-12-09. **PROVED-DRAFT.** All original edges, filled faces, Gauss
projection and the true Perron normalization are retained on an L by L
planar Wilson square complex. This is a scoped actual Wilson counterexample
to a proposed frame-to-loss implication. It is not a no-go for the
four-dimensional mass gap or the prescribed isotropic refinement path.

The relative alignment is optimized after both replicas have been seen.
The source is an actual neutral physical eigenmode. Source/frame
independence is neither assumed nor needed.

## 1. Statement in the original Wilson model

Let A_beta,L=M_beta P_G K_beta M_beta on the complete physical space
of the L by L filled planar graph with free boundary, L>=3. Let its true
Perron pair be (lambda_0,beta,L,Omega_beta,L), and its actual Doob law be
pi_beta,L=Omega_beta,L^2 dU. Choose four pairwise nonadjacent original
faces, for instance the faces (1,1),(1,3),(3,1),(3,3), and transport their
holonomies to one root by a fixed original tree. In two independent
stationary replicas call these U_i,V_i and set a_i=Ad U_i,b_i=Ad V_i.

Define exactly the SO3/SO5 relative frame, normalized by four,

\[
 \Gamma_{\beta,L}(U,V)=\frac14
  \min_{O\in SO(3),\,n\in S^2}
    \sum_{i=1}^4|a_i O b_i^{-1}O^T n-n|^2 .
 \tag{1}
\]

It is invariant under independent root gauge rotations. The minimization
allows O and n to depend on all observed data.

For every fixed L, the complete cold physical transfer has a simple first
nonvacuum radial mode. Its actual sufficiently-large-beta eigenbranch
defines a real physical Doob source f_beta,L with

\[
 \int f_{\beta,L}\,d\pi_{\beta,L}=0,\quad
 \|f_{\beta,L}\|_{\pi_{\beta,L}}=1,\quad
 P_{\beta,L} f_{\beta,L}=q_{\beta,L}f_{\beta,L}.
 \tag{2}
\]

Let F_beta,L=J_2 f_beta,L be its isometric two-replica difference lift.
Use the exact complete-bridge amplitude and conditional variance forms
L_N,E_N of PST20 EX3 on the actual pair law.

**Theorem.** For each epsilon>0 there exists delta_epsilon>0, independent
of L, such that

\[
 \inf_{L\ge3}\lim_{\beta\to\infty}
 \int_{\{\beta\Gamma_{\beta,L}>\delta_\varepsilon\}}
        |F_{\beta,L}|^2\,d\pi_{\beta,L}^{\otimes2}
 \ge1-\varepsilon.
 \tag{3}
\]

At the same time, for each fixed L,N,

\[
 \lim_{\beta\to\infty}
 [L_N(F_{\beta,L})+E_N(F_{\beta,L})]
 =1-e^{-4N\omega_L}
 \le\frac{4\sqrt2\pi N}{L+1},
 \tag{4}
\]

where

\[
 \mu_L=8\sin^2\frac{\pi}{2(L+1)},\qquad
 \omega_L=2\operatorname{arsinh}(\sqrt{\mu_L}/2).
\]

Consequently, for any integers N_L with N_L/(L+1)->0, one can choose
finite beta_L large enough for each L, with the additional paid choice
| -log q_beta_L,L - 2 omega_L | <= 1/[L N_L], so that the actual source-weighted
frame occupation in (3) is at least 1-2epsilon, while the actual total
signed loss tends to zero. Every quantity then concerns the actual
continuous SU(2) Wilson transfer at finite beta_L, not a substituted
Gaussian measure.

In particular, no fixed c>0 can make the estimate

\[
 L_N(J_2f)+E_N(J_2f)\ \ge\
 c\int_{\{\beta\Gamma_{\beta,L}>\delta_\varepsilon\}}
          |J_2f|^2\,d\pi_{\beta,L}^{\otimes2}
 \tag{5}
\]

valid uniformly over this actual graph family, its displayed large-beta
sequences and sources. This refutes the sufficiency of the displayed
local relative-frame event. It does not exclude comparisons that pay
additional collective spatial, temporal, action or source transport terms.

## 2. Inherited full cold limit, with the actual source admitted

ETD38-GRAM SK1/SK2 and ETD42-IR are inherited, not counted as new:
after the exact gauge/Haar transformation, for each fixed L the complete
physical Wilson operator converges in Hilbert–Schmidt norm to

\[
 T_L(x,y)=e^{-|x|^2/4}
  g_{C_L\otimes I_3}(y-x)e^{-|y|^2/4},\qquad
 C_L=L_L\otimes I+I\otimes L_L,
 \quad L_L=\operatorname{tridiag}(-1,2,-1),
 \tag{6}
\]

on the full simultaneous-SO(3)-invariant space. Its actual stationary
Gaussian covariance is

\[
 \Sigma_L\otimes I_3,\qquad
 \Sigma_L=\sqrt{C_L(C_L+4I)^{-1}}.
 \tag{7}
\]

This is the A=MKM coordinate space. It is not the different kinetic-Gram
G precision.

The sine mode with eigenvalue mu_L is unique. Its color triplet,
standardized to Z in R^3 with independent standard Gaussian components,
has physical centered radial source

\[
 f_L(x)=\frac{|Z|^2-3}{\sqrt6},\qquad
 P_L f_L=e^{-2\omega_L}f_L,\quad
 \|f_L\|=1.
 \tag{8}
\]

No linear oscillator source is a Gauss singlet. Every other physical
degree-two mode has smaller eigenvalue; all higher degrees have a still
smaller product. Hence (8) is a simple isolated physical eigenbranch
for each fixed L. Norm convergence gives convergence of the actual
normalized Haar eigenvectors phi_beta,L=Omega_beta,L f_beta,L and
Omega_beta,L to their Gaussian counterparts. In particular the pair
source wavefunction

\[
 \Psi_{\beta,L}
 =(\phi_{\beta,L}\otimes\Omega_{\beta,L}
     -\Omega_{\beta,L}\otimes\phi_{\beta,L})/\sqrt2
 \tag{9}
\]

converges in L2 under the exact Haar chart isometry. Its squared modulus,
the actual measure |F_beta,L|^2 d pi_beta,L^2, converges in total variation
to the Gaussian source-weighted law. There is no need to divide a
convergence estimate by a possibly small Perron wavefunction.

Equation (8), actual EX3 admission and the exact eigenvalue branch give
(4). The estimate uses arsinh(s)<=s and sin(s)<=s. It is a statement
about the full bridge source loss, not just a selected posterior moment.

## 3. The local covariance stays nondegenerate as L grows

All eigenvalues of C_L lie in (0,8). For 0<=t<=8,

\[
 \sqrt{\frac{t}{t+4}}\ge\frac{t}{\sqrt{96}},
 \qquad
 \sqrt{\frac{t}{t+4}}\le1.
\]

Therefore, as actual Gaussian covariance matrices,

\[
 \frac{C_L}{\sqrt{96}}\le\Sigma_L\le I.
 \tag{10}
\]

On the four chosen nonadjacent faces S, (C_L)_{SS}=4I_4. Compression of
the positive inequality gives

\[
 \boxed{m I_4\le(\Sigma_L)_{SS}\le I_4,\qquad m=1/\sqrt6,}
 \tag{11}
\]

uniformly in L. This is the crucial new joint estimate: the local
frame does not inherit the vanishing smallest global eigenvalue.
Shared-edge correlations and the full original covariance remain in
(10); no independent-face sampling is introduced.

Let X=(x_i) and Y=(y_i), i in S, be the selected curvature vectors in
two stationary Gaussian replicas. Each has covariance
Sigma_SS tensor I3, and the replicas are independent. Define

\[
 \Delta_L(X,Y)=
 \min_{O\in SO(3),n\in S^2}
       \sum_{i=1}^4|(x_i-Oy_i)\times n|^2.
 \tag{12}
\]

The genuine SU(2) adjoint map rotates by twice its quaternion angle.
Taylor expansion on every compact set, uniformly in O,n, gives

\[
 \beta\Gamma_{\beta,L}\longrightarrow\Delta_L.
 \tag{13}
\]

The factor4 from the adjoint differential cancels the factor1/4 in
(1). The fixed rooting tree affects only higher-order terms in the
flat chart. The invariant minimization remains after the limit.

## 4. Uniform small-ball estimate after all alignments are allowed

For fixed O,n, the 8 real transverse components in (12) are Gaussian
with covariance 2 Sigma_SS tensor I2, hence density at most
(4 pi m)^(-4). The probability that their squared norm is <=4t is
at most

\[
 \frac{t^4}{4!\,m^4}.
 \tag{14}
\]

This uses the full correlated covariance bound (11), not conditional
independence of the four anchors.

On |X|^2+|Y|^2<=R^2, R>=1, the residual vector in (12) is
4R-Lipschitz in the product of the sphere Euclidean metric and the
rotation operator metric. Use SO3's explicit S2 and SO3 nets with
at most 16 eta^{-2} and 432 eta^{-3} points. Taking
eta=sqrt(t)/(4R), t<=1, a residual of norm <=sqrt(t) at any O,n
gives one of norm <=2sqrt(t) at a net point. The net has at most

\[
 C_{\rm net} R^5t^{-5/2},\qquad
 C_{\rm net}=7\,077\,888.
\]

Combining this count and (14),

\[
 \Pr(\Delta_L\le t,\ |X|^2+|Y|^2\le R^2)
 \le\frac{C_{\rm net}R^5}{24m^4}t^{3/2}.
 \tag{15}
\]

The complete 24-dimensional selected Gaussian covariance is <=I.
Its quadratic exponential moment gives

\[
 \Pr(|X|^2+|Y|^2>R^2)\le2^{12}e^{-R^2/4}.
\]

Set R(t)=2 sqrt(log(4096/t^2)) and define

\[
 B(t)=\min\left\{1,\,
 \frac{C_{\rm net}R(t)^5}{24m^4}t^{3/2}+t^2\right\},
 \qquad 0<t\le1.
 \tag{16}
\]

Then, uniformly in L>=3,

\[
 \boxed{\Pr(\Delta_L\le t)\le B(t),\qquad B(t)\longrightarrow0.}
 \tag{17}
\]

The constants are deliberately conservative. This proves the required
after-observation alignment control without optimizing a numerical net.

## 5. Transfer to the actual signed source weight

For f_L in (8), direct chi-square moments give E f_L^2=1 and
E f_L^4=7. Two independent copies therefore satisfy

\[
 \mathbb E|J_2f_L|^4=5.
\]

The slow mode and the anchor fields can be correlated. Cauchy–Schwarz,
using (17), handles those correlations exactly:

\[
 \boxed{
 \mathbb E[1_{\{\Delta_L\le t\}}|J_2f_L|^2]
 \le\sqrt{5B(t)}.}
 \tag{18}
\]

Choose delta_epsilon with sqrt(5B(delta_epsilon))<=epsilon. The
homogeneity of Delta and the smooth full Gaussian density imply no
positive level set has positive probability: condition on the radial
variable of the full selected vector. Equation (17) also gives
Pr(Delta=0)=0. Thus the indicators in (13) converge almost everywhere
away from their threshold. The L2 wavefunction convergence (9) and
bounded indicator convergence transfer (18) to the actual Wilson
source-weighted limit, proving (3).

This step is essential. A probability estimate under an unrelated
Haar law, or an assertion that the source is independent of the
anchors, would not prove (3).

## 6. Physical meaning, scope and controls

The source has an honest SU(2) Gauss-singlet structure: it is the
radial quadratic of a vector-valued soft collective curvature mode.
The good local frame uses four actual noncommuting curvature vectors.
Nonetheless collective low momentum makes its signed loss arbitrarily
small. This explains specifically why local frame conditioning is
not by itself the missing nonperturbative input.

One can even keep a positive assigned physical time tau by taking
N_L->infinity with N_L=o(L) and a_L=tau/N_L. Then a_L L->infinity,
while the actual source energy
-a_L^{-1}log q_beta_L,L tends to zero and its tau-time signed loss
tends to zero. This is an ordered-cold planar spatial-extension
counterfamily, not the prescribed four-dimensional continuum path.

The beta_L thresholds are existential and may grow very fast with L.
Nothing proves beta_L~log L, or allows exchanging the cold and
spatial limits. No original target face has been dropped: the stated
graph is two-dimensional and has all its own faces. It lacks the
target torus's winding electric sectors. The counterexample is enough
to invalidate a purported general inference (5), not a direct
counterexample to a theorem restricted to the target3D torus.

For U(1), the adjoint frame (1) is identically degenerate, so this
particular good-frame event has no Abelian analogue. That distinction
does not make its SU(2) occurrence a confinement mechanism; (3)–(4)
show the gap in that inference. A massive three-color Gaussian with
covariance obtained from C_L+m0^2 I has a positive uniform lowest
frequency and cannot realize the soft loss (4). These are explicit
controls, not replacements for the original Wilson calculation.

## 7. Trigger, source and count

After SL1 exposed the retained fixed-cell dynamics dependency, the
SL2 proposed form implication was recorded before source retrieval.
Read Rudelson–Vershynin arXiv:1402.4492v2, Section6, Lemma6.1 and
Corollary6.3 with their complete proofs (printed pp.10–12). The
extracted mechanism is to retain the dimension-dependent small-ball
volume before any union over parameters. The exact Gaussian
correlated-density calculation (14), the relative alignment net and
the original source-weighted return are supplied here; no independence
hypothesis from that paper is imported into Wilson fields.

SK1/SK2 full cold transfer, SO3's net constants, PST20's EX3 identity
and the standard Gaussian moments are inherited or elementary
ingredients, each count0. One candidate event SL2 covers the entire
actual frame/soft-source incompatibility. Numerical cases, the
positive-time spatial-extension restatement and internal review
earn no extra events.

