# CC3 / KB1 — positive fractional Wilson kinetic convolution and an actual G-source bridge

2026-12-09. **PROVED-DRAFT**, one actually executed source-to-return process,
**zero retained novelty credit after late intake**. Same-team scoped cold
review passed. This is separate from CC1/CC2, which remain unchanged.
Base `09b434494a4fb1aa8c26fca410f9e54113dd3ead`.

**Late novelty correction, shared HEAD e008ecb38153443593d16f9566e94eccdf619335.**
The newly arrived `etd43-signed-boundary-preparation-20261209/root/PK43-1-POSITIVE-FRACTIONAL-WILSON-BRIDGE.md`
has now been read in full. It already supplies the same Hartman
infinite-divisibility adaptation, all positive fractional Wilson kernels,
the true A/G Perron pair, both directions of conditional variance, and the
spectral-window inverse-factor warning. CC3/KB1 is therefore a duplicate
and receives **0 additional ETD events**. All derivations and numerical
checks below are preserved as a corroborating execution. The earlier
non-overlap decision concerned a different incoming A-native conditional
variance report and is superseded for this later packet. Spectral-window
corollaries do not restore novelty credit.

## 1. Obstacle and exact contract

The inherited ETD39 kinetic-window transfer uses the positive spectral square
root of the original Wilson kinetic operator. A positive operator need not
have a nonnegative coordinate kernel. Therefore neither conditional Jensen
nor a probabilistic G-coordinate bridge had been justified by that notation.
ETD17 R6 already supplies a positive heat mixture for the ordinary Wilson
factor; taking a square root of its Laplace transform requires an additional
infinite-divisibility theorem. That missing input is paid here.

Let a finite original spatial SU(2) lattice have edge set E, probability Haar
measure dU, its full physical Gauss-invariant Hilbert space, and all original
spatial Wilson interactions. Write

\[
 p_\beta(g)=\frac{e^{\beta\operatorname{Re}g}}{F_0(\beta)},\quad
 F_0(\beta)=2I_1(\beta)/\beta,\quad
 c_n(\beta)=I_{n+1}(\beta)/I_1(\beta),\quad C_n=n(n+2).
\]

Here n is doubled spin, d_n=n+1, and beta>0. K is the product of the
normalized original link convolutions p_beta. Set

\[
 M(U)=\exp\left(\frac\beta2\sum_{p\ {\mathrm{spatial}}}W_p(U)\right),
 \qquad A=MKM,\qquad Q=K^{1/2},\qquad G=QM^2Q.
\]

A common constant magnetic shift is harmless if made consistently. We use
the actual common Perron root lambda. There is no change to the physical
Hilbert space, boundary multiplicities, electric sectors, or Wilson factors.

## 2. Primary input and what was actually read

P. Hartman, *Completely Monotone Families of Solutions of n-th Order Linear
Differential Equations and Infinitely Divisible Distributions*, Ann. Scuola
Norm. Sup. Pisa, series4, 3(2) (1976), 267–287,
[original scanned article](https://www.numdam.org/article/ASNSP_1976_4_3_2_267_0.pdf).
Theorem1.0(a), printed267–268, particularly (1.2), includes the endpoint
tau=infinity. It says that

\[
 L_\beta(s)=I_{\sqrt{s}}(\beta)/I_0(\beta),\qquad s\ge0,
 \tag{KB.1}
\]

is the Laplace transform of an infinitely divisible probability law on the
nonnegative half-line. The scanned theorem and printed276–277 proof were
actually inspected. The latter obtains probability laws by the
Hausdorff–Bernstein theorem, uses the exact parameter-cascade convolution,
and its uniformly infinitesimal factors to obtain infinite divisibility;
Theorem1.2 passes to the endpoint. We use that established theorem, rather
than claiming to reprove its differential-equation analysis.

Our heat convention is H_t=exp(t Delta) on the unit three-sphere, with
Fourier multiplier exp(-t C_n). The ETD17 convention exp(-t C_n/2) differs
only by doubling the auxiliary clock. These clocks are not physical time.

## 3. Actual positive fractional convolution

**Claim KB1.** For every alpha>0 there is a strictly positive smooth central
probability density q_(beta,alpha) on SU(2), with

\[
 q_{\beta,\alpha}(g)
 =\sum_{n\ge0}d_n c_n(\beta)^\alpha\chi_n(g)
 =\int_{(0,\infty)}H_t(g)\,\nu_{\beta,\alpha}(dt).
 \tag{KB.2}
\]

Its positive clock law has transform

\[
 \int e^{-st}\nu_{\beta,\alpha}(dt)
 =\left[\frac{I_{\sqrt{1+s}}(\beta)}{I_1(\beta)}\right]^\alpha.
 \tag{KB.3}
\]

Consequently q_(beta,1)=p_beta and
q_(beta,alpha)*q_(beta,gamma)=q_(beta,alpha+gamma), exactly. In particular
the product over original edges of q_(beta,1/2)(U_e V_e^-1) is the
nonnegative coordinate kernel of the actual spectral K^(1/2).

**Proof.** An exponential tilt of the law in (KB.1) by e^-t has transform
L_beta(s+1)/L_beta(1). Infinite divisibility is preserved: tilt each of its
k independent convolution roots, then convolve; the normalization is
L_beta(1)^(1/k) per root. Rational convolution powers, followed by the
Laplace continuity theorem, give every positive alpha and (KB.3).
At s=C_n, sqrt(1+s)=n+1, so the heat mixture has the desired multipliers.

For completeness, the positive Bessel series bounds

\[
 I_m(\beta)\le \frac{(\beta/2)^m}{m!}
 \exp\left(\frac{\beta^2}{4(m+1)}\right),\qquad m\ge1.
 \tag{KB.4}
\]

Thus sum_n (n+1)^r c_n^alpha is finite for every fixed r. The mixture law
has no atom at zero, because its transform at C_n tends to zero.
Absolute integration of the character expansion is justified by
sum d_n^2 c_n^alpha<infinity. The same argument after any finite number of
invariant derivatives gives smoothness. Every H_t(g) is strictly positive
for t>0 on connected SU(2); the mixture is therefore strictly positive.
Its mass is one and its coefficients identify q_(beta,1) with p_beta.
Character convolution proves the semigroup assertion. On a finite product
of original links, functional calculus of the commuting link operators
identifies the product density with K^alpha. Gauss averaging commutes with
K and every power; restriction to the physical space gives the required Q.
No generic positivity-of-square-roots principle has been used. QED.

There is no Wilson half-coupling replacement here: q_(beta,1/2) is generally
neither p_(beta/2) nor p_(2beta). Its full representation sequence is
c_n(beta)^(1/2). Nor does (KB.2) provide an untruncated fixed heat prefix.
For fixed beta, log c_n=-n log n+O_beta(n). A decomposition
q_(beta,alpha)=H_t0*rho with a positive probability rho and t0>0 would require
c_n^alpha exp(t0 C_n)<=1, impossible as n tends to infinity. This is
compatible with inherited ETD17's *paid truncated* heat prefix and MR3.

## 4. A positive bridge between the two actual Perron laws

The positive continuous raw kernels of A and G on the compact finite
configuration space are positivity improving. Their normalized Perron
vectors Omega_A and Omega_G can be chosen strictly positive. Uniqueness
and gauge covariance make them Gauss invariant, so their top eigenvalue
is the same physical lambda. With V=QM, A=V*V and G=VV*,

\[
 \Omega_A=\frac{M Q\Omega_G}{\sqrt\lambda},\qquad
 \Omega_G=\frac{Q M\Omega_A}{\sqrt\lambda}.
 \tag{KB.5}
\]

The normalization follows from the respective eigenvalue equations.
Use the positive product kernel Q(U,Z) from KB1 to define

\[
 d\Pi(U,Z,V)=\lambda^{-1}\Omega_G(U)Q(U,Z)M(Z)^2
 Q(Z,V)\Omega_G(V)\,dU\,dZ\,dV.
 \tag{KB.6}
\]

This is an exact probability law. Its U and V marginals are
Omega_G(U)^2 dU, while its Z marginal is **Omega_A(Z)^2 dZ**: indeed

\[
 \lambda^{-1}M(Z)^2[Q\Omega_G(Z)]^2=\Omega_A(Z)^2.
 \tag{KB.7}
\]

Conditional on Z, the endpoints U and V are independent with the same
probability law

\[
 \nu_Z(dU)=\frac{Q(U,Z)\Omega_G(U)}{Q\Omega_G(Z)}\,dU.
 \tag{KB.8}
\]

All magnetic interactions remain in the actual Perron weights and M.
The raw-coordinate augmentation is gauge covariant; for gauge-invariant
sources its expectations agree exactly with the physical operator
restriction. Equivalently one may average the coordinate kernels over
Gauss transformations. No independent face or spatial-block sampling has
been substituted for the actual vacuum law.

## 5. Complete physical-source identity and admitted spectral spaces

For any complex gauge-invariant f in L2(Omega_G^2 dU), conditional variance
means E(|f|^2|Z)-|E(f|Z)|^2. Formula (KB.6) gives the exact identity

\[
 \boxed{
 \|f\|^2_{\Omega_G^2}
 -\frac{\langle\Omega_G f,G\Omega_G f\rangle}{\lambda}
 =\int\operatorname{Var}_{\nu_Z}(f)\,\Omega_A(Z)^2dZ .}
 \tag{KB.9}
\]

This holds for all such sources, including their phases and physical
electric sectors. Centering is the actual condition
int f Omega_G^2=0. It is unnecessary for the identity, but necessary when
using its left side for nonvacuum contraction. The top root in (KB.9) is
the original common lambda, not a source- or sector-specific denominator.

To record exactly which window is transported, introduce weighted spaces
H_A=L2_phys(Omega_A^2 dZ), H_G=L2_phys(Omega_G^2 dU), and

\[
 (Ta)(U)=\frac{Q(M\Omega_A a)(U)}{\sqrt\lambda\Omega_G(U)},\qquad
 (T^*f)(Z)=\frac{Q(\Omega_G f)(Z)}{Q\Omega_G(Z)}.
 \tag{KB.10}
\]

These are the two conditional expectation operators of the (U,Z) marginal
of Pi. They are contractions, T1=T*1=1, and

\[
 T^*T=\Omega_A^{-1}(A/\lambda)\Omega_A,
 \qquad TT^*=\Omega_G^{-1}(G/\lambda)\Omega_G.
 \tag{KB.11}
\]

Hence T maps the transformed E_theta window bijectively onto the
transformed F_theta window, with singular values in [sqrt(theta),1].
The same statements hold after intersecting with the centered physical
subspaces. This is an exact source-space assertion, not an inference from
a bare magnetic Gibbs average. Equation (KB.9) is the conditional-variance
form of I-TT* on precisely this actual law.

## 6. What this pays, and what remains open

The reproduced return is the **paid positive half-kinetic realization of the
actual G-window source bridge**, including its exact A-vacuum latent law.
The alpha=1 Hartman–Watson mixture in ETD17 is inherited; generic
conditional-variance algebra is inherited; neither is recounted.
ETD18 builds correlated heat generators, not Wilson spectral roots.
ETD36 MR3 permits summable fractional kernels without proving positivity;
ETD40-CBDV DV1 explicitly did not assume positive convolution or infinite
divisibility for K^(1/2). KB1 closes that specific missing hypothesis.

It does **not** by itself imply
||F_theta (1-W_p)^3 F_theta||=O_theta(beta^-3). The conditional endpoint law
(KB.8) is tilted by the unknown actual Omega_G. Dropping that tilt or
replacing it by the prior heat-clock law would lose the actual source.
The A-window exponential curvature moment is already available from SD5;
the noncommuting transfer of higher moments remains the precise input in
[A-TO-G-MOMENT-ATTEMPT.md](A-TO-G-MOMENT-ATTEMPT.md).

No uniform lower bound for (KB.9) on centered sources is proved. The same
positive subordination construction has an Abelian counterpart and does
not distinguish Maxwell infrared behavior. The auxiliary alpha-semigroup
acts on K only: it is not full physical propagation exp(-tH). Fixed
physical time, growing spatial scales, the complete nonvacuum residual,
and the continuum mass gap remain OPEN.

`check_positive_kinetic.py` supplies finite continuous-group Fourier and
one-face bridge diagnostics, not a proof of ID, a sampled Hartman–Watson
law, an interval spectrum certificate, or a four-dimensional Gibbs run.

## 7. Late source correction audit: Hartman's formal erratum

After the overlapping PK43-1 arrived, the complete official
[1976 erratum, printed725](https://www.numdam.org/item/ASNSP_1976_4_3_4_725_0.pdf)
was retrieved and visually read. It changes the boundary basis in (3.4),
its indices in (3.5)–(3.6), adds the interpretation of X^k at the end of
Proposition3.1, and deletes the remark after Proposition3.2. Neither this
packet nor KB1 uses that deleted remark. Theorem1.0 and its
infinite-divisibility assertion are not withdrawn. For the Bessel
specialization n=2,k=1 there is a single boundary basis element, with the
same scalar endpoint conditions after the correction.

The incoming proof also correctly makes the endpoint reading boundary
explicit: Theorem1.2(b)'s repeated proof is omitted in print. Its needed
endpoint follows from the fully proved finite-T probability transforms

`F_(beta,T)(s)=I_sqrt(s)(beta) I0(T)/(I_sqrt(s)(T) I0(beta))`.

For T>beta, every positive power is a probability Laplace transform. As
T tends to infinity, fixed-order Bessel asymptotics give the limit
`[I_sqrt(s)(beta)/I0(beta)]^alpha`, continuous at zero and equal to1 there.
Laplace continuity retains the probability law. Thus the omitted repeated
paragraph and the formal erratum create no obstruction to the exact
input used here. This source audit and the endpoint clarification receive
zero credit and do not imply a newly independent audit of all of Hartman's
higher-order ODE machinery.
