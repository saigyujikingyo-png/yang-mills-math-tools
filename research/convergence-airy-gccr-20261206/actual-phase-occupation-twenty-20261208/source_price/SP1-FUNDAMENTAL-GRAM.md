# SP1 — actual heatbath Gram coercivity, including constants

Status: **PROVED-DRAFT**. Original continuous Wilson one-link conditional; no
independent-link replacement. This is a new quantitative input to the inherited
ETD30B finite-source Gram interface, not a new name for that interface.

## Hypotheses and exact matrix

Use probability Haar measure on SU(2)=S^3. After fixing every other original
link and all twist labels, a Wilson link has density

\[
 p_H(u)=e^{H\cdot u}/F_0(h),\qquad h=|H|,\quad
 F_0(h)=2I_1(h)/h,\quad F_0(0)=1.
\]

In four isotropic dimensions, h<=6 beta. Center signs and arbitrary frozen
staples are already included in H. Rotate H=h e_0. For the probability-Haar
orthonormal basis Phi=(1,2u_0,2u_1,2u_2,2u_3), let G_H=E_H[Phi Phi^T]. Write
A=I_2(h)/I_1(h), with A/h=1/4 at h=0. Direct differentiation of F_0, or the
spherical moment formula in [S1], gives

\[
G_H=\begin{pmatrix}1&2A\\2A&4(1-3A/h)\end{pmatrix}
 \oplus (4A/h)I_3.
\tag{SP1.1}
\]

The Bessel recurrences [S2] give

\[
A'=1-3A/h-A^2=\operatorname{Var}_H(u_0)>0.
\]

Consequently the 2 by 2 block has determinant 4A' and trace at most 5.
Neither dropping the constant basis vector nor bounding only the transverse
covariance would control arbitrary linear combinations of the whole source
space.

## Explicit uniform lower bound

Set

\[
p_1=\frac{2e^{-1/2}}{3\sqrt\pi}(1/2)^{3/2},\qquad
p_2=\frac{2e^{-3/2}}{3\sqrt\pi}\big((3/2)^{3/2}-1\big),
\quad c_1=\min\{e^{-2},p_1p_2/5,2p_2/3\}.
\]

Then, for every H,

\[
\boxed{G_H\succeq c_1(1+h)^{-2}I_5.}\tag{SP1.2}
\]

Proof. Under probability Haar, x=1-u_0 has density
(2/pi)sqrt(x(2-x)), 0<x<2. If h>=1, its tilted normalization satisfies

\[
z(h)=e^{-h}F_0(h)
 \le \frac{2\sqrt2}{\pi}\int_0^\infty e^{-hx}x^{1/2}\,dx
 =\sqrt{2/\pi}\,h^{-3/2}.
\]

On each of I_1=[0,1/(2h)] and I_2=[1/h,3/(2h)], use 2-x>=1/2.
Changing variables y=hx proves P_H(I_j)>=p_j. Their separation is 1/(2h),
so the independent-copy formula for variance gives
A'>=p_1p_2/(4h^2). The small eigenvalue of the block is at least
det/trace>=p_1p_2/(5h^2). Also

\[
4A/h=\frac43 E_H[x(2-x)]\ge\frac{2p_2}{3h}.
\]

For h<=1, p_H>=e^{-2} relative to Haar, hence G_H>=e^{-2}I. Both regimes
imply (SP1.2). Rotations of H act unitarily on the full five-dimensional space.
This proves uniformity in all external configurations, including H=0. QED.

## Scale and limitations

The large-h Bessel expansion [S3] gives A'=3/(2h^2)+O(h^-3), and hence
lambda_min(G_H)=6/(5h^2)+O(h^-3). The power 2 cannot be improved uniformly
over this entire source space. This is an algebraic source-normalization
estimate, not a lower bound on an actual signed phase-cycle occupation.

## Targeted source distillation

[S1] A. Shyntar and T. Hillen, *First and Second Moments of Spherical
Distributions That Are Relevant for Biological Applications*, Axioms 14 (2025),
743, https://doi.org/10.3390/axioms14100743. Read Theorem 1 and the expectation
and second-moment construction in equations (19)--(25) and the immediately
following divergence identity. Used only the vMF moment mechanism; the explicit
uniform coercivity estimate above is proved here.

[S2] NIST DLMF, section 10.29, https://dlmf.nist.gov/10.29; and K. Hornik and
B. Gruen, *On maximum likelihood estimation of the concentration parameter of
von Mises--Fisher distributions*, Computational Statistics 29 (2014), 945--957,
https://pmc.ncbi.nlm.nih.gov/articles/PMC4180038/. Read the normalized vMF
definition and Bessel-ratio Riccati equation. Distilled differentiation of the
normalizer and retained the constant mode in the Gram matrix.

[S3] NIST DLMF, 10.40.1, https://dlmf.nist.gov/10.40.E1. Read the fixed-order
positive-real large-argument expansion. Used only for the stated asymptotic;
the uniform lower bound uses the explicit interval proof.

SciSpace discovery query was recorded before this return: covariance eigenvalues
and Fisher information for vMF on S^3 at high concentration, with Bessel ratios.
No paper here proves a Yang--Mills source-admission theorem on our behalf.
