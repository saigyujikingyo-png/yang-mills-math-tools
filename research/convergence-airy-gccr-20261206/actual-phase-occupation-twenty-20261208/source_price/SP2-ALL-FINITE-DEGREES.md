# SP2 — sharp-power coercivity for every finite representation cutoff

Status: **PROVED-DRAFT**. Same actual Wilson heatbath as SP1.

Let V_L be the restrictions to S^3 of complex polynomials in four real
coordinates of total degree at most L. Equivalently it is the full SU(2)
Peter--Weyl space of spins j<=L/2, including both center parities. Its dimension is

\[
d_L=\sum_{n=0}^{L}(n+1)^2=(L+1)(L+2)(2L+3)/6.
\]

For any probability-Haar orthonormal basis Phi_L let
G_{H,L}=E_H[overline(Phi_L) Phi_L^T]. There is an explicit c_L>0 such that

\[
\boxed{G_{H,L}\succeq c_L(1+|H|)^{-2L}I_{d_L}.}\tag{SP2.1}
\]

The exponent 2L is optimal for this whole space. All constants depend on L;
this statement gives no uniform control of an infinite-spin tail.

## An explicit constant

For n>=0 and alpha>-1 define the positive Cauchy moment matrix

\[
(C_{n,\alpha})_{ij}=\frac1{i+j+\alpha+1},\quad 0\le i,j\le n,
\quad q_{n,\alpha}=1/\operatorname{tr}(C_{n,\alpha}^{-1}),
\quad U_n=\sum_{j=0}^n\frac{2^{2j+1}}{2j+1}.
\]

Its positivity follows directly by integrating the squared nonzero polynomial
against x^alpha dx on (0,1). Its least eigenvalue is at least q. In our
application alpha is half an odd integer, so C and its inverse have exact
rational entries. For L>=2 one usable constant is

\[
c_L=\min\left\{e^{-2},\frac{e^{-1}}{\sqrt{2/\pi}}
 \min_{0\le\ell\le L}\frac{q_{L-\ell,\ell+1/2}}{U_{L-\ell}}\right\}.
\tag{SP2.2}
\]

Take c_0=1 and the explicit c_1 in SP1 for L=1. Improving these constants is
not counted as another research cycle.

## Proof by angular decomposition and a shrinking cap

Rotate H=h e_0 and write u=(t,sqrt(1-t^2) omega), omega in S^2. The Fischer
decomposition in three transverse coordinates, as in Dai--Xu [S4, Theorem 1.3],
gives the exact finite expansion

\[
F(u)=\sum_{\ell=0}^L\sum_a(1-t^2)^{\ell/2}
               p_{\ell,a}(t)Y_{\ell,a}(\omega),
\qquad \deg p_{\ell,a}\le L-\ell.
\tag{SP2.3}
\]

Indeed each transverse homogeneous term is a sum of |y|^(2j) times harmonic
homogeneous terms of degree ell; on S^3, |y|^2=1-t^2. The remaining polynomial
in t has degree at most L-ell. Choose the Y's orthonormal for probability
surface measure. Distinct angular terms stay orthogonal under both Haar and
p_H, because the tilt depends only on t.

Set x=1-t, alpha=ell+1/2, n=L-ell, and
p(1-x)=sum_(j=0)^n b_j x^j. For 0<r<=1,

\[
\begin{aligned}
\int_0^r |p(1-x)|^2[x(2-x)]^\alpha dx
&\ge r^{\alpha+1} b^*D_r C_{n,\alpha}D_r b\\
&\ge q_{n,\alpha}\,r^{\alpha+1+2n}\|b\|^2,
\end{aligned}
\]

where D_r=diag(1,r,...,r^n); 2-x>=1 on this cap. In contrast,

\[
\int_0^2 |p(1-x)|^2[x(2-x)]^\alpha dx\le U_n\|b\|^2,
\]

because x(2-x)<=1, alpha>=1/2, and Cauchy--Schwarz bounds the squared
polynomial by ||b||^2 sum_j x^(2j). For h>=1 use r=1/h, e^(-hx)>=e^-1 on the
cap, and z(h)<=sqrt(2/pi) h^-3/2 from SP1. The ratio of tilted to Haar
quadratic norms in this angular component is at least

\[
\frac{e^{-1}q_{n,\alpha}}{\sqrt{2/\pi}U_n}
h^{-(2n+\ell)}\ge c_L h^{-2L}.
\]

Summing the orthogonal terms proves the claim for h>=1. For h<=1 the direct
density bound p_H>=e^-2 proves it. The full polynomial space is rotation
invariant, so the conclusion holds in every staple direction. QED.

## Sharpness

The fixed polynomial F(u)=(1-u_0)^L lies in V_L and has positive Haar norm.
With x=1-u_0, scaling y=hx and dominated convergence gives

\[
E_{h e_0}|F|^2\sim
\frac{\Gamma(2L+3/2)}{\Gamma(3/2)}h^{-2L}.
\]

This is the Gamma(3/2) endpoint of the tilted radial density, with domination
by a polynomial times exp(-y). Thus even a fixed source in V_L forbids any
uniform better power. Constants may be very small at large L; no spectrum
coverage claim is hidden in this estimate.

## Targeted source and exact use

[S4] F. Dai and Y. Xu, *Spherical Harmonics*, arXiv:1304.2585v1,
https://arxiv.org/pdf/1304.2585v1, author version of Chapter 1 of
*Approximation Theory and Harmonic Analysis on Spheres and Balls* (2013).
Read Section 1, Theorems 1.2--1.3 and the decomposition proof, Corollaries
1.4--1.5. The source supplies harmonic decomposition and dimension counting.
The shrinking-cap matrix estimate and its application to actual Wilson
source coercivity are proved above. SciSpace's search also returned spherical
concentration and separated-variable papers; they are discovery leads, not
unread theorem evidence. No Remez theorem with unverified constants is used.
