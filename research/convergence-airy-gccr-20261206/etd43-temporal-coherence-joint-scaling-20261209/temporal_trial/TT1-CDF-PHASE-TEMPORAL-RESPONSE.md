# TT1 — the exact square charge phase has a nonzero full time response

2026-12-09. **PROVED-DRAFT**, conditional on the inherited BW3 full
fixed-square Hilbert–Schmidt limit. **Zero new ETD events:** this completes
CBDV-R2 using the already established BW3 kernel. It is not another
single-square gap theorem, nor a general positive charge-block law.

## 1. Actual positive bridge on the complete filled square

Use the actual four-link filled SU(2) square, probability Haar, the full
Gauss class space, and the magnetic shift of BW3. In its character basis,

\[
G_\beta(n,m)=c_n^2c_m^2e^{-\beta}
[I_{|n-m|}(\beta)-I_{n+m+2}(\beta)],\qquad
c_n=I_{n+1}(\beta)/I_1(\beta).
\tag{1.1}
\]

The sine-product integral proves (1.1). Positivity of every entry follows
by telescoping the same-parity Bessel recurrence
\(I_k-I_{k+2}=2(k+1)I_{k+1}/\beta>0\), from \(|n-m|\) to
\(n+m+2\). This uses the exact magnetic integral and all character
indices. In a general spatial graph, no analogous scalar entrywise
positive charge-block law has been established here.

Let \(\Omega_{\beta,n}>0\) be its normalized Perron vector, let
\(\lambda_\beta\) be its Perron root, and put

\[
P_\beta(n,m)=\frac{G_\beta(n,m)\Omega_{\beta,m}}
{\lambda_\beta\Omega_{\beta,n}},\qquad
\pi_{\beta,n}=\Omega_{\beta,n}^{2}.
\]

The row sums of P are one, and \(\pi_nP(n,m)=\pi_mP(m,n)\). For any
unit-modulus sequence u, the exact full temporal response obeys

\[
1-\frac{\langle u\Omega_\beta,G_\beta u\Omega_\beta\rangle}
{\lambda_\beta}
=\frac12\sum_{n,m}\pi_{\beta,n}P_\beta(n,m)|u_n-u_m|^2.
\tag{1.2}
\]

This identity concerns the actual full charge bridge. Replacing it by
nearest-neighbor charge increments would erase the relevant time scale.

## 2. Limit of the exact closed-polygon phase

BW3 embeds the character coefficients as step functions on intervals
\([n/\sqrt\beta,(n+1)/\sqrt\beta)\). The complete G kernel converges in
Hilbert–Schmidt norm to

\[
g(x,y)=(2\pi)^{-1/2}e^{-3(x^2+y^2)/2}(e^{xy}-e^{-xy}),\qquad x,y>0.
\]

With \(r=3-\sqrt8\) and \(\sigma=\sqrt8\), the normalized Perron
vector and the complete radial eigenvalue ratios are

\[
f_0(x)=2\sigma^{3/4}\pi^{-1/4}xe^{-\sigma x^2/2},\qquad
\lambda_0=r^{3/2},\qquad \lambda_j/\lambda_0=r^{2j}.
\tag{2.1}
\]

These are inherited results, not this packet's novelty. The probability
\(f_0(x)^2dx\) becomes Gamma(shape 3/2, rate 1) after \(t=\sigma x^2\).

For sufficiently large beta, the CBDV-R2 closed polygon is available:
its edge lengths are \(p_n=\Omega_{\beta,n}^2\), total length one,
and maximal edge tending to zero. Choose its common circumradius R so

\[
\sum_n\alpha_n=2\pi,\qquad
\alpha_n=2\arcsin[p_n/(2R)].
\]

Its edge phases are \(u_n=\exp(i[\pi/2+\sum_{k<n}\alpha_k+
\alpha_n/2])\). The closed polygon gives \(\sum_np_nu_n=0\)
exactly. The radius is bounded below by \(1/(2\pi)\), and the uniform
arcsine expansion, with \(\max p_n\to0\), gives
\(R\to1/(2\pi)\) and
\(\sup_n|\sum_{k<n}\alpha_k-2\pi\sum_{k<n}p_k|\to0\).

Norm convergence of the positive Perron vectors gives L1 convergence
of their squared densities. Therefore their CDFs converge uniformly,
and the embedded exact phase vector converges in L2 to

\[
i\exp[2\pi i F_\Gamma(\sigma x^2)]f_0(x),
\tag{2.2}
\]

where \(F_\Gamma\) is the Gamma(3/2,1) CDF. The constant phase i has
no effect on the response. Exact finite-beta orthogonality has been
retained throughout this passage.

## 3. Complete fixed-time expansion and a paid spectral tail

Let

\[
\ell_j(t)=\frac{L_j^{1/2}(t)}
{\sqrt{\Gamma(j+3/2)/(j!\,\Gamma(3/2))}},\qquad
a_j=\int_0^\infty e^{2\pi iF_\Gamma(t)}\ell_j(t)
\frac{t^{1/2}e^{-t}}{\Gamma(3/2)}\,dt.
\]

The Laguerre basis is complete in this radial probability space. Thus
\(a_0=\int_0^1e^{2\pi iu}du=0\) and \(\sum_{j\ge1}|a_j|^2=1\).
For every fixed integer N>=1, convergence of the complete operators and
vectors gives

\[
\boxed{\lim_{\beta\to\infty}
\frac{\langle u\Omega_\beta,G_\beta^Nu\Omega_\beta\rangle}
{\lambda_\beta^N}
=R_N=\sum_{j\ge1}r^{2jN}|a_j|^2>0.}
\tag{3.1}
\]

Strict positivity follows from completeness and positive eigenvalues;
it does not rely on decimal quadrature. Since the displayed coefficients
have total squared mass one, truncation at J pays the explicit error

\[
0\le R_N-\sum_{j=1}^Jr^{2jN}|a_j|^2
\le r^{2(J+1)N}.
\tag{3.2}
\]

For N=1, J=6, floating multiprecision quadrature evaluates the partial sum
as approximately 0.00625463279707195576, and the analytic remainder
bound is \(r^{14}\approx1.9154940643\times10^{-11}\). A separate
two-dimensional positive-kernel quadrature gives approximately
0.006254632797938. The numerical integration error of these decimal
approximations has **not** been enclosed by intervals; (3.2) pays the
spectral tail only. This is not an exact finite interval certificate.

The scalar phase keeps the full charge probabilities, and hence all
one-link kinetic factors, unchanged. Its local charge differences
nevertheless do not determine its complete temporal response. The
bounded-energy, connected, mixed-probe obstruction is proved separately
in TT2; this square completion is deliberately counted zero.

## 4. Sources and verification

The original-model compact limit is BW3, read in full. The polygon is
CBDV-R2, read in full. The radial eigenfunctions and normalization use
Odake, arXiv:2008.10756v2, sections 2 and 3.1–3.2; Mehler and Bessel
recurrence formulas were checked against the exact DLMF entries listed
in SOURCES.md. The positive-bridge algebra and phase-limit argument are
given above. See checks.py and CHECK-RECORD.md for the two independent
numerical evaluations and their scope.
