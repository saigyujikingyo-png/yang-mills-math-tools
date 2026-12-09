# WA2 — Second-moment payment for the exact A-to-G curvature transport

Status: **PROVED-DRAFT**, audited refinement of ETD39 R1. Zero separate ETD event: the improved scalar envelope is elementary, and the transport mechanism is inherited. Combined with WA1, the complete-window curvature bound extends to all even spatial periods at least four.

## 1. No commutation assumption

On the exact physical space use `A=MKM`, `G=K^(1/2)M^2K^(1/2)`, `V=K^(1/2)M`. For a unit f in `E_theta`, put `g=A^(-1/2)f`, `h=Mg`, and `psi=Vg=Jf`. The vector psi is a unit vector in `F_theta`.

Let `d=1-W_p` for an original spatial plaquette. WA1 gives

\[
 \|E_\theta d E_\theta\|
 \le\frac{L_\theta}{\beta},\qquad
 L_\theta=4[K_0+\log(1/\theta)].
\]

Since M commutes with d and both g and Ag lie in the same window,

\[
 \operatorname{Re}\langle h,dKh\rangle
 =\operatorname{Re}\langle g,dAg\rangle
 \le\frac{L_\theta}{\beta}\|g\|\|Ag\|
 \le\frac{L_\theta}{\beta\sqrt\theta}. \tag{1}
\]

The missing term is an actual commutator remainder, not an error that may be discarded.

## 2. Exact representation-block identity

Resolve the four distinct original links of p into doubled SU(2) labels `r=(n1,n2,n3,n4)` and define

\[
 k_r=\prod_{e\in p}c_{n_e}(\beta),\qquad \psi_r=P_r\psi.
\]

Multiplication by the fundamental plaquette trace connects r to at most sixteen neighbors s with `s_e=r_e+1` or `r_e-1` on every one of the four links. All outside representations are unchanged. On finite complete representation cutoffs, pairing the r,s matrix elements gives the exact identity

\[
 \langle\psi,W_p\psi\rangle
 -\operatorname{Re}\langle h,W_pKh\rangle
 =-\sum_{r,s}b_{rs}\langle\psi_r,W_p\psi_s\rangle,
\]

\[
 b_{rs}=\cosh\left(\frac{\log k_r-\log k_s}{2}\right)-1. \tag{2}
\]

The sum is real after pairing conjugate terms; the individual terms need not be real or positive. No independent sampling of labels is involved. Outside kinetic factors commute with `W_p` and cancel from the coefficient. The estimates below justify absolute convergence, hence passage to the full physical space.

## 3. The sharper global envelope

The required adjacent Bessel ratio is elementary. For `R_nu(x)=I_(nu+1)(x)/I_nu(x)`, the recurrence/ODE gives `R_nu'=1-(2nu+1)R_nu/x-R_nu^2`. Its positive power series has `R_nu(x)~x/(2nu+2)` near zero. At any first upward contact with one the derivative would be `-(2nu+1)/x<0`, impossible. Thus `0<R_nu<1` for the indices used here. The Bessel recurrence and this ratio bound imply

\[
 0\le\log\frac{c_n}{c_{n+1}}
 \le\log\left(1+\frac{2(n+2)}\beta\right).
\]

Set `R_r=max_e n_e` and `X_r=R_r+3`. For any neighboring s,

\[
 \frac12|\log k_r-\log k_s|
 \le2\log\left(1+\frac{2X_r}\beta\right).
\]

For any `y>=1` there is an exact identity and inequality

\[
 \cosh(2\log y)-1
 =\frac12(y-y^{-1})^2
 =\frac12(y-1)^2(1+y^{-1})^2
 \le2(y-1)^2.
\]

Consequently the globally valid envelope is

\[
 \boxed{b_{rs}\le8\frac{X_r^2}{\beta^2},}
 \tag{3}
\]

and the same bound holds with s in place of r. The extra `(1+2X/beta)^2` in ETD39 is unnecessary. This is a bound for all representations, including `R>>beta`, rather than a small-spin Taylor expansion.

Use `||W_p||<=1`, `2ab<=a^2+b^2`, symmetry, and at most sixteen neighbors. The absolute value of (2) is at most

\[
 \frac{128}{\beta^2}\sum_r X_r^2\|\psi_r\|^2
 =\frac{128}{\beta^2}\mathbb E_\psi(R+3)^2. \tag{4}
\]

Only a second moment is required.

## 4. Actual kinetic-image law and a volume-free second moment

The normalized original source `g/||g||` has Rayleigh quotient at least `theta lambda`, and its normalized kinetic image is exactly psi. ETD36 R2 therefore gives, by a union over the four selected original links,

\[
 \mathbb P_\psi(R\ge n)
 \le\min\{1,4\theta^{-1}2^{3/2-\Phi_\beta(n)}\},\qquad
 \Phi_\beta(n)=\frac{n(n+2)}{4\beta+n+2}.
\]

For beta at least one,

\[
 \Phi_\beta(n)\ge n^2/(7\beta)\ (n\le\beta),\qquad
 \Phi_\beta(n)\ge n/7\ (n>\beta).
\]

Put `a0=(log 2)/7` and `r0=exp(-a0)`. The exact discrete tail identity is

\[
 \mathbb E(R+3)^2=9+\sum_{n\ge1}(2n+5)\mathbb P(R\ge n).
\]

For the Gaussian part use

\[
 \sum_{n\ge1}n e^{-a_0n^2/\beta}
 \le\int_0^\infty(x+1)e^{-a_0x^2/\beta}dx,
\]

and the analogous integral for the sum without n. For the other part enlarge the sum to all n and sum the geometric series. Since `sqrt(beta)<=beta`, one explicit adequate constant is

\[
 C_X=9+4\,2^{3/2}\left[
 \frac1{a_0}+\frac{7\sqrt\pi}{2\sqrt{a_0}}
 +\frac{2r_0}{(1-r_0)^2}+\frac{5r_0}{1-r_0}
 \right].
\]

Thus

\[
 \mathbb E_\psi(R+3)^2\le C_X\theta^{-1}\beta. \tag{5}
\]

No representation independence, lattice-volume bound, or uniform spectral gap has entered. This also establishes absolute convergence in (2).

## 5. Complete G-window result and explicit dependence

Since `<psi,psi>=<h,Kh>=1`, combining (1), (4), and (5) gives

\[
 \langle\psi,d\psi\rangle
 \le \frac{4[K_0+\log(1/\theta)]}{\beta\sqrt\theta}
 +\frac{128C_X}{\theta\beta}.
\]

The elementary maximum `sup_(0<theta<=1) sqrt(theta) log(1/theta)=2/e` yields

\[
 \boxed{\|F_\theta(1-W_p)F_\theta\|
 \le\min\left\{2,\frac{C_*}{\theta\beta}\right\},\qquad
 C_*=4K_0+\frac8e+128C_X.} \tag{6}
\]

This deliberately non-optimal explicit constant is independent of the spatial volume, the plaquette, beta at least one, and theta in `(0,1]`. It holds for all coherent window vectors and density matrices, with all physical electric sectors included relative to the same global Perron cutoff.

Combining with the already proved partial-gauge uncertainty argument of ETD39 R2 extends its subthermal-charge exclusion and neutral-trial obstruction to the enlarged even-period geometry. This is a scope extension of inherited results, not a newly counted gap theorem.

## 6. What the result does not admit

An arbitrary finite-mean-energy vector in the G representation need not have an `A^(-1/2)` preimage in L2. Equation (6) therefore must not be silently extended from full windows to all such vectors by using WA1's original-A log-form corollary. The exact polar image of that corollary contains the dressed observable `J d J*`, not the original face multiplication d. This distinction remains explicit.

The result still controls local ultraviolet curvature. No claim is made about the first nonvacuum physical eigenvalue, the quality of a coherent boundary trial, or a continuum mass gap.
