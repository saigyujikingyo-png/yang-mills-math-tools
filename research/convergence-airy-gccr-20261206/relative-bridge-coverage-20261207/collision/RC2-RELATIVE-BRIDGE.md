# RC2 — same-denominator heat bridge and its true odd conditional channel

Status: **PROVED-DRAFT**, with an exact rational SU(2) control. Actual physical contraction remains **OPEN**.

## Source and return

After the obstruction in `RC2-TRIGGER.md`, retrieved Anantharam–Gohari–Kamath–Nair, [arXiv:1304.6133v1](https://arxiv.org/pdf/1304.6133), Section I.A, equations (4)–(6) and their proofs; Section I.B Theorem 2 and its tensor singular-value proof. Their exposition explicitly works with finite alphabets. We use its conditional-expectation and normalized-kernel mechanism and prove the compact continuous adaptation directly below. No information-theoretic contraction coefficient is confused with relative-entropy contraction. A requested publisher Gaussian article was inaccessible; no claim is imported from its full text.

## RC2.1 exact relative bridge

Let X be a finite compact product of SU(2)'s, with Haar dx, positive symmetric heat kernel h_s(x,y), and a center involution C commuting with it. The same proof works for a finite commuting center group and a specified nontrivial character.

Let `f=H_u xi_+`, `g=H_v nu_+` be the actual positive endpoint factors and `f_-=H_u xi_-`, `g_-=H_v nu_-`, with `|f_-|<=f`, `|g_-|<=g`. They have the appropriate even/odd characters. Preserve

\[
D=\langle f,H_sg\rangle=(H_t\nu_+)(I),\quad
d\pi= D^{-1}f(x)h_s(x,y)g(y)\,dx\,dy.
\]

The original truncated target is exactly

\[
b^G=E_\pi[a(X)b(Y)],\quad a=f_-/f,\quad b=g_-/g.
\tag{RC2.1}
\]

The marginals are `mu_X=f H_sg/D` and `mu_Y=g H_sf/D`. Their center invariance makes a,b mean zero. Define

\[
(T\varphi)(x)=\frac{H_s(g\varphi)(x)}{H_sg(x)}.
\]

Conditional Jensen makes T a contraction `L2(mu_Y)->L2(mu_X)`. Its restriction to the required character subspace has norm `rho_chi<=1`, and

\[
|b^G|\le\rho_\chi\|a\|_{L^2(\mu_X)}\|b\|_{L^2(\mu_Y)}\le\rho_\chi.
\tag{RC2.2}
\]

Conjugating to Haar L2 gives the explicit normalized kernel

\[
\mathsf K(x,y)=h_s(x,y)
\sqrt{\frac{f(x)g(y)}{(H_sg)(x)(H_sf)(y)}}.
\tag{RC2.3}
\]

Its leading singular value is one. Formula (RC2.3) cancels the overall common scalar exactly; it does not remove the actual endpoint shapes. This is a genuine same-law replacement for the absolute collision norm. The inherited `exp(-3Ks/2)` is **not** a bound on this tilted operator without an additional theorem.

## RC2.2 exact Gaussian calibration: dimension factors really cancel

For Brownian heat on R^n, take f=p_a, g=p_b centered Gaussian heat densities and middle time s. Completing the quadratic form gives a centered joint Gaussian, with coordinate correlation

\[
r=\sqrt{ab/((a+s)(b+s))}.
\]

After standardization, the generating identity for Hermite polynomials gives `E[H_m(Y)|X]=r^m H_m(X)`. Their complete orthogonal basis proves the odd channel norm is r. For independent coordinates and the subspace odd in **each** coordinate, it is r^n. For only one global inversion it is r, not r^n.

The corresponding absolute L2 collision factor is
`[(a+b+s)/(2 sqrt(ab))]^(n/2)`. At a=b=s=1 it grows as `(3/2)^(n/2)`, while the true odd bridge norm is 1/2 (or `2^-n` for the all-coordinate character). Hence cancellation of an evaluation-volume loss by the bridge normalization is a real phenomenon, not simply a rephrasing of the old bound. This Gaussian calibration supplies no SU(2) physical input.

## RC2.3 an all-spin SU(2) countercontrol for a free Haar-rate transfer

For this calibration only, take f=g=`1+c chi_3`, with `0<c<1`, a strictly positive center-even density on SU(2). It is not identified with the prescribed `H_u xi_+` of the Wilson target; it tests the proposed general transfer from Haar to arbitrary even endpoint factors. The bridge test `a=b=chi_2` is odd; its normalized correlation is

\[
R_c(s)=\frac{(1+c)^2e^{-3s/2}+c^2e^{-15s/2}}
 {1+c+c(1+2c)e^{-4s}}\le\rho_-.
\tag{RC2.4}
\]

This is exact: `chi_2 chi_3=chi_2+chi_4`, `chi_3^2=1+chi_3+chi_5`, and character orthogonality leave no omitted representation tail. The bridge denominator `1+c^2e^{-4s}` cancels only after the two marginal variances are included.

At `c=1/2`, `s=2 log2`,

\[
R_{1/2}(2\log2)=\frac{36865}{197120}>\frac18=e^{-3s/2}.
\tag{RC2.5}
\]

Thus even endpoint factors can increase the odd channel relative to Haar. For the K-fold product calibration, the required all-coordinate odd channel norm is at least `(36865/197120)^K`, strictly larger than the naive `(1/8)^K`. This is an exact positive continuum SU(2) example with the complete relevant spectrum, not a spin-cutoff artifact or a Wilson counterexample.

## Remaining obstruction

The exact bridge removes a known spurious dimension loss but exposes its correct replacement: actual center communication under the endpoint-tilted bridge. Neither positive endpoint factors nor center evenness control it. RC3 must produce a usable actual-law estimate for this channel rather than import a Haar gap or multiply marginal good-event probabilities.
