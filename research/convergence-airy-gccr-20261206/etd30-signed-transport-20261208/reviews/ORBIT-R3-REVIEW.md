# Internal scoped review of R3 continuous-star Hellinger control

2026-12-08. Reviewer: `orbit_audit`. **Zero additional ETD cycles.** This is an internal analytical review, not an independent outside-model or proof-kernel audit. Reviewed `root/R3-CONTINUOUS-STAR-HELLINGER.md` after its creation.

## Verdict

The two coefficients

\[
\rho_\beta=1-\frac{3}{256\beta^2}+O(\beta^{-3}),
\qquad
D_{\rm KL}(\mu_\beta\Vert\nu_\beta)
=\frac{3}{64\beta^2}+O(\beta^{-3})
\]

are correct. The exact product-affinity and stated total-variation crossover are correct with the half-`L^1` convention for total variation. The document properly restricts independence to the specified auxiliary product model and makes no such claim about four-dimensional Wilson stars.

The draft's domination argument is sufficient. Two short proof-completion details are useful: obtain the factor `q` in the remainder of R3.3 by integrating the uniform Bessel-ratio expansion; and derive the differentiated cumulant expansion directly, rather than differentiating an unspecified `O(beta^-3)` term. Both details are supplied below. Neither changes a coefficient or hypothesis.

## 1. Exact reference law and moment domination

Normalized `S^3` Haar gives the real coordinate `z=Re(v)` density

\[
\frac2\pi\sqrt{1-z^2}\,dz,\qquad -1\le z\le1.
\]

With `x=1-z`, `q=5 beta x/6`, the reference `q` law is exactly Gamma with a bounded cutoff weight:

\[
d\nu_\beta^{Q}(q)=\frac{f_\beta(q)}{E_\gamma f_\beta}\,d\gamma(q),
\quad \gamma=\operatorname{Gamma}(3/2,1),
\quad f_\beta(q)=\sqrt{1-\frac{3q}{5\beta}}
\mathbf1_{[0,5\beta/3]}(q).
\tag{1}
\]

The identity

\[
0\le1-f_\beta(q)\le\frac{3q}{5\beta},\qquad q\ge0,
\tag{2}
\]

holds also beyond the cutoff: there the right side is at least one. The normalizing denominator is bounded below by a positive constant for `beta>=1`, by restricting to `q<=1`. Thus every fixed polynomial moment under `nu_beta` is uniformly bounded, and its difference from the Gamma moment is `O(beta^-1)`. There is no hidden substitution of a Gaussian or a different exterior measure.

## 2. Remainder with its required zero at q=0

Put `zeta=q/(3 beta)`, so `0<=zeta<=5/9`, and

\[
h=6\beta\sqrt{1-\zeta},\qquad L=6\beta,
\qquad 4\beta\le h\le L.
\]

The uniform positive-argument Bessel ratio has

\[
A(t)=\frac{I_2(t)}{I_1(t)}
=1-\frac{3}{2t}+O(t^{-2}),\qquad t\ge4\beta.
\]

Since `psi=int_h^L A(t)dt`, integration gives

\[
\psi=(L-h)+\frac32\log(h/L)+O(q/\beta^2).
\tag{3}
\]

Indeed `L-h=2q/(1+sqrt(1-zeta))<=6q/5`. This directly controls the difference of remainders and avoids differentiating a Bessel `O` term without justification.

Uniform Taylor expansion on the compact interval `0<=zeta<=5/9` now gives

\[
L-h=q+\frac{q^2}{12\beta}+O(q^3/\beta^2),
\qquad
\frac32\log(h/L)=-\frac{q}{4\beta}+O(q^2/\beta^2).
\]

Therefore, in fact globally on the support,

\[
e_\beta(q)=\psi-q
=\frac{q^2-3q}{12\beta}
+O\left(\frac{q+q^2+q^3}{\beta^2}\right).
\tag{4}
\]

The draft's more conservative strategy of using (4) only up to `q<=beta/2` and using the exponentially small complement also works.

For an alternative elementary way to see the uniform positive-argument expansion, substitute `u=t(1-z)` into the exact Haar integral for `F_0(t)`. This gives

\[
F_0(t)=\sqrt{\frac2\pi}\,e^t t^{-3/2}
E_\gamma\left[\sqrt{1-\frac{u}{2t}}\,
\mathbf1_{[0,2t]}(u)\right].
\]

Expansion on `u<=t` and the Gamma tail on its complement gives the familiar first coefficients `1-3/(8t)-15/(128t^2)+O(t^-3)`. No small-argument Bessel behavior enters this model.

## 3. Exponential Taylor remainders, including the derivative

The inherited aligned-star bounds used in R3.4 imply

\[
|e_\beta(q)|\le C(q+q^2)/\beta,
\qquad
e^{-t e_\beta(q)}\le e^{2q/(3\beta)},\quad0\le t\le1.
\]

Together with (1), they imply uniformly for `beta>=2` and `0<=t<=1`

\[
E_\nu\left[|e_\beta|^3e^{(-t e_\beta)_+}\right]
=O(\beta^{-3}).
\tag{5}
\]

One may dominate by a fixed polynomial times `e^{-q/2}`. Thus the expanding support and the fact that `e_beta` is not uniformly small do not invalidate the exponential expansion.

Let `a_beta=E_nu e_beta` and `v_beta=Var_nu(e_beta)`. Direct Taylor expansion with (5) gives both

\[
\log Z(t)=-t a_\beta+\frac{t^2}{2}v_\beta+O(\beta^{-3}),
\]

and

\[
\frac{d}{dt}\log Z(t)
=-a_\beta+t v_\beta+O(\beta^{-3}).
\tag{6}
\]

For the second line, expand `-E_nu[e_beta exp(-t e_beta)]` directly to second order before dividing by `Z(t)`. Equation (5) controls its remainder. This is stronger than, and avoids, formally differentiating an unqualified big-`O` estimate.

## 4. Exact constants and normalizations

For `r(q)=(q^2-3q)/12`, the Gamma moments are

\[
E q=3/2,\quad E q^2=15/4,\quad E q^3=105/8,\quad E q^4=945/16.
\]

They give

\[
E r=-1/16,\qquad E r^2=25/256,\qquad
\operatorname{Var}(r)=3/32.
\]

Equations (2) and (4) imply

\[
a_\beta=-1/(16\beta)+O(\beta^{-2}),\quad
v_\beta=3/(32\beta^2)+O(\beta^{-3}).
\]

The actual normalized likelihood is `dmu/dnu=exp(-e_beta)/Z(1)`. Consequently

\[
\log\rho_\beta=\log Z(1/2)-\tfrac12\log Z(1)
=-v_\beta/8+O(\beta^{-3}),
\]

and, by (6),

\[
D_{\rm KL}(\mu\Vert\nu)
=(\log Z)'(1)-\log Z(1)
=v_\beta/2+O(\beta^{-3}).
\]

These yield the displayed coefficients. No first-order mean is left after normalized-law comparison. The Hellinger **affinity** convention is important: under the alternative unhalved squared Hellinger distance, that distance is `2(1-rho_beta)`.

Finally `log rho_beta=-(3/256)beta^-2(1+O(beta^-1))`. Thus even for `N=N(beta)` growing arbitrarily fast, the relative error in `N log rho_beta` remains `O(beta^-1)`. The conclusions for `N/beta^2 -> 0`, a finite positive limit, or infinity follow as stated. No independence of actual Wilson stars is needed or asserted in this zero-count review.
