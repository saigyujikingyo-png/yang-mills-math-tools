# JC3 — exact coarse Wilson holonomy with complete representation tails

Status **PROVED-DRAFT**. Geometry and law: an original SU(2) Wilson model
on a filled finite planar disk, free boundary, with M faces. This is a
probability theorem for the actual magnetic seed law from JC1. It is not
the complete transfer operator or a four-dimensional Wilson marginal.

## 1. Exact noncommutative sewing

Write `w_beta(U)=exp(beta Re U)/F0(beta)` for the normalized central
single-face density. The outer boundary holonomy, based at any boundary
vertex, has density

\[
f_{\beta,M}=w_\beta^{*M}
\tag{1}
\]

with respect to normalized Haar measure. No commutation of face variables
is used in (1). One proof chooses based lassos using a planar dual tree;
the exact Haar changes leave independent central face variables, and the
boundary word is their ordered product. Equivalently, remove an interior
edge shared by adjacent faces. With the remaining boundary words held
fixed, its integration is a convolution of the two central face weights.
For example, after cyclically arranging the words, the integral is

\[
\int_G f(Au^{-1})g(uB)\,du=(f*g)(AB).
\]

This follows from the Haar substitution `v=Au^{-1}` and the convolution
definition; it is valid for arbitrary central normalized weights, not only
heat kernels. Repeating face merging along a dual tree leaves the outer
boundary weight (1). Haar gauge variables integrate to one and no original
Wilson face has been deleted from its influence on that final weight.

Lévy's Theorem1.6.1 proof gives precisely this edge-integration mechanism
for the heat-kernel action. The Wilson family is **not** a convolution
semigroup: the merged weight is the convolution in (1), and is not asserted
to be another Wilson weight at an effective bare coupling.

Let chi_n be the spin n/2 character and d_n=n+1. Character orthogonality,
the Weyl Haar integral, and `I_n-I_(n+2)=2(n+1)I_(n+1)/beta` give

\[
w_\beta(U)=\sum_{n=0}^{\infty}d_n c_n(\beta)\chi_n(U),
\qquad c_n(\beta)=\frac{I_{n+1}(\beta)}{I_1(\beta)}.
\]

The identity `chi_n*chi_m=1_(n=m) chi_n/d_n` therefore proves

\[
\boxed{f_{\beta,M}(U)=
\sum_{n=0}^{\infty}d_n c_n(\beta)^M\chi_n(U),
\qquad \mathbb E\frac{\chi_n(U_{\partial})}{d_n}=c_n(\beta)^M.}
\tag{2}
\]

The estimates below justify the full series, including uniform convergence
for every fixed beta>0 and integer M>=1.

## 2. A global Bessel bound pays every representation

For nu>=1/2 and x>0,

\[
\frac{I_\nu(x)}{I_{\nu-1}(x)}
<\frac{x}{\nu-1/2+\sqrt{(\nu-1/2)^2+x^2}}
=\exp[-\operatorname{arsinh}((\nu-1/2)/x)].
\tag{3}
\]

For completeness, the Riccati proof read in Ruiz-Antolín and Segura can be
made closed here. The ratio r satisfies
`r'=1-(2nu-1)r/x-r²`. For nu>1/2 the positive zero of this right side is
the strictly increasing displayed bound b(x). Near zero,
`r(x)~x/(2nu)<x/(2nu-1)~b(x)`. At a first upward contact r=b, one would
have `(r-b)'=-b'<0`, a contradiction. The endpoint nu=1/2 is
`r=tanh(x)<1=b`. Positivity and smoothness follow from the convergent
positive Bessel series for x>0. This proves (3) without a large-order
asymptotic assumption.

Multiplying (3) for nu=2,...,n+1 and using
`arsinh(u)>=u/(1+u)` for u>=0 yields, for every integer n>=1,

\[
\begin{aligned}
c_n(\beta)
&\le\exp\left[-\sum_{j=1}^n
\operatorname{arsinh}\frac{j+1/2}{\beta}\right]\\
&\le\exp\left[-\frac{n(n+2)}{2(\beta+n+1/2)}\right]
\le\exp\left[-\frac{n}{2(\beta+1)}\right].
\end{aligned}
\tag{4}
\]

The middle step bounds every denominator `beta+j+1/2` by
`beta+n+1/2` and uses `sum_(j=1)^n(j+1/2)=n(n+2)/2`.
The final step follows directly from
`(n+2)(beta+1)>=beta+n+1/2`. The elementary inequality for arsinh follows
by differentiating: `1/sqrt(1+u²)>=1/(1+u)²`.

Character orthogonality now gives a complete, explicit bound. Set
`z=exp[-M/(beta+1)]`. Then

\[
\boxed{
\|f_{\beta,M}-1\|_{L^2(G)}^2
=\sum_{n=1}^{\infty}(n+1)^2c_n(\beta)^{2M}
\le\frac{z(4-3z+z^2)}{(1-z)^3}.}
\tag{5}
\]

The series identity is obtained by twice differentiating the geometric
series, or by summing `(n+1)² z^n`. On normalized Haar measure,

\[
\|f_{\beta,M}dU-dU\|_{\mathrm{TV}}
\le\frac12\sqrt{\frac{z(4-3z+z^2)}{(1-z)^3}}.
\tag{6}
\]

The right side may be replaced by its minimum with one. In particular,
`M/(beta+1)->infinity` implies full coarse-holonomy convergence to Haar,
with no representation cutoff and no assumption that the boundary word
is abelian.

## 3. A paid heat-kernel comparison on the entire group

Fix t>0 and take beta->infinity with integer M=M(beta) and M/beta->t.
For fixed n, the ordinary fixed-order Bessel expansion gives

\[
\log c_n(\beta)
=-\frac{n(n+2)}{2\beta}+O_n(\beta^{-2}).
\]

Thus `c_n^M -> exp[-t n(n+2)/2]`. Define the SU(2) heat density, with the
unit S³ Laplacian normalization,

\[
H_t(U)=\sum_{n=0}^{\infty}(n+1)e^{-t n(n+2)/2}\chi_n(U).
\tag{7}
\]

This fixed-n limit alone would not pay the infinite tail. Equation (4)
does: for all sufficiently large beta, `M/(beta+1)>=t/2`, and hence

\[
d_n|c_n^M\chi_n(U)|\le(n+1)^2e^{-tn/4},
\]

a summable majorant independent of U and beta. The heat series has an
even stronger summable bound. Dominated summation proves

\[
\boxed{\|f_{\beta,M}-H_t\|_\infty\longrightarrow0,}
\tag{8}
\]

and therefore total-variation convergence. This is an actual simultaneous
many-face limit, not the fixed-graph Gaussian chart theorem used in DV2.
It concerns a single retained compact-group holonomy.

There is also a fully specified finite-plus-tail error bound. For every
R>=0 define

\[
\mathcal T_R(z)=\sum_{n=R+1}^{\infty}(n+1)^2z^n
=z^{R+1}\left[
\frac{(R+2)^2}{1-z}
+\frac{2(R+2)z}{(1-z)^2}
+\frac{z(1+z)}{(1-z)^3}\right].
\]

Since `n(n+2)>=3n` for n>=1, the exact full comparison satisfies

\[
\begin{aligned}
\|f_{\beta,M}-H_t\|_\infty
\le{}&\sum_{n=1}^R(n+1)^2
\left|c_n(\beta)^M-e^{-tn(n+2)/2}\right|\\
&+\mathcal T_R(e^{-M/[2(\beta+1)]})
+\mathcal T_R(e^{-3t/2}).
\end{aligned}
\tag{9}
\]

Thus finite evaluations have an analytic complete-tail budget. The
accompanying floating-point evaluations are diagnostics of this inequality,
not outward-rounded interval certificates.

## 4. What this closes, and what it does not

For M=L² and beta proportional to log L, JC1 proves that the full fine-face
seed law and its chart Gaussian product have total variation tending to one.
At the same time, (6) proves that the actual boundary holonomy approaches
Haar in total variation. There is no contradiction: coarse observation can
discard the accumulated fine-configuration discrepancy.

The exactly solved original planar law therefore supplies both a rigorous
global-seed failure and a rigorous coarse success in the same joint regime.
It prevents promoting the global Hellinger obstruction into a no-go theorem
for all coarse/local comparisons. It also prevents calling (8) a complete
four-dimensional transfer estimate. Planar convolution closure does not
survive the constrained faces of a three-dimensional spatial slice or the
full temporal magnetic-kinetic interaction without a new paid comparison.

The same convolution-to-Haar mechanism has an abelian analogue. It cannot
by itself distinguish SU(2) mass generation from the four-dimensional
U(1) Coulomb phase. No four-dimensional gap or spectral ratio is deduced.

## Sources and scope

* Lévy, arXiv:math/0101239v1, Theorem1.6.1 and its proof by elementary edge
  insertion/removal and Haar convolution, printed pp11–13; §1.8.2 was also
  read. The action in the cited construction is a heat-kernel action.
  Equation (1) is proved here for the original Wilson weight, without
  claiming Wilson subdivision invariance inside its one-parameter family.
* Ruiz-Antolín and Segura, arXiv:1606.02008v1, §2, Riccati equation(10),
  Theorem2 and its upper-bound proof, pp4–5. Equation (3) is re-proved here;
  no unproved high-representation truncation is used.
* DLMF10.40.1 is used only for fixed n in (8). The uniform representation
  control comes from (4), not from exchanging a fixed-order asymptotic
  expansion with an infinite sum.
