# JC2 — a paid nonlinear repair and exact seed transport

Status **PROVED-DRAFT**. Same original filled planar disk, exact Haar face
coordinates, and actual magnetic seed as JC1. No dynamical independence of
faces is asserted. Polynomial repair and exact completion address the same
obstacle and are counted as one source-to-return event.

## 1. First-order transport with a positive Jacobian

Put epsilon=1/beta and define on R³

\[
T_\beta(y)=\left[1+\frac{|y|^2-3}{24\beta}\right]y.
\tag{1}
\]

For beta>=1, the two tangential derivative eigenvalues are
`1+(|y|²-3)/(24 beta)>=7/8`, and the radial eigenvalue is
`1+(|y|²-1)/(8 beta)>=7/8`. Hence T_beta is a smooth orientation-preserving
radial diffeomorphism of R³ onto itself, not a signed polynomial density.
Let q_beta be T_beta#gamma. Let q_beta^c be its restriction to the principal
chart ball B_(pi sqrt(beta)), renormalized to probability. The discarded
q_beta probability is O(exp(-c beta)): T_beta maps radii of order sqrt(beta)
to radii of order sqrt(beta), with constants independent of beta.

Taking square roots and undoing the exact Haar unitary gives a normalized,
conjugation-invariant actual SU(2) trial vector from q_beta^c. Its product
over planar faces is a legitimate full Gauss physical vector. The action of
the model has not been changed.

## 2. The second score and its exact extensive price

Use the explicit f,g from JC1. The density of the pullback T_beta^{-1}#P_beta
relative to gamma is

\[
\frac{p_\beta(T_\beta(y))\det DT_\beta(y)}{\gamma(y)}.
\]

Set z=|y|², h=(z-3)/24 and k=(z-1)/8. The first logarithmic coefficient is
`f(z)-h z+2h+k=0`. The second is

\[
H(z)=g(z)+2hz f'(z)-\tfrac12h^2z-h^2-\tfrac12k^2
=\frac{3z^3-41z^2+65z+105}{640}.
\tag{2}
\]

Exact chi²_3 moments give

\[
E H=0,\qquad E H^2=\frac{2721}{10240}.
\tag{3}
\]

The tail argument is fully paid as in JC1. T_beta(y) has norm at least
7|y|/8; its determinant is bounded by a fixed polynomial in |y| for beta>=1.
The pulled-back p_beta thus has an integrable Gaussian tail uniform in beta.
On |y|<=beta^(1/12), Taylor expansions with polynomial remainder yield

\[
\sqrt{p_\beta(T_\beta(y))\det DT_\beta(y)}
=\sqrt\gamma(y)+\frac{H(|y|^2)}{2\beta^2}\sqrt\gamma(y)
+O_{L^2}(\beta^{-3}).
\tag{4}
\]

Outside the local ball both densities and all polynomial correction terms
have faster-than-polynomial tails. The compact truncation of q_beta adds
only an exponentially small term. Hellinger affinity is invariant under a
common diffeomorphism, so

\[
\boxed{\int\sqrt{p_\beta q_\beta^c}
=1-\frac{2721}{81920\beta^4}+O(\beta^{-5}).}
\tag{5}
\]

For the actual M-face seed and this transported trial,

\[
\boxed{-\log F^{\rm transported}_{\beta,M}
=\frac{2721M}{40960\beta^4}(1+O(\beta^{-1})).}
\tag{6}
\]

Thus this explicit positive correction improves the product scale from
M/beta² to M/beta⁴. It still fails along M=L² and beta proportional to log L.
The result is a quantitative correction, not an all-orders assertion. More
generally, a nonzero centered first remaining square-root density score of
order beta^-k produces an affinity price of order beta^(-2k); this conditional
observation is not separately counted as a new event.

## 3. Exact radial completion removes the seed cost for every M

The finite-order failure does not mean that the magnetic seed intrinsically
resists preparation. Define radial distribution functions

\[
F_\beta(r)=\int_{|x|\le r}p_\beta(x)dx,
\qquad F_G(r)=\int_{|y|\le r}\gamma(y)dy,
\]

and the increasing radial map

\[
Q_\beta(y)=q_\beta^{\rm rad}(|y|)\frac y{|y|},
\quad q_\beta^{\rm rad}(r)=F_\beta^{-1}(F_G(r)),
\quad Q_\beta(0)=0.
\tag{7}
\]

For finite r>0 the radial derivative is positive by differentiation of the
CDF identity; near zero, the positive smooth radial densities give a smooth
radial extension. Q_beta maps R³ onto the open principal chart ball and
intertwines rotations. Change of variables proves exactly

\[
p_\beta(Q_\beta(y))\det DQ_\beta(y)=\gamma(y).
\tag{8}
\]

There is no Gaussian approximation in (8). Let J_beta(x) be the exact scaled
Haar density, so `p_beta(x)=M_beta(U(x))² J_beta(x)/Z_mag,beta` with
`Z_mag,beta=e^{-beta} F0(beta)`. Applying Q_beta independently in the *exact
planar face coordinates* defines the unitary

\[
(\mathcal U_{\beta,M}f)(y)
=\prod_{p=1}^M
\sqrt{J_\beta(Q_\beta(y_p))\det DQ_\beta(y_p)}
\ f\big(U(Q_\beta(y_1)),\ldots,U(Q_\beta(y_M))\big).
\tag{9}
\]

It maps the entire actual physical space onto the simultaneous-rotation
invariant Euclidean space, because every radial map commutes with the root
Gauss action. In particular,

\[
\boxed{\mathcal U_{\beta,M}h_{\beta,M}=\sqrt{\gamma^{\otimes M}}
\quad\text{for every finite }\beta>0,M.}
\tag{10}
\]

This pays the seed comparison exactly, including all representation tails
and arbitrarily fast growth of M. It is an explicit one-dimensional CDF
construction in each face coordinate, not a call to an unknown vacuum.

## 4. Where the real interaction goes

Let k_beta(z,z') be the exact tree-reduced kinetic kernel with non-root Gauss
variables integrated and root Gauss restriction retained, as in SK1. The
unitarily transformed full A_beta kernel is exactly

\[
\boxed{
\widetilde A_{\beta,M}(y,y')
=Z_{\rm mag,\beta}^{\,M}
\sqrt{\gamma_M(y)}\,
k_\beta\big(U(Q_\beta(y)),U(Q_\beta(y'))\big)
\sqrt{\gamma_M(y')}.
}
\tag{11}
\]

All shared-edge interactions remain in this actual kinetic kernel. The
factor Z_mag,beta^M is common and cancels in Perron-normalized spectral
ratios. Equations (10)–(11) isolate precisely what a joint-scale proof still
has to estimate: the nonlinear transformed *complete* kinetic operator,
with growing geometry and its true Perron root. No independence of kinetic
increments, no four-dimensional decoupling and no operator-norm bound are
inferred from making one seed exactly Gaussian.

For a three-dimensional spatial slice the original face variables are
constrained and are not independent Haar coordinates. Applying (7) separately
to all such faces would be invalid. The planar construction therefore repairs
a concrete step in DV2 while leaving the target geometry and dynamics OPEN.

## Source mechanism and scope

Lüscher, arXiv:0907.5491v3, sections2.3–4.3 was read: transformed action minus
log Jacobian, exact transport identity, flow Jacobian, and the elliptic
equation for a trivializing flow. In particular, existence of a finite-field
trivializing map does not bound its geometry dependence or preserve a simple
kinetic term. We use that mechanism to demand the exact Jacobian and to locate
the surviving dynamics in (11). The paper's SU(3) construction is not imported
as an SU(2) quantitative estimate. The radial map, its score cancellation,
constants, exact SU(2) CDF and original planar transfer identity are proved here.
