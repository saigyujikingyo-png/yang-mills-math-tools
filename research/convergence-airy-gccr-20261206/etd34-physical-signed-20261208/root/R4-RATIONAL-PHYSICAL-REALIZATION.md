# R4 — complete rational realization of the physical one-cut block

Status: **PROVED-DRAFT**, finite spatial graph and finite odd block length.
This is an effective certificate theorem, not an evaluated four-dimensional
physical gap. The new return completes R1's still nonpolynomial half-block
matrix, preserves the physical sectors, and gives a rational acceptance
test without a density-of-states remainder or an assumed vacuum.

## 1. Overlap audit and source mechanism

The positive Taylor envelope is ETD12 SW3. The existing
`sector-weight-20261206/THERMAL-TRACE-CERTIFICATE.md` already gives complete
electric trace tails, a magnetic polynomial halo, and fixed-box eventual
certifiability. None is counted again here. Its construction pays electric
tails and magnetic absolute error. R1 instead leaves the two actual
half-blocks unevaluated. The present completion replaces them symmetrically
with positive polynomials and pays their error **relative to the original
block's Perron root**, while representing the entire resulting physical
range by an exact rational generalized eigenproblem.

The primary source Diez--Miaskiwskyi, arXiv:2203.11607v1, Corollary 4.3
and Theorem 4.6 (including the pseudoinverse proof), supplies the invariant
Haar projector mechanism. Ammon et al., arXiv:1610.01931, section 2, gives
the sphere realization and polynomial integration route. We use only
SU(2)=S3 and prove its moment formula below; the paper's general-SU(N)
numerical exactness discussion is not a general theorem imported here.

## 2. Reflection-symmetric completion and its paid error

Keep R1's A, A_J, N=2q+1, F=A^q A_J A^q, and kappa=(1-r_J)^E.
Let P be the number of spatial plaquettes. Use the positive polynomials
of R1 to replace every factor in M by p_(beta/2,D_M)(eta_p Re U_p),
and every ordinary kinetic factor outside the distinguished crossing by
p_(beta,D_K)(Re UV^-1). Denote the results by M_tilde and K_tilde.
Set

\[
 \widetilde A=P_G\widetilde M\widetilde K\widetilde M P_G,
 \quad \widetilde A_J=P_G\widetilde M K_J\widetilde M P_G,
 \quad \widetilde F=\widetilde A^q\widetilde A_J\widetilde A^q.
                                                               \tag{1}
\]

Every magnetic polynomial is pointwise strictly positive, including
eta_p=-1. Ordinary kinetic polynomials are positive definite. Thus all
three operators in (1) are PSD, and F_tilde has a strictly positive
continuous kernel. All Gauss and electric symmetries are retained. No
positive-definiteness assertion is made for a twisted magnetic factor.

Define

\[
 r_M=\Pr\{\operatorname{Pois}(\beta)>D_M\},\quad
 r_K=\Pr\{\operatorname{Pois}(2\beta)>D_K\},\quad
 c=(1-r_M)^{2NP}(1-r_K)^{(N-1)E},\quad d=1-c\kappa.
                                                               \tag{2}
\]

There are exactly 2N magnetic half factors and N-1 noncentral kinetic
crossings in the expanded path integral. Positive integration gives

\[
 cF(U,V)\le\widetilde F(U,V)\le F(U,V),\qquad
 c\kappa A^N(U,V)\le\widetilde F(U,V)\le A^N(U,V).
                                                               \tag{3}
\]

Consequently, using pointwise domination on |f|,

\[
 \|A^N-\widetilde F\|\le d\lambda_0^N.                       \tag{4}
\]

One must **not** infer F_tilde <= F in form order from (3): the magnetic
multiplier changed on both sides. Equation (4), Weyl/min--max, and the
Perron comparison suffice. If t_j are the descending eigenvalues of
F_tilde, with zeros appended, then

\[
 c\kappa\lambda_0^N\le t_0\le\lambda_0^N,\qquad
 \boxed{\max\{0,c\kappa(t_j/t_0)-d\}
 \le (\lambda_j/\lambda_0)^N
 \le\min\{1,t_j/t_0+d\}.}                                  \tag{5}
\]

Every mode beyond the range of F_tilde is included in the d remainder.
There is no extra count of omitted physical states. This is an operator
norm enclosure, not a trace enclosure.

The one-cut representation R1 has error independent of N. Actually
evaluating its messages has a price: (2) counts every additionally
approximated factor. We do not describe this completion as a zero-cost
time-independent numerical construction. With beta=O(log(1/a)), N and
the lattice size polynomial in 1/a, a fixed d budget still permits
J,D_M,D_K=O(log(1/a)). This says nothing about feasible matrix size.

## 3. Exact rational physical range

Assume rational beta>0. Each polynomial p carries a positive constant
exp(-gamma). Their product in the entire block is a single known scalar
C>0, independent of external links, sector, and magnetic sign. Remove
it: F_hat=C^-1 F_tilde. All coefficients of F_hat in real quaternion
coordinates are rational. Only its eigenvalue ratios are required.

For a normalized S3 Haar coordinate x=(x0,x1,x2,x3),

\[
 \int_{S^3}\prod_{i=0}^3x_i^{b_i}\,dx=0
 \quad\text{if any }b_i\text{ is odd},
 \qquad
 \int_{S^3}\prod_i x_i^{2a_i}\,dx
 =\frac{\prod_i(1/2)_{a_i}}{(2)_{\sum_i a_i}}\in\mathbb Q.
                                                               \tag{6}
\]

Proof: write four independent standard Gaussians as radius times a
uniform sphere vector. Their even moments are products of double
factorials; the radius-squared is chi-square with four degrees of
freedom and has moment 2^A(2)_A. Dividing yields (6). Odd powers vanish
by reflection. Tensor (6) over all link and gauge variables.

The endpoint dependence of F_hat is polynomial. On an ordinary cubic
spatial graph (no plaquette uses an edge twice), the per-edge degree is
at most D_K+4D_M for q>=1, and J+4D_M for q=0. More generally replace 4
by the total occurrence count of that edge in the spatial plaquettes.
Gauge averaging is linear in each original edge coordinate and does
not increase these degrees. Thus one has an explicit finite monomial
space containing the entire image of F_hat.

Apply P_G and each electric projector E_chi to every monomial in that
space, using actual Haar integration, and compute its rational Haar
Gram matrix by (6). Select a linearly independent subfamily by exact
Gram elimination. This removes polynomial identities on S3 and all
linear dependencies; it does not drop any invariant tensor. In each
sector obtain real physical functions b_1,...,b_d with

\[
 G_{ij}=\langle b_i,b_j\rangle\in\mathbb Q,\quad G>0,
 \qquad H_{ij}=\langle b_i,\widehat F b_j\rangle\in\mathbb Q,
 \quad H\succeq0.                                             \tag{7}
\]

All internal path links and all Gauss variables are integrated by (6).
Since the image of F_hat lies in this space, every nonzero eigenvalue
of F_hat is a generalized eigenvalue of Hx=tGx. Additional zero modes
in this spanning space are harmless. This supplies a complete physical
matrix without choosing square-root Clebsch--Gordan normalizations.
It is neither exp of a compressed magnetic generator nor a local source
matrix substituted for the interacting path integral.

## 4. Rational acceptance by inertia, with full neutral centering

Let ell>0 be any rational neutral Rayleigh lower bound
v^T H_0 v/(v^T G_0 v) >= ell. Let u>=0 be rational. Certify

* H_chi-u G_chi has no positive eigenvalues for every chi != 1;
* H_0-u G_0 has at most one positive eigenvalue.

These finite inertia statements, checked by exact congruence elimination
(including 2x2 pivots when needed), prove t_1<=u for the full physical
F_hat spectrum; the neutral trial gives t_0>=ell. The common scalar C
cancels. If rational upper bounds on the Poisson tails give d<=d_plus,
then

\[
 \boxed{\frac{u}{\ell}+d_+<1
 \quad\Longrightarrow\quad
 \left\|(A/\lambda_0)^N-\Pi_\Omega\right\|
 \le\frac{u}{\ell}+d_+<1.}                                  \tag{8}
\]

Every source in the physical L2 space is covered; no bare-loop density
claim or conditioned rare-sector denominator is needed. The correct
neutral Perron vector need not have been identified explicitly.

For any fixed finite lattice with a strict proposed bound and positive
margin, (3)--(5), density of rational Rayleigh trials, and exact rational
inertia eventually certify that bound as the polynomial degrees grow.
This is fixed-box semidecision. It is not a uniform complexity result,
not a continuum estimate, and not an assertion that (8) has been checked
on the target four-dimensional refining family.

## 5. What this changes

R1's finite physical Gram is now connected to a completely specified
exact-arithmetic realization, with the complete spectral remainder and
the original normalization paid in (5). The unsolved physical claim is
still a uniform positive margin in (8). The construction applies to
Abelian transfers too and supplies no group-specific confinement by
itself. The new event is this all-source rational physical completion
of the one-cut block; the old polynomial envelope, moment technique,
and fixed-box certificate principle are explicitly inherited methods.

Primary sources:
[Diez--Miaskiwskyi](https://arxiv.org/pdf/2203.11607),
[Ammon et al.](https://arxiv.org/pdf/1610.01931).
