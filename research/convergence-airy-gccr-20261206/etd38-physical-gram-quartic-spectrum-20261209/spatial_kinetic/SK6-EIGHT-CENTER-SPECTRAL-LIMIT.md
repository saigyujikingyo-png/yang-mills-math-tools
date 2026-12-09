# SK6 — complete actual Wilson spectrum at the eight quartic centers

2026-12-09. Status: **PROVED-DRAFT**. This is a new return after the explicit
SK6 trigger in [TRIGGERS.md](TRIGGERS.md), primary compact-convergence proof
reading, and the SK5 smoothing result. The geometry remains the original
three-link one-site spatial torus with all three SU(2) commutator faces. It is
not the target periodic spatial lattice with periods at least four.

The primary mechanism reading was Kuwae–Shioya, *Convergence of spectral
structures*, Communications in Analysis and Geometry 11 (2003), 599–673:
Definitions 2.11–2.13, Lemma 2.8 and its proof, the compact part of Theorem 2.4,
and the complete eigenvalue/multiplicity proof of Theorem 2.6. The publisher
PDF failed to open; the primary author-uploaded full paper was read instead.
The details of the actual Wilson convergence are supplied below, rather than
assumed from a local tangent expansion. Source record S8 is in [SOURCES.md](SOURCES.md).

## 1. Statement and fixed common normalization

Use exactly the common normalization of [REPORT.md](REPORT.md):

\[
A_\beta=M_\beta K_\beta M_\beta,\qquad
M_\beta=e^{-\beta V/2},\quad
V=2\sum_{i<j}|u_i\times u_j|^2,
\]

on the complete physical space
\(\mathcal H_{\rm phys}=L^2(SU(2)^3)^{\operatorname{Ad}SU(2)}\).
Each kinetic link has density \(e^{\beta\operatorname{Re}U}/F_0(\beta)\).
Thus \(0<A_\beta\le I\); the residual Gauss projection is the identity on this
space. All eight center characters are included. Put

\[
h=\beta^{-1/3},\qquad
H_q=-\tfrac12\Delta_{\mathbb R^9}
       +Q(x),\qquad Q(x)=2\sum_{i<j}|x_i\times x_j|^2.
\]

Let \(\epsilon_0<\epsilon_1\le\epsilon_2\le\cdots\) be the eigenvalues,
with multiplicity, of the **physical restriction** of \(H_q\) to simultaneous
SO(3) invariants. SK4 proves compact resolvent and a simple physical ground
state, so \(\epsilon_1-\epsilon_0>0\). No numerical value is asserted.

For each center character \(\chi\), let
\(\lambda_{\chi,0}(\beta)\ge\lambda_{\chi,1}(\beta)\ge\cdots>0\)
be the complete actual transfer eigenvalues in that sector. Then for every
fixed character and fixed index j,

\[
\boxed{\lim_{\beta\to\infty}
\frac{1-\lambda_{\chi,j}(\beta)}{h}=\epsilon_j.}
\tag{SK6.1}
\]

Equivalently the rescaled operator converges, in the precise norm-resolvent
identification below, to eight copies of the physical quartic Hamiltonian.
There is no representation cutoff and no unpriced high-mode tail. Convergence
is for every fixed spectral level, not uniform for a growing index or graph.

The actual Perron root is \(\lambda_0=\lambda_{1,0}\), with 1 denoting the
trivial character. Consequently

\[
\boxed{
1-\frac{\lambda_{1,1}}{\lambda_0}
=h(\epsilon_1-\epsilon_0)+o(h),\qquad
1-\frac{\lambda_{\chi,0}}{\lambda_0}=o(h)\quad(\chi\ne1).
}
\tag{SK6.2}
\]

The neutral excitation and the seven electric channels have different leading
orders. The second formula does not give the subleading tunneling exponent or
a positive lower bound of its order. It shows why single-well non-Abelian
confinement cannot be equated with the full neutral-and-electric transfer gap.

## 2. An exact common Hilbert-space identification

Except on the Haar-null equators, write each original link uniquely as

\[
U_i=\sigma_i\exp(hx_i),\qquad
\sigma_i\in\{\pm1\},\quad |x_i|<\frac\pi{2h}.
\]

Here \(\sigma_i=\operatorname{sign}\operatorname{Re}U_i\). Define
\(\Omega_h=B(0,\pi/(2h))^3\subset\mathbb R^9\), and write
\(j(y)=(2\pi^2)^{-1}(\sin|y|/|y|)^2\) for exponential Haar density.
The map

\[
(J_h f)_\sigma(x)=h^{9/2}
\Bigl[\prod_{i=1}^3j(hx_i)\Bigr]^{1/2}
f(\sigma_1e^{hx_1},\sigma_2e^{hx_2},\sigma_3e^{hx_3})
\tag{SK6.3}
\]

is an exact isometry into

\[
\mathcal H_\infty=\bigoplus_{\sigma\in\{\pm1\}^3}
                   L^2(\mathbb R^9)^{SO(3)},
\]

with range the functions supported in \(\Omega_h\) in every component.
Extend them by zero. The range projections tend strongly to I. Residual
conjugation becomes the same SO(3) rotation on each vector, and center flips
permute the eight components exactly. No gauge slice has deleted a physical
relative orientation.

Put

\[
\widetilde A_h=J_hA_\beta J_h^*,\qquad
T_h=h^{-1}(I-\widetilde A_h),\qquad
q_h(f)=\langle f,T_h f\rangle.
\]

The limit form is the direct sum \(q_0=\bigoplus_\sigma q_q\), with operator
\(T_0=\bigoplus_\sigma H_q\). At each fixed h, \(T_h\) is bounded and its
resolvent is **not compact**: it has essential value \(h/(1+h)\) at spectral
parameter −1. This value tends to zero. The proof requires asymptotic compactness
as h tends to zero, not a false finite-h compact-resolvent assertion.

## 3. Actual smoothing gives compactness of every bounded-energy sequence

Let \(f_h\in\mathcal H_\infty\) have bounded norms and \(q_h(f_h)\le C\).
Set \(F_h=J_h^*f_h\), \(g_h^{\rm orig}=A_\beta F_h\), and
\(g_h=J_hg_h^{\rm orig}=\widetilde A_hf_h\). Positivity and contraction give

\[
\|f_h-g_h\|^2
\le\langle f_h,(I-\widetilde A_h)f_h\rangle\le Ch.
\tag{SK6.4}
\]

To apply the **actual** SK5 smoothing map choose
\(\psi=K_\beta^{1/2}M_\beta F_h\). Then its output is precisely
\(M_\beta K_\beta^{1/2}\psi=A_\beta F_h\), and the homogeneous deficit is

\[
\|\psi\|^2-\|g_h^{\rm orig}\|^2
=\langle F_h,(A_\beta-A_\beta^2)F_h\rangle
\le Ch.
\]

Hence the complete compact Hamiltonian comparator satisfies

\[
\boxed{\langle g_h^{\rm orig},\mathscr H_\beta
                       g_h^{\rm orig}\rangle\le9Ch.}
\tag{SK6.5}
\]

In particular \(h^2\|\nabla g_h^{\rm orig}\|^2\le18C\). In any fixed
rescaled coordinate compact set, the metric and Haar factor in (SK6.3) converge
smoothly to their Euclidean values. The rescaled \(g_h\) therefore have a
uniform local H1 bound. Rellich gives a strongly convergent subsequence on every
fixed compact set.

That local compactness cannot by itself prevent escape. The global SK5 bound
also gives, for bounded \(\|f_h\|\le M\),

\[
\int\sum_i|u_i|\,|g_h^{\rm orig}|^2
\le(9Ch+3h^3M^2)/\sqrt2.
\]

On the hemisphere charts \(|u_i|=\sin(h|x_i|)\ge2h|x_i|/\pi\). Thus

\[
\boxed{\sum_\sigma\int_{\max_i|x_i|>R}|g_{h,\sigma}(x)|^2\,dx
\le\frac{\pi(9C+3h^2M^2)}{2\sqrt2R}.}
\tag{SK6.6}
\]

This uniform tail bound combines with local Rellich and (SK6.4) to make every
bounded-norm, bounded-q_h sequence precompact in the full eight-copy L2 space.
It is not a claim of independence between centers or links.

Moreover every such limit lies in the form domain of q_0. Indeed, on fixed
rescaled compacts the kinetic part of \(h^{-1}\mathscr H_\beta\) tends to
\(-\Delta/2\), and its nonnegative potential \(h^{-4}V(e^{hx})\) tends
uniformly to Q. Local weak H1 lower semicontinuity, strong local L2 convergence,
and then increasing the compact sets give \(q_0(f)\le9C\). This last bound
is only used to establish form-domain membership; the sharp limiting form
coefficient will be recovered next.

## 4. Strong generator convergence on a dense smooth core

Let \(\phi=(\phi_\sigma)\) consist of finitely many smooth compactly supported
SO(3)-invariant functions, and let \(\phi_h=J_h^*\phi\) for h small enough.
It is globally smooth on the original compact group because its support stays
away from all equators. Its Lie derivatives of order k have L2 norm
\(O_\phi(h^{-k})\).

For an original Wilson increment \(W=\exp\xi\), radial Haar integration and
the Gaussian domination used in SK1 give

\[
\mathbb E\xi_a=0,\quad
\mathbb E\xi_a\xi_b=(\beta^{-1}+O(\beta^{-2}))\delta_{ab},\quad
\mathbb E|\xi|^3=O(\beta^{-3/2}).
\]

These follow by Taylor expansion in the fixed single-link radial integral,
with Gaussian bounds for the remainder. For the three product links the mixed
covariances vanish. Taylor expansion of the exact unitary left translations,
with the integral remainder bounded in L2 by the third Lie derivatives, gives

\[
K_\beta\phi_h
=\phi_h+\frac1{2\beta}\Delta\phi_h
  +O_{L^2,\phi}(\beta^{-3/2}h^{-3}+\beta^{-2}h^{-2})
=\phi_h+\tfrac12h^3\Delta\phi_h+O_{L^2,\phi}(h^{3/2}).
\tag{SK6.7}
\]

This is a global translation estimate, so no unbounded chart-boundary leakage
or omitted off-center kernel remains. The same bound holds for
\(M_\beta\phi_h\): on the fixed rescaled support,
\(M_\beta=1-hQ/2+O_{C^3}(h^2)\). Consequently

\[
\frac{I-A_\beta}{h}\phi_h
=\frac{1-M_\beta^2}{h}\phi_h
 -\frac{h^2}{2}M_\beta\Delta(M_\beta\phi_h)
 +O_{L^2,\phi}(h^{1/2}).
\]

The scaled metric/Haar coefficients converge on that support, and so

\[
\boxed{T_h\phi\longrightarrow T_0\phi\quad\text{strongly in }\mathcal H_\infty.}
\tag{SK6.8}
\]

The displayed smooth core is dense in the q_0 form domain: cut off radially,
mollify on finite compacts, and average over the compact SO(3) action. The
nonnegative polynomial potential is locally bounded, so these approximations
converge in both the kinetic and potential parts of the form. The cutoffs and
averaging preserve any selected center character.

## 5. Mosco convergence with the exact coefficient

Suppose \(f_h\rightharpoonup f\), and pass to a subsequence attaining a finite
liminf of q_h. Section 3 makes that subsequence strongly convergent to f and
places f in the form domain of q_0. For every smooth core vector \(\phi\),
positivity gives

\[
q_h(f_h)\ge2\operatorname{Re}\langle f_h,T_h\phi\rangle-q_h(\phi).
\]

Using (SK6.8) and integration by parts for f in the form domain,

\[
\liminf q_h(f_h)
\ge2\operatorname{Re}q_0(f,\phi)-q_0(\phi).
\]

Taking the supremum over the form core gives exactly \(q_0(f)\). The factor9
from smoothing has therefore not been promoted into the tangent coefficient.
For the converse, (SK6.8) gives convergence of forms on compact smooth vectors;
form-core approximation and a diagonal choice give a strong recovery sequence
for every f in the q_0 domain. These are both Mosco conditions.

For completeness, the resulting resolvent convergence can be proved directly.
For fixed u, \(R_hu=(T_h+1)^{-1}u\) uniquely minimizes
\(q_h(v)+\|v\|^2-2\operatorname{Re}\langle u,v\rangle\). Its norms and q_h
energies are uniformly bounded. Section 3 gives precompactness; the Mosco
liminf and recovery properties show that every subsequential limit uniquely
minimizes the corresponding q_0 functional. Hence \(R_hu\to R_0u\) strongly.

This convergence is actually in operator norm. If not, choose unit vectors
\(u_h\rightharpoonup u\) witnessing failure. The vectors \(R_hu_h\) have
bounded q_h energy and are precompact. Self-adjointness and the already proved
strong convergence on fixed tests identify every limit as \(R_0u\).
Meanwhile \(R_0u_h\to R_0u\), since SK4 makes \(R_0\) compact. Thus
\(\|(R_h-R_0)u_h\|\to0\), a contradiction. We have proved

\[
\boxed{\|(T_h+1)^{-1}-(T_0+1)^{-1}\|\longrightarrow0.}
\tag{SK6.9}
\]

The finite-h essential value \(h/(1+h)\) is present throughout and vanishes
in this limit. No assertion that the finite-h resolvent is compact is needed.

## 6. Every center sector, ordered low levels, and the actual Perron

All the exact maps, operators, core approximations and limit forms commute with
the fixed regular action of \((\mathbb Z_2)^3\) on the center label. Projecting
onto a character therefore restricts (SK6.9) to that character subspace.
Each character occurs once in the regular representation, so its limit is one
copy of the complete physical H_q.

Norm convergence of the resolvents gives convergence of every fixed ordered
eigenvalue and of isolated spectral subspaces, with multiplicity. One may see
this directly by min–max on the positive resolvents: every fixed limit
eigenvalue is positive and eventually lies above the vanishing essential value
\(h/(1+h)\); the variational values differ by at most the operator norm in
(SK6.9). Inverting those positive values proves (SK6.1). Thus no unexamined
high-spin sequence can insert an extra bounded rescaled eigenvalue.

The original A has a strictly positive kernel on the compact group and a unique
positive Perron vector. Symmetry makes it Gauss and center invariant, so its
root is exactly \(\lambda_{1,0}\), not an external or single-well vacuum.
Equation (SK6.1) proves

\[
1-\lambda_0=h\epsilon_0+o(h),
\]

and elementary division by this same root gives (SK6.2). The eight lowest
rescaled levels coalesce at \(\epsilon_0\); one lies in each center character.

As a zero-count corollary, for integer step counts \(N_h\) with
\(N_hh\to t>0\), the neutral second/Perron ratio to power \(N_h\) tends to
\(e^{-t(\epsilon_1-\epsilon_0)}\), whereas each leading nontrivial electric
ratio to that power tends to 1. Hence the full physical second/Perron ratio
also tends to 1 at this particular zero-mode time scale. This statement is
about the fixed one-site cell. It neither identifies that scale with the
four-dimensional lattice spacing nor proves or disproves its physical mass gap.

## 7. Remaining limitation

The complete fixed-cell leading spectrum is now paid, improving the earlier
compact-test and order-only results. The subleading center splitting, its
quantitative rate, fixed-cell explicit thresholds, a growing spatial geometry,
the beta-versus-lattice-spacing relation, full source/vacuum reconstruction and
the target four-dimensional mass gap remain unresolved. This is one new
obstacle–primary-proof–return event; its compactness, resolvent proof, sector
selection and corollaries are not counted separately.
